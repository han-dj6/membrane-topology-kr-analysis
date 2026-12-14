"""소수성 CSV + FASTA -> K/R 기반 막 방향 추정(교육용).

기존 hydropathy_window.py를 수정하거나 import하지 않습니다.
설치: python -m pip install biopython matplotlib koreanize-matplotlib
실행 예:
 python topology_analysis.py proteins.fasta hydropathy_windows.csv \
     --annotations annotations.csv --outdir topology_results
 python topology_analysis.py --test
 python topology_analysis.py --demo --outdir demo_results

좌표: 입력/출력 모두 1-based inclusive. 내부 문자열 슬라이스만 0-based.
주의: 임계값 초과 window 중심 구간은 실제 helix 경계가 아닙니다.
K/R 개수는 순전하가 아니며, 결과는 실제 topology의 확정 판정이 아닙니다.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.SeqUtils import ProtParamData

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
ANNOT_FIELDS = ["protein_id", "group", "feature", "start", "end",
                "cytoplasmic_side", "source", "evidence"]
WINDOW_FIELDS = ["protein_id", "window_start", "window_end",
                 "center_position", "center_residue", "score"]
RESULT_FIELDS = [
    "protein_id", "group", "boundary_source", "segment_id", "start", "end",
    "support_start", "support_end", "boundary_note", "excluded_reason",
    "matched_tm", "match_status", "reference_source", "reference_evidence",
    "flank_requested", "n_start", "n_end", "n_sequence", "n_length", "n_K", "n_R", "n_KR",
    "c_start", "c_end", "c_sequence", "c_length", "c_K", "c_R", "c_KR",
    "delta_KR_C_minus_N", "predicted_cytoplasmic_side", "reference_cytoplasmic_side",
    "comparison", "warnings"]


def read_table(path, fields):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = set(fields) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: 필요한 열 누락 {sorted(missing)}")
        return [dict(r) for r in reader if any((v or '').strip() for v in r.values())]


def write_table(path, rows, fields):
    # Excel에서도 한글을 읽기 쉽도록 BOM 포함 UTF-8 사용.
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_sequences(path):
    seqs = {}
    with open(path, encoding="utf-8-sig") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            seq = "".join(str(record.seq).split()).upper()
            if record.id in seqs:
                raise ValueError(f"FASTA ID 중복: {record.id}")
            if not seq or set(seq) - STANDARD:
                raise ValueError(f"{record.id}: 비어 있거나 비표준 잔기 포함: {sorted(set(seq)-STANDARD)}")
            seqs[record.id] = seq
    if not seqs:
        raise ValueError("FASTA에 서열이 없습니다.")
    return seqs


def load_windows(path, seqs):
    """좌표/잔기뿐 아니라 CSV 점수도 FASTA의 단순 KD 평균과 대조한다."""
    data = defaultdict(list)
    for raw in read_table(path, WINDOW_FIELDS):
        pid = raw["protein_id"]
        if pid not in seqs:
            raise ValueError(f"소수성 CSV의 ID가 FASTA에 없습니다: {pid}")
        r = {k: int(raw[k]) for k in ("window_start", "window_end", "center_position")}
        r["score"] = float(raw["score"])
        a, b, c = r["window_start"], r["window_end"], r["center_position"]
        w = b - a + 1
        if not (1 <= a <= b <= len(seqs[pid])) or w % 2 != 1 or c != (a+b)//2:
            raise ValueError(f"{pid}: 잘못된 window 좌표: {raw}")
        if raw["center_residue"] != seqs[pid][c-1]:
            raise ValueError(f"{pid}: CSV 중심 잔기와 FASTA 불일치")
        expected = sum(ProtParamData.kd[x] for x in seqs[pid][a-1:b]) / w
        if not math.isfinite(r["score"]) or abs(r["score"] - expected) > 0.00011:
            raise ValueError(f"{pid}:{c}: FASTA와 CSV 점수 불일치(다른 서열/척도/가중치 확인)")
        data[pid].append(r)
    for pid, rows in data.items():
        rows.sort(key=lambda r: r["center_position"])
        w = rows[0]["window_end"] - rows[0]["window_start"] + 1
        expected_n = len(seqs[pid])-w+1
        if len(rows) != expected_n or any(r["window_start"] != i+1 or
                r["window_end"] != i+w for i, r in enumerate(rows)):
            raise ValueError(f"{pid}: window 누락/중복/크기 혼합. 기존 코드 CSV 전체를 사용하세요.")
    missing = set(seqs)-set(data)
    if missing:
        raise ValueError(f"FASTA 중 CSV가 없는 단백질: {sorted(missing)}")
    return data


def load_annotations(path, seqs):
    data = defaultdict(list)
    if not path:
        return data
    for raw in read_table(path, ANNOT_FIELDS):
        r = {k: (raw[k] or "").strip() for k in ANNOT_FIELDS}
        pid = r["protein_id"]
        if pid not in seqs:
            raise ValueError(f"주석 ID가 FASTA에 없습니다: {pid}")
        r["feature"] = r["feature"].upper()
        r["cytoplasmic_side"] = r["cytoplasmic_side"].upper() or "UNKNOWN"
        r["start"], r["end"] = int(r["start"]), int(r["end"])
        if r["feature"] not in ("TM", "SIGNAL"):
            raise ValueError("feature는 TM 또는 SIGNAL이어야 합니다.")
        if r["cytoplasmic_side"] not in ("N", "C", "UNKNOWN"):
            raise ValueError("cytoplasmic_side는 N/C/UNKNOWN 중 하나여야 합니다.")
        if not 1 <= r["start"] <= r["end"] <= len(seqs[pid]):
            raise ValueError(f"{pid}: 주석 좌표가 서열 범위를 벗어남")
        if not r["source"]:
            raise ValueError(f"{pid}: 주석 source(접근번호/버전/출처)를 기록하세요.")
        if any(overlaps(r["start"], r["end"], x["start"], x["end"]) for x in data[pid]):
            raise ValueError(f"{pid}: 주석 구간 중복. 한 아이소폼의 TM/SIGNAL만 입력하세요.")
        data[pid].append(r)
    for pid, rows in data.items():
        rows.sort(key=lambda r: r["start"])
        if len({r["group"] for r in rows}) > 1:
            raise ValueError(f"{pid}: group 값이 서로 다릅니다.")
    return data


def overlaps(a, b, c, d):
    return max(a, c) <= min(b, d)


def detect_candidates(rows, threshold, min_centers):
    """반올림된 입력 CSV 점수에서 엄격히 > threshold인 중심 연속 구간."""
    runs, current = [], []
    for r in rows:
        if r["score"] > threshold:
            if current and r["center_position"] != current[-1]["center_position"] + 1:
                runs.append(current)
                current = []
            current.append(r)
        elif current:
            runs.append(current)
            current = []
    if current:
        runs.append(current)
    return [dict(start=g[0]["center_position"], end=g[-1]["center_position"],
                 support_start=g[0]["window_start"], support_end=g[-1]["window_end"])
            for g in runs if len(g) >= min_centers]


def get_flanks(seq, start, end, length, blockers):
    """서열 끝 및 인접 TM/SIGNAL 앞에서 절단. blocker와 겹치면 해당 쪽은 빈 flank."""
    lo, hi = 1, len(seq)
    for a, b in blockers:
        if a <= start-1:
            lo = max(lo, min(b, start-1)+1)
        if b >= end+1:
            hi = min(hi, max(a, end+1)-1)
    na, nb = max(lo, start-length), start-1
    ca, cb = end+1, min(hi, end+length)
    def one(a, b):
        text = seq[a-1:b] if a <= b else ""
        return dict(start=a if text else "", end=b if text else "", sequence=text,
                    length=len(text), K=text.count("K"), R=text.count("R"),
                    KR=text.count("K")+text.count("R"))
    return one(na, nb), one(ca, cb)


def infer_side(n, c):
    if not n["length"] or not c["length"]:
        return "INSUFFICIENT"
    if n["KR"] == c["KR"]:
        return "UNDECIDED"
    return "N" if n["KR"] > c["KR"] else "C"


def analyze(seqs, windows, annotations, threshold, min_centers, lengths):
    results, segments = [], {}
    for pid, seq in seqs.items():
        features = annotations.get(pid, [])
        tms = [r for r in features if r["feature"] == "TM"]
        signals = [r for r in features if r["feature"] == "SIGNAL"]
        candidates = detect_candidates(windows[pid], threshold, min_centers)
        for i, s in enumerate(candidates, 1):
            s["segment_id"] = f"P{i}"
            s["excluded_reason"] = "SIGNAL_SUPPORT_OVERLAP" if any(
                overlaps(s["support_start"], s["support_end"], f["start"], f["end"])
                for f in signals) else ""
        active = [s for s in candidates if not s["excluded_reason"]]
        # 중심 구간과 주석 구간의 겹침으로 대응시킨다. 복잡한 대응은 비교하지 않는다.
        hits = {s["segment_id"]: [j for j, tm in enumerate(tms) if
                overlaps(s["start"], s["end"], tm["start"], tm["end"])] for s in active}
        uses = Counter(j for js in hits.values() for j in js)
        segments[pid] = candidates
        modes = [("candidate_centers", candidates), ("annotated", tms)]
        for mode, intervals in modes:
            for index, s in enumerate(intervals):
                if mode == "annotated":
                    matched, status = [index], "REFERENCE_BOUNDARY"
                    support_a, support_b = s["start"], s["end"]
                    excluded, sid = "", f"A{index+1}"
                else:
                    excluded, sid = s["excluded_reason"], s["segment_id"]
                    matched = hits.get(sid, [])
                    status = ("EXCLUDED" if excluded else "NO_OVERLAP" if not matched else
                              "ONE_TO_ONE" if len(matched) == 1 and uses[matched[0]] == 1 else
                              "AMBIGUOUS_OVERLAP")
                    support_a, support_b = s["support_start"], s["support_end"]
                usable_reference = status in ("ONE_TO_ONE", "REFERENCE_BOUNDARY")
                ref = tms[matched[0]] if usable_reference else {}
                blockers = [(x["start"], x["end"]) for x in intervals if x is not s]
                blockers += [(x["start"], x["end"]) for x in signals]
                for length in lengths:
                    n, c = get_flanks(seq, s["start"], s["end"], length, blockers)
                    side = "EXCLUDED" if excluded else infer_side(n, c)
                    expected = ref.get("cytoplasmic_side", "UNKNOWN")
                    comparison = ("EXCLUDED" if excluded else "NOT_COMPARABLE"
                                  if expected not in ("N", "C") else "INSUFFICIENT"
                                  if side == "INSUFFICIENT" else "UNDECIDED"
                                  if side == "UNDECIDED" else "MATCH" if side == expected else "MISMATCH")
                    warning = []
                    if n["length"] != length or c["length"] != length:
                        warning.append("TRUNCATED_FLANK")
                    if n["length"] != c["length"]:
                        warning.append("UNEQUAL_LENGTHS_COUNTS_MAY_BE_BIASED")
                    if mode == "candidate_centers":
                        warning.append("CENTER_RUN_NOT_HELIX_BOUNDARY")
                    row = dict(protein_id=pid, group=features[0]["group"] if features else "unassigned",
                               boundary_source=mode, segment_id=sid, start=s["start"], end=s["end"],
                               support_start=support_a, support_end=support_b,
                               boundary_note="reference_annotation" if mode == "annotated" else "thresholded_window_centers",
                               excluded_reason=excluded, matched_tm=";".join(f"A{j+1}" for j in matched),
                               match_status=status, reference_source=ref.get("source", ""),
                               reference_evidence=ref.get("evidence", ""), flank_requested=length,
                               delta_KR_C_minus_N=c["KR"]-n["KR"],
                               predicted_cytoplasmic_side=side, reference_cytoplasmic_side=expected,
                               comparison=comparison, warnings=";".join(warning))
                    for prefix, flank in (("n", n), ("c", c)):
                        row.update({f"{prefix}_{k}": v for k, v in flank.items()})
                    results.append(row)
    return results, segments


def summarize(results, seqs, annotations, lengths):
    """분모와 판정 보류를 숨기지 않는 기술통계. flank 반복은 독립 표본이 아니다."""
    summary = []
    for pid in seqs:
        for mode in ("candidate_centers", "annotated"):
            for length in lengths:
                subset = [r for r in results if r["protein_id"] == pid and
                          r["boundary_source"] == mode and r["flank_requested"] == length]
                counts = Counter(r["comparison"] for r in subset)
                features = annotations.get(pid, [])
                row = dict(protein_id=pid, group=features[0]["group"] if features else "unassigned",
                           boundary_source=mode, flank_requested=length, rows=len(subset))
                row.update({k: counts[k] for k in ("MATCH", "MISMATCH", "UNDECIDED", "INSUFFICIENT", "NOT_COMPARABLE", "EXCLUDED")})
                summary.append(row)
    return summary


def plot_all(out, seqs, windows, annotations, segments, results, threshold, lengths):
    import matplotlib
    matplotlib.use("Agg")
    import koreanize_matplotlib  # noqa: F401
    import matplotlib.pyplot as plt
    colors = ["#1751D0", "#E2661E", "#0E9E8F", "#C08A00"]
    for number, pid in enumerate(seqs, 1):
        # 원본 ID를 파일 경로로 사용하지 않는다.
        stem = f"protein_{number:03d}"
        fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                                 gridspec_kw={"height_ratios": [4, 1.4]}, layout="constrained")
        ax, track = axes
        rows = windows[pid]
        ax.plot([r["center_position"] for r in rows], [r["score"] for r in rows], color=colors[0])
        ax.axhline(threshold, linestyle="--", color="#737D96", label=f"threshold > {threshold:g}")
        ax.set(title=f"{pid} | KD hydropathy (window {rows[0]['window_end']-rows[0]['window_start']+1})",
               ylabel="Mean KD score (not a probability)")
        ax.legend(frameon=False)
        for s in segments[pid]:
            track.broken_barh([(s["start"]-.5, s["end"]-s["start"]+1)], (1.7, .6), facecolors=colors[0])
        for f in annotations.get(pid, []):
            tm = f["feature"] == "TM"
            track.broken_barh([(f["start"]-.5, f["end"]-f["start"]+1)], (.85 if tm else 0, .6),
                             facecolors=colors[1] if tm else colors[2])
        track.set(yticks=[2, 1.15, .3], yticklabels=["Candidate centers", "Annotated TM", "Signal peptide"],
                  xlabel="Residue position (1-based)", xlim=(.5, len(seqs[pid])+.5), ylim=(-.2, 2.6))
        style_axes(axes)
        fig.savefig(out / f"{stem}_hydropathy.png", dpi=150, facecolor="#FDFDFF")
        plt.close(fig)
        for mode in ("annotated", "candidate_centers"):
            subset = [r for r in results if r["protein_id"] == pid and r["boundary_source"] == mode and not r["excluded_reason"]]
            ids = list(dict.fromkeys(r["segment_id"] for r in subset))
            # 한 페이지에 최대 6구간. flank 길이별 열을 유지한다.
            for page_start in range(0, len(ids), 6):
                page_ids = ids[page_start:page_start+6]
                fig, axes = plt.subplots(len(page_ids), len(lengths), squeeze=False,
                    figsize=(3.8*len(lengths), 2.7*len(page_ids)), layout="constrained")
                for i, sid in enumerate(page_ids):
                    for j, length in enumerate(lengths):
                        ax = axes[i][j]
                        r = next(r for r in subset if r["segment_id"] == sid and r["flank_requested"] == length)
                        bars = ax.bar(["N flank", "C flank"], [r["n_KR"], r["c_KR"]], color=colors[:2])
                        ax.bar_label(bars, padding=3, color="#1E2433")
                        ax.set_ylim(0, max(r["n_KR"], r["c_KR"], 1)+2)
                        ax.set_ylabel("K + R count")
                        ax.set_title(f"{sid} | flank {length} (actual {r['n_length']}/{r['c_length']})\n"
                                     f"Predicted: {r['predicted_cytoplasmic_side']} | {r['comparison']}", fontsize=10)
                        ax.yaxis.get_major_locator().set_params(integer=True)
                fig.suptitle(f"{pid} | {mode}\nLocal count rule only; unequal flank lengths require caution", fontsize=12)
                style_axes(axes.flat)
                fig.savefig(out / f"{stem}_{mode}_KR_{page_start//6+1}.png", dpi=150, facecolor="#FDFDFF")
                plt.close(fig)


def style_axes(axes):
    for ax in axes:
        ax.set_facecolor("#FDFDFF")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#CDD3E0")
        ax.tick_params(colors="#505A74")
        ax.title.set_color("#1E2433")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E2E6F0", linewidth=.6)


def make_demo(out):
    """실제 단백질이 아닌 인공 서열. reference 방향도 교육용으로 지정."""
    out.mkdir(parents=True, exist_ok=True)
    seq = "GSDENTQAGS" + "L"*19 + "RRRHIVRKRT"
    fasta, windows, annot = out/"demo.fasta", out/"demo_windows.csv", out/"demo_annotations.csv"
    fasta.write_text(">toy_artificial NOT_A_REAL_PROTEIN\n"+seq+"\n", encoding="utf-8")
    rows = []
    for i in range(len(seq)-18):
        rows.append(dict(protein_id="toy_artificial", window_start=i+1, window_end=i+19,
                         center_position=i+10, center_residue=seq[i+9],
                         score=round(sum(ProtParamData.kd[x] for x in seq[i:i+19])/19, 4)))
    write_table(windows, rows, WINDOW_FIELDS)
    write_table(annot, [dict(protein_id="toy_artificial", group="artificial_not_a_taxon", feature="TM",
                start=11, end=29, cytoplasmic_side="C", source="ARTIFICIAL_NOT_UNIPROT",
                evidence="Assigned for software demonstration; not experimental")], ANNOT_FIELDS)
    return fasta, windows, annot


def self_test():
    """외부 다운로드 없이 좌표, 계수, 판정, 제외 및 대응을 검증."""
    seq = "GSDENTQAGS" + "L"*19 + "RRRHIVRKRT"
    n, c = get_flanks(seq, 11, 29, 10, [])
    assert (n["KR"], c["K"], c["R"], c["KR"]) == (0, 1, 5, 6)
    assert (n["start"], n["end"], c["start"], c["end"]) == (1, 10, 30, 39)
    assert infer_side(n, c) == "C"
    assert infer_side(n, n) == "UNDECIDED"
    n0, _ = get_flanks(seq, 1, 19, 10, [])
    assert infer_side(n0, c) == "INSUFFICIENT"
    short, _ = get_flanks(seq, 11, 29, 15, [(1, 8)])
    assert short["sequence"] == seq[8:10] and short["length"] == 2
    rows = [dict(center_position=i, window_start=i-1, window_end=i+1, score=v)
            for i, v in zip(range(2, 7), [1.6, 2., 2., 0., 3.])]
    runs = detect_candidates(rows, 1.6, 1)
    assert [(s["start"], s["end"]) for s in runs] == [(3, 4), (6, 6)]
    assert len(detect_candidates(rows, 1.6, 2)) == 1
    windows = {"toy": [dict(window_start=1, window_end=19, center_position=10, score=2.)]}
    tm = dict(start=11, end=29, feature="TM", cytoplasmic_side="C", group="toy",
              source="ARTIFICIAL", evidence="test")
    out, _ = analyze({"toy": seq}, windows, {"toy": [tm]}, 1.6, 1, [10])
    assert next(r for r in out if r["boundary_source"] == "annotated")["comparison"] == "MATCH"
    assert next(r for r in out if r["boundary_source"] == "candidate_centers")["comparison"] == "NOT_COMPARABLE"
    signal = dict(start=1, end=9, feature="SIGNAL", cytoplasmic_side="UNKNOWN", group="toy", source="ARTIFICIAL", evidence="test")
    out, _ = analyze({"toy": seq}, windows, {"toy": [signal, tm]}, 1.6, 1, [10])
    assert next(r for r in out if r["boundary_source"] == "candidate_centers")["comparison"] == "EXCLUDED"
    # 두 후보가 같은 TM에 대응하면 독립적인 일치 판정을 하지 않는다.
    split_windows = {"toy": [dict(window_start=i-1, window_end=i+1, center_position=i, score=v)
                              for i, v in [(15, 2.), (16, 0.), (17, 2.)]]}
    out, _ = analyze({"toy": seq}, split_windows, {"toy": [tm]}, 1.6, 1, [10])
    assert all(r["match_status"] == "AMBIGUOUS_OVERLAP" for r in out if r["boundary_source"] == "candidate_centers")
    print("PASS: 손 계산 K/R=0/6, 좌표, 동률, 빈 flank, 경계 절단, 임계값, 구간 병합, 주석 비교, 신호 제외, 중복 대응")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fasta", nargs="?")
    p.add_argument("windows_csv", nargs="?")
    p.add_argument("--annotations", help="TM/SIGNAL 주석 CSV. 없으면 주석 비교 불가")
    p.add_argument("--threshold", type=float, default=1.6)
    p.add_argument("--min-centers", type=int, default=1, help="최소 연속 중심 수(helix 길이가 아님)")
    p.add_argument("--flanks", type=int, nargs="+", default=[10, 15, 20])
    p.add_argument("--outdir", type=Path, default=Path("topology_results"))
    p.add_argument("--no-plots", action="store_true")
    p.add_argument("--test", action="store_true")
    p.add_argument("--demo", action="store_true", help="인공 서열을 생성하고 분석")
    args = p.parse_args()
    if args.test:
        self_test()
        return
    if not math.isfinite(args.threshold) or args.min_centers < 1 or any(n < 1 for n in args.flanks):
        p.error("유한한 threshold, 1 이상인 min-centers/flanks가 필요합니다.")
    if args.demo:
        if args.fasta or args.windows_csv or args.annotations:
            p.error("--demo와 실제 입력을 함께 지정하지 마세요.")
        args.fasta, args.windows_csv, args.annotations = make_demo(args.outdir/"artificial_inputs")
    if not args.fasta or not args.windows_csv:
        p.error("FASTA와 기존 소수성 CSV를 모두 지정하세요.")
    lengths = sorted(set(args.flanks))
    seqs = read_sequences(args.fasta)
    windows = load_windows(args.windows_csv, seqs)
    annot = load_annotations(args.annotations, seqs)
    results, segments = analyze(seqs, windows, annot, args.threshold, args.min_centers, lengths)
    summary = summarize(results, seqs, annot, lengths)
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    write_table(out/"topology_results.csv", results, RESULT_FIELDS)
    write_table(out/"comparison_summary.csv", summary, list(summary[0]))
    write_table(out/"protein_index.csv", [dict(plot_prefix=f"protein_{i:03d}", protein_id=pid,
                sequence_length=len(seq), group=annot[pid][0]["group"] if annot.get(pid) else "unassigned",
                window_size=windows[pid][0]["window_end"]-windows[pid][0]["window_start"]+1,
                candidate_count=len(segments[pid]), annotated_tm_count=sum(r["feature"] == "TM" for r in annot.get(pid, [])))
                for i, (pid, seq) in enumerate(seqs.items(), 1)],
                ["plot_prefix", "protein_id", "sequence_length", "group", "window_size", "candidate_count", "annotated_tm_count"])
    files = [args.fasta, args.windows_csv] + ([args.annotations] if args.annotations else [])
    config = dict(threshold=args.threshold, comparison="rounded CSV score > threshold", min_centers=args.min_centers,
                  flanks=lengths, candidate_boundary="thresholded centers; not actual helix boundary",
                  signal_policy="exclude candidate if any contributing window overlaps annotated SIGNAL",
                  inputs=[dict(path=str(f), sha256=hashlib.sha256(Path(f).read_bytes()).hexdigest()) for f in files],
                  warning="Local KR counts only. No global topology constraint. No taxon-wide inference.")
    (out/"run_config.json").write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")
    if not args.no_plots:
        plot_all(out, seqs, windows, annot, segments, results, args.threshold, lengths)
    print(f"완료: {out.resolve()} | 단백질 {len(seqs)}개, 분석 조건행 {len(results)}개")
    print("분석 조건행은 독립 표본 수가 아닙니다. CENTER 구간은 실제 helix 경계가 아닙니다.")
    if not args.annotations:
        print("주의: 주석 없음. 신호펩타이드 제외 및 UniProt 방향 비교를 수행할 수 없습니다.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError) as exc:
        raise SystemExit(f"오류: {exc}")
