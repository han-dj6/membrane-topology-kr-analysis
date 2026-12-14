"""
단백질 FASTA -> 전처리 -> Kyte-Doolittle 소수성 -> window 평균 -> 윈도우별 CSV

사용법:
    python hydropathy_window.py proteins.fasta
    python hydropathy_window.py proteins.fasta --window 19 --out hydropathy_windows.csv
    python hydropathy_window.py --test      # 손 계산 값과 비교하는 자체 검증

CSV 열:
    protein_id, window_start, window_end, center_position, center_residue, score
    (위치는 모두 1부터 세는 번호이며, score는 창 안 19개 잔기의 평균 소수성)
"""
import argparse
import csv
import sys

from Bio import SeqIO
from Bio.SeqUtils import ProtParamData
from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")  # 표준 아미노산 20종
DEFAULT_WINDOW = 19


def clean_sequence(raw):
    """공백/줄바꿈을 모두 제거하고 대문자로 바꾼다."""
    return "".join(str(raw).split()).upper()


def find_invalid(seq):
    """표준 아미노산 20종이 아닌 글자(X, U, *, 숫자 등)를 찾아 돌려준다."""
    return sorted(set(seq) - STANDARD)


def window_scores(seq, window):
    """Kyte-Doolittle 값의 window 평균 리스트.

    리스트 길이 = len(seq) - window + 1
    """
    return ProteinAnalysis(seq).protein_scale(ProtParamData.kd, window)


def make_rows(protein_id, seq, window):
    """윈도우 하나당 CSV 한 줄(딕셔너리)을 만든다."""
    half = window // 2
    rows = []
    for i, score in enumerate(window_scores(seq, window)):  # i는 0부터 시작
        start = i + 1            # 창 시작 위치 (1-based)
        end = i + window         # 창 끝 위치
        center = i + half + 1    # 창 중심 잔기 위치 (점수를 이 위치에 대응시킴)
        rows.append({
            "protein_id": protein_id,
            "window_start": start,
            "window_end": end,
            "center_position": center,
            "center_residue": seq[center - 1],
            "score": round(score, 4),
        })
    return rows


def read_fasta_rows(path, window):
    """FASTA의 모든 단백질을 읽어 검사한 뒤 윈도우 행 리스트를 만든다."""
    all_rows = []
    for record in SeqIO.parse(path, "fasta"):
        seq = clean_sequence(record.seq)

        bad = find_invalid(seq)
        if bad:
            print(f"[건너뜀] {record.id}: 표준 아미노산이 아닌 글자 {bad}")
            continue
        if len(seq) < window:
            print(f"[건너뜀] {record.id}: 길이 {len(seq)} < window {window}")
            continue

        rows = make_rows(record.id, seq, window)
        top = max(rows, key=lambda r: r["score"])
        print(f"[완료] {record.id}: 길이 {len(seq)}, 윈도우 {len(rows)}개, "
              f"최댓값 {top['score']} (중심 {top['center_position']}번)")
        all_rows.extend(rows)
    return all_rows


def write_csv(rows, out_path):
    fields = ["protein_id", "window_start", "window_end",
              "center_position", "center_residue", "score"]
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def self_test():
    """IIIIIGGGGG, window 5 를 손 계산값과 비교한다."""
    expected = [4.5, 3.52, 2.54, 1.56, 0.58, -0.4]
    rows = make_rows("toy", "IIIIIGGGGG", 5)
    got = [r["score"] for r in rows]
    centers = [r["center_position"] for r in rows]
    print("손 계산:", expected)
    print("코드   :", got)
    print("중심 위치:", centers)
    ok = (len(got) == len(expected)
          and all(abs(a - b) < 1e-6 for a, b in zip(got, expected))
          and centers == [3, 4, 5, 6, 7, 8])
    print("결과:", "PASS" if ok else "FAIL")
    return ok


def main():
    parser = argparse.ArgumentParser(description="단백질 FASTA의 윈도우별 소수성 CSV 만들기")
    parser.add_argument("fasta", nargs="?", help="입력 단백질 FASTA 파일")
    parser.add_argument("--window", type=int, default=DEFAULT_WINDOW,
                        help="윈도우 크기(홀수, 기본 19)")
    parser.add_argument("--out", default="hydropathy_windows.csv", help="출력 CSV 경로")
    parser.add_argument("--test", action="store_true", help="자체 검증만 실행")
    args = parser.parse_args()

    if args.test:
        sys.exit(0 if self_test() else 1)

    if not args.fasta:
        parser.error("FASTA 파일 경로를 입력하세요 (또는 --test)")
    if args.window % 2 == 0:
        parser.error("window는 홀수여야 중심 잔기가 하나로 정해집니다")

    rows = read_fasta_rows(args.fasta, args.window)
    if not rows:
        print("저장할 결과가 없습니다.")
        sys.exit(1)
    write_csv(rows, args.out)
    print(f"저장: {args.out} ({len(rows)}행)")


if __name__ == "__main__":
    main()
