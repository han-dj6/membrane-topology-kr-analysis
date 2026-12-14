"""실행: python -m unittest -v test_topology_analysis.py"""
import csv
from pathlib import Path
import tempfile
import unittest
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
import topology_analysis as t


class TopologyTests(unittest.TestCase):
    def test_builtin(self):
        t.self_test()

    def test_original_csv_compatibility(self):
        # 첨부 hydropathy_window.py와 같은 API/반올림/좌표 공식으로 만든 CSV.
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as folder:
            root = Path(folder)
            seq = "GSDENTQAGS" + "L"*19 + "RRRHIVRKRT"
            scores = ProteinAnalysis(seq).protein_scale(ProtParamData.kd, 19)
            rows = [dict(protein_id="toy", window_start=i+1, window_end=i+19,
                         center_position=i+10, center_residue=seq[i+9], score=round(s, 4))
                    for i, s in enumerate(scores)]
            path = root/"windows.csv"
            t.write_table(path, rows, t.WINDOW_FIELDS)
            data = t.load_windows(path, {"toy": seq})
            self.assertEqual(len(data["toy"]), len(seq)-18)
            rows[0]["score"] += .1
            t.write_table(path, rows, t.WINDOW_FIELDS)
            with self.assertRaises(ValueError):
                t.load_windows(path, {"toy": seq})

    def test_empty_candidates_kept_in_summary(self):
        seq = "E"*25
        windows = {"toy": [dict(window_start=i+1, window_end=i+19,
                                center_position=i+10, score=-3.5) for i in range(7)]}
        results, segments = t.analyze({"toy": seq}, windows, {}, 1.6, 1, [10])
        self.assertEqual(results, [])
        self.assertEqual(segments["toy"], [])
        summary = t.summarize(results, {"toy": seq}, {}, [10])
        self.assertEqual([r["rows"] for r in summary], [0, 0])

    def test_neighbor_clipping(self):
        seq = "K"*70
        n, c = t.get_flanks(seq, 21, 39, 20, [(1, 15), (45, 65)])
        self.assertEqual((n["start"], n["end"], n["length"]), (16, 20, 5))
        self.assertEqual((c["start"], c["end"], c["length"]), (40, 44, 5))

    def test_missing_csv_protein_rejected(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as folder:
            path = Path(folder)/"empty.csv"
            t.write_table(path, [], t.WINDOW_FIELDS)
            with self.assertRaises(ValueError):
                t.load_windows(path, {"toy": "L"*19})

    def test_bad_annotation_rejected(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as folder:
            path = Path(folder)/"a.csv"
            row = dict(protein_id="toy", group="test", feature="TM", start=1, end=19,
                       cytoplasmic_side="outside", source="artificial", evidence="test")
            t.write_table(path, [row], t.ANNOT_FIELDS)
            with self.assertRaises(ValueError):
                t.load_annotations(path, {"toy": "L"*19})

    def test_demo_end_to_end_without_plots(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as folder:
            fasta, windows, annot = t.make_demo(Path(folder))
            seqs = t.read_sequences(fasta)
            data = t.load_windows(windows, seqs)
            features = t.load_annotations(annot, seqs)
            results, _ = t.analyze(seqs, data, features, 1.6, 1, [10, 15, 20])
            annotated = [r for r in results if r["boundary_source"] == "annotated"]
            self.assertEqual(len(annotated), 3)
            self.assertTrue(all(r["comparison"] == "MATCH" for r in annotated))
            self.assertTrue(all((r["n_KR"], r["c_KR"]) == (0, 6) for r in annotated))
            t.write_table(Path(folder)/"out.csv", results, t.RESULT_FIELDS)
            with open(Path(folder)/"out.csv", encoding="utf-8-sig", newline="") as h:
                self.assertEqual(len(list(csv.DictReader(h))), len(results))


if __name__ == "__main__":
    unittest.main()
