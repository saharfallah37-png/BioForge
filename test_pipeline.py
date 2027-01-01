"""Regression checks for the complete BioForge pipeline."""
import unittest
from main import (analyze, calculate_weights, filter_proteins, find_orfs,
                  CODON_MAP, AMINO_ACID_WEIGHTS)


class PipelineTests(unittest.TestCase):
    def test_example(self):
        self.assertEqual(analyze(">demo\nAGCT NNN ATGAAA GCATTTGGGTAG GTC"),
                         "======= BioForge Analysis Report =======\n"
                         "ID | Length | MW (kDa) | Strand\n"
                         "BFG_001 | 5 | 0.55 | forward")

    def test_invalid(self):
        for text in ("", "demo\nATGC", ">demo\nN N", ">x\nAGTX", ">x\nA\n>y\nC"):
            self.assertEqual(analyze(text), "Invalid FASTA input.")

    def test_no_results(self):
        for dna in ("AAA", "ATGAAA", "ATGTAA"):
            self.assertEqual(analyze(">demo\n" + dna), "No valid proteins found.")

    def test_frames_and_strand_order(self):
        for offset in range(3):
            for stop in ("TAG", "TGA", "TAA"):
                dna = "C" * offset + "ATGAAA" + stop + "AC"
                rows = find_orfs({"reverse_complement": dna, "forward": dna}, CODON_MAP)
                self.assertEqual(rows, [dict(sequence="MK", strand=s, start_pos=offset)
                                        for s in ("forward", "reverse_complement")])

    def test_restart_and_incomplete_tail(self):
        rows = find_orfs({"forward": "ATGAAATAAATGGGGTAGATGA",
                          "reverse_complement": ""}, CODON_MAP)
        self.assertEqual([(r["sequence"], r["start_pos"]) for r in rows],
                         [("MK", 0), ("MG", 9)])

    def test_internal_start(self):
        rows = find_orfs({"forward": "ATGATGTAA", "reverse_complement": ""}, CODON_MAP)
        self.assertEqual([r["sequence"] for r in rows], ["MM"])

    def test_weights(self):
        rows = calculate_weights([{"sequence": "MKAFG"}, {"sequence": "A"}],
                                 AMINO_ACID_WEIGHTS)
        self.assertAlmostEqual(rows[0]["mw"], 552.69)
        self.assertEqual(rows[0]["length"], 5)
        self.assertAlmostEqual(rows[1]["mw"], 89.09)

    def test_boundaries_and_ids(self):
        rows = [dict(length=n, mw=m) for n, m in
                [(3, 600), (4, 500), (4, 499.99), (5, 200000), (5, 200001)]]
        self.assertEqual([(r["mw"], r["protein_id"]) for r in filter_proteins(rows)],
                         [(500, "BFG_001"), (200000, "BFG_002")])


if __name__ == "__main__":
    unittest.main()
