"""Candidate-engine behavior retained from the 0.2.0rc1 regression fixtures."""
import unittest
from unittest.mock import patch

from hapsv.calling._cutehap import cuteHap_resolveINDEL as indel
from hapsv.calling._cutehap.cuteHap_genotype import assign_gt
from hapsv.calling._cutehap.engine import generate_combine_sigs


def merge(kind, positions, distance):
    out = []
    sigs = [[x, 60] + (["A" * 60] if kind == "INS" else []) for x in positions]
    generate_combine_sigs(sigs, "chr1", "r", kind, out, distance, 1,
                          [[x, 60, kind] for x in positions])
    return [x[1] for x in out]


def fuzzy(rows):
    out = []
    indel.generate_bad_fuzzy(rows, "chr1", "INS", 5, .9, 2, out, True, 50, 1, [], [], [], 1000)
    return [(i[4], len(i[8]), len(i[9])) for i in out]


def allele(hp, pos):
    return ["chr1", "INS", [pos] * 3, [60, 60, 60, 3], 3, ".", ".", ".",
            "1|0" if hp == 1 else "0|1", ".", ".", ".",
            {str(hp) + x for x in "abc"}, ("A" if hp == 1 else "T") * 60]


class CandidateRegression(unittest.TestCase):
    def test_merging(self):
        self.assertEqual(merge("DEL", [100, 500, 570], 0), [60, 120])
        self.assertEqual(merge("INS", [100, 140], 50), [120])
        self.assertEqual(merge("INS", [100, 140], 0), [60, 60])
        self.assertEqual(merge("DEL", [100, 170], 5), [60, 60])

    def test_distinct_molecules(self):
        rows = [["one", 100 + i * 40, 60, "A" * 60, 1] for i in range(100)]
        self.assertEqual(fuzzy(rows), [])
        self.assertEqual(fuzzy(rows + [["two", 100, 60, "A" * 60, 1]]), [(2, 2, 2)])
        self.assertEqual(len(indel.generate_balance(
            rows, "chr1", "INS", 5, .9, 2, True, 50, 1000, "", [], {}, [])), 0)

    def test_tied_hp(self):
        result = assign_gt({0: 8}, {0: 8}, {0: set("abcd")}, {0: set("efgh")},
                           {0: [4, 0, 0]}, dict.fromkeys("abcd", 0), [], [True])
        self.assertEqual(result[0][2], "0/1")

    def test_extra_read_votes(self):
        calls = indel.combine_alleles({1: [allele(1, 100)], 2: [allele(2, 100)], 0: []},
                                     2, [{"extra": [[100, 60], [102, 60]]}, {}, {}], 50)
        self.assertEqual(sum(calls[0][4]), 7)

    def test_closest_insertion(self):
        out = []
        rows = [["a", 100, 60, "A" * 60, 1], ["b", 101, 80, "T" * 80, 1]]
        with patch.object(indel, "solve_beam", return_value=[[100, 60, rows]]):
            indel.generate_bad_ultra(rows, "chr1", "INS", 5, .9, 2,
                                     out, True, 50, 1, [], [], [], 1000)
        self.assertEqual(out[0][10][0], "A")


if __name__ == "__main__":
    unittest.main()
