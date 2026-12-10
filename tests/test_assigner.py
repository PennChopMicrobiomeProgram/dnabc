from collections import namedtuple, Counter
import itertools
import unittest

from src.dnabc.assigner import (
    BarcodeAssigner,
    deambiguate,
    reverse_complement,
)

MockRead = namedtuple("Read", "seq")
MockSample = namedtuple("Sample", "name barcode")


class BarcodeAssignerTests(unittest.TestCase):
    def test_error_barcodes(self):
        a = BarcodeAssigner([], mismatches=1)
        obs = a._error_barcodes("AGG")
        exp = [
            "CGG",
            "GGG",
            "TGG",
            "AAG",
            "ACG",
            "ATG",
            "AGA",
            "AGC",
            "AGT",
            "NGG",
            "ANG",
            "AGN",
        ]
        self.assertEqual(set(obs), set(exp))

    def test_one_mismatch(self):
        s = MockSample("Abc", "ACCTGAC")
        a = BarcodeAssigner([s], mismatches=1, revcomp=True)
        self.assertEqual(a.read_counts, {"Abc": 0, "unassigned": 0})

        # 0 mismatches
        self.assertEqual(a.assign("GTCAGGT"), s)
        self.assertEqual(a.read_counts, {"Abc": 1, "unassigned": 0})

        # 1 mismatch
        self.assertEqual(a.assign("GTCAAGT"), s)
        self.assertEqual(a.unassigned_counts, Counter())
        self.assertEqual(a.read_counts, {"Abc": 2, "unassigned": 0})

        # 2 mismatches
        self.assertEqual(a.assign("GTCAAAT"), None)
        self.assertEqual(a.unassigned_counts, Counter({"GTCAAAT": 1}))
        self.assertEqual(a.read_counts, {"Abc": 2, "unassigned": 1})

    def test_error_barcodes_two_mismatches(self):
        # With up to 2 mismatches, the error barcodes of "AGG" include
        # every barcode 1 or 2 bases away, and none 0 or 3 bases away.
        a = BarcodeAssigner([], mismatches=2)
        obs = list(a._error_barcodes("AGG"))
        for bc in ("".join(x) for x in itertools.product("ACGT", repeat=3)):
            n = sum(x != y for x, y in zip(bc, "AGG"))
            self.assertEqual(bc in obs, n in (1, 2), bc)
        # Each error barcode is generated only once
        self.assertEqual(len(obs), len(set(obs)))

    def test_two_mismatches(self):
        s = MockSample("Abc", "ACCTGAC")
        a = BarcodeAssigner([s], mismatches=2, revcomp=True)

        # 0 mismatches
        self.assertEqual(a.assign("GTCAGGT"), s)
        # 1 mismatch
        self.assertEqual(a.assign("CTCAGGT"), s)
        self.assertEqual(a.assign("GTCAAGT"), s)
        self.assertEqual(a.assign("GTCAGGA"), s)
        # 2 mismatches
        self.assertEqual(a.assign("GTCAAAT"), s)
        self.assertEqual(a.assign("CTCAGGA"), s)
        self.assertEqual(a.read_counts, {"Abc": 6, "unassigned": 0})

        # 3 mismatches
        self.assertEqual(a.assign("GTCAAAA"), None)
        self.assertEqual(a.read_counts, {"Abc": 6, "unassigned": 1})

    def test_most_common_unassigned(self):
        s = MockSample("Abc", "ACCTGAC")
        a = BarcodeAssigner([s])
        a.assign("GGGGGG")
        a.assign("GGGGGG")
        a.assign("GGGGGG")
        a.assign("AAAAAA")
        a.assign("AAAAAA")
        barcode_counts = a.most_common_unassigned()
        self.assertEqual(list(barcode_counts), [("GGGGGG", 3), ("AAAAAA", 2)])


class FunctionTests(unittest.TestCase):
    def test_deambiguate(self):
        obs = set(deambiguate("AYGR"))
        exp = set(["ACGA", "ACGG", "ATGA", "ATGG"])
        self.assertEqual(obs, exp)

        obs = set(deambiguate("AGN"))
        exp = set(["AGA", "AGC", "AGG", "AGT"])
        self.assertEqual(obs, exp)

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("AGATC"), "GATCT")
        self.assertRaises(KeyError, reverse_complement, "ANCC")


if __name__ == "__main__":
    unittest.main()
