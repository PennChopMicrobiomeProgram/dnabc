from collections import namedtuple, Counter
import unittest

from src.dnabc.assigner import (
    BarcodeAssigner,
    deambiguate,
    reverse_complement,
)

MockRead = namedtuple("Read", "seq")
MockSample = namedtuple("Sample", "name barcode")

def test_one_mismatch_found():
    """
    Check that a barcode with one mismatch is assigned
    when mismatches=2.
    """
    s = MockSample("mysample", "ACCTGAC")
    a = BarcodeAssigner([s], mismatches = 2, revcomp = False)
    print(a._barcodes)
    print("ACCTAAC" in a._barcodes)
    assert a.assign("ACCTAAC") == s # should end GAC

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
