"""Checks for the sulfur-correction explanation of the cross-export drift."""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "results" / "sulfur_correction.json"

try:
    import sulfur_check
except ImportError:  # pymatgen is optional
    sulfur_check = None


@unittest.skipIf(sulfur_check is None, "pymatgen is not installed")
class CorrectionValue(unittest.TestCase):
    def test_reads_mp2020_sulfur_correction(self):
        self.assertAlmostEqual(sulfur_check.mp2020_sulfur_correction(), 0.503)


@unittest.skipUnless(REPORT.exists(), "run sulfur_check.py first")
class PublishedReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads(REPORT.read_text(encoding="utf-8"))

    def test_every_drift_flag_is_explained(self):
        self.assertEqual(self.report["drift_flags_at_0_10"], 27)
        self.assertEqual(self.report["drift_flags_explained"], 27)

    def test_shift_appears_only_for_non_anionic_sulfur(self):
        for row in self.report["rows"]:
            shifted = row["pattern"] == "sulfur correction"
            self.assertEqual(shifted, row["sulfur_role"] == "non-anion", row["id"])
            self.assertNotEqual(row["pattern"], "other", row["id"])

    def test_predicted_shift_matches_correction_times_fraction(self):
        correction = self.report["mp2020_sulfur_correction_ev_per_s_atom"]
        for row in self.report["rows"]:
            if row["pattern"] == "sulfur correction":
                self.assertAlmostEqual(row["shift_ev_atom"], -correction * row["sulfur_fraction"], places=5)


if __name__ == "__main__":
    unittest.main()
