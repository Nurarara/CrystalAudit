"""Cross-check the published queue, structures and measured coverage."""
import csv
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parent


class PublishedRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.summary = json.loads((ROOT / "results/summary.json").read_text("utf-8"))
        source = (ROOT / "web/data.js").read_text("utf-8").strip()
        cls.viewer = json.loads(source.removeprefix("window.CRYSTAL_AUDIT = ").removesuffix(";"))

    def test_queue_matches_summary_and_reviewable_structures(self):
        structures = {r["rank"]: r for r in self.viewer["records"]}
        self.assertEqual(len(structures), self.summary["viewer_records"])
        self.assertEqual(len(structures), len(self.viewer["records"]))
        total = flagged = measured = displayed = 0
        previous_key = None
        with (ROOT / "web/queue.csv").open(encoding="utf-8", newline="") as file:
            for total, row in enumerate(csv.DictReader(file), 1):
                self.assertEqual(int(row["rank"]), total)
                score = int(row["score"])
                key = (-score, row["dataset"], row["id"])
                if previous_key is not None:
                    self.assertLess(previous_key, key)
                previous_key = key
                flagged += score > 0
                measured += bool(row["max_force_eV_per_A"])
                if total in structures:
                    displayed += 1
                    record = structures[total]
                    self.assertEqual((record["dataset"], record["id"]), key[1:])
                    self.assertEqual(record["score"], score)
                    self.assertEqual(len(record["cell"]), 3)
                    self.assertEqual(len(record["species"]), len(record["frac"]))
        self.assertEqual(displayed, len(structures))
        self.assertEqual(total, self.summary["records"])
        self.assertEqual(flagged, self.summary["ranked_flagged_rows"])
        self.assertEqual(measured, self.summary["forces"]["measured"])

    def test_displayed_benchmark_matches_heldout_run(self):
        result = json.loads((ROOT / "results/evaluation.json").read_text("utf-8"))
        budget = next(b for b in result["budgets"] if b["budget_percent"] == 5)
        panel = self.viewer["evaluation"]
        self.assertEqual(panel["holdout"], result["test_rows"])
        self.assertEqual(panel["budget"], budget["review_count"])
        self.assertEqual(panel["caught"], budget["recovered"])
        self.assertEqual(panel["planted"], result["planted"])


if __name__ == "__main__":
    unittest.main()
