import itertools
import unittest

import numpy as np

try:
    from .audit import link_records, periodic_min_distance, run_audit, screen_record, structure_fingerprint
except ImportError:
    from audit import link_records, periodic_min_distance, run_audit, screen_record, structure_fingerprint


def row(**overrides):
    return dict({"id": "mp-1", "dataset": "A", "split": "train", "formula": "NaCl",
                 "species": ["Na", "Cl"], "cell": np.diag([5, 5, 5]).tolist(),
                 "frac": [[0, 0, 0], [0.5, 0.5, 0.5]], "energy": -0.5, "gap": 2.0}, **overrides)


def codes(record):
    return {issue["code"] for issue in record["issues"]}


class GeometryTests(unittest.TestCase):
    def test_boundary_crossing(self):
        item = row(frac=[[0.99, 0.5, 0.5], [0.01, 0.5, 0.5]])
        result = screen_record(item)
        self.assertAlmostEqual(result["min_distance_angstrom"], 0.1)
        self.assertIn("atomic_overlap", codes(result))

    def test_skew_cell_checks_more_than_adjacent_images(self):
        cell = np.array([[3.0, 0, 0], [1.49, 0.18, 0], [0, 0, 5.0]])
        self.assertAlmostEqual(periodic_min_distance(cell, np.zeros((1, 3))), np.hypot(0.02, 0.36))

    def test_matches_brute_force(self):
        rng = np.random.default_rng(24)
        shifts = np.array(list(itertools.product(range(-5, 6), repeat=3)))
        for _ in range(24):
            cell = np.diag([3.0, 4.0, 5.0]) + rng.normal(0, 0.5, (3, 3))
            frac = rng.random((5, 3))
            vectors = frac[:, None, None, :] - frac[None, :, None, :] + shifts
            lengths = np.linalg.norm(vectors @ cell, axis=-1)
            lengths[np.arange(5), np.arange(5), np.all(shifts == 0, axis=1).nonzero()[0][0]] = np.inf
            self.assertAlmostEqual(periodic_min_distance(cell, frac), float(lengths.min()))

    def test_periodic_guard(self):
        cell = np.array([[5, 0, 0], [5, 1e-3, 0], [0, 0, 5]])
        self.assertIsNone(periodic_min_distance(cell, np.zeros((1, 3))))

    def test_invalid_inputs(self):
        self.assertIn("invalid_cell", codes(screen_record(row(cell=np.zeros((3, 3))))))
        self.assertIn("invalid_coordinates", codes(screen_record(row(frac=[[0, 0, 0]]))))
        self.assertIn("invalid_species", codes(screen_record(row(species=np.array("Na")))))
        self.assertIn("invalid_energy", codes(screen_record(row(energy=float("nan")))))

    def test_density_and_charge(self):
        original = screen_record(row())
        self.assertAlmostEqual(original["density_g_cm3"], 0.7763352244)
        self.assertEqual(original["charge_status"], "common_charges_balance")
        altered = row(species=["Mg", "Cl"], frac=[[0, 0, 0], [0.5, 0.5, 0.5]])
        self.assertTrue({"formula_mismatch", "charge_imbalance"} <= codes(screen_record(altered)))
        self.assertEqual(screen_record(row(species=["K", "O"]))["charge_status"], "indeterminate")


class LinkingTests(unittest.TestCase):
    def test_signature_translation_rotation_and_order(self):
        original = row(species=["Na", "Cl", "Cl"], frac=[[0, 0.01, 0], [0.5, 0.5, 0.5], [0.1, 0.9, 0.3]])
        order = [2, 0, 1]
        shift = np.array([0.27, -1.23, 2.999])
        rotation = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
        translated = dict(original, cell=np.asarray(original["cell"]) @ rotation,
                          species=[original["species"][i] for i in order],
                          frac=np.asarray(original["frac"])[order] + shift)
        self.assertEqual(structure_fingerprint(original), structure_fingerprint(translated))
        self.assertNotEqual(structure_fingerprint(original),
                            structure_fingerprint(dict(translated, frac=translated["frac"] * 1.01)))

    def test_repeat_split_duplicate_and_conflicts(self):
        first, second = run_audit([row(), row(id="mp-2", split="test", energy=-1.0)])
        self.assertEqual(codes(first), {"cross_split_duplicate", "duplicate_label_conflict"})
        self.assertEqual(codes(first), codes(second))
        self.assertGreater(first["score"], 0)

    def test_cross_export_only_compares_exact_ids_and_explicit_provenance(self):
        a, b, c = run_audit([row(), row(dataset="B", energy=-1.0), row(dataset="C", id="1", energy=-1.0)])
        self.assertFalse(codes(a) | codes(b) | codes(c))
        a, b = run_audit([row(), row(dataset="B", energy=-1.0)],
                         comparable_labels={("B", "A"): {"energy"}})
        self.assertEqual(codes(a), {"cross_export_label_drift"})
        self.assertEqual(codes(a), codes(b))
        a, b = run_audit([row(energy_definition="method_a"), row(dataset="B", energy=-1.0, energy_definition="method_b")],
                         comparable_labels={("A", "B"): {"energy"}})
        self.assertFalse(codes(a) | codes(b))

    def test_cross_export_ambiguous_ids_and_volume(self):
        rows = [row(cell=np.diag([7, 7, 7])), row(dataset="B"), row(dataset="B", energy=-1.0)]
        self.assertFalse(any("cross_export_volume_drift" in codes(result) for result in run_audit(rows)))
        self.assertIn("cross_export_volume_drift", codes(run_audit(rows[:2])[0]))

    def test_compact_output_and_isolation(self):
        records = [screen_record(row()), screen_record(row(split="test"))]
        self.assertNotIn("cell", records[0])
        self.assertNotIn("frac", records[0])
        self.assertIn("cross_split_duplicate", codes(link_records(records)[0]))
        self.assertNotIn("cross_split_duplicate", codes(run_audit([row(), row()], compare_records=False)[0]))

    def test_label_and_force_checks(self):
        a, b = run_audit([row(energy=25), row(dataset="B", energy=-100, gap=-1,
                                              energy_definition="formation_energy_ev_atom",
                                              force_residual_ev_angstrom=0.8,
                                              force_residual_threshold_ev_angstrom=0.3)], compare_records=False)
        self.assertFalse(codes(a))
        self.assertEqual(codes(b), {"low_formation_energy", "negative_gap", "force_residual"})


if __name__ == "__main__":
    unittest.main()
