"""Measure MACE force response to the 24 subtle shifts from the held-out benchmark."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median
from types import SimpleNamespace

import experiment
import forces
from report import FORCE_LIMIT


ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
SAMPLE_PERCENT = 7
SEED = 1739
PAIR_COUNT = 24
SHIFT_MODE = "shift_0_20_angstrom"


def select_pairs(source_path):
    """Replay the sampling, grouped split and planting in experiment.py."""
    sampled = []
    source_counts = Counter()
    with source_path.open(encoding="utf-8-sig") as source:
        for line in source:
            if not line.strip():
                continue
            row = json.loads(line)
            source_counts[row["dataset"]] += 1
            identifier = row.get("parent_material_id") or row.get("parent_id") or row.get("material_id") or row["id"]
            sample_hash = int.from_bytes(experiment.keyed(SEED, "sample", identifier)[:8], "big")
            if sample_hash * 100 < SAMPLE_PERCENT * (1 << 64):
                if row["dataset"] in ("MP-20", "MPTS-52"):
                    row.setdefault("energy_definition", "formation_energy_ev_atom")
                sampled.append(row)

    partitions, group_counts, group_by_index = experiment.grouped_partition(sampled, SEED)
    test = [sampled[index] for index in partitions["test"]]
    groups = [group_by_index[index] for index in partitions["test"]]
    disturbed, labels, modes = experiment.plant(test, groups, SEED)
    detail = {
        "seed": SEED,
        "sample_percent_target": SAMPLE_PERCENT,
        "source_rows_by_dataset": dict(source_counts),
        "sample_rows_by_dataset": dict(Counter(row["dataset"] for row in sampled)),
        "input_rows": len(sampled),
        "calibration_rows": len(partitions["calibration"]),
        "test_rows": len(test),
        "groups": dict(group_counts),
        "planted": len(labels),
    }
    published = json.loads((ROOT / "results/evaluation.json").read_text(encoding="utf-8"))
    if any(published[field] != value for field, value in detail.items()):
        raise ValueError("Input does not reproduce the published benchmark selection counts")
    expected = {"planted": PAIR_COUNT, "recovered": 0}
    if any(budget["displacement_breakdown"][SHIFT_MODE] != expected for budget in published["budgets"]):
        raise ValueError("Published benchmark does not identify these shifts as missed at every review budget")
    indexes = [index for index, mode in modes.items() if mode == SHIFT_MODE]
    if len(indexes) != PAIR_COUNT or len({groups[index] for index in indexes}) != PAIR_COUNT:
        raise ValueError("Expected 24 shifts from distinct held-out groups")
    pairs = [(test[index], disturbed[index]) for index in indexes]
    for original, shifted in pairs:
        expected_shift = 0.20 / math.hypot(*original["cell"][0])
        if experiment.row_key(original) != experiment.row_key(shifted) or not math.isclose(
            (shifted["frac"][1][0] - original["frac"][1][0]) % 1.0, expected_shift
        ):
            raise ValueError("A paired structure did not match its original and expected shift")
    pairs.sort(key=lambda pair: experiment.row_key(pair[0]))
    return pairs, detail


def change_summary(measurements, metric):
    original = [pair["original"][metric] for pair in measurements]
    shifted = [pair["shifted"][metric] for pair in measurements]
    changes = [after - before for before, after in zip(original, shifted)]
    return {
        "increased": sum(change > 0 for change in changes),
        "median_original": median(original),
        "median_shifted": median(shifted),
        "median_paired_change": median(changes),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=WORK / "records.jsonl")
    parser.add_argument("--checkpoint", type=Path, default=WORK / "models" / forces.CHECKPOINT_URL.rsplit("/", 1)[1])
    parser.add_argument("--output", type=Path, default=ROOT / "results/sensitivity.json")
    parser.add_argument("--work-dir", type=Path, default=WORK / "force-sensitivity")
    args = parser.parse_args()

    pairs, selection = select_pairs(args.records)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    eligible_records = args.work_dir / "pairs.jsonl"
    eligible_records.write_text("".join(json.dumps(row) + "\n" for pair in pairs for row in pair), encoding="utf-8")
    inference_path = args.work_dir / "inference.json"
    status = forces.run(SimpleNamespace(records=eligible_records, checkpoint=args.checkpoint, output=inference_path,
                                        cache=args.work_dir / "cache", limit=2 * len(pairs), threads=1,
                                        device="cpu", time_budget=0))
    if status != 0:
        raise SystemExit(f"Force inference incomplete. See {inference_path}")
    inference = json.loads(inference_path.read_text(encoding="utf-8"))
    predictions = {row["record_sha256"]: row for row in inference["results"]}
    if len(predictions) != 2 * len(pairs):
        raise ValueError("Expected one unique inference for each original and shifted row")
    metrics = ("max_force_eV_per_A", "rms_force_eV_per_A")
    measurements = []
    for original, shifted in pairs:
        dataset, split, material_id = experiment.row_key(original)
        pair = {"dataset": dataset, "split": split, "id": material_id}
        for state, record in (("original", original), ("shifted", shifted)):
            record_hash = forces.digest(record)
            prediction = predictions[record_hash]
            pair[state] = {"record_sha256": record_hash, **{metric: prediction[metric] for metric in metrics}}
        measurements.append(pair)

    before = [pair["original"][metrics[0]] > FORCE_LIMIT for pair in measurements]
    after = [pair["shifted"][metrics[0]] > FORCE_LIMIT for pair in measurements]
    result = {
        "scope": "Post-hoc sensitivity follow-up on all 24 known misses from the held-out 0.20 Å shift cohort",
        "selection": selection,
        "pairs": len(pairs),
        "structures_inferred": inference["completed"],
        "model": {key: inference[key] for key in ("model", "checkpoint_url", "checkpoint_sha256", "packages",
                                                   "device", "dtype", "threads", "engine")},
        "paired_force_response": {metric: change_summary(measurements, metric) for metric in metrics},
        "absolute_max_force_rule": {
            "operator": ">",
            "threshold_eV_per_A": FORCE_LIMIT,
            "original_flagged": sum(before),
            "shifted_flagged": sum(after),
            "crossed_up": sum(new and not old for old, new in zip(before, after)),
            "crossed_down": sum(old and not new for old, new in zip(before, after)),
        },
        "measurements": measurements,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    forces.atomic_json(args.output, result)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
