"""Run a deterministic planted-error retrieval benchmark on normalized crystal rows."""

import argparse
import hashlib
import json
import math
from collections import Counter
from copy import deepcopy
from pathlib import Path


DEFAULT_SEED = 1739
BUDGET_PCT = (1, 5, 10)
ERROR_TYPES = ("atom_displacement", "formation_energy_unit_error", "energy_from_another_material")


def keyed(seed, purpose, key):
    data = json.dumps([seed, purpose, key], separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(data.encode()).digest()


def row_key(row):
    return tuple(str(row.get(field, "")) for field in ("dataset", "split", "id"))


def grouped_partition(rows, seed):
    from audit import structure_fingerprint

    keys = [row_key(row) for row in rows]
    if len(set(keys)) != len(keys):
        raise ValueError("Input has repeated (dataset, split, id) row keys")
    parents = list(range(len(rows)))

    def component(index):
        while parents[index] != index:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    first_seen = {}
    for index, row in enumerate(rows):
        identity = [("id", str(row[field])) for field in ("id", "parent_id", "material_id", "parent_material_id")
                    if row.get(field)]
        signature = structure_fingerprint(row)
        if signature is not None:
            identity.append(("structure", signature))
        for alias in identity:
            previous = first_seen.setdefault(alias, index)
            parents[component(index)] = component(previous)

    groups = {}
    for index in range(len(rows)):
        groups.setdefault(component(index), []).append(index)

    partitions = {"calibration": [], "test": []}
    group_counts = Counter()
    group_by_index = {}
    for indexes in groups.values():
        identifier = min(keys[i] for i in indexes)
        half = "test" if keyed(seed, "split", identifier)[0] >= 128 else "calibration"
        group_counts[half] += 1
        partitions[half].extend(indexes)
        group_by_index.update(dict.fromkeys(indexes, identifier))
    return ({name: sorted(items, key=keys.__getitem__) for name, items in partitions.items()},
            group_counts, group_by_index)


def formation_energy(row):
    energy = row.get("energy")
    if isinstance(energy, (float, int)) and math.isfinite(energy) and -5.0 <= energy <= 1.0:
        return energy
    return None


def altered_row(row, kind, *, mode=None, donor_energy=None):
    """Return a copy with one planted error, or None if it is ineligible."""
    if kind == "atom_displacement":
        if len(row.get("frac") or []) < 2 or row["frac"][0] == row["frac"][1]:
            return None
        edited = deepcopy(row)
        if mode == "overlap":
            edited["frac"][1] = list(edited["frac"][0])
        else:
            length = math.hypot(*row["cell"][0])
            if not math.isfinite(length) or length < 1:
                return None
            edited["frac"][1][0] = (edited["frac"][1][0] + 0.20 / length) % 1.0
    elif kind == "formation_energy_unit_error":
        energy = formation_energy(row)
        if energy is None or abs(energy) < 0.05:
            return None
        edited = dict(row, energy=energy * 96.485332)
    elif kind == "energy_from_another_material":
        if donor_energy is None:
            return None
        edited = dict(row, energy=donor_energy)
    else:
        raise ValueError(f"Unknown corruption {kind}")
    return edited


def plant(test, groups, seed):
    target = len(test) // 20
    if target < len(ERROR_TYPES):
        raise ValueError(f"Test split requires at least {20 * len(ERROR_TYPES)} rows to exercise each corruption")
    disturbed = test.copy()
    labels = {}
    displacement_modes = {}
    planted_groups = set()
    donors = {}
    for index, row in enumerate(test):
        value = formation_energy(row)
        if value is not None:
            donors.setdefault(row["dataset"], []).append((groups[index], value))
    for position, kind in enumerate(ERROR_TYPES):
        expected = target // len(ERROR_TYPES) + (position < target % len(ERROR_TYPES))
        available = sorted((i for i in range(len(test)) if i not in labels),
                           key=lambda i: keyed(seed, f"plant-{kind}", row_key(test[i])))
        applied = 0
        for index in available:
            if groups[index] in planted_groups:
                continue
            row = test[index]
            mode = "overlap" if applied % 2 == 0 else "shift_0_20_angstrom"
            donor_energy = None
            if kind == "energy_from_another_material" and formation_energy(row) is not None:
                options = donors[row["dataset"]]
                entropy = keyed(seed, "donor", row_key(row))
                offset = int.from_bytes(entropy[:8], "big") % len(options)
                for delta in range(len(options)):
                    group, candidate = options[(offset + delta) % len(options)]
                    if group != groups[index] and 0.10 <= abs(candidate - row["energy"]) <= 1.0:
                        donor_energy = candidate
                        break
            edited = altered_row(row, kind, mode=mode, donor_energy=donor_energy)
            if edited is not None:
                disturbed[index] = edited
                labels[index] = kind
                planted_groups.add(groups[index])
                if kind == "atom_displacement":
                    displacement_modes[index] = mode
                applied += 1
                if applied == expected:
                    break
        if applied < expected:
            raise ValueError(f"Only {applied} eligible test rows available for {kind}, need {expected}")
    return disturbed, labels, displacement_modes


def random_interval(population, positive, draws, observed):
    """Central 95% prediction interval and upper-tail p-value under uniform review."""
    def log_choose(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)

    low = max(0, draws + positive - population)
    high = min(draws, positive)
    normalizer = log_choose(population, draws)
    mass = [math.exp(log_choose(positive, k) + log_choose(population - positive, draws - k) - normalizer)
            for k in range(low, high + 1)]
    total = math.fsum(mass)
    upper_tail = math.fsum(mass[max(0, observed - low):]) / total
    cumulative = 0.0
    quantiles = []
    for k, probability in enumerate(mass, start=low):
        cumulative += probability / total
        while len(quantiles) < 2 and cumulative >= (0.025, 0.975)[len(quantiles)]:
            quantiles.append(k)
    return quantiles, upper_tail


def review_metrics(rows, clean, labels, displacement_modes, priority, random_priority, budget_percent):
    size = len(rows)
    budget = size * budget_percent // 100
    reviewed = priority[:budget]
    counts = Counter(labels[index] for index in reviewed if index in labels)
    realized_random = sum(index in labels for index in random_priority[:budget])
    positives = len(labels)
    hits = sum(counts.values())
    random_expected = budget * positives / size
    interval, p_value = random_interval(size, positives, budget, hits)
    by_kind = Counter(labels.values())
    planted_by_mode = Counter(displacement_modes.values())
    recovered_by_mode = Counter(displacement_modes[i] for i in reviewed if i in displacement_modes)
    return {
        "budget_percent": budget_percent, "review_count": budget, "recovered": hits,
        "recall": hits / positives, "precision": hits / budget if budget else None,
        "reviewed_unplanted": budget - hits,
        "random_expected_recovered": random_expected, "random_seeded_recovered": realized_random,
        "random_recovered_95pct_prediction_interval": interval,
        "random_upper_tail_p": p_value,
        "enrichment_vs_random_expectation": hits / random_expected if random_expected else None,
        "reviewed_plants_with_positive_clean_score": sum(index in labels and clean[index]["score"] > 0 for index in reviewed),
        "by_type": {kind: {"planted": by_kind[kind], "recovered": counts[kind]} for kind in ERROR_TYPES},
        "displacement_breakdown": {mode: {"planted": planted_by_mode[mode], "recovered": recovered_by_mode[mode]}
                                   for mode in ("overlap", "shift_0_20_angstrom")},
        "by_dataset": {name: {"test_rows": sum(row["dataset"] == name for row in rows),
                              "planted": sum(rows[i]["dataset"] == name for i in labels),
                              "reviewed": sum(rows[i]["dataset"] == name for i in reviewed),
                              "recovered": sum(rows[i]["dataset"] == name and i in labels for i in reviewed)}
                       for name in sorted({row["dataset"] for row in rows})},
    }


def evaluate(rows, seed=DEFAULT_SEED, scope="normalized input corpus"):
    from audit import link_records, run_audit, screen_record

    partitions, group_counts, group_by_index = grouped_partition(rows, seed)
    if not partitions["calibration"]:
        raise ValueError("Calibration partition is empty")
    test = [rows[index] for index in partitions["test"]]
    groups = [group_by_index[index] for index in partitions["test"]]
    disturbed, labels, displacement_modes = plant(test, groups, seed)
    clean_local = run_audit(test, compare_records=False)
    disturbed_local = [screen_record(disturbed[i]) if i in labels else clean_local[i] for i in range(len(test))]
    clean = link_records(dict(row, issues=row["issues"].copy()) for row in clean_local)
    audited = link_records(dict(row, issues=row["issues"].copy()) for row in disturbed_local)
    if any(len(output) != len(test) or any(row_key(audit_row) != row_key(original)
           for audit_row, original in zip(output, test)) for output in (clean, audited)):
        raise ValueError("Audit must return exactly one output per row in input order")
    tie_order = [keyed(seed, "tie", row_key(row)) for row in test]
    priority = sorted(range(len(test)), key=lambda i: (-audited[i]["score"], tie_order[i]))
    local_priority = sorted(range(len(test)), key=lambda i: (-disturbed_local[i]["score"], tie_order[i]))
    random_priority = sorted(range(len(test)), key=lambda i: keyed(seed, "baseline", row_key(test[i])))
    return {
        "scope": scope, "seed": seed, "input_rows": len(rows),
        "calibration_rows": len(partitions["calibration"]), "test_rows": len(test),
        "groups": dict(group_counts), "planted": len(labels), "planted_fraction": len(labels) / len(test),
        "unmodified_test_rows_with_positive_score": sum(row["score"] > 0 for row in clean),
        "budgets": [review_metrics(test, clean, labels, displacement_modes, priority, random_priority, pct)
                    for pct in BUDGET_PCT],
        "single_record_budgets": [review_metrics(test, clean_local, labels, displacement_modes, local_priority,
                                                  random_priority, pct) for pct in BUDGET_PCT],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("work/records.jsonl"))
    parser.add_argument("--output", type=Path, default=Path("work/evaluation.json"))
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--scope", default="normalized input corpus")
    parser.add_argument("--sample-percent", type=int, default=7)
    args = parser.parse_args()
    if not 1 <= args.sample_percent <= 100:
        parser.error("--sample-percent must be within 1–100")
    rows = []
    source_rows = Counter()
    with args.input.open(encoding="utf-8-sig") as source:
        for line in source:
            if not line.strip():
                continue
            row = json.loads(line)
            source_rows[row["dataset"]] += 1
            identifier = row.get("parent_material_id") or row.get("parent_id") or row.get("material_id") or row["id"]
            sample_hash = int.from_bytes(keyed(args.seed, "sample", identifier)[:8], "big")
            if sample_hash * 100 >= args.sample_percent * (1 << 64):
                continue
            if row["dataset"] in ("MP-20", "MPTS-52"):
                row.setdefault("energy_definition", "formation_energy_ev_atom")
            rows.append(row)
    results = evaluate(rows, args.seed, args.scope)
    results["source_rows_by_dataset"] = dict(source_rows)
    results["sample_rows_by_dataset"] = dict(Counter(row["dataset"] for row in rows))
    results["sample_percent_target"] = args.sample_percent
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.output} for {results['test_rows']:,} test rows and {results['planted']:,} plants")


if __name__ == "__main__":
    main()
