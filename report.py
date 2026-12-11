"""Build the public audit report, ranked CSV, and browser data from the audit outputs."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
WEB = ROOT / "web"
RESULTS = ROOT / "results"
TOP = 200
CONTROLS = 10
FORCE_LIMIT = 0.5


def load_optional(name):
    path = WORK / name
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.exists() else {}


def rows(name):
    with (WORK / name).open(encoding="utf-8-sig") as stream:
        for line in stream:
            yield json.loads(line)


def key(row):
    return row["dataset"], row["id"]


def save(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_suffix(path.suffix + ".part")
    staged.write_text(text, encoding="utf-8", newline="\n")
    staged.replace(path)


def paired_stats(exports):
    left, right = exports["MP-20"], exports["MPTS-52"]
    shared = left.keys() & right.keys()
    split_pairs = Counter((left[id][0], right[id][0]) for id in shared)
    diffs = [abs(left[id][1] - right[id][1]) for id in shared
             if left[id][1] is not None and right[id][1] is not None]
    return dict(shared_ids=len(shared), comparable_formation_energy_pairs=len(diffs),
                differences_gt_1e_8_ev_atom=sum(d > 1e-8 for d in diffs),
                differences_gte_0_1_ev_atom=sum(d >= .1 for d in diffs),
                max_difference_ev_atom=max(diffs, default=None),
                split_pairs={f"{a} / {b}": n for (a, b), n in sorted(split_pairs.items())})


def corpus_stats(ranked, force):
    exports = defaultdict(dict)
    elements = defaultdict(set)
    sites = defaultdict(list)
    splits = defaultdict(Counter)
    scores = defaultdict(Counter)
    rules = defaultdict(Counter)
    gaps = Counter()
    energies = Counter()
    parse_errors = Counter()
    marked = Counter()
    signatures = defaultdict(lambda: defaultdict(list))
    for row in ranked:
        dataset, id = key(row)
        exports[dataset][id] = row["split"], row["energy"]
        elements[dataset].update(row["site_composition"] or ())
        sites[dataset].append(sum((row["site_composition"] or {}).values()))
        splits[dataset][row["split"]] += 1
        scores[dataset][row["score"]] += 1
        codes = {issue["code"] for issue in row["issues"]}
        rules[dataset].update(codes)
        marked[dataset] += bool(codes)
        gaps[dataset] += row["gap"] is not None
        energies[dataset] += row["energy"] is not None
        if signature := row["signature"]:
            signatures[dataset][signature].append(row["split"])
    for row in rows("records.jsonl"):
        parse_errors[row["dataset"]] += bool(row.get("parse_error"))

    stats = {}
    for dataset in sorted(exports):
        site_counts = [n for n in sites[dataset] if n]
        duplicates = [value for value in signatures[dataset].values() if len(value) > 1]
        cross = [value for value in duplicates if len(set(value)) > 1]
        measured = [item for (name, _), item in force.items() if name == dataset]
        stats[dataset] = dict(
            records=len(sites[dataset]), unique_ids=len(exports[dataset]), splits=dict(splits[dataset]),
            elements=sorted(elements[dataset]), site_count=dict(min=min(site_counts), median=median(site_counts),
                    max=max(site_counts)), cif_parse_failures=parse_errors[dataset],
            formation_energy_available=energies[dataset], band_gap_available=gaps[dataset],
            flagged_rows=marked[dataset], rule_counts=dict(sorted(rules[dataset].items())),
            score_counts=dict(sorted(scores[dataset].items())),
            duplicate_groups=len(duplicates), duplicate_rows=sum(map(len, duplicates)),
            cross_split_duplicate_groups=len(cross), cross_split_duplicate_rows=sum(map(len, cross)),
            forces_measured=len(measured),
            force_warnings=sum(item["max_force_eV_per_A"] > FORCE_LIMIT for item in measured))
    return stats, paired_stats(exports)


def browser_eval(evaluation):
    budget = next((row for row in evaluation.get("budgets", []) if row["budget_percent"] == 5), None)
    if budget is None:
        return {}
    return dict(holdout=evaluation["test_rows"], planted=evaluation["planted"],
                budget=budget["review_count"], caught=budget["recovered"],
                randomExpected=budget["random_expected_recovered"], recall=f'{100 * budget["recall"]:.1f}%',
                perType=[dict(type=type_name, planted=summary["planted"], caught=summary["recovered"])
                         for type_name, summary in budget["by_type"].items()],
                note="Grouped held-out hash sample with synthetic perturbations and a 5% review budget. "
                     "Recovery measures the planted errors only.")


def browser_records(ranked, force):
    selected = {key(row) for row in ranked[:TOP]}
    control_count = Counter()
    covered = set()
    for row in ranked:
        for issue in row["issues"]:
            if issue["code"] not in covered:
                selected.add(key(row))
                covered.add(issue["code"])
    # Sample control rows reproducibly across splits, outside the top-ranked tranche.
    controls = sorted((row for row in ranked
                       if not row["issues"] and key(row) not in selected and key(row) not in force),
                      key=lambda row: hashlib.sha256("/".join(key(row)).encode()).digest())
    split_budget = {"train": 4, "val": 3, "test": 3}
    for row in controls:
        stratum = row["dataset"], row["split"]
        if control_count[stratum] < split_budget[row["split"]]:
            selected.add(key(row))
            control_count[stratum] += 1
    selected.update(force)
    structures = {key(row): row for row in rows("records.jsonl") if key(row) in selected}
    browser = []
    for row in ranked:
        pair = key(row)
        if pair in selected:
            browser.append({**structures[pair], **row, **force.get(pair, {})})
    return browser


def write_queue(ranked, force):
    path = WEB / "queue.csv"
    staged = path.with_suffix(".csv.part")
    fields = ["rank", "dataset", "id", "split", "formula", "score", "rule_codes", "energy_eV_per_atom",
              "band_gap_eV", "density_g_cm3", "min_distance_angstrom", "volume_per_atom_angstrom3",
              "max_force_eV_per_A", "rms_force_eV_per_A", "force_above_0_5_eV_per_A"]
    with staged.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in ranked:
            item = {field: row.get(field) for field in fields}
            item.update(energy_eV_per_atom=row["energy"], band_gap_eV=row["gap"],
                        rule_codes="|".join(sorted({issue["code"] for issue in row["issues"]})),
                        **force.get(key(row), {}))
            writer.writerow(item)
    staged.replace(path)


def write_cards(stats, overlap, timing, evaluation, browser_count):
    manifest = json.loads((ROOT / "data" / "sources.json").read_text(encoding="utf-8-sig"))
    body = [
        "# Dataset cards", "",
        f"The audit processed {sum(item['records'] for item in stats.values()):,} real rows across two "
        f"public exports in {timing.get('elapsedSeconds', 'unrecorded')} seconds. The downloadable CSV "
        f"contains every rank and the 3D viewer opens {browser_count:,} selected records.", "",
        "## Public benchmark exports", "",
        "| Dataset | Train | Validation | Test | Total | Unique IDs | Unique elements | Sites per cell (min / median / max) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, item in stats.items():
        splits, sizes = item["splits"], item["site_count"]
        body.append(f"| {name} | {splits['train']:,} | {splits['val']:,} | {splits['test']:,} | "
                    f"{item['records']:,} | {item['unique_ids']:,} | {len(item['elements'])} | "
                    f"{sizes['min']} / {sizes['median']:g} / {sizes['max']} |")
    body += ["", "| Dataset | Formation energy (eV/atom) | Band gap (eV) | CIF parse failures |",
             "|---|---:|---:|---:|"]
    for name, item in stats.items():
        body.append(f"| {name} | {item['formation_energy_available']:,} | {item['band_gap_available']:,} | "
                    f"{item['cif_parse_failures']:,} |")
    for name, item in stats.items():
        source = manifest["sources"][name]
        body += ["", f"### {name}", "",
                 f"Pinned revision `{source['revision']}`.",
                 f"[Repository]({source['repository']}) · [MIT repository license]({source['repository_license']})",
                 "", "Elements present are " + ", ".join(item["elements"]) + "."]
    body += ["", "MPTS-52's released CSVs omit band gap. Both exports publish formation energy per atom. "
             "Calculation task IDs, correction lineage, and database snapshots are unavailable per row.",
             "", "## Screening findings", "", "| Measure | " + " | ".join(stats) + " |",
             "|---|" + "|".join("---:" for _ in stats) + "|"]
    for field in ("flagged_rows", "duplicate_groups", "duplicate_rows", "cross_split_duplicate_groups",
                  "cross_split_duplicate_rows", "forces_measured", "force_warnings"):
        body.append("| " + field.replace("_", " ").capitalize() + " | "
                    + " | ".join(f"{item[field]:,}" for item in stats.values()) + " |")
    for rule in sorted({rule for item in stats.values() for rule in item["rule_counts"]}):
        body.append(f"| `{rule}` | " + " | ".join(f"{item['rule_counts'].get(rule, 0):,}" for item in stats.values()) + " |")
    body += ["", "Rule counts are rows with the rule. A single row can appear under several rules. Duplicate "
             "groups use the fixed-basis fingerprint within an export. The cross-export audit pairs shared material IDs.",
             "",
             f"The exports share {overlap['shared_ids']:,} IDs. Of those, {overlap['differences_gt_1e_8_ev_atom']:,} "
             f"formation energies differ by more than 1e-8 eV/atom and {overlap['differences_gte_0_1_ev_atom']:,} differ "
             "by at least 0.10 eV/atom. Each threshold-level pair can flag both rows.",
             "", "| Shared IDs by split | MPTS-52 train | MPTS-52 validation | MPTS-52 test |",
             "|---|---:|---:|---:|"]
    for left, name in (("train", "train"), ("val", "validation"), ("test", "test")):
        crosses = [overlap["split_pairs"].get(f"{left} / {right}", 0)
                   for right in ("train", "val", "test")]
        body.append(f"| MP-20 {name} | " + " | ".join(f"{count:,}" for count in crosses) + " |")
    body += ["", "## Planted-error evaluation", ""]
    if evaluation:
        body += [f"A separate held-out experiment used {evaluation['holdout']:,} rows with {evaluation['planted']:,} "
                 f"planted errors. Reviewing {evaluation['budget']:,} rows recovered {evaluation['caught']:,} "
                 f"plants ({evaluation['recall']}) versus {evaluation['randomExpected']:.2f} expected under random selection.",
                 "See [evaluation methods and all budgets](EVALUATION.md)."]
    else:
        body += ["Evaluation output unavailable."]
    body += ["", "## Attribution", "",
             "- [CDVAE benchmark, Xie et al.](https://arxiv.org/abs/2110.06197)",
             "- [MPTS-52 benchmark, Baird et al.](https://doi.org/10.21105/joss.05618)",
             "- [DiffCSP++ split export, Jiao et al.](https://arxiv.org/abs/2402.03992)",
             "- [The Materials Project, Jain et al.](https://doi.org/10.1063/1.4812323)",
             "- [Materials Project data terms](https://materialsproject.org/about/terms)", ""]
    save(ROOT / "DATA-CARDS.md", "\n".join(body))


def main():
    force_report = load_optional("forces.json")
    force = {}
    for row in force_report.get("results", []):
        max_force = row["max_force_eV_per_A"]
        force[key(row)] = dict(max_force_eV_per_A=max_force, rms_force_eV_per_A=row["rms_force_eV_per_A"],
                               force_above_0_5_eV_per_A=max_force > FORCE_LIMIT)
    ranked = sorted(rows("screened.jsonl"), key=lambda row: (-row["score"], *key(row)))
    for index, row in enumerate(ranked, 1):
        row["rank"] = index
    timing = load_optional("timing.json")
    evaluation = load_optional("evaluation.json")
    eval_browser = browser_eval(evaluation)
    stats, overlap = corpus_stats(ranked, force)
    browser = browser_records(ranked, force)
    write_queue(ranked, force)
    cards = [dict(dataset=name, records=item["records"], splits=item["splits"], elements=len(item["elements"]),
                  sites_per_cell=item["site_count"], flagged_rows=item["flagged_rows"],
                  gapAvailable=item["band_gap_available"], duplicate_groups=item["duplicate_groups"],
                  duplicate_rows=item["duplicate_rows"], forces_measured=item["forces_measured"],
                  records_in_viewer=sum(row["dataset"] == name for row in browser)) for name, item in stats.items()]
    summary = dict(records=len(ranked), ranked_flagged_rows=sum(item["flagged_rows"] for item in stats.values()),
                   datasets=stats, overlap=overlap, timing=timing,
                   viewer_records=len(browser), evaluation=eval_browser,
                   forces=dict(status=force_report.get("status", "unavailable"), measured=len(force),
                               warnings=sum(item["force_above_0_5_eV_per_A"] for item in force.values()),
                               model=force_report.get("model")))
    scope = (f"The full screening queue covers {len(ranked):,} exported rows. The viewer opens {len(browser):,} "
             f"records including the first {TOP} ranked rows, {CONTROLS} additional controls per export, "
             "examples for every triggered rule and any measured force cases.")
    force_note = (f"MACE produced {len(force)} force estimates. A maximum above 0.5 eV/angstrom appears as a "
                  "separate model-based review signal and has no effect on rank.") if force else (
                      "MACE force estimates are unavailable for this run.")
    manifest = json.loads((ROOT / "data" / "sources.json").read_text(encoding="utf-8-sig"))
    sensitivity_path = RESULTS / "sensitivity.json"
    sensitivity = json.loads(sensitivity_path.read_text(encoding="utf-8-sig")) if sensitivity_path.exists() else {}
    meta = dict(sourceSplits=[dict(dataset=row["dataset"], split=row["split"], url=row["raw_url"]) for row in manifest["splits"]],
                forceSensitivity=sensitivity, title="CrystalAudit", scope=scope,
                description="Inspect flagged crystal records from MP-20 and MPTS-52, compare their evidence, "
                            "and record a review decision.",
                method=["Read the pinned exports, convert expanded CIF cells, and rank the records by screening rules.",
                        "Pair comparable formation-energy labels by shared Materials Project IDs. "
                        "Use fixed-basis fingerprints for duplicate candidates within each export."],
                limitations=["Flags identify review candidates. Label differences between snapshots have incomplete task provenance.",
                             "MPTS-52 omits band gaps. Fixed-basis fingerprints can miss equivalent cells in other settings.",
                             "The separate held-out experiment measures recovery of synthetic perturbations."],
                forceNote=force_note, dossier="REVIEW.md", queueUrl="queue.csv")
    save(WEB / "data.js", "window.CRYSTAL_AUDIT = "
         + json.dumps(dict(records=browser, cards=cards, evaluation=eval_browser, meta=meta),
                      ensure_ascii=True, allow_nan=False, separators=(",", ":")) + ";\n")
    save(RESULTS / "summary.json", json.dumps(summary, indent=2, allow_nan=False) + "\n")
    write_cards(stats, overlap, timing, eval_browser, len(browser))
    print(f"Wrote {len(ranked):,} ranked rows and {len(browser):,} drawable cases")


if __name__ == "__main__":
    main()
