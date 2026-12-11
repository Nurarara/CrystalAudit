"""Explain the MP-20 / MPTS-52 formation-energy drift with the MP2020 sulfur anion correction.

For every material ID present in both exports, compare the formation energy against
0.503 eV x (fraction of S atoms), the magnitude of pymatgen's MP2020 sulfide correction,
and classify the sulfur with pymatgen's own ``sulfide_type`` (the function MP2020 uses to
decide whether sulfur is an anion). The correction value is read from pymatgen's
MP2020Compatibility.yaml, not hard-coded.

Requires: pymatgen (``pip install pymatgen``). Run after ``python data/rebuild.py``.
Writes results/sulfur_correction.json and prints a summary.
"""
import importlib.metadata
import json
import warnings
from collections import Counter
from pathlib import Path

import yaml
from pymatgen.analysis import compatibility
from pymatgen.analysis.structure_analyzer import sulfide_type
from pymatgen.core import Lattice, Structure

ROOT = Path(__file__).resolve().parent
TOLERANCE = 1e-5  # eV/atom; source labels agree with the prediction to about 1e-15


def mp2020_sulfur_correction():
    path = Path(compatibility.__file__).with_name("MP2020Compatibility.yaml")
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    return -float(config["Corrections"]["CompositionCorrections"]["S"])


def sulfur_role(record):
    """'anion' when pymatgen classifies S as sulfide/polysulfide, 'elemental' for pure S, else 'non-anion'."""
    if set(record["species"]) == {"S"}:
        return "elemental"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        kind = sulfide_type(Structure(Lattice(record["cell"]), record["species"], record["frac"]))
    return "anion" if kind in ("sulfide", "polysulfide") else "non-anion"


def main():
    correction = mp2020_sulfur_correction()
    by_id = {}
    with (ROOT / "work" / "records.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            by_id.setdefault(record["id"], {})[record["dataset"]] = record

    shared, mp20_only = [], Counter()
    for material_id, rows in sorted(by_id.items()):
        mp20 = rows.get("MP-20")
        if mp20 is None or "S" not in mp20["species"]:
            continue
        role = sulfur_role(mp20)
        mpts = rows.get("MPTS-52")
        if mpts is None:
            mp20_only[(role, mp20["split"])] += 1
            continue
        if mp20["energy"] is None or mpts["energy"] is None:
            continue
        fraction = mp20["species"].count("S") / len(mp20["species"])
        shift = mpts["energy"] - mp20["energy"]
        predicted = correction * fraction
        pattern = ("sulfur correction" if abs(shift - predicted) <= TOLERANCE
                   else "no shift" if abs(shift) <= TOLERANCE else "other")
        shared.append(dict(id=material_id, formula=mp20["formula"], mp20_split=mp20["split"],
                           mpts52_split=mpts["split"], sulfur_role=role, sulfur_fraction=round(fraction, 6),
                           shift_ev_atom=round(shift, 9), predicted_ev_atom=round(predicted, 9), pattern=pattern))

    table = Counter((row["sulfur_role"], row["pattern"]) for row in shared)
    flagged = [row for row in shared if abs(row["shift_ev_atom"]) >= 0.10]
    report = dict(
        description=("Shared MP-20/MPTS-52 IDs containing sulfur. shift = MPTS-52 minus MP-20 formation energy; "
                     "predicted = MP2020 S correction magnitude x S atom fraction."),
        pymatgen_version=importlib.metadata.version("pymatgen"),
        mp2020_sulfur_correction_ev_per_s_atom=-correction,
        tolerance_ev_atom=TOLERANCE,
        shared_sulfur_ids=len(shared),
        role_by_pattern={f"{role} / {pattern}": count for (role, pattern), count in sorted(table.items())},
        drift_flags_at_0_10=len(flagged),
        drift_flags_explained=sum(row["pattern"] == "sulfur correction" for row in flagged),
        mp20_only_sulfur_rows={f"{role} / {split}": count for (role, split), count in sorted(mp20_only.items())},
        rows=shared,
    )
    out = ROOT / "results" / "sulfur_correction.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"MP2020 sulfur correction: {-correction} eV per S atom (pymatgen {report['pymatgen_version']})")
    for key, count in report["role_by_pattern"].items():
        print(f"  {key}: {count}")
    print(f"Drift flags (|shift| >= 0.10 eV/atom): {report['drift_flags_explained']}/{len(flagged)} explained")
    print("MP-20-only sulfur rows:", report["mp20_only_sulfur_rows"])


if __name__ == "__main__":
    main()
