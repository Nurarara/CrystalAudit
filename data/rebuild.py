#!/usr/bin/env python3
"""Download the pinned benchmark CSVs and normalize their P1 CIF records."""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import warnings
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = Path(__file__).with_name("sources.json")
CELL_TAGS = ["_cell_" + field for field in (
    "length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma",
)]
SITE_COLUMNS = ["_atom_site_" + field for field in (
    "type_symbol", "fract_x", "fract_y", "fract_z", "occupancy",
)]
ELEMENT = re.compile(r"([A-Z][a-z]?)(?:\d*(?:\+|-))?\Z")


def finite_number(value):
    parsed = float(value)
    if not math.isfinite(parsed):
        raise ValueError(f"nonfinite value: {value}")
    return parsed


def label(value):
    return finite_number(value) if value else None


def cell_vectors(meta):
    a, b, c, alpha, beta, gamma = (finite_number(meta[k]) for k in CELL_TAGS)
    if min(a, b, c) <= 0 or not all(0 < angle < 180 for angle in (alpha, beta, gamma)):
        raise ValueError("invalid cell lengths or angles")
    alpha, beta, gamma = map(math.radians, (alpha, beta, gamma))
    x = c * math.cos(beta)
    y = c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma)) / math.sin(gamma)
    height_squared = c * c - x * x - y * y
    if height_squared <= 0:
        raise ValueError("degenerate cell")
    return [[a, 0, 0], [b * math.cos(gamma), b * math.sin(gamma), 0],
            [x, y, math.sqrt(height_squared)]]


def read_cif(cif):
    lines = [line.strip() for line in cif.splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    meta = {}
    table = None
    symmetry = None
    i = 0
    while i < len(lines):
        line = lines[i]
        i += 1
        if line.lower() == "loop_":
            columns = []
            while i < len(lines) and lines[i].startswith("_"):
                columns.append(lines[i].lower())
                i += 1
            start = i
            while i < len(lines) and not (
                lines[i].startswith("_") or lines[i].lower().startswith(("loop_", "data_"))
            ):
                i += 1
            if "_symmetry_equiv_pos_as_xyz" in columns:
                symmetry = lines[start:i]
            if "_atom_site_fract_x" in columns:
                table = columns, lines[start:i]
        elif line.startswith("_"):
            key, value = line.split(maxsplit=1)
            meta[key.lower()] = value.strip("'\x22")

    formula = meta.get("_chemical_formula_structural")
    if (meta.get("_symmetry_int_tables_number") != "1"
            or symmetry is None
            or [s.replace(" ", "").replace("'", "").replace('"', "") for s in symmetry] != ["1x,y,z"]):
        raise ValueError("expected P1 with one identity operation")
    if table is None or not table[1]:
        raise ValueError("missing atom site table")
    columns, rows = table
    indexes = [columns.index(key) for key in SITE_COLUMNS]
    species, frac = [], []
    for row in rows:
        fields = row.split()
        if len(fields) != len(columns):
            raise ValueError("unexpected atom site field count")
        symbol, *values = (fields[j] for j in indexes)
        match = ELEMENT.fullmatch(symbol)
        if match is None:
            raise ValueError(f"unsupported species: {symbol}")
        x, y, z, occupancy = map(finite_number, values)
        if occupancy != 1.0:
            raise ValueError("partially occupied atom site")
        species.append(match.group(1))
        frac.append([x, y, z])
    return formula, cell_vectors(meta), species, frac


def normalize(row, dataset, split, fallback_formula):
    energy = label(row["formation_energy_per_atom"])
    gap = label(row.get("band_gap"))
    try:
        cif_formula, cell, species, frac = read_cif(row["cif"])
        error = None
    except (KeyError, ValueError) as exc:
        cif_formula, cell, species, frac = None, None, [], []
        error = str(exc)
    record = dict(dataset=dataset, id=row["material_id"], split=split,
                  formula=row.get("pretty_formula") or cif_formula or fallback_formula,
                  cell=cell, species=species, frac=frac, energy=energy, gap=gap)
    if error:
        record["parse_error"] = error
    return record


def verified_source(source, path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_suffix(".part")
        curl = ["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "2"]
        if os.name == "nt":
            curl[0] = "curl.exe"
            curl.append("--ssl-revoke-best-effort")
        subprocess.run([*curl, source["raw_url"], "-o", str(temp)], check=True)
        temp.replace(path)
    payload = path.read_bytes()
    blob = hashlib.sha1(f"blob {len(payload)}\0".encode())
    blob.update(payload)
    if blob.hexdigest() != source["git_blob_sha1"]:
        raise ValueError(f"{path}: the downloaded CSV does not match the pinned Git blob SHA-1")


def rebuild(raw_dir, output):
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    output.parent.mkdir(parents=True, exist_ok=True)
    staged_output = output.with_suffix(".part")
    with staged_output.open("w", encoding="utf-8", newline="\n") as target:
        for source in manifest["splits"]:
            dataset, split = source["dataset"], source["split"]
            path = raw_dir / f"{dataset}-{split}.csv"
            verified_source(source, path)
            failures = Counter()
            ids = set()
            count = 0
            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle)
                if reader.fieldnames != source["columns"]:
                    raise ValueError(f"{path}: source columns differ from the manifest")
                for count, row in enumerate(reader, start=1):
                    data_name = re.search(r"(?m)^data_(.+)$", row["cif"])
                    fallback_formula = data_name.group(1).strip() if data_name else None
                    record = normalize(row, dataset, split, fallback_formula)
                    ids.add(record["id"])
                    if error := record.get("parse_error"):
                        failures[error] += 1
                    target.write(json.dumps(record, separators=(",", ":"), allow_nan=False) + "\n")
            if count != source["records"] or len(ids) != count:
                raise ValueError(f"{path}: expected distinct material IDs and the pinned record count")
            print(f"{dataset} {split}: {count:,} rows, {sum(failures.values()):,} CIF parse failures",
                  flush=True)
            if failures:
                warnings.warn(str(failures))
    staged_output.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "work" / "raw")
    parser.add_argument("--output", type=Path, default=ROOT / "work" / "records.jsonl")
    args = parser.parse_args()
    rebuild(args.raw_dir, args.output)
