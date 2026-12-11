"""Compare raw structure text for shared IDs with large formation-energy drift."""
import csv
from collections import Counter
from pathlib import Path

THRESHOLD = 0.10


def read_export(raw_dir, dataset):
    rows = {}
    for split in ("train", "val", "test"):
        with (raw_dir / f"{dataset}-{split}.csv").open(encoding="utf-8", newline="") as source:
            for row in csv.DictReader(source):
                if row["material_id"] in rows:
                    raise ValueError(f"Nonunique ID in {dataset}: {row['material_id']}")
                rows[row["material_id"]] = float(row["formation_energy_per_atom"]), row["cif"]
    return rows


def main():
    raw = Path(__file__).resolve().parent / "work" / "raw"
    mp, mpts = (read_export(raw, name) for name in ("MP-20", "MPTS-52"))
    identical = 0
    offsets = Counter()
    for id in sorted(mp.keys() & mpts.keys()):
        mp_energy, mp_cif = mp[id]
        mpts_energy, mpts_cif = mpts[id]
        delta = mpts_energy - mp_energy
        if abs(delta) >= THRESHOLD:
            same_cif = mp_cif == mpts_cif
            identical += same_cif
            offsets[round(delta, 6)] += 1
            print(f"{id:<14} {delta:+.9f} {'identical' if same_cif else 'different'}")
    print(f"Identical CIF text: {identical}/{sum(offsets.values())}")
    for delta, count in offsets.most_common():
        print(f"{delta:+.6f} eV/atom: {count}")


if __name__ == "__main__":
    main()
