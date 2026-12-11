"""Stream the real corpus, then link compact records across splits and exports."""
import hashlib
import json
import time
from pathlib import Path
from audit import link_records, screen_record

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"

def main():
    start = time.perf_counter()
    rows = []
    with (WORK/"records.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            row["energy_definition"] = "formation_energy_ev_atom"
            if row["gap"] is not None:
                row["gap_definition"] = "band_gap_ev"
            rows.append(screen_record(row))
            if len(rows) % 10000 == 0:
                print(f"{len(rows):,} structures screened", flush=True)
    link_records(rows)
    with (WORK/"screened.tmp").open("w", encoding="utf-8", newline="\n") as out:
        for row in rows:
            out.write(json.dumps(row, separators=(",",":"), allow_nan=False)+"\n")
    (WORK/"screened.tmp").replace(WORK/"screened.jsonl")
    elapsed = time.perf_counter()-start
    info = {"records":len(rows), "elapsedSeconds":round(elapsed,3),
            "checks_sha256":hashlib.sha256((ROOT/"audit.py").read_bytes()).hexdigest()}
    (WORK/"timing.json").write_text(json.dumps(info,indent=2),encoding="utf-8")
    print(info,flush=True)

if __name__=="__main__":
    main()
