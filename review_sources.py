from pathlib import Path
import csv, hashlib, json
from collections import defaultdict

ROOT = Path(__file__).resolve().parent
rows = [json.loads(line) for line in (ROOT / 'work/screened.jsonl').read_text(encoding='utf-8').splitlines()]
ranked = sorted(rows, key=lambda x: (-x['score'], x['dataset'], x['id']))[:20]
source = defaultdict(list)
for path in sorted((ROOT / 'work/raw').glob('*.csv')):
    dataset, split = path.stem.rsplit('-', 1)
    with path.open(encoding='utf-8', newline='') as f:
        for record in csv.DictReader(f):
            source[record['material_id']].append((dataset, split, record))

def get(dataset, id, split=None):
    found = [(d,s,r) for d,s,r in source[id] if d == dataset and (split is None or s == split)]
    if len(found) != 1:
        raise ValueError(f'Expected one source row for {dataset} {id} {split}, got {len(found)}')
    return found[0]

def sha_cif(record):
    return hashlib.sha256(record['cif'].encode('utf-8')).hexdigest()[:12]

def fmt(v):
    return f'{float(v):.6f}'

lines = ['# Top 20 source-check review', '', 'Agent-assisted desk review of the original rows, ordered by descending score, then dataset and ID. This is triage, not expert adjudication or a finding of bad labels. Scores are heuristic priorities; they are not error probabilities. Formation energies and hull energies below are in eV/atom.', '', 'Reproduce with `python review_sources.py` after building `work/screened.jsonl` and obtaining the six `work/raw/*-*.csv` files. The script checks the screened record against the raw CSV and looks up its comparison row. CIF hashes are the first 12 hex characters of SHA-256 of each raw CIF field; matching raw text is stronger than, but not required for, a structural match.', '', '| Rank | Source row | Source evidence and comparison | Desk assessment and next action |', '|---:|---|---|---|']
for n, item in enumerate(ranked, 1):
    dataset, split, record = get(item['dataset'], item['id'], item['split'])
    value = float(record['formation_energy_per_atom'])
    if abs(value - item['energy']) > 1e-10:
        raise ValueError(f"Source energy mismatch: {item['id']}")
    code = item['issues'][0]['code']
    name = f"{dataset} {split} `{item['id']}` ({item['formula']}); score {item['score']}"
    if code == 'high_formation_energy':
        hull = record.get('energy_above_hull') or record.get('e_above_hull')
        ev = f"Energy {fmt(value)}; source hull {fmt(hull)}; min distance {item['min_distance_angstrom']:.3f} Å; CIF `{sha_cif(record)}`."
        verdict = 'Extreme value confirmed in source; not proof of an error. Check original calculation, reference energies and structure against the upstream record before any correction.'
    elif code == 'cross_split_duplicate':
        peers = [x for x in rows if x['dataset'] == dataset and x['id'] != item['id'] and x.get('signature') == item['signature']]
        if len(peers) != 1:
            raise ValueError(f"Unexpected fingerprint peer count for {item['id']}: {len(peers)}")
        peer = peers[0]; _, ps, pr = get(dataset, peer['id'], peer['split'])
        ev = f"Fingerprint `{item['signature'][:12]}` shared with `{peer['id']}` ({ps}); source energies {fmt(value)} / {fmt(pr['formation_energy_per_atom'])}; CIF hashes `{sha_cif(record)}` / `{sha_cif(pr)}`."
        verdict = 'Cross-split fixed-basis fingerprint match is a leakage candidate, not a proven identical crystal. Run a structure matcher with explicit tolerances and inspect provenance before deduplicating.'
    elif code == 'cross_export_label_drift':
        other = 'MPTS-52' if dataset == 'MP-20' else 'MP-20'
        _, osplit, paired = get(other, item['id'])
        other_e = float(paired['formation_energy_per_atom'])
        ev = f"Energy {fmt(value)}; {other} {osplit} {fmt(other_e)}; absolute difference {abs(value-other_e):.6f}; CIF hashes `{sha_cif(record)}` / `{sha_cif(paired)}`."
        verdict = 'Cross-export value difference confirmed. The shift equals the MP2020 sulfur correction (0.503 eV per S atom) on a compound where pymatgen does not classify S as an anion; see SULFUR.md. Decide which correction convention the training labels should follow before harmonizing.'
    else:
        raise ValueError(f'Unexpected top-20 issue {code}')
    lines.append(f'| {n} | {name} | {ev} | {verdict} |')
lines += ['', '## Interpretation', '', 'The three extreme cases are source values, not injected perturbations. Formation energy and energy above hull are distinct quantities, even when their numerical values happen to coincide. The source rows alone do not establish the physical cause of the extreme values.', '', 'The two HeSiO2 entries are the same flagged pair, not two independent duplicate incidents. A fixed-basis fingerprint is a screening signal; verify with an independent tolerance-based crystal structure matcher. Raw CIF hashes differ for this pair, so the source text is not byte-identical.', '', 'All cross-export drift rows in this table match the MP2020 sulfur anion correction exactly: MPTS-52 minus MP-20 equals 0.503 eV x the fraction of S atoms, and pymatgen does not classify sulfur as an anion in these compounds (`python sulfur_check.py`, [SULFUR.md](SULFUR.md)). That explains the repeated offsets; it does not by itself say which convention a model should train on. A shared material ID or identical CIF text does not guarantee identical calculation provenance in general. Do not merge splits or alter labels without deciding on one correction convention.']
(ROOT / 'REVIEW.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('Wrote REVIEW.md with',len(ranked),'source-checked rows')
