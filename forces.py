"""Optional, resumable real MACE-MP-0 single-point force pilot (no synthetic fallback)."""
import argparse
from collections import deque
import hashlib
import heapq
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import tempfile
import time

CHECKPOINT_URL = 'https://github.com/ACEsuit/mace-mp/releases/download/mace_mp_0/2023-12-10-mace-128-L0_energy_epoch-249.model'
CHECKPOINT_SHA256 = '2ddb079cee0e131eaaf6912ba581b394551ead283e95c99cfe78c605d10b5736'

def atomic_json(path, value):
    stream = tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                         prefix=path.name + '.', suffix='.tmp', delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            json.dump(value, stream, indent=2)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)

def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()

def select(records, limit):
    """Round-robin deterministic dataset/split strata, ordered by content hash."""
    groups = {}
    for sequence, r in enumerate(records):
        group = groups.setdefault((r['dataset'], r.get('split', 'unknown')), [])
        score = int(digest(r), 16)
        item = (-score, sequence, r)
        if len(group) < limit: heapq.heappush(group, item)
        elif score < -group[0][0]: heapq.heapreplace(group, item)
    groups = {key: [item[2] for item in group] for key, group in groups.items()}
    for group in groups.values():
        group.sort(key=lambda r: digest(r))
    groups = {key: deque(group) for key, group in sorted(groups.items())}
    result = []
    while len(result) < limit and any(groups.values()):
        for group in groups.values():
            if group and len(result) < limit:
                result.append(group.popleft())
    return result

def run(args):
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    report = dict(status='blocked', model='MACE-MP-0 small (original release)',
                  checkpoint_url=CHECKPOINT_URL, device=args.device, dtype='float64',
                  units={'forces': 'eV/angstrom', 'energy': 'eV/structure'},
                  host=platform.platform(), cpu_logical=os.cpu_count(),
                  sample_strategy='round-robin dataset/split; SHA256 content order',
                  requested=args.limit, completed=0, failures=[], packages={}, compute_stress=False,
                  engine='MACECalculator (ASE/PyTorch)', kUPS_used=False,
                  kUPS_note='The published CuspAI kUPS export uses MACE-MPA-0 medium.')
    for package in ['mace-torch', 'torch', 'ase']:
        try: report['packages'][package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError: report['packages'][package] = None
    try:
        record_count = 0
        def records():
            nonlocal record_count
            with Path(args.records).open(encoding='utf-8-sig') as stream:
                for line in stream:
                    if line.strip():
                        record_count += 1
                        yield json.loads(line)
        sample = select(records(), args.limit)
        report.update(available_records=record_count, sampled=len(sample))
        print(f'Selected {len(sample)} real structures from {record_count} records', flush=True)
        checkpoint = Path(args.checkpoint)
        if not checkpoint.is_file():
            raise RuntimeError('Explicit local original MACE-MP-0 small checkpoint missing: ' + str(checkpoint))
        report['checkpoint_path'] = str(checkpoint.resolve())
        report['checkpoint_sha256'] = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
        if report['checkpoint_sha256'] != CHECKPOINT_SHA256:
            raise ValueError('Checkpoint SHA256 does not match pinned original MP-0 small artifact')
        import numpy as np
        import torch
        from ase import Atoms
        from mace.calculators import MACECalculator
        print('MACE dependencies imported', flush=True)
        torch.set_num_threads(args.threads)
        report['threads'] = args.threads
        start = time.perf_counter()
        calc = MACECalculator(model_paths=str(checkpoint), device=args.device,
                              default_dtype='float64', compute_stress=False)
        report['load_seconds'] = time.perf_counter() - start
        cache = Path(args.cache)
        cache.mkdir(parents=True, exist_ok=True)
        results = []
        newly_measured = 0
        inference_seconds = 0.0
        measured_atoms = 0
        cohort_start = time.perf_counter()

        def save_progress():
            count = len(results)
            report.update(status='complete' if count == len(sample) else 'partial', completed=count,
                          results=results, coverage=count / len(sample) if sample else 0,
                          dataset_coverage=count / record_count if record_count else 0,
                          newly_measured=newly_measured, inference_seconds=inference_seconds,
                          structures_per_second=newly_measured / inference_seconds if inference_seconds else None,
                          atoms_per_second=measured_atoms / inference_seconds if inference_seconds else None,
                          cohort_wall_seconds=time.perf_counter() - cohort_start)
            atomic_json(output, report)

        for r in sample:
            if args.time_budget and time.perf_counter() - cohort_start >= args.time_budget:
                report['budget_exhausted'] = True
                break
            identity = {'record': r, 'checkpoint_sha256': report['checkpoint_sha256'],
                        'dtype': 'float64', 'device': args.device, 'packages': report['packages'],
                        'compute_stress': False}
            target = cache / (digest(identity) + '.json')
            cached_target = target if target.exists() else None
            legacy_threads = None
            if cached_target is None:
                for threads in dict.fromkeys([args.threads, 1, 4]):
                    legacy = cache / (digest(dict(identity, threads=threads)) + '.json')
                    if legacy.exists():
                        cached_target, legacy_threads = legacy, threads
                        break
            if cached_target is not None:
                result = json.loads(cached_target.read_text(encoding='utf-8'))
                result['cached'] = True
                if legacy_threads is not None:
                    result['threads'] = legacy_threads
                    atomic_json(target, result)
            else:
                try:
                    atoms = Atoms(symbols=r['species'], cell=r['cell'], scaled_positions=r['frac'], pbc=True)
                    atoms.calc = calc
                    start = time.perf_counter()
                    forces = atoms.get_forces()
                    energy = float(atoms.get_potential_energy())
                    elapsed = time.perf_counter() - start
                    if not np.isfinite(forces).all() or not np.isfinite(energy):
                        raise ValueError('non-finite force or energy')
                    norms = np.linalg.norm(forces, axis=1)
                    result = dict(dataset=r['dataset'], id=r['id'], split=r.get('split'), record_sha256=digest(r),
                                  atoms=len(atoms), max_force_eV_per_A=float(norms.max()),
                                  rms_force_eV_per_A=float(np.sqrt(np.mean(norms**2))),
                                  forces_eV_per_A=forces.tolist(), energy_eV=energy,
                                  seconds=elapsed, threads=args.threads, cached=False)
                    atomic_json(target, result)
                except Exception as exc:
                    report['failures'].append(dict(dataset=r['dataset'], id=r['id'], error=str(exc)))
                    continue
            results.append(result)
            if not result['cached']:
                newly_measured += 1
                inference_seconds += result['seconds']
                measured_atoms += result['atoms']
            if len(results) <= 12 or len(results) % 100 == 0:
                elapsed = time.perf_counter() - cohort_start
                print(f'Completed {len(results)}/{len(sample)} in {elapsed:.1f} s', flush=True)
            if len(results) % 100 == 0:
                save_progress()
        save_progress()
    except Exception as exc:
        report['error'] = type(exc).__name__ + ': ' + str(exc)
        report.setdefault('coverage', 0)
        atomic_json(output, report)
    print(json.dumps({k:v for k,v in report.items() if k != 'results'}, indent=2))
    return 0 if report['status'] == 'complete' else 2

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--records', default='work/records.jsonl')
    p.add_argument('--output', default='work/forces.json')
    p.add_argument('--checkpoint', default='work/models/2023-12-10-mace-128-L0_energy_epoch-249.model')
    p.add_argument('--cache', default='work/force-cache')
    p.add_argument('--limit', type=int, default=12)
    p.add_argument('--device', choices=['cpu','cuda'], default='cpu')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--time-budget', type=float, default=0, help='Inference cohort wall seconds; zero means unlimited')
    args = p.parse_args()
    if args.limit < 1 or args.threads < 1: p.error('limit and threads must be positive')
    return run(args)

if __name__ == '__main__':
    raise SystemExit(main())
