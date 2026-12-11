# kUPS PyTorch adapter smoke test

kUPS 1.0.8 loaded the original MACE-MP-0 small checkpoint using its native `load_mace` adapter on CPU in float64, with a 6 Å interaction cutoff. This uses the same checkpoint as the ASE force pilot. The published kUPS JAX export uses MACE-MPA-0 medium. [Force pilot](FORCE.md)

For MP-20 test record `mp-981214`, ASE reported a maximum force of `7.47584e-6 eV/Å`. The kUPS force call stopped inside `TorchModuleWrapper`'s JAX buffer callback on Windows 11 CPU with `JaxRuntimeError: UNIMPLEMENTED: XLA FFI GPU context is not available`. Force parity and speed remain unmeasured on this setup.

Run the command below from the project directory after reproducing the [force sensitivity run](SENSITIVITY.md), with kUPS 1.0.8, JAX 0.12.1, PyTorch 2.15.0 CPU, ASE 3.30.0 and MACE 0.3.17 importable. The command supplies the original structure's periodic neighbor graph from ASE and calls the kUPS model bridge directly.

```powershell
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = '1'
$env:OMP_NUM_THREADS = '1'
$env:MPLCONFIGDIR = Join-Path (Get-Location) 'work/matplotlib'
@'
import hashlib
import json
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import torch
from ase import Atoms
from ase.neighborlist import neighbor_list
from kups.potential.mliap.torch import load_mace

from forces import CHECKPOINT_SHA256, CHECKPOINT_URL

jax.config.update('jax_enable_x64', True)
torch.set_num_threads(1)
rows = Path('work/force-sensitivity/pairs.jsonl').read_text(encoding='utf-8').splitlines()
record = json.loads(rows[2])
reference = json.loads(Path('results/sensitivity.json').read_text(encoding='utf-8'))['measurements'][1]
assert record['id'] == reference['id']
atoms = Atoms(symbols=record['species'], cell=record['cell'], scaled_positions=record['frac'], pbc=True)
checkpoint = Path('work/models') / CHECKPOINT_URL.rsplit('/', 1)[1]
assert hashlib.sha256(checkpoint.read_bytes()).hexdigest() == CHECKPOINT_SHA256
model = load_mace(checkpoint, device='cpu', dtype='float64')
cutoff = float(np.asarray(model.cutoff.data)[0])
i, j, shifts = neighbor_list('ijS', atoms, cutoff)
values = dict(pos=atoms.positions, atomic_numbers=atoms.numbers, cell=atoms.cell.array[None],
              pbc=atoms.pbc[None], edge_index=np.stack((i, j)), cell_offsets=shifts,
              batch=np.zeros(len(atoms), dtype='int64'), charge=np.zeros(1), spin=np.zeros(1))
outputs = model.call({key: jnp.asarray(value) for key, value in values.items()})
measured = np.linalg.norm(np.asarray(outputs['position_gradients']), axis=1).max()
print(record['id'], 'kUPS', measured, 'ASE', reference['original']['max_force_eV_per_A'])
'@ | python -
```
