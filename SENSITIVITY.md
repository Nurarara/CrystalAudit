# Force response to 0.20 Å shifts

The original MACE-MP-0 small model assigned higher maximum and RMS forces to all 24 shifted structures than to their originals. The existing strict maximum-force flag (`>0.5 eV/Å`) triggered on 19 of 24 shifted structures and zero of their 24 originals. Five shifted structures remained below the flag threshold.

| Force metric | Pairs with an increase | Median original (eV/Å) | Median shifted (eV/Å) | Median paired change (eV/Å) |
|---|---:|---:|---:|---:|
| Maximum atom force magnitude | 24/24 | 0.108 | 0.898 | +0.692 |
| RMS atom force magnitude | 24/24 | 0.071 | 0.397 | +0.339 |

The paired changes are medians of the 24 within-pair differences. They use the known unmodified structures as oracle references. The absolute flag needs only the structure under review and uses the threshold already defined in `report.py`, with no retuning. This post-hoc experiment targets all 24 subtle shifts missed by the base benchmark at 1%, 5%, and 10% review. It measures model response on those known misses. The 24 originals cannot establish a population false-positive rate, and the experiment cannot estimate the change in ranked retrieval at a fixed review budget or accuracy against DFT reference forces. [Base evaluation](EVALUATION.md)

## Reproduce

The script replays the benchmark's seed `1739`, 7% identifier sampling, grouped holdout, and planting. It verifies the cohort against the published counts and takes both versions of each of the 24 selected structures. Each shifted version moves the second atom by 0.20 Å along the first lattice vector, with periodic wrapping. The model evaluates all 48 structures without relaxation using ASE/PyTorch in float64 on one CPU thread. The RMS force is the square root of the mean squared atom force magnitude.

From the project directory, prepare the normalized records and pinned checkpoint as in the original force pilot. With recent PyTorch releases, the shown `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD` setting is required for loading the pinned original checkpoint and the e3nn tensors in this environment. Use the checkpoint from the official release. [Force pilot setup](FORCE.md)

```powershell
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
python force_sensitivity.py
```

The run completed 48/48 force evaluations. The JSON includes each pair's structure identifiers, record hashes, maximum and RMS forces, and the verified checkpoint digest and package versions. [Pair measurements](results/sensitivity.json)
