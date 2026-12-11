# Force measurements for 5,000 structures

The current run evaluated 84,341 atomic sites across 5,000 structures (2,501 MP-20, 2,499 MPTS-52) with zero inference failures, on Linux CPU with two threads. The sample covered both exports and all six official dataset/split combinations. Of the 5,000 structures, 282 had a maximum predicted force above 0.5 eV/Å (101 MP-20, 181 MPTS-52). The other 80,705 source records were unmeasured. An earlier Windows run reported 277 of 5,000 over 83,780 sites; it was produced by an older revision of the audit code, and the current code selects a slightly different sample. [Machine-readable measurements](results/forces.json) · [kUPS smoke test](KUPS.md)

`forces.py` evaluates periodic force vectors and total energies at the supplied coordinates with the **original MACE-MP-0 small** model, now also called MP-0a. The input datasets lack reference force arrays, and Materials Project structures can overlap the model's MPTrj training domain. Treat large predicted forces as review leads.

The explicit checkpoint is `2023-12-10-mace-128-L0_energy_epoch-249.model` from the [official original release](https://github.com/ACEsuit/mace-mp/releases/tag/mace_mp_0). The [upstream model registry](https://github.com/ACEsuit/mace-foundations) identifies the original model as MIT licensed, trained on MPTrj, DFT PBE+U. Every run records its actual SHA256, absolute path, package versions, device and dtype. Inputs are angstrom cells and fractional coordinates; outputs are eV per structure and eV/angstrom forces. Dispersion is not added.

From this directory, install `mace-torch==0.3.17` and its dependencies, then place the official checkpoint at the path below. The runner checks the pinned SHA256 before the model is loaded. The environment setting enables PyTorch's legacy checkpoint loader for this invocation.

```powershell
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = '1'
python forces.py --records work/records.jsonl --checkpoint work/models/2023-12-10-mace-128-L0_energy_epoch-249.model --limit 5000 --threads 4 --output work/forces.json
```

The sampler retains the lowest structure content hashes per dataset and split, then selects records in round-robin order across those groups. Cache identity includes the full record, checkpoint hash, device, dtype, package versions and stress setting. Reruns resume from successful predictions and retry failures. Predictions retain the thread count used to compute them. Inference throughput includes the first calculation and excludes model loading, sample selection and cache writes. Cohort wall time includes cache writes.

## kUPS suitability

[kUPS](https://cusp-ai-oss.github.io/kUPS/) is CuspAI's open-source JAX simulation engine. kUPS 1.0.8 and JAX 0.12.1 imported on this host, detected a CPU device and loaded the original checkpoint through the native Torch adapter. The force call stopped at `UNIMPLEMENTED: XLA FFI GPU context is not available`. This run uses ASE/PyTorch for all measured CPU forces. The [published CuspAI JAX export](https://huggingface.co/CuspAI/kUPS-mace-jax) uses MACE-MPA-0 medium. [Adapter smoke test](KUPS.md)

## CPU smoke and throughput

On Windows with MACE 0.3.17, PyTorch 2.15.0, ASE 3.30.0 and float64, the initial four-thread smoke returned finite predictions for all 12 selected structures. It took 2.59 seconds of inference including the first call. A four-thread, force-only comparison completed 100 structures in 16.23 seconds of cohort wall time, with 15.83 seconds spent in inference (6.32 structures/s and 92.60 atoms/s).

On the same 100 structures, one- and four-thread calculations agreed to within 5.48 × 10⁻¹⁵ eV/Å in per-atom force vector distance and 2.85 × 10⁻¹⁴ eV in total energy. Turning off stress in the 12-structure smoke produced identical forces and energies with four threads.
