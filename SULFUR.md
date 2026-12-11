# The drift is a sulfur correction

**Every one of the 27 cross-export label-drift pairs is explained by one rule.** MPTS-52 minus MP-20 formation energy equals **0.503 eV × the fraction of sulfur atoms**, to within 10⁻¹⁵ eV/atom. 0.503 eV per S atom is the magnitude of the MP2020 sulfide correction in pymatgen's `MP2020Compatibility.yaml`.

The correction is meant for sulfur acting as an anion (sulfides). In every shifted compound, pymatgen's own `sulfide_type` says sulfur is **not** an anion: sulfites, sulfates, sulfur halides, SO₂, SO₃. MP-20 labels for these compounds include the correction; MPTS-52 labels do not.

| Shared MP-20 / MPTS-52 IDs containing sulfur | Shift = 0.503 eV × S fraction | No shift |
|---|---:|---:|
| Sulfur not an anion (pymatgen `sulfide_type` is None) | **101** | 0 |
| Sulfide or polysulfide | 0 | 1,418 |
| Elemental sulfur | 0 | 3 |

No shared sulfur compound shows any other shift. The 27 drift flags are the 101 shifted pairs whose shift reaches the 0.10 eV/atom review threshold.

## What it means

- **Two benchmarks disagree on a correction convention, not on structures.** The CIFs are byte-identical; only the energy reference changed.
- **MP-20 likely carries the correction on 64 more rows that cannot be cross-checked here.** MP-20 has 165 rows with non-anionic sulfur: 101 also appear in MPTS-52 (all shifted), and 64 appear only in MP-20 (37 train, 12 val, 15 test). Those 64 are a prediction, not a measurement.
- **Models trained on one export and evaluated on the other inherit a systematic 0.10–0.25 eV/atom offset** on these chemistries, larger than typical formation-energy model errors.
- Which convention is "right" depends on the intended energy reference. Current pymatgen logic would not apply the sulfide correction to these compounds, which matches the MPTS-52 labels. Confirm against the Materials Project task and correction history before changing labels.

## Reproduce

```bash
python data/rebuild.py
python -m pip install pymatgen
python sulfur_check.py
```

The script reads the correction value from the installed pymatgen, classifies sulfur in each MP-20 structure with `pymatgen.analysis.structure_analyzer.sulfide_type`, and writes every shared row to [`results/sulfur_correction.json`](results/sulfur_correction.json). This run used pymatgen 2026.10.24.
