# CrystalAudit

CrystalAudit ranks crystal dataset records for scientific review. Open the 3D workbench, choose a flagged structure, inspect the evidence, and record a decision. This independent portfolio project uses public Materials Project benchmark exports.

The included run screens 85,705 records from pinned MP-20 and MPTS-52 exports. Its flagged cases are leads, not confirmed scientific errors.

**Headline finding.** The two benchmarks disagree on formation energy for 101 identical crystal files, and every disagreement equals the MP2020 sulfur correction: **0.503 eV × the fraction of sulfur atoms**. MP-20 applies the sulfide correction to compounds where sulfur is not an anion (sulfites, sulfates, sulfur halides); MPTS-52 does not. All 1,421 shared sulfides and elemental-sulfur rows agree exactly. See [SULFUR.md](SULFUR.md). [RESULTS.md](RESULTS.md) summarizes the run and the limits; [REVIEW.md](REVIEW.md) traces the top 20 ranked rows to their original CSVs; [PAIR.md](PAIR.md) gives an independent geometric check of the HeSiO2 pair. The optional force pilot's current status is in [FORCE.md](FORCE.md) and `results/forces.json` in the packaged results when present. [DATA-CARDS.md](DATA-CARDS.md) describes the datasets and screening coverage.

## Open the viewer

[Launch the public workbench](https://nurarara.github.io/CrystalAudit/) (mirror: [crystalaudit.nurarara.chatgpt.site](https://crystalaudit.nurarara.chatgpt.site)).

For the complete offline release, [download the source and measured data](https://crystalaudit.nurarara.chatgpt.site/CrystalAudit-source.zip). The viewer data (`web/data.js`), the full ranked queue (`web/queue.csv`) and the force predictions (`results/forces.json`) are committed, so a fresh clone opens the workbench directly. `python data/restore_release.py` remains available for the checksum-pinned archive.

Start with **Investigate a finding**. The HeSiO₂ example opens a structure whose position-matched counterpart appears in the other benchmark split. The MgS₂O₇ example opens one of 27 shared IDs whose CIF text stayed identical while the formation-energy label shifted by at least 0.10 eV/atom; the shift is the sulfur correction (0.503 eV × 2/10 S atoms). Compare the source rows and the signed shifts in [DRIFT.md](DRIFT.md) and the explanation in [SULFUR.md](SULFUR.md).

The viewer is [web/index.html](web/index.html). In a packaged build with `web/data.js`, open it directly or start a local server from this directory:

```bash
python -m http.server 8000 --directory web
```

Open http://localhost:8000/ in a browser. The viewer contains a bounded set of drawable records rather than all 85,705 structures; the full ranked queue is available as a CSV. Review decisions are local to your browser. If `web/data.js` is missing, rebuild the data and run `python report.py` below.

## Rebuild locally

Python 3 with NumPy and SciPy is required for screening and evaluation. Downloading source CSVs requires network access; alternatively place the six pinned CSV files in `work/raw/` using the names in `data/sources.json`. The rebuild validates Git blob hashes, column names, counts and unique IDs before use. Run from this directory:

```bash
python -m pip install numpy scipy
python data/rebuild.py
python screen.py
python experiment.py --scope "Hash sample of public MP-20 and MPTS-52 exports"
python review_sources.py
python pair_check.py
python -m pip install pymatgen   # only for the sulfur explanation
python sulfur_check.py
python report.py
python -m unittest discover
```

The commands generate `work/records.jsonl`, `work/screened.jsonl`, `work/timing.json`, `work/evaluation.json`, `REVIEW.md`, the viewer data and queue, `DATA-CARDS.md`, and `results/summary.json`. The portable package may also include `results/evaluation.json` and `results/forces.json` snapshots; the latest regenerated experiment and pilot outputs are under `work/`. Screening can take several minutes. The deterministic planted-error experiment uses a 7% ID-hash sample by default, with grouped holdout, seed 1739 and fixed thresholds. See [EVALUATION.md](EVALUATION.md) for design, baselines and shortcomings. Raw data and generated work products are not necessarily included; rebuild them from the manifest.

To create a portable single-file viewer and source archive after generating the report, run:

```bash
python release.py --out work/release
```

This produces `work/release/CrystalAudit.html` and `work/release/CrystalAudit-source.zip`. The source archive contains the viewer, code, documentation, manifest and available result snapshots; it excludes the raw source CSVs and model checkpoint.

The optional MACE force diagnostic has additional dependencies and a separately pinned checkpoint; use [FORCE.md](FORCE.md) for its command and actual coverage. A force magnitude is not a measured DFT error or a validated defect label. kUPS is a simulation engine; no kUPS benchmark or speedup is assumed.

## Sources and semantics

[MP-20 source (CDVAE)](https://github.com/txie-93/cdvae) and [MPTS-52 source (DiffCSP++)](https://github.com/jiaor17/DiffCSP-PP) are distinct exports with different split schemes, atom limits and fields; MPTS-52 is not just a newer MP-20 release. See the [MPTS-52 dataset description](https://mp-time-split.readthedocs.io/en/latest/readme.html), and `data/sources.json` for pinned revisions, raw URLs, licenses, counts and hashes. Materials Project data terms apply separately from repository code licenses: https://materialsproject.org/about/terms.

Code in this repository is MIT licensed ([LICENSE](LICENSE)).

Formation energy is in eV/atom and is distinct from energy above hull. MP-20 provides band gaps; this MPTS-52 export does not, so missing gaps are not zero. Cross-export differences can reflect calculation or reference choices and do not alone establish an error. Fixed-basis fingerprints are candidate matches; independent structure matching and provenance review are needed before deduplication.
