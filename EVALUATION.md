# Planted-error retrieval on MP-20 and MPTS-52

CrystalAudit recovered **85 of 143 planted errors (59.4%)** by reviewing the highest-ranked 143 of 2,866 held-out rows. Uniform random review of the same number would recover 7.14 on average, and one seeded random draw recovered 6. At this budget, the audit found all 24 exact overlaps and 47 of 48 formation-energy unit errors. It found 14 of 47 plausible wrong formation energies and zero of 24 small position shifts.

## Sampling and leakage control

The public exports furnished 85,705 normalized records. A SHA-256 draw keyed by the original material ID and seed `1739` sampled each ID with 7% probability, retaining 5,705 rows (3,007 MP-20 and 2,698 MPTS-52). Matching IDs in either export had the same sampling outcome. Within the sample, transitive groups connect shared IDs, optional material or parent IDs, and the audit's fixed-basis structure fingerprint. The fingerprint accounts for origin shifts, site ordering and rigid cell rotation in the same lattice basis. Crystals expressed with different lattice bases or supercells can evade this grouping, and neither source supplied parent lineage.

A second hash assigned entire groups to calibration reserve or holdout. The reserve contains 2,839 rows in 2,195 groups. The holdout contains 2,866 rows in 2,233 groups, including 1,487 MP-20 and 1,379 MPTS-52 rows. The reserve was unused because the audit employed fixed rule thresholds and severity weights, with no fitting or tuning on the holdout. The official export split labels were retained for auditing cross-split duplicate issues.

## Corruption and review protocol

One corruption was applied to each of `floor(0.05 × 2,866) = 143` rows (4.99% of the entire holdout), with at most one altered row per group. SHA-256 permutations selected eligible rows separately for each corruption family. Edited values lived in a benchmark copy. The source records and the isolated clean run preserved the original values. The evaluator used corruption labels to count recoveries after the audit scored the rows. Existing same-material sibling rows could remain in the holdout. A single-record comparison isolated per-row evidence using the same holdout and selected changes.

| Corruption family | Rule | Planted |
|---|---|---:|
| Atom displacement | Move the second site onto the first site for half the rows, or shift it 0.20 Å along the first lattice vector and wrap fractional coordinates for the other half. | 48 |
| Formation-energy unit error | Multiply a finite source value in [−5, 1] eV/atom with magnitude at least 0.05 by 96.485332 while keeping the eV/atom label. This simulates reading kJ/mol of atoms as eV/atom. | 48 |
| Energy from another material | Replace the source value with an observed clean energy from a different group in the same export. Both values lie in [−5, 1] eV/atom and differ by 0.10–1.00 eV/atom. | 47 |

Review counts are rounded down at 1%, 5%, and 10% of the holdout. Larger scores rank first, with ties resolved by a seeded SHA-256 permutation independent of the planting and random baseline permutations. The random baseline is sampling rows without replacement. Its central 95% prediction interval describes random recovery on this fixed holdout and plant set.

## Results

| Budget | Rows reviewed | Full audit recovered | Recall | Precision | Single-record recovered | Random expected | Random seeded draw | Random 95% interval |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1% | 28 | 28 | 19.6% | 100% | 28 | 1.40 | 1 | 0–4 |
| 5% | 143 | 85 | 59.4% | 59.4% | 72 | 7.14 | 6 | 3–12 |
| 10% | 286 | 86 | 60.1% | 30.1% | 74 | 14.27 | 15 | 8–21 |

| Corruption at 5% review | Full audit recovered | Single-record recovered |
|---|---:|---:|
| Exact overlap | 24/24 | 24/24 |
| 0.20 Å displacement | 0/24 | 0/24 |
| Formation-energy unit error | 47/48 | 47/48 |
| Energy from another material | 14/47 | 1/47 |

Three unmodified holdout rows had a positive audit score. At 5% review, the full audit selected 58 unplanted rows, a mix that can include genuine source anomalies, comparisons to modified siblings, and zero-score ties. These outcomes depend on the planted mix, especially the gross unit errors and overlaps. Native error prevalence and sensitivity to small displacements require separate measurement. The rankings used geometry, labels and record comparisons only.

Reproduce from the project directory after normalizing both exports.

```text
python experiment.py --scope "Hash sample of public MP-20 and MPTS-52 exports"
```

The command writes `work/evaluation.json` with counts for each corruption, export, and budget.
