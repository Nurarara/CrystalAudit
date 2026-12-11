# Results

CrystalAudit screened **85,705 original rows**: 45,229 MP-20 and 40,476 MPTS-52. In this run, 92 rows received a positive heuristic score: 54 cross-export label-drift flags, 26 common-charge imbalance flags, seven density outliers, three high formation-energy flags and two cross-split fingerprint flags. These are row-level screening counts, not a count of confirmed defects or independent incidents. The two fingerprint rows are one pair. Heuristics can miss problems and can flag physically valid cases.

## Planted-error experiment

A deterministic ID-hash sample yielded 5,705 records; the grouped holdout contained 2,866 rows. The evaluator planted 143 errors, at most one per group. At a review budget of 143 rows (5% of holdout), the full audit retrieved **85/143 (59.4%)**, versus 7.14 expected for uniform random review and six in one seeded draw. These are controlled synthetic results, not measured precision on native errors. At this budget, 58 selected rows were unplanted and may include pre-existing anomalies, comparisons to altered siblings, or zero-score ties.

| Planted family | Retrieved at 5% |
|---|---:|
| Exact atomic overlap | 24/24 |
| 0.20 Å displacement | 0/24 |
| Formation-energy unit error | 47/48 |
| Plausible energy from another material | 14/47 |

The full audit retrieved 28/143 at 1% review and 86/143 at 10%; the isolated single-record audit retrieved 72/143 at 5%. Grouping reduces leakage but fixed-basis fingerprints cannot capture all alternate cells or supercells. Results depend heavily on the chosen corruption mix. See [EVALUATION.md](EVALUATION.md) for sampling, tie-breaking, random interval and limitations.

## Original records

All 27 shared material IDs with a formation-energy difference of at least 0.10 eV/atom have byte-identical CIF text across exports. All 27 shifts have the same sign. Eighteen are +0.100600 eV/atom when rounded to six decimals. The source rows isolate the change to the labels in this comparison, while the original calculation and correction provenance would be needed to explain it. [Source comparison](DRIFT.md)

The MP-20 train record `mp-1019742` and test record `mp-1143773` both contain 16 HeSiO₂ sites in closely matching cells. An independent species-aware periodic alignment brought corresponding positions within 1.45 × 10⁻¹⁵ Å in the shared mean cell. That makes this pair a concrete candidate for benchmark split review. [Alignment and assumptions](PAIR.md)

[REVIEW.md](REVIEW.md) provides an agent-assisted desk review of the top 20 original rows, with source splits, values, comparison rows, CIF hashes and next steps. The source confirms unusual values, a candidate cross-split structure match and cross-export energy differences; none alone proves a bad label. Check upstream reference and correction lineage and use an independent structure matcher before making changes. `python review_sources.py` reproduces the table against the source CSVs.

## Force diagnostic

MACE-MP-0 small returned finite forces for all 5,000 sampled structures (83,780 atomic sites). Of those structures, 277 exceeded the preset maximum-force threshold of 0.5 eV/Å. The downloadable queue includes each measured value and leaves unmeasured rows blank. The CPU run used the ASE/PyTorch calculator. [Force run](FORCE.md) · [kUPS adapter test](KUPS.md)

The base audit missed all 24 subtle positional shifts. A follow-up evaluated the original and altered structures with MACE-MP-0 small. The existing maximum-force threshold of 0.5 eV/Å flagged 19 of the 24 shifted structures and zero of their paired originals. The median paired increase in maximum force was 0.692 eV/Å. This follow-up uses known misses and does not change the held-out retrieval result of 85/143. [Paired experiment and per-case results](SENSITIVITY.md)

See [FORCE.md](FORCE.md) and the latest `work/forces.json` for actual coverage, failures, model provenance and timing. A pilot cannot establish full-corpus coverage, DFT force accuracy, or kUPS performance.
