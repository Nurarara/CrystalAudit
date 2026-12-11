# HeSiO2 pair: independent geometric check

The two MP-20 source records `mp-1019742` (train) and `mp-1143773` (test) both contain 16 sites, with the same species counts. This is a candidate cross-split duplicate, not proof of an incorrect label or of downstream model leakage.

| Measurement | Result |
|---|---|
| Train cell-vector lengths | 9.148197190, 9.148197190, 9.148197380 Å |
| Test cell-vector lengths | 9.148197190, 9.148197190, 9.148197870 Å |
| Maximum absolute difference between cell Gram-matrix entries | 0.0000089652 Å² |
| Species-matched Cartesian RMS displacement | 4.61 × 10⁻¹⁶ Å |
| Maximum matched displacement | 1.44 × 10⁻¹⁵ Å |
| Test-to-train fractional translation | (−0.5, −0.5, −0.5) |

The near-zero positional residual is at numerical precision, using the mean of the two almost-identical cell matrices. It does not mean the cells are exactly equal: their raw cell metrics differ slightly. The CIF text fields also differ. Confirm provenance and decide on split handling before treating these records as one observation.

Reproduce with `python pair_check.py` after `python data/rebuild.py` has obtained the pinned raw CSVs. The script parses the two raw source CIFs, compares cell Gram matrices, and computes species-resolved assignments using the Hungarian algorithm. It tries all same-element anchor translations for the least frequent element, enumerates periodic images within ±2 cells per coordinate around wrapped differences, and iteratively refines the global translation by the mean matched residual. Distances use the mean cell, not independent relaxation or a third-party crystal matcher. The method finds the reported numerical match for this pair; it does not prove a global optimum for arbitrary structures, search alternative lattice bases or supercells, or compare electronic calculation provenance.
