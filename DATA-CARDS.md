# Dataset cards

The audit processed 85,705 real rows across two public exports in 40.056 seconds. The downloadable CSV contains every rank and the 3D viewer opens 5,210 selected records.

## Public benchmark exports

| Dataset | Train | Validation | Test | Total | Unique IDs | Unique elements | Sites per cell (min / median / max) |
|---|---:|---:|---:|---:|---:|---:|---:|
| MP-20 | 27,136 | 9,047 | 9,046 | 45,229 | 45,229 | 89 | 1 / 10 / 20 |
| MPTS-52 | 27,380 | 5,000 | 8,096 | 40,476 | 40,476 | 89 | 1 / 18 / 52 |

| Dataset | Formation energy (eV/atom) | Band gap (eV) | CIF parse failures |
|---|---:|---:|---:|
| MP-20 | 45,229 | 45,229 | 0 |
| MPTS-52 | 40,476 | 0 | 0 |

### MP-20

Pinned revision `f857f598d6f6cca5dc1ea0582d228f12dcc2c2ea`.
[Repository](https://github.com/txie-93/cdvae) · [MIT repository license](https://github.com/txie-93/cdvae/blob/f857f598d6f6cca5dc1ea0582d228f12dcc2c2ea/LICENSE)

Elements present are Ac, Ag, Al, Ar, As, Au, B, Ba, Be, Bi, Br, C, Ca, Cd, Ce, Cl, Co, Cr, Cs, Cu, Dy, Er, Eu, F, Fe, Ga, Gd, Ge, H, He, Hf, Hg, Ho, I, In, Ir, K, Kr, La, Li, Lu, Mg, Mn, Mo, N, Na, Nb, Nd, Ne, Ni, Np, O, Os, P, Pa, Pb, Pd, Pm, Pr, Pt, Pu, Rb, Re, Rh, Ru, S, Sb, Sc, Se, Si, Sm, Sn, Sr, Ta, Tb, Tc, Te, Th, Ti, Tl, Tm, U, V, W, Xe, Y, Yb, Zn, Zr.

### MPTS-52

Pinned revision `e82e7ffa7cb2a383bde69b067a343ca137d73e47`.
[Repository](https://github.com/jiaor17/DiffCSP-PP) · [MIT repository license](https://github.com/jiaor17/DiffCSP-PP/blob/e82e7ffa7cb2a383bde69b067a343ca137d73e47/LICENSE)

Elements present are Ac, Ag, Al, Ar, As, Au, B, Ba, Be, Bi, Br, C, Ca, Cd, Ce, Cl, Co, Cr, Cs, Cu, Dy, Er, Eu, F, Fe, Ga, Gd, Ge, H, He, Hf, Hg, Ho, I, In, Ir, K, Kr, La, Li, Lu, Mg, Mn, Mo, N, Na, Nb, Nd, Ne, Ni, Np, O, Os, P, Pa, Pb, Pd, Pm, Pr, Pt, Pu, Rb, Re, Rh, Ru, S, Sb, Sc, Se, Si, Sm, Sn, Sr, Ta, Tb, Tc, Te, Th, Ti, Tl, Tm, U, V, W, Xe, Y, Yb, Zn, Zr.

MPTS-52's released CSVs omit band gap. Both exports publish formation energy per atom. Calculation task IDs, correction lineage, and database snapshots are unavailable per row.

## Screening findings

| Measure | MP-20 | MPTS-52 |
|---|---:|---:|
| Flagged rows | 47 | 45 |
| Duplicate groups | 1 | 0 |
| Duplicate rows | 2 | 0 |
| Cross split duplicate groups | 1 | 0 |
| Cross split duplicate rows | 2 | 0 |
| Forces measured | 2,501 | 2,499 |
| Force warnings | 101 | 181 |
| `charge_imbalance` | 17 | 9 |
| `cross_export_label_drift` | 27 | 27 |
| `cross_split_duplicate` | 2 | 0 |
| `density_outlier` | 1 | 6 |
| `high_formation_energy` | 0 | 3 |

Rule counts are rows with the rule. A single row can appear under several rules. Duplicate groups use the fixed-basis fingerprint within an export. The cross-export audit pairs shared material IDs.

The exports share 19,819 IDs. Of those, 101 formation energies differ by more than 1e-8 eV/atom and 27 differ by at least 0.10 eV/atom. Each threshold-level pair can flag both rows.

| Shared IDs by split | MPTS-52 train | MPTS-52 validation | MPTS-52 test |
|---|---:|---:|---:|
| MP-20 train | 8,850 | 1,194 | 1,788 |
| MP-20 validation | 3,089 | 380 | 601 |
| MP-20 test | 2,913 | 400 | 604 |

## Planted-error evaluation

A separate held-out experiment used 2,866 rows with 143 planted errors. Reviewing 143 rows recovered 85 plants (59.4%) versus 7.14 expected under random selection.
See [evaluation methods and all budgets](EVALUATION.md).

## Attribution

- [CDVAE benchmark, Xie et al.](https://arxiv.org/abs/2110.06197)
- [MPTS-52 benchmark, Baird et al.](https://doi.org/10.21105/joss.05618)
- [DiffCSP++ split export, Jiao et al.](https://arxiv.org/abs/2402.03992)
- [The Materials Project, Jain et al.](https://doi.org/10.1063/1.4812323)
- [Materials Project data terms](https://materialsproject.org/about/terms)
