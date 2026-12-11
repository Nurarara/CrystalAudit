"""Compare two source CIFs with same-basis periodic species assignment."""
import csv
import itertools
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'data'))
from rebuild import read_cif


def load(split, material):
    path = ROOT / 'work' / 'raw' / f'MP-20-{split}.csv'
    with path.open(encoding='utf8', newline='') as f:
        matches = [r for r in csv.DictReader(f) if r['material_id'] == material]
    if len(matches) != 1:
        raise ValueError(f'{material}: expected one row, found {len(matches)}')
    formula, cell, species, frac = read_cif(matches[0]['cif'])
    return formula, np.array(cell), np.array(species), np.array(frac)


def main():
    f1, c1, s1, x = load('train', 'mp-1019742')
    f2, c2, s2, y = load('test', 'mp-1143773')
    if sorted(s1) != sorted(s2):
        raise ValueError('Species do not match')
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3)))
    # Align raw Cartesian frames through their near-identical fractional basis.
    # Use the mean cell as a symmetric approximation for these nearly equal cells.
    cell = (c1 + c2) / 2
    best = None
    rare = min(set(s1), key=lambda s: sum(s1 == s))
    for i in np.where(s1 == rare)[0]:
        for j in np.where(s2 == rare)[0]:
            t = x[i] - y[j]
            for _ in range(30):
                residuals = []
                for element in sorted(set(s1)):
                    a, b = x[s1 == element], y[s2 == element]
                    delta = b[None, :, :] + t - a[:, None, :]
                    delta -= np.rint(delta)
                    images = delta[:, :, None, :] + shifts
                    cart = images @ cell
                    norms = np.sum(cart * cart, axis=-1)
                    image = np.argmin(norms, axis=2)
                    cost = np.take_along_axis(norms, image[..., None], axis=2)[..., 0]
                    ri, ci = linear_sum_assignment(cost)
                    residuals.extend(images[ri, ci, image[ri, ci]])
                residuals = np.asarray(residuals)
                correction = residuals.mean(axis=0)
                t -= correction
                if np.linalg.norm(correction @ cell) < 1e-12:
                    break
            cart = residuals @ cell
            distances = np.linalg.norm(cart, axis=1)
            rms = float(np.sqrt(np.mean(distances**2)))
            candidate = (rms, float(distances.max()), t)
            if best is None or candidate[0] < best[0]:
                best = candidate
    lengths1, lengths2 = np.linalg.norm(c1, axis=1), np.linalg.norm(c2, axis=1)
    gram_delta = np.max(np.abs(c1 @ c1.T - c2 @ c2.T))
    print(f'Raw CIF formula: {f1} / {f2}; {len(x)} sites each')
    print('Train cell lengths (Å):', ', '.join(f'{v:.9f}' for v in lengths1))
    print('Test cell lengths (Å): ', ', '.join(f'{v:.9f}' for v in lengths2))
    print(f'Max absolute Gram-matrix difference (Å²): {gram_delta:.9g}')
    print(f'Best mean-cell species-matched RMS displacement (Å): {best[0]:.9g}')
    print(f'Max matched displacement (Å): {best[1]:.9g}')
    print('Best test-to-train fractional translation:', ', '.join(f'{v:.9g}' for v in best[2]))

if __name__ == '__main__':
    main()
