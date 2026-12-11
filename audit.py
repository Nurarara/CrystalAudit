"""Periodic geometry and provenance-aware triage for crystal dataset records."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
import hashlib
import math
import re

import numpy as np
from scipy.spatial import cKDTree


THRESHOLDS = {
    "minimum_distance_angstrom": 0.65,
    "density_low_g_cm3": 0.1,
    "density_high_g_cm3": 30.0,
    "energy_delta_ev_atom": 0.10,
    "gap_delta_ev": 0.50,
    "volume_per_atom_relative_delta": 0.10,
    "positive_formation_energy_ev_atom": 5.0,
    "negative_formation_energy_ev_atom": -20.0,
    "cell_min_singular_value_angstrom": 1e-6,
    "fingerprint_fractional_resolution": 1e-5,
    "fingerprint_metric_resolution_angstrom_squared": 1e-4,
}
_SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd "
            "Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th "
            "Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
_ATOMIC_NUMBER = {symbol: index for index, symbol in enumerate(_SYMBOLS, 1)}
_MASSES = (1.008,4.003,6.94,9.012,10.81,12.011,14.007,15.999,18.998,20.180,22.990,24.305,
           26.982,28.085,30.974,32.06,35.45,39.948,39.098,40.078,44.956,47.867,50.942,51.996,
           54.938,55.845,58.933,58.693,63.546,65.38,69.723,72.630,74.922,78.971,79.904,83.798,
           85.468,87.62,88.906,91.224,92.906,95.95,98,101.07,102.91,106.42,107.87,112.41,
           114.82,118.71,121.76,127.60,126.90,131.29,132.91,137.33,138.91,140.12,140.91,144.24,
           145,150.36,151.96,157.25,158.93,162.50,164.93,167.26,168.93,173.05,174.97,178.49,180.95,
           183.84,186.21,190.23,192.22,195.08,196.97,200.59,204.38,207.2,208.98,209,210,222,223,
           226,227,232.04,231.04,238.03,237,244,243,247,247,251,252,257,258,259,266,267,268,269,
           270,277,278,281,282,285,286,289,290,293,294,294)
MASS = dict(zip(_SYMBOLS, _MASSES, strict=True))
# Restricted to predominantly ionic families with strong common charge assignments.
_CATIONS = dict.fromkeys("Li Na K Rb Cs".split(), 1) | dict.fromkeys("Be Mg Ca Sr Ba".split(), 2)
_ANIONS = dict.fromkeys("F Cl Br I".split(), -1) | {"O": -2}
_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)([0-9]*)")
_LABELS = {"energy": ("energy_definition", "energy_delta_ev_atom"),
           "gap": ("gap_definition", "gap_delta_ev")}


def _add(result, code, severity, detail, **evidence):
    result["issues"].append(dict(code=code, severity=severity, detail=detail, **evidence))


def _number(value):
    try:
        value = float(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return value if math.isfinite(value) else None


def _formula_counts(formula):
    if not isinstance(formula, str):
        return None
    formula = "".join(formula.split())
    tokens = _FORMULA_TOKEN.findall(formula)
    if not tokens or "".join(symbol + count for symbol, count in tokens) != formula:
        return None
    counts = Counter()
    for symbol, count in tokens:
        if symbol not in MASS or (count and (len(count) > 9 or not int(count))):
            return None
        counts[symbol] += int(count or 1)
    return counts


def _reduced(counts):
    divisor = math.gcd(*counts.values())
    return tuple(sorted((symbol, count // divisor) for symbol, count in counts.items()))


@lru_cache(maxsize=16)
def _half_image_shifts(bound):
    return np.asarray(
        [shift for shift in product(range(-bound, bound + 1), repeat=3) if shift > (0, 0, 0)],
        dtype=float,
    )


def periodic_min_distance(cell, fractions, sigma_min=None, max_images=8192):
    """Return shortest distinct site/image distance, or None when enumeration is capped.

    For wrapped fractions the difference along any component has magnitude below one.
    A candidate shorter than best must have fractional norm below best / sigma_min.
    Therefore a translation with any component outside ceil(best / sigma_min) cannot
    improve the bound. Query only one sign of each translation by pair symmetry.
    """
    wrapped = np.mod(fractions, 1)
    lengths = np.linalg.norm(cell, axis=1)
    best = float(lengths.min())
    metric = cell @ cell.T
    if not np.any(metric[np.triu_indices(3, 1)]):
        if len(wrapped) == 1:
            return best
        scaled = np.minimum(wrapped * lengths, np.nextafter(lengths, 0))
        return min(best, float(cKDTree(scaled, boxsize=lengths).query(scaled, k=2)[0][:, 1].min()))
    cart = wrapped @ cell
    tree = cKDTree(cart)
    if len(cart) > 1:
        best = min(best, float(tree.query(cart, k=2)[0][:, 1].min()))
    sigma_min = np.linalg.svd(cell, compute_uv=False)[-1] if sigma_min is None else sigma_min
    if not best:
        return 0.0
    radius = best / sigma_min
    bound = math.ceil(radius)
    if ((2 * bound + 1) ** 3 - 1) // 2 > max_images:
        return None
    shifts = _half_image_shifts(bound)
    lower_bounds = np.linalg.norm(np.maximum(np.abs(shifts) - (1 if len(cart) > 1 else 0), 0), axis=1)
    shifts = shifts[lower_bounds <= radius] @ cell
    batch_size = max(1, 4096 // len(cart))
    for index in range(0, len(shifts), batch_size):
        batch = shifts[index:index + batch_size]
        queries = (cart[None, :, :] + batch[:, None, :]).reshape(-1, 3)
        best = min(best, float(tree.query(queries, distance_upper_bound=best)[0].min()))
    return best


def _signature(cell, species, fractions, counts):
    """Fingerprint a fixed lattice basis under translation, site order and rigid rotation."""
    if len(species) > 256:
        return None
    rare = min(counts, key=lambda symbol: (counts[symbol], symbol))
    scale = round(1 / THRESHOLDS["fingerprint_fractional_resolution"])
    metric = np.rint((cell @ cell.T) / THRESHOLDS["fingerprint_metric_resolution_angstrom_squared"])
    species_numbers = np.array([_ATOMIC_NUMBER[symbol] for symbol in species], dtype=np.int64)
    canonical = None
    for anchor in fractions[species_numbers == _ATOMIC_NUMBER[rare]]:
        shifted = (np.rint(np.mod(fractions - anchor, 1) * scale).astype(np.int64) % scale)
        sites = np.column_stack((species_numbers, shifted))
        order = np.lexsort(sites[:, ::-1].T)
        candidate = sites[order].astype("<i8", copy=False).tobytes()
        canonical = candidate if canonical is None else min(canonical, candidate)
    return hashlib.sha256(metric.astype("<i8").tobytes() + canonical).hexdigest()


def _elements(value):
    if isinstance(value, (list, tuple)) or (isinstance(value, np.ndarray) and value.ndim == 1):
        return list(value)
    return []


def _screen(row):
    result = {**row, "score": 0, "issues": [], "density_g_cm3": None,
              "min_distance_angstrom": None, "volume_per_atom_angstrom3": None,
              "charge_status": "indeterminate", "signature": None}
    raw_species = row.get("species")
    species = _elements(raw_species)
    if species and all(isinstance(symbol, str) and symbol in MASS for symbol in species):
        counts = Counter(species)
        listed = _formula_counts(row.get("formula"))
        if listed and _reduced(listed) != _reduced(counts):
            _add(result, "formula_mismatch", 35, "Reported formula and site species have different ratios.",
                 formula_counts=dict(listed), site_counts=dict(counts))
        cations = counts.keys() & _CATIONS.keys()
        anions = counts.keys() & _ANIONS.keys()
        if len(cations) == len(anions) == 1 and len(counts) == 2:
            cation, anion = next(iter(cations)), next(iter(anions))
            # Peroxides and superoxides make an oxygen-rich alkali binary inconclusive.
            net = _CATIONS[cation] * counts[cation] + _ANIONS[anion] * counts[anion]
            if not net:
                result["charge_status"] = "common_charges_balance"
            elif anion != "O":
                result["charge_status"] = "common_charges_unbalanced"
                _add(result, "charge_imbalance", 20,
                     "Common fixed ionic charges for this binary composition do not sum to zero.",
                     formal_charge=net)
        result["site_composition"] = dict(counts)
        _geometry(result, species, counts)
    else:
        _add(result, "invalid_species", 65, "Site species are empty or contain unsupported element symbols.")
    energy = _number(row.get("energy"))
    gap = _number(row.get("gap"))
    if row.get("energy") is not None and energy is None:
        _add(result, "invalid_energy", 35, "Energy label is non-finite or non-numeric.")
    if row.get("gap") is not None and gap is None:
        _add(result, "invalid_gap", 35, "Band gap label is non-finite or non-numeric.")
    if gap is not None and gap < -0.01:
        _add(result, "negative_gap", 30, "Reported band gap is below -0.01 eV.", value=gap)
    threshold = THRESHOLDS["positive_formation_energy_ev_atom"]
    energy_definition = str(row.get("energy_definition") or "").lower()
    if energy_definition == "formation_energy_ev_atom" and energy is not None and energy > threshold:
        _add(result, "high_formation_energy", 28, "Reported formation energy exceeds 5 eV/atom.",
             value=energy, threshold=threshold)
    threshold = THRESHOLDS["negative_formation_energy_ev_atom"]
    if energy_definition == "formation_energy_ev_atom" and energy is not None and energy < threshold:
        _add(result, "low_formation_energy", 28, "Reported formation energy is below -20 eV/atom.",
             value=energy, threshold=threshold)
    residual = _number(row.get("force_residual_ev_angstrom"))
    threshold = _number(row.get("force_residual_threshold_ev_angstrom"))
    if residual is not None and threshold is not None and threshold > 0 and residual > threshold:
        _add(result, "force_residual", 35, "Independent force residual exceeds its supplied threshold.",
             value=residual, threshold=threshold,
             model=row.get("force_residual_model"))
    return result


def _geometry(result, species, counts):
    try:
        cell = np.asarray(result.get("cell"), dtype=float)
        frac = np.asarray(result.get("frac"), dtype=float)
    except (ValueError, TypeError, OverflowError):
        _add(result, "invalid_geometry", 70, "Cell or fractional coordinates cannot be parsed as numeric arrays.")
        return
    if cell.shape != (3, 3) or not np.isfinite(cell).all():
        _add(result, "invalid_cell", 70, "Cell must contain three finite lattice vectors.")
        return
    if np.abs(cell).max() > 1e6:
        _add(result, "invalid_cell", 70, "Cell exceeds the supported numeric lattice-vector range.")
        return
    sigma_min = np.linalg.svd(cell, compute_uv=False)[-1]
    if sigma_min < THRESHOLDS["cell_min_singular_value_angstrom"]:
        _add(result, "invalid_cell", 70, "Cell is singular or below the minimum singular value.")
        return
    volume = abs(float(np.linalg.det(cell)))
    density = 1.66053906660 * sum(MASS[s] * n for s, n in counts.items()) / volume
    result["density_g_cm3"] = density
    result["volume_per_atom_angstrom3"] = volume / len(species)
    if not THRESHOLDS["density_low_g_cm3"] <= density <= THRESHOLDS["density_high_g_cm3"]:
        _add(result, "density_outlier", 22, "Cell density is outside the broad 0.1–30 g/cm³ screening range.",
             value=density)
    if frac.shape != (len(species), 3) or not np.isfinite(frac).all():
        _add(result, "invalid_coordinates", 70, "Each species must have three finite fractional coordinates.")
        return
    frac = np.mod(frac, 1)
    distance = periodic_min_distance(cell, frac, sigma_min)
    result["min_distance_angstrom"] = distance
    if distance is None:
        _add(result, "distance_indeterminate", 0, "Cell skew exceeded the periodic image enumeration budget.")
    elif distance < THRESHOLDS["minimum_distance_angstrom"]:
        _add(result, "atomic_overlap", 55, "Shortest periodic site/image distance is below 0.65 Å.",
             value=distance, threshold=THRESHOLDS["minimum_distance_angstrom"])
    result["signature"] = _signature(cell, species, frac, counts)

def _label_pairs(left, right, allowed, same_export=False):
    for label, (field, cutoff) in _LABELS.items():
        definition_left, definition_right = left.get(field), right.get(field)
        if definition_left and definition_right and definition_left != definition_right:
            continue
        if not (label in allowed or (definition_left and definition_left == definition_right)
                or (same_export and not definition_left and not definition_right)):
            continue
        a, b = _number(left.get(label)), _number(right.get(label))
        if a is not None and b is not None and abs(a - b) >= THRESHOLDS[cutoff]:
            yield label, a, b, THRESHOLDS[cutoff]


def _record_label_conflicts(group):
    for label, (definition_field, cutoff) in _LABELS.items():
        partitions = defaultdict(list)
        for record in group:
            value = _number(record.get(label))
            if value is not None:
                partitions[record.get(definition_field)].append((value, record))
        for records in partitions.values():
            low, high = min(records, key=lambda pair: pair[0]), max(records, key=lambda pair: pair[0])
            if high[0] - low[0] < THRESHOLDS[cutoff]:
                continue
            for value, record in records:
                other_value, other = high if high[0] - value >= value - low[0] else low
                if abs(value - other_value) >= THRESHOLDS[cutoff]:
                    _add(record, "duplicate_label_conflict", 32,
                         f"Rows with the same structure fingerprint differ in {label}.",
                         label=label, value=value, other_value=other_value,
                         other_id=other.get("id"), threshold=THRESHOLDS[cutoff])


def _duplicate_checks(results):
    groups = defaultdict(list)
    for record in results:
        if record["signature"]:
            groups[record.get("dataset"), record["signature"]].append(record)
    for group in groups.values():
        if len(group) < 2:
            continue
        splits = sorted({str(record["split"]) for record in group if record.get("split")})
        for record in group:
            _add(record, "cross_split_duplicate" if len(splits) > 1 else "structure_duplicate",
                 24 if len(splits) > 1 else 8,
                 "Fixed-basis structure fingerprint matches other rows in this export.",
                 group_size=len(group), splits=splits)
        _record_label_conflicts(group)


def _drift(left, right, allowed):
    findings = []
    a_counts = left.get("site_composition")
    b_counts = right.get("site_composition")
    if a_counts and b_counts:
        if _reduced(a_counts) != _reduced(b_counts):
            findings.append(("cross_export_composition_drift", 28, "Site-species ratios differ for the shared ID.",
                             dict(left=dict(a_counts), right=dict(b_counts))))
        else:
            a, b = left["volume_per_atom_angstrom3"], right["volume_per_atom_angstrom3"]
            cutoff = THRESHOLDS["volume_per_atom_relative_delta"]
            if a is not None and b is not None and abs(a - b) / min(a, b) >= cutoff:
                findings.append(("cross_export_volume_drift", 18, "Volume per atom differs by at least 10% for the shared ID.",
                                 dict(left=a, right=b, threshold=cutoff)))
    for label, a, b, cutoff in _label_pairs(left, right, allowed):
        findings.append(("cross_export_label_drift", 24, f"Comparable {label} differs for the shared ID.",
                         dict(label=label, left=a, right=b, threshold=cutoff)))
    for code, score, detail, evidence in findings:
        for record in (left, right):
            _add(record, code, score, detail, comparison_exports=[left["dataset"], right["dataset"]],
                 **evidence)


def _cross_export_checks(results, comparable_labels):
    groups = defaultdict(lambda: defaultdict(list))
    for record in results:
        if record.get("id") not in (None, "") and record.get("dataset"):
            groups[record["id"]][record["dataset"]].append(record)
    for exports in groups.values():
        singles = [rows[0] for rows in exports.values() if len(rows) == 1]
        for i, left in enumerate(singles):
            for right in singles[i + 1:]:
                key = left["dataset"], right["dataset"]
                allowed = comparable_labels.get(key, comparable_labels.get(key[::-1], ()))
                _drift(left, right, allowed)



def structure_fingerprint(row):
    """Return the same fixed-basis fingerprint used for duplicate candidates."""
    species = _elements(row.get("species"))
    if not species or not all(isinstance(symbol, str) and symbol in MASS for symbol in species):
        return None
    try:
        cell = np.asarray(row.get("cell"), dtype=float)
        frac = np.asarray(row.get("frac"), dtype=float)
    except (ValueError, TypeError, OverflowError):
        return None
    if (cell.shape != (3, 3) or frac.shape != (len(species), 3)
            or not np.isfinite(cell).all() or not np.isfinite(frac).all()
            or np.abs(cell).max() > 1e6
            or np.linalg.svd(cell, compute_uv=False)[-1] < THRESHOLDS["cell_min_singular_value_angstrom"]):
        return None
    return _signature(cell, species, np.mod(frac, 1), Counter(species))


def screen_record(row):
    """Screen one row and retain compact metadata for subsequent linking."""
    result = _screen(row)
    result["score"] = sum(issue["severity"] for issue in result["issues"])
    keys = ("dataset", "id", "split", "formula", "energy", "gap", "energy_definition", "gap_definition",
            "score", "issues", "site_composition", "density_g_cm3", "min_distance_angstrom",
            "volume_per_atom_angstrom3", "charge_status", "signature")
    return {key: result[key] for key in keys if key in result}


def link_records(results, *, comparable_labels=None):
    """Add dataset-wide issues to compact screened records in place, once per batch.

    Cross-export comparisons require an exact ID in a shared namespace, unique in
    each participating export. Labels need matching nonempty definitions or an
    explicit mapping of export-name pairs to comparable label keys.
    """
    results = list(results)
    _duplicate_checks(results)
    _cross_export_checks(results, comparable_labels or {})
    for result in results:
        result["score"] = sum(issue["severity"] for issue in result["issues"])
    return results


def run_audit(rows, *, comparable_labels=None, compare_records=True):
    """Screen rows in input order and attach inspection evidence and a triage score."""
    results = [{**row, **screen_record(row)} for row in rows]
    return link_records(results, comparable_labels=comparable_labels) if compare_records else results

