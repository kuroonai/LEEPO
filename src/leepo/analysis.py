"""Analyses built on the model: sweeps, screening, regression, fitting, uncertainty."""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import optimize, stats

from .model import Formulation, predict

#: Numeric inputs that can be varied, with label, unit and a sensible search range.
VARIABLES = {
    "mean_size": ("Mean size", "nm", (20.0, 2000.0)),
    "cv": ("Size SD / mean", "-", (0.01, 1.0)),
    "size_sd": ("Size SD", "nm", (0.1, 1000.0)),
    "bilayer_thickness": ("Bilayer thickness", "nm", (2.0, 8.0)),
    "lipid_area": ("Lipid molecular area", "nm²", (0.2, 1.0)),
    "lipid_conc": ("Lipid concentration", "mM", (0.1, 1000.0)),
    "aspect_ratio": ("Aspect ratio", "-", (1.0, 10.0)),
    "defect_fraction": ("Defect fraction", "-", (0.0, 1.0)),
    "solute_radius": ("Solute radius", "nm", (0.0, 20.0)),
    "outer_layer": ("Outer hydration/PEG layer", "nm", (0.0, 20.0)),
    "interlamellar_water": ("Inter-lamellar water", "nm", (0.0, 10.0)),
    "dilution_factor": ("Dilution after vesicle formation", "×", (1.0, 100.0)),
}


def label(variable: str, unit: bool = True) -> str:
    name, u, _ = VARIABLES[variable]
    return f"{name} ({u})" if unit and u != "-" else name


def get_value(f: Formulation, variable: str) -> float:
    return f.cv if variable == "cv" else float(getattr(f, variable))


def set_value(f: Formulation, variable: str, value: float, hold_cv: bool = True) -> Formulation:
    """Copy of ``f`` with one variable changed.

    Changing the aspect ratio of a spherical formulation makes it prolate, so
    that the change has an effect.
    """
    if variable not in VARIABLES:
        raise ValueError(f"Cannot vary {variable!r}; choose one of {tuple(VARIABLES)}")
    changes = {variable: float(value)}
    if variable == "aspect_ratio" and f.shape == "sphere":
        changes["shape"] = "prolate"
    return f.with_(hold_cv=hold_cv, **changes)


def ee_of(f: Formulation) -> float:
    return predict(f).ee


# --------------------------------------------------------------------------- sweeps
def sweep(f: Formulation, variable: str, values, hold_cv: bool = True) -> pd.DataFrame:
    """EE and related outputs as one variable is varied."""
    rows = []
    for v in np.asarray(values, dtype=float):
        r = predict(set_value(f, variable, v, hold_cv))
        rows.append({
            variable: v,
            "ee": r.ee,
            "entrapment": r.entrapment,
            "total_vesicles": r.total_vesicles,
            "volume_fraction": r.vesicle_volume_fraction,
        })
    return pd.DataFrame(rows)


def sweep2d(f: Formulation, var_x: str, values_x, var_y: str, values_y,
            hold_cv: bool = True) -> np.ndarray:
    """EE (%) on a grid; rows follow ``values_y``, columns ``values_x``."""
    values_x = np.asarray(values_x, dtype=float)
    values_y = np.asarray(values_y, dtype=float)
    out = np.empty((values_y.size, values_x.size))
    for i, vy in enumerate(values_y):
        fy = set_value(f, var_y, vy, hold_cv)
        for j, vx in enumerate(values_x):
            out[i, j] = ee_of(set_value(fy, var_x, vx, hold_cv))
    return out


def local_sensitivity(f: Formulation, variables=None, rel_change: float = 0.10,
                      hold_cv: bool = True) -> pd.DataFrame:
    """Effect on EE of changing each variable by ``+/- rel_change`` (tornado data)."""
    if variables is None:
        variables = ["mean_size", "cv", "bilayer_thickness", "lipid_area", "lipid_conc"]
        if f.shape != "sphere":
            variables.append("aspect_ratio")
    base = ee_of(f)
    rows = []
    for var in variables:
        v0 = get_value(f, var)
        lo, hi = v0 * (1 - rel_change), v0 * (1 + rel_change)
        if var == "aspect_ratio":
            lo = max(lo, 1.0)
        if var == "defect_fraction":
            hi = min(hi, 1.0)
        ee_lo = ee_of(set_value(f, var, lo, hold_cv))
        ee_hi = ee_of(set_value(f, var, hi, hold_cv))
        elasticity = ((ee_hi - ee_lo) / base) / ((hi - lo) / v0) if base and hi > lo else np.nan
        rows.append({
            "variable": var, "label": label(var), "base_value": v0,
            "low_value": lo, "high_value": hi,
            "ee_low": ee_lo, "ee_high": ee_hi,
            "delta_low": ee_lo - base, "delta_high": ee_hi - base,
            "elasticity": elasticity,
        })
    df = pd.DataFrame(rows)
    df["span"] = (df["ee_high"] - df["ee_low"]).abs()
    return df.sort_values("span", ascending=False, ignore_index=True)


# ------------------------------------------------------------------ factorial screening
def levels(start: float, increment: float, steps: int) -> np.ndarray:
    """``steps + 1`` levels starting at ``start`` (as in the original spreadsheet)."""
    return start + increment * np.arange(int(steps) + 1)


def factorial(f: Formulation, factor_levels: dict, hold_cv: bool = True,
              ee_min: float = 0.0, ee_max: float = 100.0, progress=None) -> pd.DataFrame:
    """Full-factorial simulation: EE for every combination of the factor levels.

    ``factor_levels`` maps variable name -> sequence of levels.  With
    ``hold_cv`` the size SD follows the mean size (the spreadsheet fixed it at
    20 % of the mean).  Only rows with ``ee_min <= EE <= ee_max`` are returned.
    """
    names = list(factor_levels)
    grids = [np.asarray(factor_levels[n], dtype=float) for n in names]
    total = int(np.prod([g.size for g in grids]))
    rows = []
    for i, combo in enumerate(itertools.product(*grids)):
        g = f
        for name, value in zip(names, combo):
            g = set_value(g, name, value, hold_cv)
        rows.append((*combo, ee_of(g)))
        if progress is not None and (i % 16 == 0 or i + 1 == total):
            progress((i + 1) / total)
    df = pd.DataFrame(rows, columns=[*names, "ee"])
    return df[(df["ee"] >= ee_min) & (df["ee"] <= ee_max)].reset_index(drop=True)


@dataclass
class Regression:
    """Multiple linear regression of a response on several factors, with ANOVA."""

    coefficients: pd.DataFrame   # term, coefficient, std_error, t, p_value, significance
    r_squared: float
    adj_r_squared: float
    std_error: float
    anova: pd.DataFrame          # source, sum_sq, df, mean_sq, F, p_value
    fitted: np.ndarray
    n_obs: int


def significance_stars(p: float) -> str:
    if not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def linear_regression(df: pd.DataFrame, factors, response: str = "ee") -> Regression:
    """Ordinary least squares ``response ~ 1 + factors`` with t-tests and ANOVA."""
    factors = [fac for fac in factors if df[fac].nunique() > 1]
    if not factors:
        raise ValueError("Regression needs at least one factor with more than one level")
    y = df[response].to_numpy(dtype=float)
    X = np.column_stack([np.ones(len(df))] + [df[fac].to_numpy(dtype=float) for fac in factors])
    n, p = X.shape
    dof = n - p
    if dof < 1:
        raise ValueError("Not enough runs for a regression (need more rows than factors + 1)")
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    fitted = X @ beta
    ss_res = float(np.sum((y - fitted) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    ss_reg = ss_tot - ss_res
    mse = ss_res / dof
    cov = mse * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.clip(np.diag(cov), 0.0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(se > 0, beta / se, np.nan)
    pvals = 2.0 * stats.t.sf(np.abs(t), dof)
    coef = pd.DataFrame({
        "term": ["Intercept", *factors],
        "coefficient": beta,
        "std_error": se,
        "t": t,
        "p_value": pvals,
    })
    coef["significance"] = [""] + [significance_stars(pv) for pv in pvals[1:]]
    f_stat = (ss_reg / (p - 1)) / mse if mse > 0 else np.inf
    anova = pd.DataFrame({
        "source": ["Regression", "Residual", "Total"],
        "sum_sq": [ss_reg, ss_res, ss_tot],
        "df": [p - 1, dof, n - 1],
        "mean_sq": [ss_reg / (p - 1), mse, np.nan],
        "F": [f_stat, np.nan, np.nan],
        "p_value": [float(stats.f.sf(f_stat, p - 1, dof)), np.nan, np.nan],
    })
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    return Regression(
        coefficients=coef,
        r_squared=r2,
        adj_r_squared=1.0 - (1.0 - r2) * (n - 1) / dof,
        std_error=float(np.sqrt(mse)),
        anova=anova,
        fitted=fitted,
        n_obs=n,
    )


# ----------------------------------------------------------------------------- solving
@dataclass
class Solution:
    variable: str
    value: float
    ee: float
    formulation: Formulation


def solve_for(f: Formulation, variable: str, target_ee: float, bounds=None,
              hold_cv: bool = True) -> Solution:
    """Value of one variable that makes the model predict ``target_ee`` (%).

    Use it for design (which size / lipid concentration gives the EE I want?)
    or for calibration (which molecular area / defect fraction explains the EE
    I measured?).  Raises ``ValueError`` when the target cannot be reached
    within ``bounds``.
    """
    lo, hi = bounds if bounds is not None else VARIABLES[variable][2]
    if not hi > lo:
        raise ValueError("Upper bound must be larger than lower bound")

    def gap(v):
        return ee_of(set_value(f, variable, v, hold_cv)) - target_ee

    grid = np.linspace(lo, hi, 41)
    gaps = []
    for v in grid:
        try:
            gaps.append(gap(v))
        except ValueError:
            gaps.append(np.nan)
    gaps = np.array(gaps)
    ok = np.isfinite(gaps)
    if not ok.any():
        raise ValueError("The model cannot be evaluated anywhere in the given range")
    idx = np.flatnonzero(ok)
    for i, j in zip(idx[:-1], idx[1:]):
        if gaps[i] == 0:
            root = grid[i]
            break
        if gaps[i] * gaps[j] < 0:
            root = optimize.brentq(gap, grid[i], grid[j], xtol=1e-10, rtol=1e-12)
            break
    else:
        if gaps[idx[-1]] == 0:
            root = grid[idx[-1]]
        else:
            ees = gaps[ok] + target_ee
            raise ValueError(
                f"A target EE of {target_ee:g}% cannot be reached by changing "
                f"{label(variable, unit=False).lower()} between {lo:g} and {hi:g}: "
                f"the model gives {ees.min():.2f}% to {ees.max():.2f}% over that range."
            )
    solved = set_value(f, variable, root, hold_cv)
    return Solution(variable, float(root), ee_of(solved), solved)


# ------------------------------------------------------------------------- uncertainty
def monte_carlo(f: Formulation, uncertainties: dict, n: int = 2000, seed: int | None = 0,
                hold_cv: bool = False) -> pd.DataFrame:
    """Propagate input uncertainty to EE by Monte Carlo sampling.

    ``uncertainties`` maps variable name -> standard deviation (same unit as
    the variable).  Inputs are drawn from independent normal distributions
    truncated to physically allowed values.  Returns the sampled inputs and EE.
    """
    rng = np.random.default_rng(seed)
    active = {k: float(v) for k, v in uncertainties.items() if v and v > 0}
    for var in active:
        if var not in VARIABLES:
            raise ValueError(f"Cannot vary {var!r}")
    floors = {"aspect_ratio": 1.0, "dilution_factor": 1.0, "defect_fraction": 0.0, "solute_radius": 0.0,
              "outer_layer": 0.0, "interlamellar_water": 0.0}
    draws = {}
    for var, sd in active.items():
        centre = get_value(f, var)
        lo = floors.get(var, 1e-9)
        hi = 1.0 if var == "defect_fraction" else np.inf
        a, b = (lo - centre) / sd, (hi - centre) / sd
        draws[var] = stats.truncnorm.rvs(a, b, loc=centre, scale=sd, size=n, random_state=rng)
    ee = np.empty(n)
    for i in range(n):
        g = f
        for var in active:
            g = set_value(g, var, draws[var][i], hold_cv)
        try:
            ee[i] = ee_of(g)
        except ValueError:
            ee[i] = np.nan
    out = pd.DataFrame(draws)
    out["ee"] = ee
    return out.dropna(subset=["ee"]).reset_index(drop=True)


def summarize_samples(ee) -> dict:
    ee = np.asarray(ee, dtype=float)
    q = np.percentile(ee, [2.5, 25, 50, 75, 97.5])
    return {
        "mean": float(ee.mean()), "sd": float(ee.std(ddof=1)) if ee.size > 1 else 0.0,
        "p2.5": float(q[0]), "p25": float(q[1]), "median": float(q[2]),
        "p75": float(q[3]), "p97.5": float(q[4]), "n": int(ee.size),
    }


# ------------------------------------------------------------------------------- batch
BATCH_COLUMNS = {
    "mean_size": "Mean size (nm)",
    "size_sd": "Size SD (nm)",
    "lipid_conc": "Lipid concentration (mM)",
    "lipid_area": "Lipid molecular area (nm²)",
    "bilayer_thickness": "Bilayer thickness (nm)",
}


def batch_predict(table: pd.DataFrame, base: Formulation, default_cv: float = 0.2) -> pd.DataFrame:
    """Predict EE for every row of a table of formulations.

    Recognised columns are any :class:`Formulation` field name; missing ones
    are taken from ``base``.  A missing/blank ``size_sd`` becomes
    ``default_cv * mean_size``.  An ``experimental_ee`` column, if present, is
    compared with the prediction.
    """
    field_names = set(Formulation.__dataclass_fields__) - {"custom_sizes", "custom_freqs"}
    used = [c for c in table.columns if c in field_names]
    if "mean_size" not in used:
        raise ValueError("The table needs at least a 'mean_size' column")
    out = table.copy()
    predictions, notes = [], []
    for _, row in table.iterrows():
        changes = {}
        for c in used:
            v = row[c]
            if pd.isna(v):
                continue
            current = getattr(base, c)
            if isinstance(current, str):
                changes[c] = str(v)
            elif c in ("lamellarity", "grid_points"):
                changes[c] = int(v)
            else:
                changes[c] = float(v)
        if "size_sd" not in changes:
            changes["size_sd"] = default_cv * changes.get("mean_size", base.mean_size)
        try:
            r = predict(base.with_(**changes))
            predictions.append(r.ee)
            notes.append("; ".join(r.warnings))
        except (ValueError, TypeError) as exc:
            predictions.append(np.nan)
            notes.append(f"ERROR: {exc}")
    out["predicted_ee"] = predictions
    if "experimental_ee" in out.columns:
        out["difference"] = out["experimental_ee"] - out["predicted_ee"]
    out["notes"] = notes
    return out


@dataclass
class Calibration:
    variable: str
    value: float
    rmse_before: float
    rmse_after: float
    table: pd.DataFrame   # batch table predicted with the calibrated value


def calibrate(table: pd.DataFrame, base: Formulation, variable: str, bounds=None,
              default_cv: float = 0.2) -> Calibration:
    """Fit one input, shared by all rows, to a table of measured EE values.

    Finds the value of ``variable`` that minimises the root-mean-square
    difference between predicted and measured EE over every row that has an
    ``experimental_ee``.  A column of that variable in the table is ignored.
    """
    if "experimental_ee" not in table.columns or table["experimental_ee"].notna().sum() < 1:
        raise ValueError("Calibration needs an 'experimental_ee' column with measured values")
    if variable not in VARIABLES:
        raise ValueError(f"Cannot vary {variable!r}")
    lo, hi = bounds if bounds is not None else VARIABLES[variable][2]
    work = table.drop(columns=[c for c in (variable, "size_sd" if variable == "cv" else None)
                               if c in table.columns])
    cv = default_cv

    def rmse(value):
        nonlocal cv
        if variable == "cv":
            out = batch_predict(work, base, float(value))
        else:
            out = batch_predict(work, set_value(base, variable, value, hold_cv=False), cv)
        diff = (out["experimental_ee"] - out["predicted_ee"]).dropna()
        return float(np.sqrt(np.mean(diff ** 2))) if len(diff) else np.inf

    before = batch_predict(table, base, default_cv)
    diff0 = (before["experimental_ee"] - before["predicted_ee"]).dropna()
    best = optimize.minimize_scalar(rmse, bounds=(lo, hi), method="bounded",
                                    options={"xatol": 1e-6 * max(abs(hi), 1.0)})
    value = float(best.x)
    if variable == "cv":
        fitted = batch_predict(work, base, value)
    else:
        fitted = batch_predict(work, set_value(base, variable, value, hold_cv=False), cv)
    return Calibration(variable, value, float(np.sqrt(np.mean(diff0 ** 2))), float(best.fun), fitted)


def compare(scenarios: dict) -> pd.DataFrame:
    """Side-by-side results for named formulations (``{name: Formulation}``)."""
    rows = []
    for name, f in scenarios.items():
        r = predict(f)
        rows.append({
            "scenario": name, "ee": r.ee, "entrapment": r.entrapment,
            "internal_volume": r.internal_volume, "total_vesicles": r.total_vesicles,
            "volume_fraction": r.vesicle_volume_fraction,
            "lipids_per_vesicle": r.lipids_per_vesicle,
            "number_mean_size": r.number_mean_size, "warnings": len(r.warnings),
        })
    return pd.DataFrame(rows)


def differences(a: Formulation, b: Formulation) -> dict:
    """Inputs that differ between two formulations: ``{field: (a, b)}``."""
    da, db = a.to_dict(), b.to_dict()
    return {k: (da[k], db[k]) for k in da if da[k] != db[k]}


def agreement(predicted, observed) -> dict:
    """Agreement statistics between predicted and observed EE values."""
    predicted = np.asarray(predicted, dtype=float)
    observed = np.asarray(observed, dtype=float)
    ok = np.isfinite(predicted) & np.isfinite(observed)
    predicted, observed = predicted[ok], observed[ok]
    n = int(predicted.size)
    if n < 2:
        return {"n": n}
    diff = observed - predicted
    out = {
        "n": n,
        "rmse": float(np.sqrt(np.mean(diff ** 2))),
        "mean_abs_error": float(np.mean(np.abs(diff))),
        "bias": float(np.mean(diff)),
    }
    if n >= 3 and np.ptp(predicted) > 0 and np.ptp(observed) > 0:
        fit = stats.linregress(predicted, observed)
        out.update(slope=float(fit.slope), intercept=float(fit.intercept),
                   r_squared=float(fit.rvalue ** 2))
    return out


def interpret_deviation(predicted: float, observed: float, observed_sd: float = 0.0) -> str:
    """Plain-language reading of a predicted-vs-measured EE difference."""
    diff = observed - predicted
    tol = max(2.0 * observed_sd, 0.1 * max(predicted, 1e-9), 1.5)
    if abs(diff) <= tol:
        return (
            f"Measured and predicted EE agree within {tol:.1f} percentage points: the sample "
            "behaves like passively loaded unilamellar vesicles with no notable drug-lipid interaction."
        )
    if diff > 0:
        return (
            f"Measured EE is {diff:.1f} points ABOVE the prediction. More drug is associated "
            "with the vesicles than the trapped water can hold, which points to drug-lipid "
            "association (charge attraction or partitioning into the bilayer), or to larger "
            "vesicles / a larger molecular area than assumed."
        )
    return (
        f"Measured EE is {-diff:.1f} points BELOW the prediction. Possible causes: multilamellar "
        "or non-spherical vesicles (less trapped volume per lipid), lipid lost during processing, "
        "drug leakage or exclusion from the vesicles, a number-mean size smaller than the "
        "(intensity-weighted) DLS size, or vesicle crowding at high lipid concentration."
    )
