"""Vesicle size distributions.

Every distribution is evaluated on a grid of diameters (nm) and returned as a
*number-weighted* probability density, which is what the encapsulation model
needs (it counts vesicles).
"""

from __future__ import annotations

import numpy as np

DISTRIBUTIONS = {
    "lognormal-xu": "Log-normal, Xu et al. 2012 convention (median = mean size, shape = SD / mean)",
    "lognormal": "Log-normal, exact (arithmetic mean and SD as entered)",
    "normal": "Normal (Gaussian), truncated at zero",
    "bimodal": "Bimodal log-normal (two vesicle populations)",
    "monodisperse": "Monodisperse (every vesicle has the mean size)",
    "custom": "Custom measured histogram (size / frequency table)",
}

#: Power of the diameter by which each kind of measurement weights a vesicle.
WEIGHTINGS = {
    "number": 0.0,     # NTA, cryo-EM counting
    "volume": 3.0,     # volume / mass weighted
    "intensity": 6.0,  # DLS intensity distribution, Rayleigh scatterers
}


def weighting_exponent(weighting: str, custom_exponent: float = 0.0) -> float:
    """Diameter exponent ``n`` such that the measured density is ~ number * D^n."""
    if weighting == "custom":
        return float(custom_exponent)
    if weighting not in WEIGHTINGS:
        raise ValueError(f"Unknown weighting {weighting!r}; choose one of {(*WEIGHTINGS, 'custom')}")
    return WEIGHTINGS[weighting]


def lognormal_shape(distribution: str, mean: float, sd: float) -> tuple[float, float]:
    """``(ln median, sigma_ln)`` of the log-normal for the given convention."""
    cv = sd / mean
    if distribution == "lognormal-xu":
        return float(np.log(mean)), float(cv)
    s2 = np.log1p(cv * cv)
    return float(np.log(mean) - 0.5 * s2), float(np.sqrt(s2))


def trapezoid_weights(x: np.ndarray) -> np.ndarray:
    """Quadrature weights so that ``sum(w * f(x))`` integrates ``f`` over ``x``."""
    x = np.asarray(x, dtype=float)
    if x.size == 1:
        return np.ones(1)
    w = np.empty_like(x)
    dx = np.diff(x)
    w[0] = dx[0] / 2.0
    w[-1] = dx[-1] / 2.0
    w[1:-1] = (dx[:-1] + dx[1:]) / 2.0
    return w


def auto_range(distribution: str, mean: float, sd: float, weighting_exp: float = 0.0,
               custom_sizes=None, second=None) -> tuple[float, float]:
    """A size window (nm) wide enough to hold the whole distribution.

    The upper limit leaves room for the D^3 volume weighting, and the lower
    one for the conversion of a volume/intensity-weighted measurement to a
    number-weighted one (which shifts the distribution to smaller sizes).
    """
    if distribution == "bimodal":
        mean2, sd2, _ = second
        lo1, hi1 = auto_range("lognormal-xu", mean, max(sd, 1e-6 * mean), weighting_exp)
        lo2, hi2 = auto_range("lognormal-xu", mean2, max(sd2, 1e-6 * mean2), weighting_exp)
        return min(lo1, lo2), max(hi1, hi2)
    if distribution == "monodisperse" or sd <= 0:
        return mean, mean
    if distribution == "custom":
        sizes = np.asarray(custom_sizes, dtype=float)
        return float(sizes.min()), float(sizes.max())
    if distribution in ("lognormal", "lognormal-xu"):
        ln_med, s = lognormal_shape(distribution, mean, sd)
        lo = np.exp(ln_med - weighting_exp * s * s - 7.0 * s)
        hi = np.exp(ln_med + max(3.0 - weighting_exp, 0.0) * s * s + 7.0 * s)
        return float(max(lo, 0.5)), float(hi)
    lo = max(mean - 7.0 * sd, 0.5)
    return float(lo), float(mean + 8.0 * sd)


def measured_pdf(x: np.ndarray, distribution: str, mean: float, sd: float,
                 custom_sizes=None, custom_freqs=None, second=None) -> np.ndarray:
    """Un-normalised density of the distribution *as measured* on grid ``x``.

    ``second`` is ``(mean, sd, fraction)`` of the second population of a
    bimodal distribution; both populations use the Xu log-normal convention.
    """
    x = np.asarray(x, dtype=float)
    if distribution not in DISTRIBUTIONS:
        raise ValueError(f"Unknown distribution {distribution!r}; choose one of {tuple(DISTRIBUTIONS)}")
    if distribution == "bimodal":
        if second is None:
            raise ValueError("A bimodal distribution needs the second population")
        mean2, sd2, frac2 = second
        first = measured_pdf(x, "lognormal-xu", mean, max(sd, 1e-6 * mean))
        other = measured_pdf(x, "lognormal-xu", mean2, max(sd2, 1e-6 * mean2))
        return (1.0 - frac2) * first + frac2 * other
    if distribution == "monodisperse" or (sd <= 0 and distribution != "custom"):
        return np.ones_like(x)
    if distribution == "custom":
        if custom_sizes is None or custom_freqs is None:
            raise ValueError("A custom distribution needs a table of sizes and frequencies")
        sizes = np.asarray(custom_sizes, dtype=float)
        freqs = np.asarray(custom_freqs, dtype=float)
        if sizes.size != freqs.size or sizes.size < 2:
            raise ValueError("Custom distribution: need at least two (size, frequency) pairs")
        if np.any(sizes <= 0) or np.any(freqs < 0) or not np.any(freqs > 0):
            raise ValueError("Custom distribution: sizes must be > 0 and frequencies >= 0 (not all zero)")
        order = np.argsort(sizes)
        return np.interp(x, sizes[order], freqs[order], left=0.0, right=0.0)
    if distribution in ("lognormal", "lognormal-xu"):
        ln_med, s = lognormal_shape(distribution, mean, sd)
        return np.exp(-0.5 * ((np.log(x) - ln_med) / s) ** 2) / (x * s * np.sqrt(2.0 * np.pi))
    return np.exp(-0.5 * ((x - mean) / sd) ** 2) / (sd * np.sqrt(2.0 * np.pi))


def number_pdf(x: np.ndarray, distribution: str, mean: float, sd: float,
               weighting_exp: float = 0.0, custom_sizes=None, custom_freqs=None, second=None):
    """Normalised number-weighted density on ``x`` and its quadrature weights.

    Returns ``(pdf, w)`` with ``sum(pdf * w) == 1``.
    """
    x = np.asarray(x, dtype=float)
    w = trapezoid_weights(x)
    p = measured_pdf(x, distribution, mean, sd, custom_sizes, custom_freqs, second)
    if weighting_exp:
        # measured ~ number * D^n  ->  number ~ measured / D^n  (scaled for stability)
        p = p * (x / x.max()) ** (-weighting_exp)
    total = float(np.sum(p * w))
    if not np.isfinite(total) or total <= 0:
        raise ValueError(
            "The size distribution is empty on the chosen size grid; widen the size range"
        )
    return p / total, w


def aspect_ratio_nodes(mean: float, sd: float, n: int = 21):
    """Quadrature nodes/weights for a normal aspect-ratio spread truncated at 1."""
    if mean < 1.0:
        raise ValueError("Aspect ratio must be >= 1 (long axis / short axis)")
    if sd <= 0:
        return np.array([mean]), np.array([1.0])
    lo = max(1.0, mean - 4.0 * sd)
    hi = mean + 4.0 * sd
    eps = np.linspace(lo, hi, n)
    wt = np.exp(-0.5 * ((eps - mean) / sd) ** 2) * trapezoid_weights(eps)
    return eps, wt / wt.sum()
