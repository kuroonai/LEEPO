"""The encapsulation-efficiency model.

Core idea (Xu, Khan & Burgess, Int. J. Pharm. 423 (2012) 410-418): a
hydrophilic solute is at the same concentration inside and outside the
vesicles, so the encapsulated fraction equals the fraction of the sample
volume enclosed by vesicles.  The amount of lipid fixes how many vesicles of
the measured size distribution can be built:

    lipids per vesicle   k(D) = (A_outer + A_inner) / a
    number of vesicles   m    = c V N_A / <k>
    internal volume      V_in = m <v_in>
    EE%                       = 100 V_in / V

where <.> is the average over the number-weighted size distribution.

On top of the published model this implementation adds spheroidal vesicles,
alternative size distributions and weightings, multilamellar vesicles, an
outer hydration/PEG layer, excluded volume for large solutes, an optional
bilayer-defect population and a choice of EE basis.  With the default
settings it reproduces the published model.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields, replace
from typing import Any

import numpy as np
from scipy.constants import N_A

from . import distributions as dist
from .geometry import SHAPES, SIZE_DEFINITIONS, Spheroids, axes_from_size

NM3_PER_ML = 1e21
EE_BASES = {
    "total": "Internal volume / total sample volume (Xu et al. 2012)",
    "aqueous": "Internal volume / total solute-accessible aqueous volume",
}
DEFECT_WEIGHTINGS = {
    "uniform": "Same defect fraction at every size",
    "pdf": "Proportional to the size distribution (peaks at the modal size; LEEPO v1)",
}
#: Volume fraction above which a suspension of spheres cannot exist.
RANDOM_CLOSE_PACKING = 0.64


@dataclass(frozen=True)
class Formulation:
    """Everything the model needs to know about one liposome sample."""

    # --- composition -------------------------------------------------------
    lipid_conc: float = 120.0          # total lipid (incl. cholesterol), mM
    volume: float = 3.0                # sample volume, mL
    lipid_area: float = 0.3756         # mean area per lipid molecule, nm^2
    bilayer_thickness: float = 5.1     # nm

    # --- size distribution -------------------------------------------------
    mean_size: float = 155.8           # diameter, nm
    size_sd: float = 19.4              # nm
    distribution: str = "lognormal-xu"
    weighting: str = "number"          # what the size measurement is weighted by
    weighting_exponent: float = 0.0    # used when weighting == "custom"
    custom_sizes: tuple[float, ...] | None = None
    custom_freqs: tuple[float, ...] | None = None
    # second population, used when distribution == "bimodal"
    mean_size2: float = 400.0          # nm
    size_sd2: float = 80.0             # nm
    fraction2: float = 0.1             # share of the second population (0-1)

    # --- vesicle shape -----------------------------------------------------
    shape: str = "sphere"              # sphere | prolate | oblate
    aspect_ratio: float = 1.0          # long axis / short axis (>= 1)
    aspect_ratio_sd: float = 0.0       # spread of the aspect ratio
    nonspherical_fraction: float = 1.0  # rest of the vesicles are spheres
    size_definition: str = "hydrodynamic"

    # --- membrane details --------------------------------------------------
    lamellarity: int = 1               # concentric bilayers per vesicle
    interlamellar_water: float = 3.0   # water gap between bilayers, nm
    outer_layer: float = 0.0           # hydration / PEG layer included in the size, nm

    # --- bilayer defects (optional empirical extension) --------------------
    defect_fraction: float = 0.0       # fraction of vesicles with a thinned bilayer (0-1)
    defect_thickness_ratio: float = 0.5
    defect_weighting: str = "uniform"

    # --- solute ------------------------------------------------------------
    solute_radius: float = 0.0         # hydrodynamic radius of the solute, nm
    ee_basis: str = "total"

    # --- process -----------------------------------------------------------
    # Vesicles formed in a concentrated dispersion and then diluted with
    # drug-free medium keep what they trapped: final volume / forming volume.
    dilution_factor: float = 1.0

    # --- numerical grid ----------------------------------------------------
    size_min: float | None = None      # nm; None = automatic
    size_max: float | None = None
    grid_points: int = 2001

    def __post_init__(self):
        for name in ("custom_sizes", "custom_freqs"):
            value = getattr(self, name)
            if value is not None and not isinstance(value, tuple):
                object.__setattr__(self, name, tuple(float(v) for v in value))

    # -- convenience ---------------------------------------------------------
    @property
    def cv(self) -> float:
        """Coefficient of variation of the size distribution (SD / mean)."""
        return self.size_sd / self.mean_size

    def with_(self, hold_cv: bool = False, **changes: Any) -> "Formulation":
        """Copy with some fields changed.

        With ``hold_cv=True`` a change of ``mean_size`` rescales ``size_sd`` so
        the relative width of the distribution stays the same.
        """
        if hold_cv and "mean_size" in changes and "size_sd" not in changes:
            changes["size_sd"] = self.cv * float(changes["mean_size"])
        if "cv" in changes:
            cv = float(changes.pop("cv"))
            changes["size_sd"] = cv * float(changes.get("mean_size", self.mean_size))
        return replace(self, **changes)

    def to_dict(self) -> dict:
        d = asdict(self)
        for name in ("custom_sizes", "custom_freqs"):
            if d[name] is not None:
                d[name] = list(d[name])
        return d

    @classmethod
    def from_dict(cls, data: dict) -> "Formulation":
        known = {f.name for f in fields(cls)}
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"Unknown formulation field(s): {sorted(unknown)}")
        return cls(**data)

    def validate(self) -> None:
        """Raise ``ValueError`` describing the first invalid input."""
        positive = {
            "Lipid concentration": self.lipid_conc,
            "Sample volume": self.volume,
            "Lipid molecular area": self.lipid_area,
            "Bilayer thickness": self.bilayer_thickness,
            "Mean size": self.mean_size,
        }
        for label, value in positive.items():
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{label} must be a positive number (got {value})")
        if self.size_sd < 0:
            raise ValueError("Size SD cannot be negative")
        if self.distribution not in dist.DISTRIBUTIONS:
            raise ValueError(f"Unknown distribution {self.distribution!r}")
        if self.distribution == "custom":
            n_sizes = len(self.custom_sizes or ())
            if n_sizes < 2 or n_sizes != len(self.custom_freqs or ()):
                raise ValueError(
                    "A custom size distribution needs a table with at least two "
                    "(size, frequency) pairs"
                )
            if min(self.custom_sizes) <= 0 or min(self.custom_freqs) < 0 or max(self.custom_freqs) <= 0:
                raise ValueError(
                    "Custom size distribution: sizes must be > 0 and frequencies >= 0 (not all zero)"
                )
        if self.distribution == "bimodal":
            if self.mean_size2 <= 0 or self.size_sd2 < 0:
                raise ValueError("Second population: mean size must be > 0 and SD >= 0")
            if not 0 <= self.fraction2 <= 1:
                raise ValueError("Second population: fraction must be between 0 and 1")
        if self.dilution_factor < 1:
            raise ValueError("Dilution factor is final volume / forming volume and must be >= 1")
        if self.shape not in SHAPES:
            raise ValueError(f"Unknown shape {self.shape!r}")
        if self.size_definition not in SIZE_DEFINITIONS:
            raise ValueError(f"Unknown size definition {self.size_definition!r}")
        if self.aspect_ratio < 1:
            raise ValueError("Aspect ratio is long/short axis and must be >= 1")
        if self.aspect_ratio_sd < 0:
            raise ValueError("Aspect-ratio SD cannot be negative")
        if not 0 <= self.nonspherical_fraction <= 1:
            raise ValueError("Non-spherical fraction must be between 0 and 1")
        if int(self.lamellarity) != self.lamellarity or self.lamellarity < 1:
            raise ValueError("Lamellarity must be a whole number >= 1")
        if self.interlamellar_water < 0 or self.outer_layer < 0 or self.solute_radius < 0:
            raise ValueError("Layer thicknesses and solute radius cannot be negative")
        if not 0 <= self.defect_fraction <= 1:
            raise ValueError("Defect fraction must be between 0 and 1")
        if not 0 < self.defect_thickness_ratio <= 1:
            raise ValueError("Defect thickness ratio must be in (0, 1]")
        if self.defect_weighting not in DEFECT_WEIGHTINGS:
            raise ValueError(f"Unknown defect weighting {self.defect_weighting!r}")
        if self.ee_basis not in EE_BASES:
            raise ValueError(f"Unknown EE basis {self.ee_basis!r}")
        if self.grid_points < 2:
            raise ValueError("The size grid needs at least 2 points")
        if (self.size_min is not None and self.size_max is not None
                and self.size_max <= self.size_min):
            raise ValueError("Size grid: maximum must be larger than minimum")
        if self.size_min is not None and self.size_min <= 0:
            raise ValueError("Size grid: minimum must be > 0")


@dataclass
class Result:
    """Outcome of one prediction.  Volumes in mL, sizes in nm."""

    formulation: Formulation
    ee: float                      # encapsulation efficiency, %
    internal_volume: float         # mL
    external_volume: float         # mL (sample volume - internal volume)
    total_vesicles: float
    entrapment: float              # uL of trapped volume per umol lipid
    lipids_per_vesicle: float      # number-average
    vesicle_volume_fraction: float  # fraction of the volume occupied by vesicles when they form
    membrane_volume: float         # mL
    membrane_area: float           # total outer vesicle surface, m^2
    number_mean_size: float        # nm
    number_sd_size: float          # nm
    volume_mean_size: float        # nm, size contributing the average trapped volume
    warnings: list[str] = field(default_factory=list)
    # per-size profile (the "Data" sheet of the original spreadsheet)
    size: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    pdf: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    quad_weight: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    vesicle_internal_volume: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    vesicle_lipids: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    vesicle_outer_area: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    vesicle_inner_area: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)
    defect_profile: np.ndarray = field(default_factory=lambda: np.empty(0), repr=False)

    @property
    def vesicles_per_ml(self) -> float:
        return self.total_vesicles / self.formulation.volume

    @property
    def vesicle_density(self) -> np.ndarray:
        """Vesicles per nm of size (integrates to ``total_vesicles``)."""
        return self.total_vesicles * self.pdf

    @property
    def entrapped_density(self) -> np.ndarray:
        """Entrapped volume per nm of size, mL/nm (integrates to ``internal_volume``)."""
        return self.vesicle_density * self.vesicle_internal_volume / NM3_PER_ML

    def summary(self) -> dict:
        return {
            "EE (%)": self.ee,
            "Non-encapsulated (%)": 100.0 - self.ee,
            "Internal volume (mL)": self.internal_volume,
            "External volume (mL)": self.external_volume,
            "Total vesicles": self.total_vesicles,
            "Vesicles per mL": self.vesicles_per_ml,
            "Entrapment (uL/umol lipid)": self.entrapment,
            "Lipids per vesicle (mean)": self.lipids_per_vesicle,
            "Vesicle volume fraction": self.vesicle_volume_fraction,
            "Membrane volume (mL)": self.membrane_volume,
            "Total outer membrane area (m2)": self.membrane_area,
            "Number-mean size (nm)": self.number_mean_size,
            "Number SD of size (nm)": self.number_sd_size,
            "Volume-weighted mean size (nm)": self.volume_mean_size,
        }

    def profile(self):
        """Per-size table as a pandas DataFrame."""
        import pandas as pd

        return pd.DataFrame({
            "size_nm": self.size,
            "number_pdf_per_nm": self.pdf,
            "internal_volume_nm3": self.vesicle_internal_volume,
            "outer_area_nm2": self.vesicle_outer_area,
            "inner_area_nm2": self.vesicle_inner_area,
            "lipids_per_vesicle": self.vesicle_lipids,
            "defect_fraction": self.defect_profile,
            "vesicles_per_nm": self.vesicle_density,
            "entrapped_mL_per_nm": self.entrapped_density,
        })


def size_grid(f: Formulation) -> np.ndarray:
    """Diameters (nm) on which the distribution is integrated."""
    if f.distribution == "monodisperse" or (
            f.size_sd <= 0 and f.distribution not in ("custom", "bimodal")):
        return np.array([f.mean_size], dtype=float)
    n_exp = dist.weighting_exponent(f.weighting, f.weighting_exponent)
    lo, hi = dist.auto_range(f.distribution, f.mean_size, f.size_sd, n_exp, f.custom_sizes,
                             _second(f))
    if f.size_min is not None:
        lo = f.size_min
    if f.size_max is not None:
        hi = f.size_max
    if hi <= lo:
        raise ValueError("Size grid is empty: maximum must be larger than minimum")
    return np.linspace(lo, hi, int(f.grid_points))


def _second(f: Formulation):
    return (f.mean_size2, f.size_sd2, f.fraction2) if f.distribution == "bimodal" else None


def _shape_nodes(f: Formulation):
    """List of ``(shape, aspect_ratio, weight)`` making up the vesicle population."""
    if f.shape == "sphere" or (f.aspect_ratio == 1.0 and f.aspect_ratio_sd == 0.0):
        return [("sphere", 1.0, 1.0)]
    nodes = []
    if f.nonspherical_fraction < 1.0:
        nodes.append(("sphere", 1.0, 1.0 - f.nonspherical_fraction))
    if f.nonspherical_fraction > 0.0:
        eps, wt = dist.aspect_ratio_nodes(f.aspect_ratio, f.aspect_ratio_sd)
        nodes += [(f.shape, float(e), float(w) * f.nonspherical_fraction) for e, w in zip(eps, wt)]
    return nodes


def _vesicle_terms(body: Spheroids, d: float, f: Formulation):
    """Per-vesicle lipid-bearing areas and solute-accessible internal volume.

    Returns ``(outer_area, inner_area, total_lipid_area, internal_volume,
    membrane_volume)`` for a bilayer of thickness ``d``; areas in nm^2 and
    volumes in nm^3.  ``outer_area``/``inner_area`` refer to the outermost
    bilayer, ``total_lipid_area`` sums both leaflets of every lamella.
    """
    rs = f.solute_radius
    pitch = d + f.interlamellar_water
    outer_area = body.area(0.0)
    inner_area = body.area(d)
    lipid_area = np.zeros_like(outer_area)
    internal = np.zeros_like(outer_area)
    membrane = np.zeros_like(outer_area)
    n_lam = int(f.lamellarity)
    for j in range(n_lam):
        top = j * pitch                 # outer surface of lamella j
        bottom = top + d                # inner surface of lamella j
        lipid_area += body.area(top) + body.area(bottom)
        membrane += body.volume(top) - body.volume(bottom)
        # aqueous compartment below lamella j, down to the next lamella (or the core)
        compartment = body.volume(bottom + rs)
        if j + 1 < n_lam:
            compartment = compartment - body.volume((j + 1) * pitch - rs)
        internal += np.maximum(compartment, 0.0)
    return outer_area, inner_area, lipid_area, internal, membrane


def predict(f: Formulation) -> Result:
    """Predict the encapsulation efficiency of a formulation."""
    f.validate()
    x = size_grid(f)
    if x.size == 1:
        pdf, w = np.ones(1), np.ones(1)
    else:
        n_exp = dist.weighting_exponent(f.weighting, f.weighting_exponent)
        pdf, w = dist.number_pdf(x, f.distribution, f.mean_size, f.size_sd, n_exp,
                                 f.custom_sizes, f.custom_freqs, _second(f))

    if f.defect_fraction > 0 and f.defect_weighting == "pdf" and x.size > 1:
        defect = f.defect_fraction * pdf / pdf.max()
    else:
        defect = np.full_like(x, f.defect_fraction)

    core_diameter = x - 2.0 * f.outer_layer   # the lipid vesicle itself
    zeros = np.zeros_like(x)
    outer_a, inner_a, lipid_a, v_in, v_mem, v_outer, v_excl = (zeros.copy() for _ in range(7))
    for shape, eps, weight in _shape_nodes(f):
        a, c = axes_from_size(np.maximum(core_diameter, 0.0), shape, eps, f.size_definition)
        body = Spheroids(a, c)
        terms = _vesicle_terms(body, f.bilayer_thickness, f)
        if f.defect_fraction > 0:
            thin = _vesicle_terms(body, f.bilayer_thickness * f.defect_thickness_ratio, f)
            terms = tuple((1.0 - defect) * t0 + defect * t1 for t0, t1 in zip(terms, thin))
        oa, ia, la, vi, vm = terms
        outer_a += weight * oa
        inner_a += weight * ia
        lipid_a += weight * la
        v_in += weight * vi
        v_mem += weight * vm
        v_outer += weight * body.volume(0.0)
        v_excl += weight * body.volume(-f.solute_radius)

    lipids = lipid_a / f.lipid_area                      # molecules per vesicle
    pw = pdf * w
    mean_lipids = float(np.sum(pw * lipids))
    if mean_lipids <= 0:
        raise ValueError("No vesicle on the size grid can hold lipid; check sizes and thickness")

    n_lipid = f.lipid_conc * f.volume * 1e-6 * N_A        # mM * mL = umol
    vesicles = n_lipid / mean_lipids
    v_internal = vesicles * float(np.sum(pw * v_in)) / NM3_PER_ML
    v_vesicles = vesicles * float(np.sum(pw * v_outer)) / NM3_PER_ML
    v_membrane = vesicles * float(np.sum(pw * v_mem)) / NM3_PER_ML
    v_excluded = vesicles * float(np.sum(pw * v_excl)) / NM3_PER_ML

    # The drug is shared between inside and outside at the moment the vesicles
    # close, i.e. in the (possibly smaller) volume in which they were formed.
    v_forming = f.volume / f.dilution_factor
    if f.ee_basis == "aqueous":
        accessible_outside = max(v_forming - v_excluded, 0.0)
        denom = v_internal + accessible_outside
        ee = 100.0 * v_internal / denom if denom > 0 else float("nan")
    else:
        ee = 100.0 * v_internal / v_forming

    n_mean = float(np.sum(pw * x))
    n_sd = float(np.sqrt(max(np.sum(pw * (x - n_mean) ** 2), 0.0)))
    vin_total = float(np.sum(pw * v_in))
    v_mean = float(np.sum(pw * v_in * x) / vin_total) if vin_total > 0 else float("nan")

    result = Result(
        formulation=f,
        ee=ee,
        internal_volume=v_internal,
        external_volume=f.volume - v_internal,
        total_vesicles=vesicles,
        entrapment=v_internal * 1000.0 / (f.lipid_conc * f.volume),
        lipids_per_vesicle=mean_lipids,
        vesicle_volume_fraction=v_vesicles / v_forming,
        membrane_volume=v_membrane,
        membrane_area=vesicles * float(np.sum(pw * outer_a)) * 1e-18,
        number_mean_size=n_mean,
        number_sd_size=n_sd,
        volume_mean_size=v_mean,
        size=x,
        pdf=pdf,
        quad_weight=w,
        vesicle_internal_volume=v_in,
        vesicle_lipids=lipids,
        vesicle_outer_area=outer_a,
        vesicle_inner_area=inner_a,
        defect_profile=defect,
    )
    result.warnings = _warnings(f, result)
    return result


def _warnings(f: Formulation, r: Result) -> list[str]:
    out = []
    phi = r.vesicle_volume_fraction
    if phi > 1.0:
        out.append(
            f"Physically impossible: the vesicles would occupy {phi:.0%} of the sample volume. "
            "There is more lipid than can form vesicles of this size in this volume; the "
            "sample would be a lipid gel / multilamellar phase and the prediction is not valid."
        )
    elif phi > RANDOM_CLOSE_PACKING:
        out.append(
            f"The vesicles would occupy {phi:.0%} of the sample volume, above random close "
            f"packing of spheres (~{RANDOM_CLOSE_PACKING:.0%}). Such a dispersion cannot be made "
            "of intact, separate vesicles; expect the real EE to fall below the prediction."
        )
    elif phi > 0.5:
        out.append(
            f"Very concentrated dispersion: vesicles occupy {phi:.0%} of the sample volume. "
            "Vesicle crowding may reduce the EE actually achieved."
        )
    if f.dilution_factor > 1:
        out.append(
            f"EE is calculated for vesicles formed at {f.lipid_conc * f.dilution_factor:g} mM lipid "
            f"and then diluted {f.dilution_factor:g}-fold with drug-free medium."
        )
    if f.distribution in ("lognormal-xu", "lognormal", "normal") and f.mean_size - 3 * f.size_sd < 0:
        out.append("The size distribution is very wide (mean - 3 SD < 0); check the SD.")
    if f.distribution == "normal" and f.size_sd > 0 and f.mean_size - 2 * f.size_sd < 0:
        out.append("A normal distribution this wide is heavily truncated at zero size.")
    edge = max(r.pdf[0], r.pdf[-1]) if r.pdf.size > 1 else 0.0
    custom_grid = f.distribution == "custom" and f.size_min is None and f.size_max is None
    if custom_grid and edge > 0.02 * r.pdf.max():
        out.append(
            "The measured histogram does not fall to zero at its ends, so part of the "
            "distribution (possibly the large vesicles that hold most volume) is missing."
        )
    elif r.pdf.size > 1 and edge > 0.02 * r.pdf.max():
        out.append(
            "The size distribution is cut off by the size grid; widen the size range "
            "(or use the automatic range)."
        )
    elif r.entrapped_density.size > 1 and r.entrapped_density[-1] > 0.02 * r.entrapped_density.max():
        out.append(
            "Large vesicles at the top of the size grid still hold a noticeable share of the "
            "trapped volume; increase the maximum size."
        )
    min_core = f.mean_size - 2.0 * f.outer_layer
    if min_core <= 2.0 * f.bilayer_thickness:
        out.append("The mean vesicle is too small to enclose an aqueous core with this bilayer thickness.")
    if (dist.weighting_exponent(f.weighting, f.weighting_exponent) != 0
            and f.distribution != "monodisperse" and r.pdf.size > 1):
        out.append(
            f"Size data converted from {f.weighting}-weighted to number-weighted: "
            f"number-mean size is {r.number_mean_size:.1f} nm (entered mean {f.mean_size:g} nm)."
        )
    if f.lamellarity > 1 and f.solute_radius * 2 > f.interlamellar_water:
        out.append("The solute is too large to enter the water layers between lamellae.")
    return out


def monodisperse(f: Formulation) -> Result:
    """Prediction ignoring the size distribution (the Szoka-type estimate)."""
    return predict(f.with_(distribution="monodisperse"))


def published_model(f: Formulation) -> Result:
    """Prediction with every extension switched off (plain Xu et al. 2012)."""
    return predict(Formulation(
        lipid_conc=f.lipid_conc, volume=f.volume, lipid_area=f.lipid_area,
        bilayer_thickness=f.bilayer_thickness, mean_size=f.mean_size, size_sd=f.size_sd,
        distribution="lognormal-xu" if f.size_sd > 0 else "monodisperse",
        dilution_factor=f.dilution_factor,
    ))


def packing_limit(f: Formulation, max_volume_fraction: float = RANDOM_CLOSE_PACKING) -> dict:
    """Highest EE reachable by adding lipid before the vesicles run out of room.

    EE and the vesicle volume fraction both grow in proportion to the lipid
    concentration, so the ceiling follows from one prediction.  Returns the
    forming lipid concentration (mM) at the limit and the EE (%) there.
    """
    r = predict(f)
    scale = max_volume_fraction / r.vesicle_volume_fraction
    conc_forming = f.lipid_conc * f.dilution_factor * scale
    if f.ee_basis == "aqueous":
        ee = predict(f.with_(lipid_conc=f.lipid_conc * scale)).ee
    else:
        ee = r.ee * scale
    return {"max_volume_fraction": max_volume_fraction, "lipid_conc": conc_forming,
            "ee": min(ee, 100.0)}


def empty_vesicle_fraction(result: Result, drug_conc_mg_ml: float, drug_mw: float) -> float:
    """Fraction of vesicles expected to contain no drug molecule at all.

    Molecules are captured at random, so the number in a vesicle of internal
    volume ``v`` is Poisson-distributed with mean ``C N_A v``.  This matters
    for dilute macromolecules in small vesicles.
    """
    if drug_mw <= 0:
        raise ValueError("Molecular weight must be positive")
    molecules_per_ml = drug_conc_mg_ml * 1e-3 / drug_mw * N_A
    molecules_per_nm3 = molecules_per_ml / NM3_PER_ML
    mean_count = molecules_per_nm3 * result.vesicle_internal_volume
    return float(np.sum(result.pdf * result.quad_weight * np.exp(-mean_count)))


def mg_per_ml_to_mM(mg_per_ml: float, molecular_weight: float) -> float:
    """Convert a mass concentration to millimolar (MW in g/mol)."""
    if molecular_weight <= 0:
        raise ValueError("Molecular weight must be positive")
    return mg_per_ml / molecular_weight * 1000.0


def payload(result: Result, drug_conc_mg_ml: float, drug_mw: float | None = None,
            lipid_mw: float | None = None) -> dict:
    """Amount of drug encapsulated, assuming equal inside/outside concentration.

    ``drug_conc_mg_ml`` is the drug concentration in the medium in which the
    vesicles form (before any dilution).
    """
    f = result.formulation
    frac = result.ee / 100.0
    total_mg = drug_conc_mg_ml * f.volume / f.dilution_factor
    out = {
        "Total drug (mg)": total_mg,
        "Encapsulated drug (mg)": total_mg * frac,
        "Free drug (mg)": total_mg * (1.0 - frac),
    }
    if drug_mw:
        mol_inside = total_mg * frac / 1000.0 / drug_mw
        out["Drug molecules per vesicle (mean)"] = mol_inside * N_A / result.total_vesicles
        out["Vesicles with no drug molecule (%)"] = 100.0 * empty_vesicle_fraction(
            result, drug_conc_mg_ml, drug_mw)
        out["Drug : lipid (mol/mol)"] = mol_inside / (f.lipid_conc * f.volume * 1e-6)
    if lipid_mw:
        lipid_mg = f.lipid_conc * f.volume * 1e-6 * lipid_mw * 1000.0
        out["Lipid in sample (mg)"] = lipid_mg
        out["Drug : lipid (w/w)"] = total_mg * frac / lipid_mg
    return out
