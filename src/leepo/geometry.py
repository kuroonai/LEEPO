"""Vesicle geometry: spheres and spheroids (ellipsoids of revolution).

A spheroid is described by its equatorial semi-axis ``a`` and its polar
semi-axis ``c`` (the axis of rotational symmetry):

* prolate ("rugby ball"):  c > a
* oblate  ("disc"):        c < a
* sphere:                  c == a

The bilayer is modelled as a shell of constant thickness, so its inner surface
is the *parallel surface* lying a distance ``t`` inside the outer one.  For a
convex body the area and enclosed volume of a parallel surface are given
exactly by the Steiner formulas

    A(t) = S - 2 M t + 4 pi t^2
    V(t) = V - S t + M t^2 - (4 pi / 3) t^3

where ``S`` is the surface area, ``V`` the volume and ``M`` the integrated mean
curvature of the outer surface.  For a sphere these reduce to the familiar
``4 pi (r - t)^2`` and ``4/3 pi (r - t)^3`` used by Xu et al. (2012).

The inward formulas hold while ``t`` does not exceed the smallest radius of
curvature of the surface.  Past that point (only reached by small, strongly
elongated vesicles) the inner surface is approximated by the spheroid whose
semi-axes are both shortened by ``t``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

SHAPES = ("sphere", "prolate", "oblate")

#: How a measured "size" (a diameter, nm) is mapped onto a spheroid.
SIZE_DEFINITIONS = {
    "hydrodynamic": "Hydrodynamic diameter (DLS / NTA, Perrin friction)",
    "volume": "Diameter of the sphere with the same volume",
    "area": "Diameter of the sphere with the same surface area",
    "major": "Longest dimension (major axis, e.g. microscopy)",
    "minor": "Shortest dimension (minor axis, e.g. microscopy)",
}

_NEAR_SPHERE = 1e-7


def spheroid_volume(a, c):
    """Volume of a spheroid with equatorial semi-axis ``a`` and polar ``c``."""
    a = np.asarray(a, dtype=float)
    c = np.asarray(c, dtype=float)
    return 4.0 / 3.0 * np.pi * a * a * c


def _piecewise(a, c, sphere, prolate, oblate):
    """Evaluate a spheroid property, picking the formula element by element."""
    a = np.asarray(a, dtype=float)
    c = np.asarray(c, dtype=float)
    shape = np.broadcast(a, c).shape
    a = np.broadcast_to(a, shape).ravel()
    c = np.broadcast_to(c, shape).ravel()
    out = np.array(sphere(a), dtype=float)
    pro = c > a * (1.0 + _NEAR_SPHERE)
    obl = c < a * (1.0 - _NEAR_SPHERE)
    with np.errstate(divide="ignore", invalid="ignore"):
        if np.any(pro):
            out[pro] = prolate(a[pro], c[pro])
        if np.any(obl):
            out[obl] = oblate(a[obl], c[obl])
    return out.reshape(shape)


def spheroid_area(a, c):
    """Exact surface area of a spheroid (vectorised, any mix of shapes)."""

    def prolate(a, c):
        e = np.sqrt(1.0 - (a / c) ** 2)
        return 2.0 * np.pi * a * a * (1.0 + c / (a * e) * np.arcsin(e))

    def oblate(a, c):
        e = np.sqrt(1.0 - (c / a) ** 2)
        return 2.0 * np.pi * a * a + np.pi * c * c / e * np.log((1.0 + e) / (1.0 - e))

    return _piecewise(a, c, lambda a: 4.0 * np.pi * a * a, prolate, oblate)


def spheroid_mean_curvature(a, c):
    """Integrated mean curvature ``M`` of a spheroid (``4 pi r`` for a sphere).

    ``M = 2 pi * (mean width)``; for a spheroid the mean width has the closed
    form ``2 * integral_0^1 sqrt(a^2 + (c^2 - a^2) u^2) du``.
    """

    def prolate(a, c):
        k = np.sqrt(c * c - a * a)
        return 2.0 * np.pi * (c + a * a / k * np.arcsinh(k / a))

    def oblate(a, c):
        k = np.sqrt(a * a - c * c)
        return 2.0 * np.pi * (c + a * a / k * np.arcsin(k / a))

    return _piecewise(a, c, lambda a: 4.0 * np.pi * a, prolate, oblate)


def hydrodynamic_radius(a, c):
    """Translational hydrodynamic (Stokes) radius of a spheroid (Perrin)."""

    def prolate(a, c):
        q = a / c
        xi = np.sqrt(1.0 - q * q)
        return c * xi / np.log((1.0 + xi) / q)

    def oblate(a, c):
        q = c / a
        xi = np.sqrt(1.0 - q * q)
        return a * xi / np.arctan(xi / q)

    return _piecewise(a, c, lambda a: a, prolate, oblate)


def unit_axes(shape: str, aspect_ratio: float) -> tuple[float, float]:
    """Semi-axes ``(a, c)`` of a spheroid whose *short* semi-axis is 1."""
    if shape not in SHAPES:
        raise ValueError(f"Unknown shape {shape!r}; choose one of {SHAPES}")
    if aspect_ratio < 1.0:
        raise ValueError("Aspect ratio is long axis / short axis and must be >= 1")
    if shape == "sphere" or aspect_ratio == 1.0:
        return 1.0, 1.0
    if shape == "prolate":
        return 1.0, float(aspect_ratio)
    return float(aspect_ratio), 1.0  # oblate


def axes_from_size(diameter, shape: str = "sphere", aspect_ratio: float = 1.0,
                   size_definition: str = "hydrodynamic"):
    """Semi-axes ``(a, c)`` in nm of a spheroid with the given measured size.

    ``diameter`` is the measured size (nm); what it means for a non-spherical
    vesicle is set by ``size_definition`` (see :data:`SIZE_DEFINITIONS`).
    """
    if size_definition not in SIZE_DEFINITIONS:
        raise ValueError(
            f"Unknown size definition {size_definition!r}; choose one of {tuple(SIZE_DEFINITIONS)}"
        )
    radius = np.asarray(diameter, dtype=float) / 2.0
    a0, c0 = unit_axes(shape, aspect_ratio)
    if size_definition == "hydrodynamic":
        ref = float(hydrodynamic_radius(a0, c0))
    elif size_definition == "volume":
        ref = float((a0 * a0 * c0) ** (1.0 / 3.0))
    elif size_definition == "area":
        ref = float(np.sqrt(spheroid_area(a0, c0) / (4.0 * np.pi)))
    elif size_definition == "major":
        ref = max(a0, c0)
    else:  # minor
        ref = min(a0, c0)
    scale = radius / ref
    return a0 * scale, c0 * scale


@dataclass(frozen=True)
class Spheroids:
    """A set of spheroidal vesicles, with parallel-surface (shell) geometry."""

    a: np.ndarray  # equatorial semi-axes, nm
    c: np.ndarray  # polar semi-axes, nm

    def __post_init__(self):
        a = np.maximum(np.asarray(self.a, dtype=float), 0.0)
        c = np.maximum(np.asarray(self.c, dtype=float), 0.0)
        object.__setattr__(self, "a", a)
        object.__setattr__(self, "c", c)
        object.__setattr__(self, "_S", spheroid_area(a, c))
        object.__setattr__(self, "_V", spheroid_volume(a, c))
        object.__setattr__(self, "_M", spheroid_mean_curvature(a, c))
        short = np.minimum(a, c)
        long_ = np.maximum(a, c)
        with np.errstate(divide="ignore", invalid="ignore"):
            rho = np.where(long_ > 0, short * short / long_, 0.0)
        object.__setattr__(self, "_short", short)
        object.__setattr__(self, "_rho_min", rho)

    def _fallback(self, t, exact):
        """Mask of vesicles needing the shortened-axes approximation."""
        return (~exact) & (t < self._short)

    def area(self, t=0.0):
        """Area (nm^2) of the surface a distance ``t`` inside the outer one.

        Negative ``t`` gives the surface outside the vesicle.  Returns 0 where
        the vesicle is too small to contain such a surface.
        """
        t = np.broadcast_to(np.asarray(t, dtype=float), self.a.shape)
        exact = t <= self._rho_min
        out = np.where(exact, self._S - 2.0 * self._M * t + 4.0 * np.pi * t * t, 0.0)
        fb = self._fallback(t, exact)
        if np.any(fb):
            out = out.copy()
            out[fb] = spheroid_area(self.a[fb] - t[fb], self.c[fb] - t[fb])
        return np.maximum(out, 0.0)

    def volume(self, t=0.0):
        """Volume (nm^3) enclosed by the surface a distance ``t`` inside."""
        t = np.broadcast_to(np.asarray(t, dtype=float), self.a.shape)
        exact = t <= self._rho_min
        out = np.where(
            exact,
            self._V - self._S * t + self._M * t * t - 4.0 / 3.0 * np.pi * t ** 3,
            0.0,
        )
        fb = self._fallback(t, exact)
        if np.any(fb):
            out = out.copy()
            out[fb] = spheroid_volume(self.a[fb] - t[fb], self.c[fb] - t[fb])
        return np.maximum(out, 0.0)
