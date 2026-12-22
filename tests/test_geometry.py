"""Geometry checks: closed forms against numerical integration and known limits."""

import numpy as np
import pytest
from scipy import integrate

from leepo.geometry import (Spheroids, axes_from_size, hydrodynamic_radius, spheroid_area,
                            spheroid_mean_curvature, spheroid_volume)


def numeric_area(a, c):
    # surface of revolution of x(t) = a sin t, z(t) = c cos t
    f = lambda t: 2 * np.pi * a * np.sin(t) * np.hypot(a * np.cos(t), c * np.sin(t))
    return integrate.quad(f, 0, np.pi)[0]


def numeric_mean_curvature(a, c):
    # M = 2 pi * mean width; support function h(u) = sqrt(a^2 (1 - u^2) + c^2 u^2)
    f = lambda u: np.sqrt(a * a * (1 - u * u) + c * c * u * u)
    return 4 * np.pi * integrate.quad(f, 0, 1)[0]


@pytest.mark.parametrize("a,c", [(1, 1), (1, 1.3), (1, 4), (3, 1), (2, 1.9), (50, 80), (80, 20)])
def test_area_and_curvature_closed_forms(a, c):
    assert float(spheroid_area(a, c)) == pytest.approx(numeric_area(a, c), rel=1e-9)
    assert float(spheroid_mean_curvature(a, c)) == pytest.approx(numeric_mean_curvature(a, c), rel=1e-9)


def test_sphere_values():
    r = 37.0
    assert float(spheroid_area(r, r)) == pytest.approx(4 * np.pi * r * r)
    assert float(spheroid_volume(r, r)) == pytest.approx(4 / 3 * np.pi * r**3)
    assert float(spheroid_mean_curvature(r, r)) == pytest.approx(4 * np.pi * r)
    assert float(hydrodynamic_radius(r, r)) == pytest.approx(r)


def test_closed_forms_continuous_near_sphere():
    for ratio in (1 - 1e-5, 1 + 1e-5):
        assert float(spheroid_area(1.0, ratio)) == pytest.approx(4 * np.pi, rel=1e-4)
        assert float(spheroid_mean_curvature(1.0, ratio)) == pytest.approx(4 * np.pi, rel=1e-4)
        assert float(hydrodynamic_radius(1.0, ratio)) == pytest.approx(1.0, rel=1e-4)


def test_hydrodynamic_radius_limits():
    # thin disc: R_h -> 2a/pi ; published Perrin value for a 2:1 prolate spheroid
    assert float(hydrodynamic_radius(1.0, 1e-6)) == pytest.approx(2 / np.pi, rel=1e-4)
    a, c = 1.0, 2.0
    r_equal_volume = (a * a * c) ** (1 / 3)
    assert float(hydrodynamic_radius(a, c)) / r_equal_volume == pytest.approx(1.044, abs=1e-3)


def test_steiner_matches_sphere_shell():
    body = Spheroids(np.array([50.0]), np.array([50.0]))
    assert body.area(5.0)[0] == pytest.approx(4 * np.pi * 45**2)
    assert body.volume(5.0)[0] == pytest.approx(4 / 3 * np.pi * 45**3)
    assert body.volume(-2.0)[0] == pytest.approx(4 / 3 * np.pi * 52**3)
    assert body.area(50.0)[0] == pytest.approx(0, abs=1e-6)
    assert body.area(60.0)[0] == 0 and body.volume(60.0)[0] == 0


@pytest.mark.parametrize("a,c", [(40.0, 70.0), (70.0, 40.0)])
def test_parallel_surface_bounds(a, c):
    """The inner parallel body lies just inside the shortened-axes spheroid."""
    t = 5.0
    body = Spheroids(np.array([a]), np.array([c]))
    shrunk = float(spheroid_volume(a - t, c - t))
    assert 0.97 * shrunk < body.volume(t)[0] < shrunk
    # volume derivative: dV/dt = -A(t)
    h = 1e-4
    slope = (body.volume(t + h)[0] - body.volume(t - h)[0]) / (2 * h)
    assert slope == pytest.approx(-body.area(t)[0], rel=1e-6)


def test_fallback_for_sharp_small_vesicles():
    # prolate 5:1, short semi-axis 15 nm: tip radius of curvature is 3 nm < bilayer
    body = Spheroids(np.array([15.0]), np.array([75.0]))
    assert body.volume(5.0)[0] == pytest.approx(float(spheroid_volume(10.0, 70.0)))
    assert body.area(5.0)[0] == pytest.approx(float(spheroid_area(10.0, 70.0)))
    assert body.volume(15.0)[0] == 0


@pytest.mark.parametrize("shape", ["prolate", "oblate"])
def test_size_definitions(shape):
    d, eps = 100.0, 2.5
    a, c = axes_from_size(d, shape, eps, "volume")
    assert float(spheroid_volume(a, c)) == pytest.approx(4 / 3 * np.pi * 50**3)
    a, c = axes_from_size(d, shape, eps, "area")
    assert float(spheroid_area(a, c)) == pytest.approx(4 * np.pi * 50**2)
    a, c = axes_from_size(d, shape, eps, "hydrodynamic")
    assert float(hydrodynamic_radius(a, c)) == pytest.approx(50.0)
    a, c = axes_from_size(d, shape, eps, "major")
    assert max(a, c) == pytest.approx(50.0) and min(a, c) == pytest.approx(20.0)
    a, c = axes_from_size(d, shape, eps, "minor")
    assert min(a, c) == pytest.approx(50.0) and max(a, c) == pytest.approx(125.0)
    assert (c > a) == (shape == "prolate")


def test_bad_geometry_inputs():
    with pytest.raises(ValueError):
        axes_from_size(100, "prolate", 0.5)
    with pytest.raises(ValueError):
        axes_from_size(100, "cube", 2)
    with pytest.raises(ValueError):
        axes_from_size(100, "prolate", 2, "weird")
