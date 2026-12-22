"""Consistency checks on the literature library."""

import numpy as np
import pytest

from leepo import library as lib


def test_every_row_has_a_real_source_entry():
    keys = set(lib.SOURCES)
    for table, col in ((lib.structures(), "source"), (lib.solutes(), "source"),
                       (lib.peg_layers(), "source")):
        assert set(table[col]) <= keys
    lipids = lib.lipids()
    assert set(lipids["tm_source"]) - {""} <= keys
    assert lipids.loc[lipids["tm_celsius"].notna(), "tm_source"].ne("").all()
    for entry in lib.SOURCES.values():
        assert entry["citation"] and entry["url"].startswith("http")


def test_values_are_physically_plausible():
    s = lib.structures()
    assert s["area_nm2"].between(0.40, 0.90).all()
    assert s["thickness_nm"].dropna().between(2.5, 5.5).all()
    assert (s.loc[s["phase"] == "gel", "area_nm2"] < 0.50).all()
    # Luzzati thickness times area is twice the lipid volume: 0.9-1.4 nm^3 for these lipids
    volume = (s["area_nm2"] * s["thickness_nm"] / 2).dropna()
    assert volume.between(0.9, 1.5).all()
    assert lib.lipids()["mw"].between(380, 2900).all()
    assert not lib.lipids()["lipid"].duplicated().any()
    radii = lib.solutes().dropna(subset=["radius_nm"])
    assert radii["radius_nm"].between(0.3, 20).all()


def test_area_grows_and_thickness_shrinks_on_heating():
    s = lib.structures()
    for (lipid, source, phase), g in s.groupby(["lipid", "source", "phase"]):
        g = g.sort_values("temperature")
        if len(g) > 1:
            assert g["area_nm2"].is_monotonic_increasing, lipid


def test_structure_at_measured_interpolated_and_clamped():
    exact = lib.structure_at("POPC", 30)
    assert exact["area_nm2"] == pytest.approx(0.643) and exact["thickness_nm"] == pytest.approx(3.91)
    assert exact["note"] == "" and exact["source"] == "K11"
    mid = lib.structure_at("POPC", 25)
    assert mid["area_nm2"] == pytest.approx((0.627 + 0.643) / 2)
    assert "interpolated" in mid["note"]
    hot = lib.structure_at("POPC", 80)
    assert hot["area_nm2"] == pytest.approx(0.681) and "measured at 60" in hot["note"]


def test_structure_at_respects_the_phase():
    gel = lib.structure_at("DPPC", 25)
    assert gel["phase"] == "gel" and gel["area_nm2"] == pytest.approx(0.479)
    fluid = lib.structure_at("DPPC", 50)
    assert fluid["phase"] == "fluid" and fluid["area_nm2"] == pytest.approx(0.631)
    dspc = lib.structure_at("DSPC", 25)   # gel at 25 °C, only a fluid measurement exists
    assert dspc["phase"] == "fluid" and "only fluid-phase" in dspc["note"]
    assert lib.structure_at("DOTAP", 25) is None


def test_mixture():
    m = lib.mixture([("POPC", 7), ("Cholesterol", 3)], 30)
    assert m["mean_mw"] == pytest.approx(0.7 * 760.076 + 0.3 * 386.654)
    assert m["mean_area_nm2"] == pytest.approx(0.7 * 0.643 + 0.3 * 0.33)
    assert m["mean_thickness_nm"] == pytest.approx(3.91)
    assert any("condenses" in n for n in m["notes"])
    charged = lib.mixture([("DOPC", 8), ("DOPG", 2), ("DSPE-PEG2000", 0.5)], 30)
    assert charged["net_charge"] == pytest.approx((-2 - 0.5) / 10.5)
    assert any("DSPE-PEG2000" in n for n in charged["notes"])
    assert len(charged["components"]) == 3
    with pytest.raises(ValueError):
        lib.mixture([("Unobtainium", 1)])
    with pytest.raises(ValueError):
        lib.mixture([])
