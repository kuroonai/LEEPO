"""Model checks against the published values and against basic physics."""

import numpy as np
import pytest

from leepo import Formulation, monodisperse, predict, published_model
from leepo import analysis as an
from leepo import data
from leepo import distributions as dist
from leepo.model import mg_per_ml_to_mM, payload

EXCEL = Formulation(mean_size=190, size_sd=38, bilayer_thickness=5.2, lipid_area=0.45,
                    lipid_conc=140, volume=5)


# ------------------------------------------------------------- published reference values
def test_paper_figure_2_example():
    r = predict(Formulation())  # defaults are the worked example of the paper
    assert r.ee == pytest.approx(32.13, abs=0.01)
    assert r.internal_volume == pytest.approx(0.964, abs=0.001)
    assert r.total_vesicles == pytest.approx(5.52e14, rel=2e-3)
    assert r.external_volume == pytest.approx(2.036, abs=0.001)


def test_excel_calc_sheet():
    r = predict(EXCEL)
    assert r.ee == pytest.approx(60.0355, abs=2e-3)
    assert r.total_vesicles == pytest.approx(8.128e14, rel=1e-3)
    assert r.entrapment == pytest.approx(4.2882, abs=1e-3)


def test_excel_grid_gives_same_answer_as_automatic_grid():
    manual = predict(EXCEL.with_(size_min=1, size_max=1000, grid_points=1000))
    assert manual.ee == pytest.approx(predict(EXCEL).ee, abs=1e-4)


@pytest.mark.parametrize("dataset", [data.tenofovir_dataset, data.literature_dataset])
def test_reproduces_paper_tables(dataset):
    out = an.batch_predict(dataset(), Formulation())
    assert np.allclose(out["predicted_ee"], out["paper_prediction"], atol=0.06)


def test_tenofovir_agreement_matches_paper_r2():
    out = an.batch_predict(data.tenofovir_dataset(), Formulation())
    stats = an.agreement(out["predicted_ee"], out["experimental_ee"])
    assert stats["r_squared"] == pytest.approx(0.933, abs=0.01)  # adj. R2 0.93156 in Fig. 5
    assert stats["slope"] == pytest.approx(0.87, abs=0.02)


def test_factorial_and_anova_match_spreadsheet():
    base = Formulation(mean_size=100, size_sd=20)
    df = an.factorial(base, {
        "mean_size": an.levels(100, 30, 3),
        "bilayer_thickness": an.levels(4, 0.4, 3),
        "lipid_area": an.levels(0.36, 0.03, 3),
        "lipid_conc": an.levels(50, 30, 3),
    })
    assert len(df) == 256
    assert df["ee"].min() == pytest.approx(8.1931, abs=1e-3)
    assert df["ee"].max() == pytest.approx(61.4852, abs=1e-3)
    reg = an.linear_regression(df, ["mean_size", "bilayer_thickness", "lipid_area", "lipid_conc"])
    coef = reg.coefficients.set_index("term")
    assert reg.r_squared == pytest.approx(0.95312, abs=1e-4)
    assert reg.std_error == pytest.approx(2.74976, abs=1e-3)
    assert coef.loc["Intercept", "coefficient"] == pytest.approx(-55.0405, abs=1e-2)
    assert coef.loc["mean_size", "coefficient"] == pytest.approx(0.212933, abs=1e-4)
    assert coef.loc["lipid_area", "coefficient"] == pytest.approx(67.9555, abs=1e-2)
    assert coef.loc["bilayer_thickness", "p_value"] == pytest.approx(0.058724, abs=1e-4)
    assert coef.loc["bilayer_thickness", "significance"] == ""
    assert coef.loc["lipid_conc", "significance"] == "***"
    assert reg.anova.loc[0, "F"] == pytest.approx(1275.82, rel=1e-4)


def test_factorial_filter():
    df = an.factorial(Formulation(), {"lipid_conc": [10, 50, 200]}, ee_min=5, ee_max=40)
    assert df["ee"].between(5, 40).all() and len(df) < 3


# ----------------------------------------------------------------------- basic behaviour
def test_ee_independent_of_volume_and_proportional_to_concentration():
    a = predict(Formulation(volume=1.0))
    b = predict(Formulation(volume=25.0))
    assert a.ee == pytest.approx(b.ee)
    assert b.total_vesicles == pytest.approx(25 * a.total_vesicles)
    assert predict(Formulation(lipid_conc=60)).ee == pytest.approx(predict(Formulation()).ee / 2)


def test_monodisperse_closed_form():
    f = Formulation(mean_size=100, size_sd=0, bilayer_thickness=5, lipid_area=0.4,
                    lipid_conc=50, volume=1)
    r, d = 50.0, 5.0
    lipids = 4 * np.pi * (r**2 + (r - d) ** 2) / 0.4
    vesicles = 50 * 1e-6 * 6.02214076e23 / lipids
    expected = vesicles * 4 / 3 * np.pi * (r - d) ** 3 / 1e21 * 100
    assert predict(f).ee == pytest.approx(expected, rel=1e-9)
    assert predict(f).lipids_per_vesicle == pytest.approx(lipids)


def test_polydispersity_raises_ee_over_monodisperse():
    f = Formulation()
    assert predict(f).ee > monodisperse(f).ee


def test_monotonic_trends():
    f = Formulation()
    assert predict(f.with_(mean_size=200)).ee > predict(f).ee
    assert predict(f.with_(lipid_area=0.45)).ee > predict(f).ee
    assert predict(f.with_(bilayer_thickness=4.0)).ee > predict(f).ee


def test_tiny_vesicles_have_no_negative_volume():
    r = predict(Formulation(mean_size=12, size_sd=6, bilayer_thickness=5))
    assert np.all(r.vesicle_internal_volume >= 0)
    assert np.all(r.vesicle_inner_area >= 0)


def test_profile_integrates_to_totals():
    r = predict(Formulation())
    assert np.sum(r.pdf * r.quad_weight) == pytest.approx(1.0)
    assert np.sum(r.entrapped_density * r.quad_weight) == pytest.approx(r.internal_volume)
    assert len(r.profile()) == r.size.size


# ------------------------------------------------------------------------- distributions
def test_exact_lognormal_has_requested_moments():
    r = predict(Formulation(distribution="lognormal", mean_size=150, size_sd=45))
    assert r.number_mean_size == pytest.approx(150, rel=1e-3)
    assert r.number_sd_size == pytest.approx(45, rel=5e-3)


def test_xu_convention_uses_mean_as_median():
    r = predict(Formulation(distribution="lognormal-xu", mean_size=150, size_sd=30))
    cdf = np.cumsum(r.pdf * r.quad_weight)
    assert np.interp(0.5, cdf, r.size) == pytest.approx(150, rel=2e-3)


def test_weighting_conversion_matches_hatch_choate():
    # intensity-weighted log-normal -> number-weighted: ln(median) shifts by -6 s^2
    f = Formulation(distribution="lognormal-xu", mean_size=150, size_sd=30, weighting="intensity")
    r = predict(f)
    s = 0.2
    cdf = np.cumsum(r.pdf * r.quad_weight)
    assert np.interp(0.5, cdf, r.size) == pytest.approx(150 * np.exp(-6 * s * s), rel=3e-3)
    assert r.ee < predict(f.with_(weighting="number")).ee
    custom = predict(f.with_(weighting="custom", weighting_exponent=6.0))
    assert custom.ee == pytest.approx(r.ee)


def test_custom_distribution_matches_parametric():
    x = np.linspace(40, 500, 400)
    freqs = dist.measured_pdf(x, "lognormal-xu", 155.8, 19.4)
    r = predict(Formulation(distribution="custom", custom_sizes=tuple(x), custom_freqs=tuple(freqs)))
    assert r.ee == pytest.approx(32.13, abs=0.05)


def test_normal_distribution_runs_and_is_close_for_narrow_spread():
    narrow = Formulation(size_sd=5)
    assert predict(narrow.with_(distribution="normal")).ee == pytest.approx(predict(narrow).ee, rel=5e-3)


def test_truncated_grid_warns():
    r = predict(Formulation(size_min=100, size_max=160))
    assert any("cut off" in w for w in r.warnings)


# -------------------------------------------------------------------------- extensions
def test_sphere_limit_of_spheroid():
    base = predict(Formulation()).ee
    for shape in ("prolate", "oblate"):
        near = predict(Formulation(shape=shape, aspect_ratio=1.0 + 1e-9)).ee
        assert near == pytest.approx(base, rel=1e-6)


@pytest.mark.parametrize("shape", ["prolate", "oblate"])
@pytest.mark.parametrize("definition", ["hydrodynamic", "area", "major"])
def test_elongation_lowers_ee(shape, definition):
    f = Formulation(shape=shape, size_definition=definition)
    ees = [predict(f.with_(aspect_ratio=e)).ee for e in (1.0, 1.5, 2.5, 4.0)]
    assert all(a > b for a, b in zip(ees, ees[1:]))


def test_equal_area_definition_conserves_lipid_and_loses_volume():
    sphere = predict(Formulation(size_sd=0))
    ell = predict(Formulation(size_sd=0, shape="prolate", aspect_ratio=2.0, size_definition="area"))
    assert ell.vesicle_outer_area[0] == pytest.approx(sphere.vesicle_outer_area[0], rel=1e-9)
    assert ell.ee < sphere.ee


def test_aspect_ratio_spread_and_mixture():
    f = Formulation(shape="oblate", aspect_ratio=2.0)
    sphere = predict(Formulation()).ee
    fixed = predict(f).ee
    half = predict(f.with_(nonspherical_fraction=0.5)).ee
    assert fixed < half < sphere
    assert predict(f.with_(nonspherical_fraction=0.0)).ee == pytest.approx(sphere)
    spread = predict(f.with_(aspect_ratio_sd=0.3)).ee
    assert spread == pytest.approx(fixed, rel=0.1) and spread != fixed


def test_multilamellar_traps_less():
    f = Formulation()
    one, two, three = (predict(f.with_(lamellarity=n)).ee for n in (1, 2, 3))
    assert one > two > three


def test_solute_exclusion_lowers_ee_and_aqueous_basis_raises_it():
    f = Formulation()
    assert predict(f.with_(solute_radius=3.0)).ee < predict(f).ee
    assert predict(f.with_(ee_basis="aqueous")).ee > predict(f).ee


def test_outer_layer_lowers_ee():
    f = Formulation()
    assert predict(f.with_(outer_layer=4.0)).ee < predict(f).ee


def test_defect_model():
    f = Formulation()
    base = predict(f).ee
    uniform = predict(f.with_(defect_fraction=0.3)).ee
    assert uniform > base
    pdf_weighted = predict(f.with_(defect_fraction=0.3, defect_weighting="pdf")).ee
    assert base < pdf_weighted < uniform
    # every vesicle defective == simply a thinner bilayer
    full = predict(f.with_(defect_fraction=1.0, defect_thickness_ratio=0.5)).ee
    assert full == pytest.approx(predict(f.with_(bilayer_thickness=2.55)).ee)


def test_published_model_strips_extensions():
    f = Formulation(shape="prolate", aspect_ratio=3, lamellarity=2, solute_radius=2)
    assert published_model(f).ee == pytest.approx(32.13, abs=0.01)


def test_packing_warning():
    r = predict(Formulation(lipid_conc=400))
    assert r.vesicle_volume_fraction > 1
    assert any("impossible" in w.lower() for w in r.warnings)
    assert not predict(Formulation(lipid_conc=30)).warnings


@pytest.mark.parametrize("changes", [
    {"lipid_conc": 0}, {"mean_size": -5}, {"aspect_ratio": 0.5}, {"lamellarity": 0},
    {"defect_fraction": 1.5}, {"distribution": "nope"}, {"shape": "cube"},
    {"size_min": 200, "size_max": 100}, {"distribution": "custom"},
])
def test_invalid_inputs_raise(changes):
    with pytest.raises(ValueError):
        predict(Formulation(**changes))


def test_roundtrip_dict():
    f = Formulation(shape="oblate", aspect_ratio=2, custom_sizes=(1.0, 2.0), custom_freqs=(1.0, 1.0))
    assert Formulation.from_dict(f.to_dict()) == f
    with pytest.raises(ValueError):
        Formulation.from_dict({"bogus": 1})


# ---------------------------------------------------------------------------- analysis
def test_hold_cv():
    f = Formulation(mean_size=100, size_sd=20)
    assert f.with_(hold_cv=True, mean_size=200).size_sd == pytest.approx(40)
    assert f.with_(mean_size=200).size_sd == pytest.approx(20)
    assert f.with_(cv=0.3).size_sd == pytest.approx(30)


@pytest.mark.parametrize("variable", ["mean_size", "lipid_conc", "lipid_area", "bilayer_thickness",
                                      "defect_fraction", "aspect_ratio", "cv"])
def test_solve_for_hits_target(variable):
    f = Formulation()
    target = {"defect_fraction": 34.0, "aspect_ratio": 28.0, "cv": 33.0,
              "bilayer_thickness": 33.0}.get(variable, 40.0)
    sol = an.solve_for(f, variable, target)
    assert sol.ee == pytest.approx(target, abs=1e-6)
    assert predict(sol.formulation).ee == pytest.approx(target, abs=1e-6)


def test_solve_for_unreachable_target_explains():
    with pytest.raises(ValueError, match="cannot be reached"):
        an.solve_for(Formulation(), "bilayer_thickness", 95.0)


def test_sweeps_and_sensitivity():
    f = Formulation()
    df = an.sweep(f, "lipid_conc", [30, 60, 120])
    assert df["ee"].is_monotonic_increasing
    grid = an.sweep2d(f, "mean_size", [100, 200], "lipid_conc", [50, 100, 150])
    assert grid.shape == (3, 2) and grid[2, 1] > grid[0, 0]
    sens = an.local_sensitivity(f)
    by_var = sens.set_index("variable")
    assert by_var.loc["lipid_conc", "elasticity"] == pytest.approx(1.0, abs=1e-6)
    assert by_var.loc["bilayer_thickness", "span"] < 0.2 * by_var.loc["lipid_conc", "span"]


def test_monte_carlo_reproducible_and_centred():
    f = Formulation()
    a = an.monte_carlo(f, {"lipid_area": 0.0035, "mean_size": 3.0}, n=300, seed=1)
    b = an.monte_carlo(f, {"lipid_area": 0.0035, "mean_size": 3.0}, n=300, seed=1)
    assert a["ee"].equals(b["ee"])
    s = an.summarize_samples(a["ee"])
    assert s["p2.5"] < predict(f).ee < s["p97.5"]
    assert s["mean"] == pytest.approx(predict(f).ee, abs=0.5)


def test_batch_reports_bad_rows_instead_of_failing():
    import pandas as pd

    table = pd.DataFrame({"mean_size": [150, -1], "lipid_conc": [100, 100]})
    out = an.batch_predict(table, Formulation())
    assert np.isfinite(out.loc[0, "predicted_ee"])
    assert np.isnan(out.loc[1, "predicted_ee"]) and out.loc[1, "notes"].startswith("ERROR")


def test_interpretation_direction():
    assert "ABOVE" in an.interpret_deviation(30, 60)
    assert "BELOW" in an.interpret_deviation(30, 10)
    assert "agree" in an.interpret_deviation(32.13, 32.5, 1.5)


def test_payload_and_units():
    r = predict(Formulation())
    p = payload(r, drug_conc_mg_ml=1.0, drug_mw=287.2, lipid_mw=700.0)
    assert p["Encapsulated drug (mg)"] == pytest.approx(3.0 * r.ee / 100)
    assert p["Encapsulated drug (mg)"] + p["Free drug (mg)"] == pytest.approx(p["Total drug (mg)"])
    assert p["Drug molecules per vesicle (mean)"] > 0
    assert mg_per_ml_to_mM(79.0, 790.0) == pytest.approx(100.0)


def test_ideal_mixing_area():
    area = data.ideal_mixing_area([(6, 51.15), (3, 39.85), (2, 57.04)])
    assert area == pytest.approx(49.14, abs=0.01)


# ------------------------------------------------------------------ newer capabilities
def test_bimodal_limits_and_effect():
    f = Formulation(distribution="bimodal", mean_size2=400, size_sd2=60, fraction2=0.0)
    assert predict(f).ee == pytest.approx(32.13, abs=0.02)
    only_second = predict(f.with_(fraction2=1.0)).ee
    assert only_second == pytest.approx(predict(Formulation(mean_size=400, size_sd=60)).ee, rel=2e-3)
    mixed = predict(f.with_(fraction2=0.1)).ee
    assert 32.13 < mixed < only_second
    with pytest.raises(ValueError):
        predict(f.with_(fraction2=1.5))


def test_dilution_keeps_what_was_trapped_at_formation():
    formed = predict(Formulation(lipid_conc=66, volume=1))
    diluted = predict(Formulation(lipid_conc=6.6, volume=10, dilution_factor=10))
    assert diluted.ee == pytest.approx(formed.ee)
    assert diluted.internal_volume == pytest.approx(formed.internal_volume)
    assert diluted.vesicle_volume_fraction == pytest.approx(formed.vesicle_volume_fraction)
    assert predict(Formulation(lipid_conc=6.6, volume=10)).ee == pytest.approx(formed.ee / 10)
    with pytest.raises(ValueError):
        predict(Formulation(dilution_factor=0.5))


def test_packing_limit_is_consistent():
    from leepo.model import packing_limit

    f = Formulation()
    lim = packing_limit(f)
    at_limit = predict(f.with_(lipid_conc=lim["lipid_conc"]))
    assert at_limit.vesicle_volume_fraction == pytest.approx(0.64)
    assert at_limit.ee == pytest.approx(lim["ee"])
    assert lim["ee"] > predict(f).ee


def test_empty_vesicle_fraction():
    from leepo.model import empty_vesicle_fraction

    r = predict(Formulation(mean_size=80, size_sd=0, bilayer_thickness=5))
    v_nm3 = 4 / 3 * np.pi * 35.0**3
    conc, mw = 0.1, 150000.0  # dilute antibody
    lam = conc * 1e-3 / mw * 6.02214076e23 / 1e21 * v_nm3
    assert empty_vesicle_fraction(r, conc, mw) == pytest.approx(np.exp(-lam), rel=1e-9)
    assert empty_vesicle_fraction(r, 50.0, 300.0) < 1e-6


def test_calibrate_recovers_known_area():
    truth = Formulation(lipid_area=0.47)
    table = data.tenofovir_dataset().drop(columns=["lipid_area", "paper_prediction"])
    table["experimental_ee"] = an.batch_predict(table, truth)["predicted_ee"]
    cal = an.calibrate(table, Formulation(lipid_area=0.38), "lipid_area")
    assert cal.value == pytest.approx(0.47, abs=1e-4)
    assert cal.rmse_after < 1e-3 < cal.rmse_before


def test_compare_and_differences():
    a, b = Formulation(), Formulation(shape="oblate", aspect_ratio=2.0)
    df = an.compare({"sphere": a, "disc": b})
    assert list(df["scenario"]) == ["sphere", "disc"] and df.loc[0, "ee"] > df.loc[1, "ee"]
    assert set(an.differences(a, b)) == {"shape", "aspect_ratio"}
