"""Smoke test of the graphical interface, driven headlessly."""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = str(Path(__file__).resolve().parents[1] / "src" / "leepo" / "app.py")


def problems(at):
    return [e.value for e in at.exception] + [e.value for e in at.error]


def widget(collection, key):
    return next(w for w in collection if w.key == key)


def click(at, label):
    next(b for b in at.button if b.label == label).click()
    at.run()
    assert not problems(at), label


@pytest.fixture(scope="module")
def app():
    at = AppTest.from_file(APP, default_timeout=120).run()
    assert not problems(at)
    return at


def test_default_prediction_is_the_paper_example(app):
    assert app.metric[0].value == "32.13 %"


def test_every_analysis_runs(app):
    for label in ("Draw map", "Run screening", "Solve", "Run"):
        click(app, label)
    values = {m.label: m.value for m in app.metric}
    assert values["Combinations"] == "256"
    assert values["R²"] in ("0.9531", "0.934")  # screening / validation, whichever is listed last
    assert values["Predicted EE"] == "50.000 %"


def test_shape_and_options_change_the_result(app):
    widget(app.selectbox, "f_shape").set_value("prolate")
    app.run()
    widget(app.number_input, "f_aspect_ratio").set_value(2.5)
    app.run()
    assert not problems(app)
    ellipsoid = float(app.metric[0].value.split()[0])
    assert ellipsoid < 32.13
    # the aspect ratio survives hiding and re-showing the control
    widget(app.selectbox, "f_shape").set_value("sphere")
    app.run()
    assert app.metric[0].value == "32.13 %"
    widget(app.selectbox, "f_shape").set_value("prolate")
    app.run()
    assert widget(app.number_input, "f_aspect_ratio").value == 2.5
    widget(app.selectbox, "f_shape").set_value("sphere")
    app.run()


def test_custom_histogram_and_bad_input_messages(app):
    widget(app.selectbox, "f_distribution").set_value("custom")
    app.run()
    assert any("at least two" in p for p in problems(app))
    widget(app.text_area, "ui_custom_text").set_value("size, freq\n80, 0\n120, 5\n160, 9\n220, 3\n320, 0")
    app.run()
    assert not problems(app)
    assert app.metric[0].label == "Encapsulation efficiency"
    widget(app.selectbox, "f_distribution").set_value("lognormal-xu")
    app.run()
    assert not problems(app)


def test_scenarios_library_and_new_inputs(app):
    click(app, "Load example")
    click(app, "Add current formulation")
    widget(app.number_input, "f_dilution_factor").set_value(2.0)
    app.run()
    assert not problems(app)
    assert app.metric[0].value == "64.27 %"          # formed at twice the concentration
    click(app, "Add current formulation")
    assert len(app.session_state["ui_scenarios"]) == 2
    widget(app.number_input, "f_dilution_factor").set_value(1.0)
    app.run()

    click(app, "Use this area")                       # composition builder: POPC/cholesterol 70:30
    assert widget(app.number_input, "f_lipid_area").value == pytest.approx(0.5435, abs=1e-4)
    click(app, "Use this thickness")
    click(app, "Set radius and MW")
    click(app, "Set outer layer")
    click(app, "Fit")                                 # calibration on the built-in data set

    widget(app.selectbox, "f_distribution").set_value("bimodal")
    app.run()
    assert not problems(app)
    click(app, "Load example")
    assert app.metric[0].value == "32.13 %"
