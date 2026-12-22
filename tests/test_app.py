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
