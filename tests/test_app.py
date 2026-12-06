"""Front-end tests with Streamlit's AppTest (runs the script headlessly)."""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")


@pytest.fixture
def at():
    a = AppTest.from_file(APP, default_timeout=300)
    a.run()
    assert not a.exception, a.exception
    return a


def _metric(at, label):
    for m in at.metric:
        if m.label == label:
            return m.value
    raise AssertionError(f"metric {label!r} not found; have {[m.label for m in at.metric]}")


def _num(s):
    return float(str(s).replace(",", "").replace("%", "").split()[0])


def test_default_page(at):
    assert not at.error
    assert [t.label for t in at.tabs][:3] == ["Overview", "Single pulse", "3-D view"]
    assert len(at.tabs) == 8
    ce = _num(_metric(at, "CE, collector hemisphere"))
    assert 0.5 < ce < 15  # percent
    assert _num(_metric(at, "Energy residual")) < 1e-6
    assert any("Pipeline." in m.value for m in at.markdown)


def test_more_energy_is_hotter(at):
    t0 = _num(_metric(at, "Peak temperature"))
    at.slider(key="energy").set_value(300).run()
    assert not at.exception, at.exception
    assert _num(_metric(at, "Peak temperature")) > t0


def test_offset_reduces_absorption(at):
    at.slider(key="radius").set_value(50).run()
    a0 = _num(_metric(at, "Absorbed"))
    at.slider(key="offset").set_value(80).run()
    assert not at.exception, at.exception
    assert _num(_metric(at, "Absorbed")) < a0


def test_linear_radiation_and_shapes(at):
    at.selectbox(key="radiation").set_value("linear")
    at.selectbox(key="kind").set_value("flat_top").run()
    assert not at.exception, at.exception
    assert _num(_metric(at, "Energy residual")) < 1e-6


def test_3d_view_follows_state(at):
    at.slider(key="t3d").set_value(10.0).run()
    r_early = _num(_metric(at, "Radius"))
    at.slider(key="t3d").set_value(100.0).run()
    assert not at.exception, at.exception
    assert _num(_metric(at, "Radius")) > r_early  # the plasma expands


def test_pulse_train_and_dose_control(at):
    at.select_slider(key="npulses").set_value(2000)
    at.button(key="run_train").click().run()
    assert not at.exception, at.exception
    t = next(d.value for d in at.dataframe if "N" in d.value.columns)
    cols = [c for c in t.columns if c.startswith("dose control")]
    assert cols
    n100 = t[t.N == 100].iloc[0]
    assert n100[cols[0]] < n100["open loop dose error"]
    assert _num(_metric(at, "Pulses outside the response table")) == 0


def test_collector_export(at):
    pb = _num(_metric(at, "In-band power, 4π"))
    share = _num(_metric(at, "Collector hemisphere share"))
    assert pb > 0 and share == pytest.approx(57.5, abs=0.05)  # a = -0.3 -> 1/2 + 0.3/4
    assert {b.label for b in at.get("download_button")} >= {
        "Download spectrum (CSV)",
        "Download sampled rays (CSV)",
    }


def test_validation_tab_runs_suite(at):
    at.button(key="run_validation").click().run()
    assert not at.exception, at.exception
    passed, total = (int(x) for x in str(_metric(at, "Checks passed")).split("/"))
    assert passed == total >= 30


def test_theory(at):
    assert any("What this model is not" in m.value for m in at.markdown)
