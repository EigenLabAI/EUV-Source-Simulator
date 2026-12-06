"""Physics, contract and CLI tests of the source engine."""

from __future__ import annotations

import json
import math

import h5py
import numpy as np
import pytest

from euv_source.angular import Angular
from euv_source.common.contracts import SpectralSource
from euv_source.common.units import EV_K, to_si
from euv_source.plasma import Laser, NegativeEnergyError, Plasma, solve_pulse
from euv_source.pulse import Pulse
from euv_source.run import build, run
from euv_source.source import SourceEngine
from euv_source.spectrum import SpectralModel
from euv_source.target import Droplet, beam_fraction
from euv_source.train import DoseControl, Jitter, ResponseTable, simulate_train
from euv_source.validation import run as run_validation

SP = SpectralModel()


@pytest.fixture(scope="module")
def default_pulse():
    return solve_pulse(Laser(), Plasma(), SP)


@pytest.fixture(scope="module")
def table():
    return ResponseTable(
        Laser(), Plasma(), SP, scales=np.linspace(0.8, 1.2, 5), offsets=np.linspace(0, 25e-6, 5)
    )


# ---------------------------------------------------------------- building blocks
@pytest.mark.parametrize("kind", ["gaussian", "flat_top", "sech2"])
def test_pulse_profile_is_normalised(kind):
    p = Pulse(kind=kind, fwhm=10e-9, t_peak=50e-9, rise=2e-9)
    t = np.linspace(0, 120e-9, 200001)
    inside = 1 - p.tail_fraction(t[0], t[-1])
    assert np.trapezoid(p(t), t) == pytest.approx(inside, abs=1e-9)
    assert inside == pytest.approx(1, abs=1e-6)
    assert p.scalar(51e-9) == pytest.approx(float(p(np.array([51e-9]))[0]), rel=1e-12)


def test_pulse_rejects_bad_input():
    with pytest.raises(ValueError):
        Pulse(kind="square")
    with pytest.raises(ValueError):
        Pulse(fwhm=-1)
    with pytest.raises(ValueError):
        Pulse(kind="flat_top", fwhm=5e-9, rise=6e-9)


def test_droplet_mass():
    d = Droplet(radius=13.5e-6)
    assert d.mass == pytest.approx(4 / 3 * math.pi * 6990 * 13.5e-6**3)
    assert d.n_atoms == pytest.approx(d.mass / (118.710e-3 / 6.02214076e23))


def test_beam_fraction_limits():
    assert beam_fraction(1.0, 0.0, 100e-6) == pytest.approx(1.0)
    assert beam_fraction(1e-9, 0.0, 100e-6) == pytest.approx(0.0, abs=1e-9)
    # moving the target off axis can only lose light
    f = beam_fraction(80e-6, np.linspace(0, 100e-6, 11), 100e-6)
    assert np.all(np.diff(f) < 0)


def test_units_at_the_boundary():
    assert to_si("13.5 nm", "length") == pytest.approx(13.5e-9)
    assert to_si("50 kHz", "frequency") == pytest.approx(5e4)
    assert to_si("100 mJ", "energy") == pytest.approx(0.1)
    with pytest.raises(ValueError):
        to_si("3 ns", "length")


def test_spectrum_band_share_peaks_near_t_opt():
    T = np.linspace(5, 150, 300) * EV_K
    f = SP.band_fraction(T)
    t_best = T[np.argmax(f)] / EV_K
    assert 25 < t_best < 45
    assert np.all((f >= 0) & (f <= 1))


def test_spectral_model_rejects_window_without_band():
    with pytest.raises(ValueError):
        SpectralModel(lam_min=14e-9)


# ------------------------------------------------------------------ energy balance
def test_default_pulse_budget_closes(default_pulse):
    r = default_pulse
    e = r.energy
    assert r.residual < 1e-8 and r.residual_quadrature < 1e-6
    parts = e["unabsorbed"] + e["radiated"] + e["kinetic"] + e["internal_final"] + e["other"]
    assert parts + e["laser_outside_window"] == pytest.approx(e["laser_nominal"], rel=1e-6)
    assert 0 < r.ce < 1 and 0 < r.spectral_efficiency < 1
    assert np.all(r.U >= 0) and np.all(np.diff(r.R) >= 0)


def test_photon_count(default_pulse):
    n = default_pulse.energy["inband"] / (6.62607015e-34 * 299792458 / 13.5e-9)
    assert n > 1e14


def test_more_laser_energy_heats_more():
    t1 = solve_pulse(Laser(energy=0.05), Plasma(), SP, rtol=1e-6).peak_temperature_ev
    t2 = solve_pulse(Laser(energy=0.2), Plasma(), SP, rtol=1e-6).peak_temperature_ev
    assert t2 > t1


def test_offset_target_absorbs_less():
    a0 = solve_pulse(Laser(offset=0), Plasma(target_radius=60e-6), SP, rtol=1e-6)
    a1 = solve_pulse(Laser(offset=60e-6), Plasma(target_radius=60e-6), SP, rtol=1e-6)
    assert a1.energy["absorbed"] < a0.energy["absorbed"]


def test_invalid_plasma_parameters_are_rejected():
    for kw in (
        {"gamma": 1.0},
        {"emissivity": -0.1},
        {"radiation": "blackbody"},
        {"heated_mass": 0},
    ):
        with pytest.raises(ValueError):
            Plasma(**kw)
    with pytest.raises(ValueError):
        Laser(absorptivity=1.5)


def test_negative_energy_is_rejected(monkeypatch):
    import euv_source.plasma as plasma_mod

    real = plasma_mod._rhs

    def leaky(laser, plasma, spectral):
        f = real(laser, plasma, spectral)

        def g(t, y):
            d = f(t, y)
            d[0] -= 1e7  # an unphysical constant sink drives U below zero
            return d

        return g

    monkeypatch.setattr(plasma_mod, "_rhs", leaky)
    with pytest.raises(NegativeEnergyError):
        solve_pulse(Laser(), Plasma(), SP)


# ----------------------------------------------------------------------- angular
def test_angular_sampling_matches_density():
    ang = Angular(a=-0.4, b=0.3)
    mu = ang.sample_mu(100000, np.random.default_rng(1))
    assert mu.mean() == pytest.approx(ang.mean_mu(), abs=0.01)
    assert np.mean(mu < 0) == pytest.approx(ang.collector_fraction(), abs=0.005)


def test_angular_rejects_negative_density():
    with pytest.raises(ValueError):
        Angular(a=2.0)


# ------------------------------------------------------------------ pulse trains
def test_response_table_matches_direct_solve(table):
    assert table.check(3) < 5e-3
    assert table.max_residual < 1e-6


def test_dose_control_beats_open_loop_for_long_windows(table):
    j = Jitter(position=5e-6, energy=0.03)
    rng = lambda: np.random.default_rng(11)  # noqa: E731
    open_ = simulate_train(table, 5000, 50e3, j, DoseControl(0.0), rng())
    ctrl = simulate_train(table, 5000, 50e3, j, DoseControl(0.5), rng())
    assert ctrl.dose_error([100])[0] < 0.5 * open_.dose_error([100])[0]
    assert abs(ctrl.dose_bias(100, table.nominal_inband)) < 1e-3
    assert open_.clamped == 0


def test_engine_contract_and_export(table):
    eng = SourceEngine(table, Angular(a=-0.3), rep_rate=40e3)
    st = eng.initialize({"seed": 2})
    st = eng.advance(st, None, 5e-3)
    st = eng.advance(st, None, 5e-3)
    src, recs = eng.observe(st)
    assert isinstance(src, SpectralSource)
    src.validate()
    assert len(recs) == 400
    assert all(r.inband > 0 and r.residual < 1e-6 for r in recs)
    ck = eng.checkpoint(st)
    json.dumps({k: v for k, v in ck.items() if k != "rng_state"})
    assert ck["pulse_index"] == 400
    # the angular callable integrates to 1 over the sphere, as the collector expects
    th = np.linspace(0, np.pi, 20001)
    assert 2 * np.pi * np.trapezoid(src.angular(th) * np.sin(th), th) == pytest.approx(1, abs=1e-6)


# ------------------------------------------------------------------- run and CLI
def test_build_parses_units():
    m = build({"laser": {"energy": "50 mJ", "fwhm": "15 ns"}, "train": {"rep_rate": "40 kHz"}})
    assert m["laser"].energy == pytest.approx(0.05)
    assert m["laser"].pulse.fwhm == pytest.approx(15e-9)
    assert m["rep_rate"] == pytest.approx(4e4)


def test_run_writes_outputs(tmp_path):
    out = run({"train": {"n_pulses": 300, "windows": [1, 10, 100]}}, tmp_path, plots=False)
    man = json.loads((tmp_path / "manifest.json").read_text())
    assert man["engine"] == "source" and man["metrics"]["energy_residual"] < 1e-6
    for f in ("pulse.h5", "budget.csv", "train.csv", "dose.csv", "collector_input.h5"):
        assert (tmp_path / f).exists(), f
    with h5py.File(tmp_path / "collector_input.h5") as h:
        assert h["power"].attrs["units"] == "W/m"
        lam, p = h["wavelength"][()], h["power"][()]
        band = (lam >= 13.365e-9 - 1e-18) & (lam <= 13.635e-9 + 1e-18)
        assert np.trapezoid(p[band], lam[band]) == pytest.approx(
            out["metrics"]["inband_power_W_4pi"], rel=5e-3
        )
        assert h["ray_direction"].shape == (20000, 3)


def test_cli_run_and_validate(tmp_path, capsys):
    from euv_source.__main__ import main

    assert main(["run", "--out", str(tmp_path / "r"), "--pulses", "50", "--no-plots"]) == 0
    assert "wrote" in capsys.readouterr().out
    assert main(["validate", "--group", "pulse", "--group", "target"]) == 0


def test_validation_suite_passes():
    rows = run_validation()
    bad = [r["check"] for r in rows if not r["pass"]]
    assert not bad, bad
    assert len(rows) >= 30
