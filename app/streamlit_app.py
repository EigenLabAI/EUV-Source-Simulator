"""EUV Source Simulator: interactive front end.

Run with ``streamlit run app/streamlit_app.py``.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from euv_source import plotting as pl
from euv_source.angular import Angular
from euv_source.common.units import EUV_WAVELENGTH, EV_K, photon_energy
from euv_source.plasma import Laser, Plasma, solve_pulse
from euv_source.pulse import KINDS, Pulse
from euv_source.source import spectral_source
from euv_source.spectrum import SpectralModel
from euv_source.target import Droplet
from euv_source.train import DoseControl, Jitter, ResponseTable, simulate_train

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
IMAGES = ROOT / "docs" / "images"

st.set_page_config(page_title="EUV Source Simulator", page_icon="💡", layout="wide")


@st.cache_data(show_spinner=False)
def summary() -> dict:
    p = RESULTS / "summary.json"
    return json.loads(p.read_text()) if p.exists() else {}


# ---------------------------------------------------------------- model inputs
def sidebar() -> dict:
    sb = st.sidebar
    sb.header("Source model")
    sb.caption("Illustrative inputs, not a machine recipe.")
    sb.subheader("Laser")
    p = {
        "energy_mJ": sb.slider("Pulse energy [mJ]", 10, 500, 100, 5, key="energy"),
        "kind": sb.selectbox("Pulse shape", KINDS, key="kind"),
        "fwhm_ns": sb.slider("Pulse FWHM [ns]", 3, 100, 20, 1, key="fwhm"),
        "waist_um": sb.slider("Beam 1/e² radius at the target [µm]", 30, 300, 100, 5, key="waist"),
        "absorptivity": sb.slider(
            "Absorptivity of intercepted light", 0.3, 1.0, 0.8, 0.05, key="absorb"
        ),
        "offset_um": sb.slider(
            "Droplet offset from the beam axis [µm]", 0, 150, 0, 5, key="offset"
        ),
    }
    sb.subheader("Target and plasma")
    p |= {
        "droplet_um": sb.slider("Droplet radius [µm]", 5.0, 25.0, 13.5, 0.5, key="droplet"),
        "radius_um": sb.slider(
            "Target radius when the main pulse arrives [µm]",
            15,
            400,
            150,
            5,
            key="radius",
            help="After a pre-pulse has expanded the droplet.",
        ),
        "heated_fraction": sb.slider("Heated mass fraction", 0.05, 1.0, 0.3, 0.05, key="heated"),
        "c_eff": sb.slider("c_eff (energy per atom per k_B T)", 5.0, 60.0, 30.0, 1.0, key="ceff"),
        "gamma": sb.slider("Effective adiabatic index γ", 1.05, 1.67, 1.2, 0.01, key="gamma"),
        "radiation": sb.selectbox("Radiation loss", ["gray", "linear", "none"], key="radiation"),
        "emissivity": sb.number_input(
            "Gray emissivity ε", 0.0001, 1.0, 0.003, 0.0005, format="%.4f", key="eps"
        ),
        "tau_rad_ns": sb.slider("Linear radiation time τ_rad [ns]", 1, 200, 20, 1, key="taurad"),
        "expansion": sb.checkbox("Plasma expansion (p dV work)", True, key="expansion"),
    }
    sb.subheader("Spectrum and emission")
    p |= {
        "t_opt": sb.slider(
            "Temperature of best in-band emission T_opt [eV]", 15.0, 60.0, 35.0, 0.5, key="topt"
        ),
        "f_max": sb.slider("Peak UTA share of the radiation", 0.1, 1.0, 0.6, 0.05, key="fmax"),
        "anisotropy": sb.slider(
            "Angular anisotropy a  (w ∝ 1 + a cos θ)",
            -0.9,
            0.9,
            -0.3,
            0.05,
            key="aniso",
            help="a < 0: brighter towards the collector (−z, back along the laser).",
        ),
    }
    return p


def models(p: dict):
    pulse = Pulse(
        kind=p["kind"],
        fwhm=p["fwhm_ns"] * 1e-9,
        t_peak=3 * p["fwhm_ns"] * 1e-9 + 5e-9,
        rise=0.15 * p["fwhm_ns"] * 1e-9,
    )
    laser = Laser(
        energy=p["energy_mJ"] * 1e-3,
        pulse=pulse,
        waist=p["waist_um"] * 1e-6,
        absorptivity=p["absorptivity"],
        offset=p["offset_um"] * 1e-6,
    )
    droplet = Droplet(radius=p["droplet_um"] * 1e-6)
    plasma = Plasma(
        target_radius=p["radius_um"] * 1e-6,
        heated_mass=p["heated_fraction"] * droplet.mass,
        c_eff=p["c_eff"],
        gamma=p["gamma"],
        radiation=p["radiation"],
        emissivity=p["emissivity"],
        tau_rad=p["tau_rad_ns"] * 1e-9,
        expansion=p["expansion"],
    )
    spectral = _spectral(p["t_opt"], p["f_max"])
    return laser, plasma, spectral, droplet, Angular(a=p["anisotropy"])


@st.cache_resource(show_spinner=False)
def _spectral(t_opt: float, f_max: float) -> SpectralModel:
    s = SpectralModel(t_opt_ev=t_opt, f_max=f_max)
    s.band_fraction_fast(1e5)  # build the in-band table once
    return s


@st.cache_resource(show_spinner="Solving the energy balance…", max_entries=16)
def pulse_result(key: str, _laser, _plasma, _spectral):
    return solve_pulse(
        _laser, _plasma, _spectral, t_end=_laser.pulse.t_peak + 6 * _laser.pulse.fwhm
    )


@st.cache_resource(show_spinner="Building the pulse-response table…", max_entries=4)
def response_table(key: str, _laser, _plasma, _spectral, smax: float, dmax: float):
    return ResponseTable(
        _laser,
        _plasma,
        _spectral,
        scales=np.linspace(1 - smax, 1 + smax, 5),
        offsets=np.linspace(0, dmax, 5),
        rtol=1e-6,
    )


def metrics_row(res, ang: Angular) -> None:
    e = res.energy
    c = st.columns(6)
    c[0].metric("CE, collector hemisphere", f"{res.ce * ang.collector_fraction():.2%}")
    c[1].metric("CE, 4π", f"{res.ce:.2%}")
    c[2].metric("Peak temperature", f"{res.peak_temperature_ev:.1f} eV")
    c[3].metric("Absorbed", f"{e['absorbed'] / e['laser_nominal']:.1%}")
    c[4].metric("In-band photons", f"{e['inband'] / photon_energy(EUV_WAVELENGTH):.2e}")
    c[5].metric("Energy residual", f"{res.residual:.1e}")


def fig_show(fig) -> None:
    st.pyplot(fig, clear_figure=True)
    import matplotlib.pyplot as plt

    plt.close(fig)


# ------------------------------------------------------------------- page body
p = sidebar()
laser, plasma, spectral, droplet, ang = models(p)
key = json.dumps(p, sort_keys=True)
res = pulse_result(key, laser, plasma, spectral)

st.title("EUV Source Simulator")
st.caption(
    "Tin-droplet laser-produced plasma: laser absorption, a lumped energy balance, a "
    "prescribed tin emission spectrum, in-band conversion efficiency, angular emission, "
    "pulse trains and dose control. A reduced educational model: absolute conversion "
    "efficiency is not validated against measurements."
)
tabs = st.tabs(
    [
        "Overview",
        "Single pulse",
        "3-D view",
        "Pulse train & dose",
        "Collector export",
        "Validation",
        "Studies",
        "Theory",
    ]
)

with tabs[0]:
    s = summary()
    demo = s.get("demo", {})
    val = s.get("validation", {})
    st.subheader("Default illustrative source (from the committed studies)")
    if demo:
        c = st.columns(4)
        c[0].metric("CE into the collector hemisphere", f"{demo['ce_2pi_collector']:.2%}")
        c[1].metric("Peak plasma temperature", f"{demo['peak_temperature_eV']:.1f} eV")
        c[2].metric("In-band power, 4π at 50 kHz", f"{demo['inband_power_W_4pi']:.0f} W")
        c[3].metric("Validation checks", f"{val.get('passed', '–')}/{val.get('total', '–')}")
    else:
        st.info("Run `make studies` to produce the committed results.")
    if (IMAGES / "budget.png").exists():
        st.image(str(IMAGES / "budget.png"), caption="Where the laser pulse energy goes")
    st.markdown(
        """
**Pipeline.** Laser pulse `E_L f(t)` → beam fraction on the target `F(R, d)` →
absorbed power → internal energy `U = C_eff T` → losses: radiation (gray or linear),
expansion work `p dV` (ion kinetic energy), other → in-band share of the radiation
from the prescribed spectrum `S(λ, T)` → conversion efficiency, spectrum and angular
emission → pulse trains with jitter and dose control → `SpectralSource` for a collector.
"""
    )

with tabs[1]:
    st.subheader("One pulse, solved live")
    metrics_row(res, ang)
    fig_show(pl.pulse_timeseries(res))
    fig_show(pl.budget_bar(res))
    c1, c2 = st.columns(2)
    with c1:
        fig_show(pl.spectrum_plot(res, spectral))
    with c2:
        parts = pl.budget_parts(res)
        st.dataframe(
            pd.DataFrame(
                {
                    "channel": list(parts),
                    "energy [mJ]": [v * 1e3 for v in parts.values()],
                    "share": [v / res.energy["laser_nominal"] for v in parts.values()],
                }
            ),
            hide_index=True,
            key="budget_table",
        )

with tabs[2]:
    st.subheader("3-D view driven by the solved plasma state")
    st.caption(
        "Plasma sphere radius R(t) and colour T(t) come from the energy balance; the grey "
        "wireframe is the original droplet; the red cylinder is the laser beam (1/e² radius) "
        "travelling +z; blue rays are sampled emission directions towards the collector."
    )
    t_ns = st.slider(
        "Time [ns]",
        float(res.t[0] * 1e9),
        float(res.t[-1] * 1e9),
        float(res.t[int(np.argmax(res.T))] * 1e9),
        0.5,
        key="t3d",
    )
    i = int(np.clip(np.searchsorted(res.t, t_ns * 1e-9), 0, len(res.t) - 1))
    rays = ang.sample(400, np.random.default_rng(0))
    c1, c2 = st.columns([3, 2])
    with c1:
        fig_show(
            pl.scene3d(res, i, rays, droplet.radius, extent=float(res.R[i]) * 1.6 + 2 * laser.waist)
        )
    with c2:
        stt = res.state(i)
        st.metric("Radius", f"{stt.radius * 1e6:.0f} µm")
        st.metric("Temperature", f"{stt.temperature / EV_K:.1f} eV")
        st.metric("Expansion velocity", f"{stt.velocity / 1e3:.1f} km/s")
        st.metric("Internal energy", f"{stt.internal_energy * 1e3:.2f} mJ")

with tabs[3]:
    st.subheader("Pulse train: targeting and energy jitter, dose control")
    c = st.columns(5)
    sig_pos = c[0].slider(
        "Droplet placement error, rms per axis [µm]", 0.0, 20.0, 5.0, 0.5, key="sigpos"
    )
    sig_e = c[1].slider("Laser energy error, rms [%]", 0.0, 8.0, 3.0, 0.5, key="sige")
    gain = c[2].slider("Dose-control gain g (0 = open loop)", 0.0, 1.5, 0.5, 0.05, key="gain")
    n_pulses = c[3].select_slider("Pulses", [1000, 2000, 5000, 10000, 20000], 5000, key="npulses")
    rep = c[4].slider("Repetition rate [kHz]", 10, 100, 50, 5, key="rep")
    if st.button("Simulate pulse train", key="run_train", type="primary"):
        smax = max(0.15, 4 * sig_e / 100 + 0.05) * (1.4 if gain else 1.0)
        dmax = max(5e-6, 4.5 * sig_pos * 1e-6)
        tab = response_table(key + f"{smax:.3f}{dmax:.3e}", laser, plasma, spectral, smax, dmax)
        j = Jitter(sig_pos * 1e-6, sig_e / 100, 2e-9)
        windows = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
        trains = {
            "open loop": simulate_train(
                tab, n_pulses, rep * 1e3, j, DoseControl(0.0), np.random.default_rng(1)
            )
        }
        if gain:
            trains[f"dose control g = {gain:g}"] = simulate_train(
                tab, n_pulses, rep * 1e3, j, DoseControl(gain), np.random.default_rng(1)
            )
        st.session_state["train"] = (trains, windows, tab.nominal_inband, rep)
    if "train" in st.session_state:
        trains, windows, ref, rep_k = st.session_state["train"]
        fig_show(pl.train_plot(trains, windows, ref))
        rows = {"N": windows}
        for name, tr in trains.items():
            rows[f"{name} dose error"] = tr.dose_error(windows)
        st.dataframe(pd.DataFrame(rows), hide_index=True, key="dose_table")
        ol = trains["open loop"]
        cc = st.columns(3)
        cc[0].metric(
            "Pulse-to-pulse in-band spread", f"{np.std(ol.inband) / np.mean(ol.inband):.2%}"
        )
        cc[1].metric("Mean in-band power, 4π", f"{np.mean(ol.inband) * rep_k * 1e3:.0f} W")
        cc[2].metric(
            "Pulses outside the response table", f"{sum(t.clamped for t in trains.values())}"
        )
    else:
        st.info("Set the jitter and press **Simulate pulse train**.")

with tabs[4]:
    st.subheader("Export to a collector engine")
    st.caption(
        "`SpectralSource`: time-averaged spectral power P_λ = f_rep E_λ [W/m] emitted into 4π, "
        "and the angular weight w(θ) normalised over the sphere (θ from the laser axis)."
    )
    rep_hz = (
        st.slider("Repetition rate for the export [kHz]", 10, 100, 50, 5, key="rep_export") * 1e3
    )
    src = spectral_source(res.wavelength, res.spectrum, rep_hz, ang, flags=["single nominal pulse"])
    n_rays = st.select_slider("Sampled rays", [1000, 5000, 20000, 50000], 5000, key="nrays")
    rays = ang.sample(n_rays, np.random.default_rng(3))
    c1, c2 = st.columns(2)
    with c1:
        fig_show(pl.angular_plot(ang, rays))
    with c2:
        pb = src.band_power(*spectral.band)
        st.metric("In-band power, 4π", f"{pb:.1f} W")
        st.metric(
            "In-band power towards the collector hemisphere",
            f"{pb * ang.collector_fraction():.1f} W",
        )
        st.metric("Collector hemisphere share", f"{ang.collector_fraction():.1%}")
    buf = io.StringIO()
    pd.DataFrame({"wavelength_m": src.wavelength, "power_W_per_m": src.power}).to_csv(
        buf, index=False
    )
    st.download_button(
        "Download spectrum (CSV)", buf.getvalue(), "source_spectrum.csv", key="dl_spec"
    )
    buf2 = io.StringIO()
    pd.DataFrame(rays, columns=["dx", "dy", "dz"]).assign(power_W=pb / n_rays).to_csv(
        buf2, index=False
    )
    st.download_button(
        "Download sampled rays (CSV)", buf2.getvalue(), "source_rays.csv", key="dl_rays"
    )

with tabs[5]:
    st.subheader("Validation suite")
    p_val = RESULTS / "validation.csv"
    if st.button("Re-run the validation suite (about 10 s)", key="run_validation"):
        from euv_source.validation import run as run_validation

        st.session_state["validation"] = pd.DataFrame(run_validation())
    df = st.session_state.get("validation")
    if df is None and p_val.exists():
        df = pd.read_csv(p_val)
    if df is not None:
        n_ok = int(df["pass"].sum())
        st.metric("Checks passed", f"{n_ok}/{len(df)}")
        st.dataframe(
            df[["group", "check", "value", "kind", "limit", "pass"]],
            hide_index=True,
            key="val_table",
        )

with tabs[6]:
    st.subheader("Studies (from `make studies`)")
    figs = [
        ("energy_scan.png", "Conversion efficiency and temperature vs laser pulse energy"),
        ("target_spot_map.png", "Target radius × laser spot size"),
        ("duration_scan.png", "Pulse duration and shape"),
        ("dose_stability.png", "Dose stability, open loop vs dose control"),
        ("jitter_sensitivity.png", "Sensitivity to droplet placement"),
        ("uncertainty.png", "Uncertainty of CE from the model inputs"),
    ]
    for f, cap in figs:
        if (IMAGES / f).exists():
            st.image(str(IMAGES / f), caption=cap)
    csvs = sorted(RESULTS.glob("*.csv"))
    if csvs:
        pick = st.selectbox("Result table", [c.name for c in csvs], key="csv_pick")
        tbl = pd.read_csv(RESULTS / pick)
        st.dataframe(tbl, hide_index=True, key="csv_table")
        st.download_button(f"Download {pick}", tbl.to_csv(index=False), pick, key="dl_csv")

with tabs[7]:
    st.markdown((ROOT / "app" / "theory.md").read_text())
