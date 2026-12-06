"""Every README table and figure of the source engine.

    python experiments/source_studies.py --workers 6

Writes ``results/*.csv``, ``results/summary.json`` and ``docs/images/*.png``.
All inputs are the illustrative defaults of ``euv_source.run.DEFAULT`` unless a
study varies them; nothing here is a machine recipe.
"""

from __future__ import annotations

import argparse
import json
import shutil
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import qmc, spearmanr

from euv_source import plotting as pl
from euv_source.plasma import solve_pulse
from euv_source.pulse import Pulse
from euv_source.run import build, run
from euv_source.spectrum import SpectralModel
from euv_source.train import DoseControl, Jitter, ResponseTable, simulate_train
from euv_source.validation import run as run_validation

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
IMG = ROOT / "docs" / "images"
M = build({})
LASER, PLASMA, SPECTRAL, ANG = M["laser"], M["plasma"], M["spectral"], M["angular"]
F2PI = ANG.collector_fraction()


def _solve(job):
    laser, plasma, spectral, extra = job
    r = solve_pulse(laser, plasma, spectral, rtol=1e-8)
    e = r.energy
    el = e["laser_nominal"]
    return {
        **extra,
        "ce_2pi": r.ce * F2PI,
        "ce_4pi": r.ce,
        "absorption": e["absorbed"] / el,
        "radiated_share": e["radiated"] / el,
        "kinetic_share": e["kinetic"] / el,
        "spectral_efficiency": r.spectral_efficiency,
        "peak_T_eV": r.peak_temperature_ev,
        "residual": r.residual,
    }


def pmap(jobs, workers):
    if workers > 1:
        with ProcessPoolExecutor(workers) as ex:
            return list(ex.map(_solve, jobs, chunksize=2))
    return [_solve(j) for j in jobs]


def _plain_log_ticks(ax, xt, yt) -> None:
    from matplotlib.ticker import FixedLocator, NullLocator

    for axis, ticks in ((ax.xaxis, xt), (ax.yaxis, yt)):
        if ticks is None:
            continue
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_minor_locator(NullLocator())
        axis.set_ticklabels([f"{t:g}" for t in ticks])


# ------------------------------------------------------------------ studies
def study_demo() -> dict:
    out = ROOT / "runs" / "studies_demo"
    res = run({"train": {"n_pulses": 20000}}, out, plots=True)
    for f in ("pulse", "budget", "spectrum", "angular", "scene3d", "train"):
        shutil.copy(out / f"{f}.png", IMG / f"{f}.png")
    pd.read_csv(out / "budget.csv").to_csv(RES / "budget.csv", index=False)
    pd.read_csv(out / "dose.csv").to_csv(RES / "dose_default.csv", index=False)
    r = res["pulse"]
    # 3-D view at three instants
    fig = plt.figure(figsize=(15, 5))
    idx = [int(np.searchsorted(r.t, t)) for t in (30e-9, float(r.t[np.argmax(r.T)]), 70e-9)]
    ext = float(r.R[idx[-1]]) * 1.15
    for sub, i in zip(fig.subfigures(1, 3), idx, strict=True):
        pl.scene3d(r, i, res["rays"], M["droplet"].radius, fig=sub, extent=ext)
    pl.save(fig, IMG / "scene3d_sequence.png", dpi=110)
    return {k: v for k, v in res["metrics"].items()}


def study_energy(workers) -> pd.DataFrame:
    energies = np.geomspace(0.01, 10.0, 31)
    jobs = [(replace(LASER, energy=e), PLASMA, SPECTRAL, {"laser_energy_J": e}) for e in energies]
    df = pd.DataFrame(pmap(jobs, workers))
    p = LASER.pulse
    df["peak_intensity_W_cm2"] = (
        df.laser_energy_J * float(p(np.array([p.t_peak]))[0]) * 2 / (np.pi * LASER.waist**2) / 1e4
    )
    df.to_csv(RES / "energy_scan.csv", index=False)
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
    ax = axs[0]
    ax.semilogx(df.laser_energy_J * 1e3, df.ce_2pi * 100, "o-", color=pl.SERIES[6], lw=2, ms=4)
    i = int(df.ce_2pi.idxmax())
    ax.annotate(
        f"max {df.ce_2pi[i]:.1%} at {df.laser_energy_J[i] * 1e3:.0f} mJ",
        (df.laser_energy_J[i] * 1e3, df.ce_2pi[i] * 100),
        xytext=(-60, -32),
        textcoords="offset points",
        fontsize=9,
        color=pl.TEXT2,
    )
    _plain_log_ticks(ax, [10, 30, 100, 300, 1000, 3000, 10000], None)
    ax.set_xlabel("laser pulse energy [mJ]")
    ax.set_ylabel("CE into the collector hemisphere [%]")
    ax.set_title("Conversion efficiency", loc="left")
    ax = axs[1]
    ax.semilogx(df.laser_energy_J * 1e3, df.peak_T_eV, "o-", color=pl.CHANNEL["rad"], lw=2, ms=4)
    ax.axhline(SPECTRAL.t_opt_ev, color=pl.TEXT2, ls=":", lw=1.5)
    ax.text(
        df.laser_energy_J.iloc[0] * 1e3,
        SPECTRAL.t_opt_ev + 1,
        "T_opt of the spectrum",
        fontsize=8,
        color=pl.TEXT2,
    )
    _plain_log_ticks(ax, [10, 30, 100, 300, 1000, 3000, 10000], None)
    ax.set_xlabel("laser pulse energy [mJ]")
    ax.set_ylabel("peak temperature [eV]")
    ax.set_title("Plasma temperature", loc="left")
    fig.tight_layout()
    pl.save(fig, IMG / "energy_scan.png")
    return df


def study_target(workers) -> pd.DataFrame:
    radii = np.array([20, 25, 30, 40, 50, 60, 80, 100, 120, 150, 180, 220, 260, 320, 400]) * 1e-6
    waists = np.array([40, 50, 60, 70, 80, 100, 120, 150, 180, 220, 260, 300]) * 1e-6
    jobs = [
        (
            replace(LASER, waist=w),
            replace(PLASMA, target_radius=R),
            SPECTRAL,
            {"radius_m": R, "waist_m": w},
        )
        for R in radii
        for w in waists
    ]
    df = pd.DataFrame(pmap(jobs, workers))
    df.to_csv(RES / "target_spot_map.csv", index=False)
    Z = df.pivot(index="radius_m", columns="waist_m", values="ce_2pi").to_numpy() * 100
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.2))
    ax = axs[0]
    pc = ax.pcolormesh(waists * 1e6, radii * 1e6, Z, cmap=pl.HEAT, shading="gouraud")
    cs = ax.contour(waists * 1e6, radii * 1e6, Z, levels=6, colors="white", linewidths=0.8)
    ax.clabel(cs, fmt="%.1f", fontsize=7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    _plain_log_ticks(ax, [50, 100, 200, 300], [20, 50, 100, 200, 400])
    ax.grid(False)
    ax.set_xlabel("laser 1/e² radius w [µm]")
    ax.set_ylabel("target radius R [µm]")
    ax.set_title("CE (collector hemisphere) [%]", loc="left")
    fig.colorbar(pc, ax=ax)
    ax = axs[1]
    w0 = waists[np.argmin(np.abs(waists - LASER.waist))]
    s = df[np.isclose(df.waist_m, w0)]
    for k, (col, lab) in enumerate(
        [
            ("absorption", "absorbed"),
            ("radiated_share", "radiated"),
            ("kinetic_share", "ion kinetic"),
        ]
    ):
        ax.semilogx(s.radius_m * 1e6, s[col], "o-", ms=3, lw=2, color=pl.SERIES[k], label=lab)
    ax.semilogx(
        s.radius_m * 1e6, s.ce_2pi * 10, "o-", ms=3, lw=2, color=pl.SERIES[6], label="CE × 10"
    )
    _plain_log_ticks(ax, [20, 50, 100, 200, 400], None)
    ax.set_xlabel("target radius R [µm]")
    ax.set_ylabel("share of laser energy")
    ax.set_title(f"Cut at w = {w0 * 1e6:.0f} µm", loc="left")
    ax.legend(fontsize=8)
    fig.tight_layout()
    pl.save(fig, IMG / "target_spot_map.png")
    return df


def study_duration(workers) -> pd.DataFrame:
    durations = np.geomspace(3e-9, 120e-9, 14)
    jobs = []
    for kind in ("gaussian", "flat_top", "sech2"):
        for d in durations:
            p = Pulse(kind=kind, fwhm=d, t_peak=4 * d + 5e-9, rise=min(0.15 * d, d))
            jobs.append((replace(LASER, pulse=p), PLASMA, SPECTRAL, {"shape": kind, "fwhm_s": d}))
    df = pd.DataFrame(pmap(jobs, workers))
    df.to_csv(RES / "duration_scan.csv", index=False)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for k, kind in enumerate(("gaussian", "flat_top", "sech2")):
        s = df[df["shape"] == kind]
        ax.semilogx(
            s.fwhm_s * 1e9, s.ce_2pi * 100, "o-", ms=4, lw=2, color=pl.SERIES[k], label=kind
        )
    _plain_log_ticks(ax, [3, 10, 30, 100], None)
    ax.set_xlabel("pulse FWHM [ns]")
    ax.set_ylabel("CE (collector hemisphere) [%]")
    ax.set_title(f"Pulse duration at {LASER.energy * 1e3:.0f} mJ", loc="left")
    ax.legend()
    fig.tight_layout()
    pl.save(fig, IMG / "duration_scan.png")
    return df


def study_dose(workers) -> dict:
    j = Jitter(position=5e-6, energy=0.03, timing=2e-9)
    table = ResponseTable(
        LASER,
        PLASMA,
        SPECTRAL,
        scales=np.linspace(0.7, 1.3, 9),
        offsets=np.linspace(0, 35e-6, 8),
        workers=workers,
    )
    windows = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
    trains = {}
    rows = []
    for g in (0.0, 0.25, 0.5, 1.0):
        name = "open loop" if g == 0 else f"dose control g = {g:g}"
        tr = simulate_train(table, 50000, 50e3, j, DoseControl(g), np.random.default_rng(42))
        trains[name] = tr
        err = tr.dose_error(windows)
        for w, e in zip(windows, err, strict=True):
            rows.append({"mode": name, "gain": g, "N": w, "dose_error": e, "clamped": tr.clamped})
    df = pd.DataFrame(rows)
    df.to_csv(RES / "dose_stability.csv", index=False)
    show = {k: trains[k] for k in ("open loop", "dose control g = 0.5")}
    pl.save(pl.train_plot(show, windows, table.nominal_inband), IMG / "dose_stability.png")

    # which error dominates: in-band spread vs each jitter source and target/spot ratio
    rows = []
    for ratio in (0.5, 1.0, 1.5):
        pls = replace(PLASMA, target_radius=ratio * LASER.waist)
        tab = ResponseTable(
            LASER,
            pls,
            SPECTRAL,
            scales=np.linspace(0.85, 1.15, 5),
            offsets=np.linspace(0, 80e-6, 9),
            workers=workers,
        )
        for sig in (0.0, 2e-6, 5e-6, 10e-6, 15e-6):
            for es in (0.0, 0.02):
                tr = simulate_train(
                    tab,
                    20000,
                    50e3,
                    Jitter(sig, es, 0.0),
                    DoseControl(0.0),
                    np.random.default_rng(1),
                )
                rows.append(
                    {
                        "R_over_w": ratio,
                        "position_sigma_m": sig,
                        "energy_sigma": es,
                        "inband_sigma_rel": float(np.std(tr.inband) / np.mean(tr.inband)),
                        "mean_loss_rel": float(1 - np.mean(tr.inband) / tab.nominal_inband),
                    }
                )
    sens = pd.DataFrame(rows)
    sens.to_csv(RES / "jitter_sensitivity.csv", index=False)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for k, ratio in enumerate((0.5, 1.0, 1.5)):
        s = sens[(sens.R_over_w == ratio) & (sens.energy_sigma == 0)]
        ax.plot(
            s.position_sigma_m * 1e6,
            s.inband_sigma_rel * 100,
            "o-",
            lw=2,
            ms=4,
            color=pl.SERIES[k],
            label=f"R / w = {ratio:g}",
        )
    ax.set_xlabel("droplet placement error, rms per axis [µm]")
    ax.set_ylabel("in-band pulse energy spread [%]")
    ax.set_title(f"Targeting sensitivity (w = {LASER.waist * 1e6:.0f} µm)", loc="left")
    ax.legend()
    fig.tight_layout()
    pl.save(fig, IMG / "jitter_sensitivity.png")
    return {"table_interp_error": table.check(8), "table_max_residual": table.max_residual}


def study_convergence() -> pd.DataFrame:
    ref = solve_pulse(LASER, PLASMA, SPECTRAL, rtol=1e-12, max_step=LASER.pulse.fwhm / 200).ce
    rows = []
    for rtol in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10):
        t0 = time.perf_counter()
        r = solve_pulse(LASER, PLASMA, SPECTRAL, rtol=rtol)
        rows.append(
            {
                "study": "rtol",
                "value": rtol,
                "ce_rel_error": abs(r.ce / ref - 1),
                "residual": r.residual,
                "seconds": time.perf_counter() - t0,
            }
        )
    for div in (5, 10, 20, 40, 80):
        r = solve_pulse(LASER, PLASMA, SPECTRAL, rtol=1e-10, max_step=LASER.pulse.fwhm / div)
        rows.append(
            {
                "study": "max_step = FWHM /",
                "value": div,
                "ce_rel_error": abs(r.ce / ref - 1),
                "residual": r.residual,
            }
        )
    for n in (501, 1001, 2001, 4001):
        sp = SpectralModel(n=n)
        r = solve_pulse(LASER, PLASMA, sp, rtol=1e-10)
        rows.append({"study": "spectral grid n", "value": n, "ce": r.ce})
    df = pd.DataFrame(rows)
    g = df[df.study == "spectral grid n"]
    df.loc[g.index, "ce_rel_error"] = (g.ce / g.ce.iloc[-1] - 1).abs()
    for t in (180e-9, 260e-9, 400e-9):
        r = solve_pulse(LASER, PLASMA, SPECTRAL, rtol=1e-10, t_end=t)
        rows2 = {
            "study": "t_end [ns]",
            "value": t * 1e9,
            "ce": r.ce,
            "ce_rel_error": abs(r.ce / ref - 1),
        }
        df = pd.concat([df, pd.DataFrame([rows2])], ignore_index=True)
    df.to_csv(RES / "convergence.csv", index=False)
    return df


PARAMS = [
    ("c_eff", 20.0, 40.0, False),
    ("gamma", 1.1, 1.4, False),
    ("emissivity", 0.001, 0.01, True),
    ("f_max", 0.4, 0.8, False),
    ("t_opt_ev", 30.0, 40.0, False),
    ("log_width", 0.25, 0.45, False),
    ("absorptivity", 0.6, 0.95, False),
    ("heated_fraction", 0.15, 0.5, False),
]


def study_uncertainty(workers, n=256) -> dict:
    u = qmc.LatinHypercube(d=len(PARAMS), seed=7).random(n)
    jobs = []
    for row in u:
        v = {}
        for (name, lo, hi, log), x in zip(PARAMS, row, strict=True):
            v[name] = float(np.exp(np.log(lo) + x * np.log(hi / lo))) if log else lo + x * (hi - lo)
        pls = replace(
            PLASMA,
            c_eff=v["c_eff"],
            gamma=v["gamma"],
            emissivity=v["emissivity"],
            heated_mass=v["heated_fraction"] * M["droplet"].mass,
        )
        sp = replace(SPECTRAL, f_max=v["f_max"], t_opt_ev=v["t_opt_ev"], log_width=v["log_width"])
        jobs.append((replace(LASER, absorptivity=v["absorptivity"]), pls, sp, v))
    df = pd.DataFrame(pmap(jobs, workers))
    df.to_csv(RES / "uncertainty.csv", index=False)
    src = {name: float(spearmanr(df[name], df.ce_2pi).statistic) for name, *_ in PARAMS}
    q = np.percentile(df.ce_2pi, [5, 50, 95])
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
    axs[0].hist(df.ce_2pi * 100, bins=30, color=pl.SERIES[6], edgecolor="white", linewidth=1.5)
    for v, lab in zip(q, ("5 %", "median", "95 %"), strict=True):
        axs[0].axvline(v * 100, color=pl.TEXT2, ls=":", lw=1.5)
        axs[0].text(v * 100, axs[0].get_ylim()[1] * 0.92, f" {lab}", fontsize=8, color=pl.TEXT2)
    axs[0].set_xlabel("CE (collector hemisphere) [%]")
    axs[0].set_ylabel("samples")
    axs[0].set_title(f"{n} Latin-hypercube samples of 8 model inputs", loc="left")
    names = sorted(src, key=lambda k: abs(src[k]))
    vals = [src[k] for k in names]
    axs[1].barh(
        names,
        vals,
        color=[pl.SERIES[0] if x > 0 else pl.SERIES[1] for x in vals],
        edgecolor="white",
        linewidth=2,
    )
    axs[1].axvline(0, color="#bdbdbd", lw=1)
    axs[1].set_xlabel("Spearman rank correlation with CE")
    axs[1].set_title("Which inputs matter", loc="left")
    fig.tight_layout()
    pl.save(fig, IMG / "uncertainty.png")
    return {
        "ce_2pi_p5": q[0],
        "ce_2pi_median": q[1],
        "ce_2pi_p95": q[2],
        "spearman": src,
        "peak_T_eV_p5_p95": list(np.percentile(df.peak_T_eV, [5, 95])),
        "max_residual": float(df.residual.max()),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    RES.mkdir(exist_ok=True)
    IMG.mkdir(parents=True, exist_ok=True)
    path = RES / "summary.json"
    summary = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.perf_counter()

    def want(k):
        return not a.only or k in a.only

    if want("demo"):
        summary["demo"] = study_demo()
    if want("energy"):
        df = study_energy(a.workers)
        i = int(df.ce_2pi.idxmax())
        summary["energy_scan"] = {
            "best_energy_J": df.laser_energy_J[i],
            "best_ce_2pi": df.ce_2pi[i],
            "T_at_best_eV": df.peak_T_eV[i],
        }
    if want("target"):
        df = study_target(a.workers)
        i = int(df.ce_2pi.idxmax())
        summary["target_map"] = {
            "best_radius_m": df.radius_m[i],
            "best_waist_m": df.waist_m[i],
            "best_ce_2pi": df.ce_2pi[i],
        }
    if want("duration"):
        df = study_duration(a.workers)
        summary["duration"] = {
            k: {
                "best_fwhm_s": float(s.fwhm_s[s.ce_2pi.idxmax()]),
                "best_ce_2pi": float(s.ce_2pi.max()),
            }
            for k, s in df.groupby("shape")
        }
    if want("dose"):
        summary["dose"] = study_dose(a.workers)
    if want("convergence"):
        study_convergence()
    if want("uncertainty"):
        summary["uncertainty"] = study_uncertainty(a.workers)
    if want("validation"):
        rows = run_validation()
        pd.DataFrame(rows).to_csv(RES / "validation.csv", index=False)
        summary["validation"] = {"passed": sum(r["pass"] for r in rows), "total": len(rows)}
    summary.pop("elapsed_s", None)
    print(f"studies took {time.perf_counter() - t0:.0f} s")
    path.write_text(json.dumps(summary, indent=1, default=float))
    print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
