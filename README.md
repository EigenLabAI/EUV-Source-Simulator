# EUV Source Simulator

[![CI](https://github.com/CommonCapital/EUV-Source-Simulator/actions/workflows/ci.yml/badge.svg)](https://github.com/CommonCapital/EUV-Source-Simulator/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12-blue)

A tested Python library and interactive Streamlit app for a reduced model of the light
source of an EUV scanner: a **tin-droplet laser-produced plasma**.

Tens of thousands of times a second, a laser pulse hits a tin target a few tens of
micrometres across. The tin turns into a plasma at a few tens of electronvolts, which
radiates, and a few percent of the laser energy comes out as 13.5 nm light inside the
2 % band that the mirrors reflect. The simulator follows one pulse from the laser to
the photons and then whole pulse trains:

* **One pulse.** Laser absorption on an offset target, then a lumped energy balance of
  the plasma: radiation, expansion work, other losses. A prescribed tin spectrum turns
  the radiated power into in-band power, which gives the conversion efficiency (CE),
  the spectrum, the photon count and the angular emission.
* **Pulse trains.** Droplet placement, laser energy and timing jitter, a fast response
  table, an integral dose controller, and the dose error a wafer point sees.
* **Export.** A `SpectralSource` (time-averaged spectral power and normalised angular
  emission) that a collector engine takes unchanged, plus sampled photon directions.

The model is **reduced and illustrative**. It has no atomic kinetics and no radiation
hydrodynamics, and its spectrum is prescribed. It is verified against closed forms,
conservation laws and independent methods (33/33 checks, see [Validation](#validation)).
Its absolute conversion efficiency is **not validated** against measurements (see
[Limitations](#limitations)).

<p align="center"><img src="docs/images/scene3d_sequence.png" width="950" alt="3-D view of the plasma at three instants, driven by the solved state"></p>

## Contents

- [Headline results](#headline-results)
- [Quick start](#quick-start)
- [Interactive app](#interactive-app)
- [Physics and mathematics](#physics-and-mathematics)
- [Results](#results)
- [Validation](#validation)
- [Project layout](#project-layout)
- [Limitations](#limitations)
- [Related projects](#related-projects)
- [References](#references)
- [Citing, contributing, licence](#citing-contributing-licence)

## Headline results

All numbers come from `make studies` with the illustrative default inputs: a 100 mJ,
20 ns Gaussian pulse; a 100 µm beam radius; a 150 µm target; ε = 0.003, c_eff = 30, γ = 1.2.
They are model outputs, not measurements of any source.

| Quantity | Value |
|---|---|
| CE into the collector hemisphere (2 % band) | **2.87 %** (4.99 % into 4π) |
| Peak plasma temperature | 29.1 eV |
| Laser energy absorbed / radiated (all bands) / ion kinetic | 80.0 % / 64.0 % / 15.4 % |
| In-band share of the radiation (spectral efficiency) | 7.8 % |
| In-band photons per pulse | 3.4 × 10¹⁴ |
| In-band power at 50 kHz, 4π / collector hemisphere | 249 W / 143 W |
| Energy closure of one pulse (flows / independent quadrature) | 3.5 × 10⁻¹³ / 2.1 × 10⁻¹¹ |
| Best CE over laser energy (10 mJ–10 J) | 5.8 % at 2.5 J (peak T 46.8 eV) |
| Best pulse duration at 100 mJ | 9–12 ns FWHM (CE 4.3–4.6 %) |
| Dose error over 100 pulses, open loop → dose control | 0.47 % → 0.071 % (6.6× lower) |
| CE spread from 8 uncertain model inputs (5–95 %) | 0.51 %–4.61 % |
| Validation checks | **33 / 33 pass** |

## Quick start

```bash
git clone https://github.com/CommonCapital/EUV-Source-Simulator.git
cd EUV-Source-Simulator
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

euv-source validate                                      # 33 checks, about 10 s
euv-source run --config configs/default.yaml --out runs/default
streamlit run app/streamlit_app.py                       # the interactive app
```

The run writes these files:
- `manifest.json`: config and its hash, seed, versions, git commit, hardware, metrics.
- `pulse.h5`: time series and spectrum, with units and axes on every dataset.
- `budget.csv`, `train.csv` and `dose.csv`.
- `collector_input.h5`: the export for a collector engine.
- Figures.

In Python:

```python
from euv_source.plasma import Laser, Plasma, solve_pulse
from euv_source.pulse import Pulse

res = solve_pulse(Laser(energy=0.1, pulse=Pulse(fwhm=12e-9)), Plasma(target_radius=200e-6))
print(
    f"CE(4pi) = {res.ce:.2%}, peak T = {res.peak_temperature_ev:.1f} eV, "
    f"closure = {res.residual:.1e}"
)
```

Every configuration value accepts units (`"13.5 um"`, `"50 kHz"`, `"100 mJ"`). Pint
converts them to SI once, at the boundary, and checks their dimensions.

## Interactive app

`streamlit run app/streamlit_app.py` opens eight tabs:

| Tab | What it does |
|---|---|
| Overview | Headline numbers from the committed studies, the energy budget, the pipeline |
| Single pulse | Every sidebar input solved live (about 0.2 s): powers, temperature, radius, budget, spectrum |
| 3-D view | Plasma sphere sized and coloured by the solved R(t) and T(t), the droplet, the laser beam and sampled emission directions, with a time slider |
| Pulse train & dose | Placement and energy jitter, dose-control gain, dose error vs exposure window |
| Collector export | Angular emission vs sampled rays; spectrum and rays as CSV |
| Validation | The 33 checks, with a button to re-run them |
| Studies | Every study figure and result table, with downloads |
| Theory | The model and what it is not |

<p align="center"><img src="docs/images/app_view3d.png" width="900" alt="The 3-D view tab of the app"></p>

## Physics and mathematics

### 1. Photons and target

The photon energy at the in-band wavelength is

```math
E_\gamma = \frac{hc}{\lambda} = 91.84\ \mathrm{eV}\quad(\lambda = 13.5\ \mathrm{nm}).
```

A droplet of liquid tin, of radius r and density ρ = 6990 kg/m³, has mass

```math
m = \frac{4}{3}\pi\rho r^3 .
```

A 13.5 µm droplet has a mass of 72 ng. A pre-pulse expands it before the main pulse;
this is not simulated. The main pulse meets a target of radius R, and a fraction
f_h of the droplet's atoms takes part in the plasma.

### 2. Laser absorption on an offset target

The laser has a Gaussian profile with 1/e² radius w:

```math
I(\rho) \propto \exp\left(-\frac{2\rho^2}{w^2}\right).
```

The power fraction that falls on a disc of radius R whose centre is offset by d is a
Marcum Q function. It is evaluated as the CDF of a non-central χ² variable with two
degrees of freedom:

```math
F(R, d) = P\left[\chi'^2_2\left(\lambda = \frac{d^2}{s^2}\right) \le \frac{R^2}{s^2}\right],
\qquad s = \frac{w}{2},
\qquad F(R, 0) = 1 - e^{-2R^2/w^2}.
```

The absorbed power is

```math
P_\mathrm{abs}(t) = A\,F\left(R(t), d\right)E_L\,f(t),\qquad \int f\,dt = 1,
```

with absorptivity A. The pulse shapes are Gaussian, flat-top with sin² edges, and
sech². All are normalised analytically, and any energy outside the simulated window
is booked separately rather than lost.

### 3. Energy balance

The specification's lumped balance is

```math
\frac{dU}{dt} = P_\mathrm{abs} - P_\mathrm{rad} - P_\mathrm{exp} - P_\mathrm{other},
\qquad U = C_\mathrm{eff}\,T,\qquad C_\mathrm{eff} = c_\mathrm{eff}\,N k_B .
```

Here N is the number of heated tin atoms. c_eff lumps thermal and ionisation energy
per atom per k_B T: it is a toy equation of state, not an ionisation-resolved one.
The loss terms are:

| Term | Model |
|---|---|
| Radiation, gray surface | $P_\mathrm{rad} = \varepsilon\sigma T^4\,4\pi R^2$ |
| Radiation, linear (for tests) | $P_\mathrm{rad} = U/\tau_\mathrm{rad}$ |
| Expansion work | $p = (\gamma-1)U/V$, $P_\mathrm{exp} = p\,\dot V = 3(\gamma-1)Uv/R$ |
| Other (optional) | $P_\mathrm{other} = U/\tau_\mathrm{other}$ |

The expanding plasma is a uniform sphere with a linear velocity profile. Its kinetic
energy and equation of motion follow from requiring the expansion work to become
kinetic energy exactly:

```math
K = \frac{3}{10}Mv^2,\qquad \frac{dK}{dt} = P_\mathrm{exp}
\;\Rightarrow\;
\frac{dv}{dt} = \frac{5(\gamma - 1)U}{MR},\qquad \frac{dR}{dt} = v .
```

So with no source and no radiation, $U + K$ is conserved and $U R^{3(\gamma-1)}$ is
invariant (adiabatic expansion). Both are validation checks.

`scipy.integrate.solve_ivp` (Radau, with every energy flow integrated alongside the
state) gives an exact budget:

```math
E_\mathrm{abs} = \Delta U + K + E_\mathrm{rad} + E_\mathrm{other}.
```

This closure is re-checked against an independent quadrature of the powers on a fine
grid. A terminal event stops the solver if U crosses zero, and the run is rejected
rather than clipped.

### 4. Prescribed tin spectrum

A tin plasma emits its 13.5 nm light in an unresolved transition array (UTA) of
Sn⁸⁺–Sn¹⁴⁺ ions. These ions dominate near 30–40 eV
([Versolato 2019](https://doi.org/10.1088/1361-6595/ab3302);
[O'Sullivan et al. 2015](https://doi.org/10.1088/0953-4075/48/14/144025)). Computing
that needs non-LTE atomic kinetics, so the normalised shape is **prescribed**:

```math
S(\lambda, T) = f_\mathrm{UTA}(T)\,G(\lambda) + \left(1 - f_\mathrm{UTA}(T)\right)B(\lambda, T),
\qquad
f_\mathrm{UTA}(T) = f_\mathrm{max}\exp\left(-\frac{\ln^2(T/T_\mathrm{opt})}{2s^2}\right).
```

- G is a Gaussian UTA at 13.5 nm, 1 nm FWHM.
- B is a Planck-shaped continuum, used only as a shape.
- The defaults are f_max = 0.6, T_opt = 35 eV and s = 0.35.
- Both shapes are normalised over the 5–40 nm window with the same discrete trapezoid
  rule that integrates the band, so band integrals are exact on the grid.

The in-band power and the conversion efficiencies are

```math
P_\mathrm{band}(t) = P_\mathrm{rad}(t)\int_\mathrm{band} S\left(\lambda, T(t)\right)d\lambda,
\qquad
\mathrm{CE}_{4\pi} = \frac{\int P_\mathrm{band}\,dt}{E_L},
\qquad
N_\gamma = \frac{\int P_\mathrm{band}\,dt}{E_\gamma}.
```

The band is 13.365–13.635 nm (2 %). The spectrum of a pulse is
$E_\lambda = \int P_\mathrm{rad}(t)\,S(\lambda, T(t))\,dt$.

### 5. Angular emission

The plasma is brighter back towards the laser, and therefore towards the collector,
which sits on the −z side. Its angular weight over μ = cos θ (θ measured from the laser
direction +z) is

```math
w(\mu) = \frac{1 + a\mu + b\mu^2}{4\pi\left(1 + b/3\right)},\qquad
2\pi\int_{-1}^{1} w\,d\mu = 1,\qquad
\left\langle\mu\right\rangle = \frac{a}{3(1 + b/3)} .
```

For b = 0 the collector hemisphere receives a share 1/2 − a/4, which is 57.5 % at the
default a = −0.3. The CE "into the collector hemisphere" is CE₄π times that share.
Directions are sampled by inverting the tabulated CDF of μ, with a uniform azimuth.
A tabulated w(θ) is also accepted.

### 6. Pulse trains and dose

Each pulse k has:
- a placement error $(\delta x, \delta y) \sim \mathcal N(0, \sigma_p^2)$, giving offset $d_k$;
- an energy error $E_k = s_k E_L (1 + \sigma_E\xi_k)$;
- a timing error that moves only its time stamp.

A wafer point integrates N consecutive pulses. For independent pulses:

```math
D_N = \sum_{i=1}^{N} E_{\mathrm{band},i},\qquad
\frac{\sigma(D_N)}{\langle D_N\rangle} = \frac{\sigma_1}{\sqrt N}.
```

The integral dose controller trims the next command from the running dose error:

```math
s_{k+1} = \mathrm{clip}\left(1 + g\,\frac{kE_\mathrm{ref} - \sum_{i \le k} E_{\mathrm{band},i}}{E_\mathrm{ref}},\ 0.7,\ 1.3\right).
```

Solving the energy balance per pulse would take about 0.2 s, so a 2-D response table
over (energy scale, offset) is built and interpolated with bicubic splines. Its error
against direct solves is measured: 1.1 × 10⁻⁵ in the dose study. A pulse outside the
table is counted (`clamped`), never silently extrapolated; all studies report 0.

### 7. Engine contract and export

`SourceEngine` follows the common LithoSim contract:
`initialize(config) → state`, `advance(state, inputs, dt)` (fires the pulses in
[t, t+dt)), `observe(state) → (SpectralSource, PulseRecord list)` and
`checkpoint(state)`. Random numbers come from a seeded generator carried in the state,
so the same seed reproduces the same train (a validation check). The `SpectralSource`
fields (`wavelength` [m], `power` [W/m] into 4π, `angular` callable w(θ), `meta`) match
the collector's contract field for field.

## Results

### One pulse

<p align="center"><img src="docs/images/pulse.png" width="950" alt="Power flows, temperature and radius, cumulative energies of the default pulse"></p>

The plasma heats on the rising edge of the pulse and peaks at 29.1 eV at 36.5 ns. It
then cools as it expands from 150 µm to about 6 mm at roughly 49 km/s. Radiation is
the largest loss.

<p align="center"><img src="docs/images/budget.png" width="900" alt="Where the laser energy goes"></p>

| Channel | Share of laser energy |
|---|---:|
| Not absorbed (missed or reflected) | 20.0 % |
| In-band radiation (2 % band, 4π) | 5.0 % |
| Out-of-band radiation | 59.0 % |
| Ion kinetic energy | 15.4 % |
| Left in the plasma at 160 ns | 0.6 % |

The shares sum to 100 % to within 10⁻¹². Most of the radiation is out of band (the
spectral efficiency is 7.8 %): at 29 eV the plasma is below the prescribed T_opt =
35 eV, so the continuum carries more of its emission.

<p align="center"><img src="docs/images/spectrum.png" width="620" alt="Radiated spectrum of one pulse"> <img src="docs/images/angular.png" width="620" alt="Angular emission and sampled rays"></p>

### Laser energy: CE has an optimum

<p align="center"><img src="docs/images/energy_scan.png" width="950" alt="CE and peak temperature vs laser pulse energy"></p>

| Pulse energy | Peak T [eV] | Radiated share | Spectral efficiency | CE, collector hemisphere |
|---:|---:|---:|---:|---:|
| 10 mJ | 9.8 | 16.5 % | 0.1 % | 0.01 % |
| 32 mJ | 20.0 | 45.4 % | 2.7 % | 0.70 % |
| 100 mJ | 29.1 | 64.0 % | 7.8 % | 2.87 % |
| 316 mJ | 36.3 | 73.1 % | 10.9 % | 4.57 % |
| 1 J | 42.3 | 77.2 % | 12.5 % | 5.54 % |
| 2.5 J | 46.8 | 78.6 % | 12.8 % | **5.77 %** |
| 10 J | 54.0 | 79.6 % | 11.0 % | 5.03 % |

CE rises steeply at first: a hotter plasma radiates a larger share of its energy, and
more of it in band. CE peaks at 2.5 J and then falls, because the plasma overshoots the
temperature of best in-band emission. The peak lies at a *peak* temperature of 47 eV,
above T_opt = 35 eV, because most of the in-band light is emitted while the plasma is
cooler than its peak. Laser-produced tin plasmas are known to have an optimum intensity
([Versolato 2019](https://doi.org/10.1088/1361-6595/ab3302)). Here that optimum follows
directly from the prescribed f_UTA(T). Its location depends on T_opt, ε and c_eff, so it
is a property of the inputs, not a prediction.

### Target size and laser spot

<p align="center"><img src="docs/images/target_spot_map.png" width="950" alt="CE over target radius and laser spot size"></p>

Two effects compete:
- **A target smaller than the spot wastes laser light.** At R = 20 µm and w = 100 µm
  only 67 % is absorbed, against 80 % for a large target. Without expansion it would
  be far less (6 %), but the plasma grows during the pulse and catches more of the
  beam.
- **A larger target radiates over a larger area, so the plasma runs cooler.** The CE
  curve at w = 100 µm peaks at R ≈ 260 µm (3.07 %) and falls beyond it.

The best CE in the map is 3.07 % at R = 260 µm and w = 120 µm. This is the trade-off
that a pre-pulse, which expands the droplet into a larger target, is used to tune. The
model shows it qualitatively; real target shaping is not modelled.

### Pulse duration and shape

<p align="center"><img src="docs/images/duration_scan.png" width="620" alt="CE vs pulse duration for three shapes"></p>

At 100 mJ, short pulses overheat the plasma (66 eV at 3 ns) and long ones leave it
too cool (10 eV at 120 ns). The best CE and duration for each shape:

| Shape | Best FWHM | CE, collector hemisphere |
|---|---:|---:|
| Gaussian | 9.3 ns | 4.34 % |
| Flat-top | 12.4 ns | 4.57 % |
| sech² | 9.3 ns | 4.35 % |

The default 20 ns pulse (2.87 %) is too long for 100 mJ in this model. The flat-top
pulse holds the temperature near T_opt for longer and wins by about 5 %.

### Dose stability: jitter and dose control

<p align="center"><img src="docs/images/dose_stability.png" width="950" alt="Pulse-to-pulse energy and dose error vs pulses per window"></p>

The study uses 50,000 pulses with 3 % laser energy error and 5 µm placement error per
axis. The pulse-to-pulse in-band spread is σ₁ = 4.95 %.

| Pulses per window N | Open loop | Control g = 0.25 | g = 0.5 | g = 1 |
|---:|---:|---:|---:|---:|
| 1 | 4.95 % | 5.56 % | 6.47 % | 11.8 % |
| 10 | 1.56 % | 0.86 % | 0.71 % | 0.92 % |
| 100 | 0.470 % | 0.086 % | **0.071 %** | 0.092 % |
| 1000 | 0.134 % | 0.0086 % | **0.0071 %** | 0.0092 % |

- **Open loop.** The error follows σ₁/√N, as it must for independent pulses (a
  validation check).
- **Dose control.** The error falls as 1/N instead, because each pulse corrects the
  running dose. The cost is a larger single-pulse spread. At g = 1 the controller
  overcorrects, so g = 0.5 is the best of the gains tried: 6.6× lower error at N = 100
  and 19× at N = 1000.

<p align="center"><img src="docs/images/jitter_sensitivity.png" width="620" alt="In-band spread vs droplet placement error for three target-to-spot ratios"></p>

**Which error dominates.** A 2 % laser energy error becomes a 3.3–3.6 % in-band
spread, because in-band energy rises faster than linearly with pulse energy (gain
1.6–1.8). Placement error matters much less, except when the target is smaller than
the spot:

| R / w | In-band spread at 15 µm placement error |
|---:|---:|
| 0.5 | 0.51 % |
| 1.0 | 0.041 % |
| 1.5 | 0.016 % |

A Gaussian beam's intercepted fraction is flat near the axis to first order, so a
target as wide as the beam is insensitive to placement.

### Convergence

| Quantity varied | Range | Largest CE change |
|---|---|---|
| Solver rtol (vs 10⁻¹², step FWHM/200) | 10⁻⁴ → 10⁻¹⁰ | 4.1 × 10⁻⁷ at 10⁻⁴; 4.7 × 10⁻¹⁰ at the default 10⁻⁸ |
| Maximum step | FWHM/5 → FWHM/80 | < 4 × 10⁻¹⁰ |
| Spectral grid points | 501 → 4001 | 5.5 × 10⁻⁴ at 501; 2.3 × 10⁻⁵ at the default 2001 |
| Simulated time | 160 → 400 ns | < 4 × 10⁻¹⁰ (all in-band light is out by 160 ns) |

The specification asks for a change under 1 % under time-step refinement. The measured
change is 4.8 × 10⁻⁸ (rtol 10⁻⁶ → 10⁻¹⁰ with the step refined 8×), and the energy
residual is under 10⁻¹² against a 1 % target.

### Uncertainty of the conversion efficiency

<p align="center"><img src="docs/images/uncertainty.png" width="950" alt="CE distribution and rank correlations over 8 uncertain inputs"></p>

The study draws 256 Latin-hypercube samples of eight inputs that the model cannot
determine itself, over plausible ranges:

| Input | Range |
|---|---|
| c_eff | 20–40 |
| γ | 1.1–1.4 |
| ε (log-uniform) | 0.001–0.01 |
| f_max | 0.4–0.8 |
| T_opt | 30–40 eV |
| s | 0.25–0.45 |
| A | 0.6–0.95 |
| f_h | 0.15–0.5 |

The CE into the collector hemisphere then spans **0.51 %–4.61 %** (5–95 %, median
2.03 %), and the peak temperature spans 20–36 eV.

The strongest drivers, by Spearman rank correlation with CE:

| Input | Correlation | Effect |
|---|---:|---|
| γ | −0.54 | more expansion loss |
| ε | −0.45 | a cooler, radiation-clamped plasma |
| A | +0.43 | more absorbed light |
| s | +0.30 | a wider UTA window |
| T_opt | −0.30 | |

This is the quantitative reason the absolute CE is not a prediction: the uncertain
inputs alone move it by a factor of nine.

## Validation

`euv-source validate` (and CI) runs 33 checks. The specification's required tests are
all present: zero input, zero loss, exponential cooling with constant C_eff and linear
loss, energy closure below 1 %, and time-step refinement below 1 %.

| Group | Check | Value | Limit | |
|---|---|---:|---:|:-:|
| pulse | Pulse: ∫f dt vs closed-form cumulative (3 shapes) | 2.22e-16 | ≤ 1e-08 | ✅ |
| pulse | Pulse: measured FWHM vs nominal (3 shapes) | 7.30e-06 | ≤ 1e-03 | ✅ |
| target | Photon energy at 13.5 nm vs hc/λ = 91.8401 eV | 4.70e-05 | ≤ 1e-03 | ✅ |
| target | Beam overlap: Marcum Q vs 2-D quadrature (3 cases) | 5.62e-07 | ≤ 1e-05 | ✅ |
| target | Beam overlap: centred disc vs 1 − exp(−2R²/w²) | 1.11e-16 | ≤ 1e-12 | ✅ |
| spectrum | ∫S(λ,T) dλ = 1 over the window (5 temperatures) | 3.33e-16 | ≤ 1e-12 | ✅ |
| spectrum | UTA in-band share vs erf closed form | 3.71e-05 | ≤ 1e-04 | ✅ |
| spectrum | Planck: π∫B_λ dλ vs σT⁴ (2, 30, 200 eV) | 1.79e-09 | ≤ 1e-06 | ✅ |
| spectrum | Tabulated in-band share vs direct (1 eV–2 keV) | 1.77e-06 | ≤ 1e-05 | ✅ |
| balance | Zero input: no laser, T₀ = 0 → all energies stay 0 [J] | 0 | ≤ 1e-30 | ✅ |
| balance | Zero loss: U_end = A F E_L ∫f (relative) | 1.47e-12 | ≤ 1e-08 | ✅ |
| balance | Exponential cooling: U(t) vs U₀ exp(−t/τ), rel. L2 | 4.26e-12 | ≤ 1e-06 | ✅ |
| balance | Two linear losses: E_rad / E_other = τ_other / τ_rad | 1.11e-16 | ≤ 1e-06 | ✅ |
| balance | Gray radiative cooling vs U₀(1+3aU₀³t)^(−1/3), rel. L2 | 8.04e-12 | ≤ 1e-06 | ✅ |
| balance | Adiabatic expansion: U R^{3(γ−1)} invariant | 1.13e-11 | ≤ 1e-06 | ✅ |
| balance | Adiabatic expansion: U + K conserved | 2.91e-12 | ≤ 1e-07 | ✅ |
| balance | Energy closure, default pulse (integrated flows) | 1.60e-13 | ≤ 1e-02 | ✅ |
| balance | Energy closure, default pulse (independent quadrature) | 1.85e-11 | ≤ 1e-02 | ✅ |
| balance | Expansion work ∫p dV = ion kinetic energy | 8.12e-13 | ≤ 1e-06 | ✅ |
| balance | In-band energy: spectrum ∫_band E_λ vs integrated P_band | 1.12e-08 | ≤ 1e-03 | ✅ |
| balance | Time-step refinement: CE change (rtol 1e-6 → 1e-10) | 4.77e-08 | ≤ 1e-02 | ✅ |
| balance | Integrator independence: CE, Radau vs LSODA | 1.65e-10 | ≤ 1e-05 | ✅ |
| angular | 2π∫w dμ = 1 (quadratic) | 3.13e-12 | ≤ 1e-10 | ✅ |
| angular | 2π∫w dμ = 1 (table) | 2.09e-11 | ≤ 1e-06 | ✅ |
| angular | Collector hemisphere share vs ½ − a/4 | 0 | ≤ 1e-12 | ✅ |
| angular | Sampled ⟨μ⟩ vs analytic [standard errors] | 0.72 | ≤ 4 | ✅ |
| angular | KS distance vs 1 % critical value 1.63/√n | 2.04e-03 | ≤ 3.6e-03 | ✅ |
| angular | Unit direction vectors | 2.22e-16 | ≤ 1e-12 | ✅ |
| train | Response table vs direct solves (in-band energy) | 3.49e-06 | ≤ 5e-03 | ✅ |
| train | Open-loop dose error at N = 100 vs σ₁/√N | 1.73e-02 | ≤ 0.1 | ✅ |
| train | Engine: pulses fired in 20 ms at 50 kHz (\|n − 1000\|) | 0 | ≤ 0 | ✅ |
| train | Engine: exported in-band power = f_rep × mean pulse energy | 1.70e-04 | ≤ 5e-03 | ✅ |
| train | Engine: same seed reproduces the pulse train [J] | 0 | ≤ 0 | ✅ |

**What the checks establish.** The code solves the model it states, correctly:
- every closed form is reproduced to integrator precision;
- energy closes to 10⁻¹³;
- two integrators agree;
- the sampler, the response table and the engine do what they claim.

**What they do not establish.** That the model describes a real tin plasma. That
needs comparison with measured spectra and conversion efficiencies, or with a
radiation-hydrodynamics code (see Limitations). The project is **verified, not
validated**.

The tests: 24 physics, contract and CLI tests (pytest); 9 Streamlit AppTest tests that
drive every tab; and 6 Playwright browser tests (`pytest -m e2e`), which CI also runs.

## Project layout

```
src/euv_source/
  pulse.py        normalised pulse shapes, cumulative energy, windows
  target.py       tin droplet, Gaussian-beam overlap (Marcum Q) and its quadrature check
  plasma.py       energy balance, Radau solve, energy accounting, negative-energy guard
  spectrum.py     prescribed tin spectrum, exact discrete band integrals, fast table
  angular.py      angular emission and direction sampling
  train.py        jitter, response table, dose control, dose statistics
  source.py       SourceEngine (initialize/advance/observe/checkpoint), SpectralSource export
  run.py          YAML config -> run directory (HDF5, CSV, manifest, figures)
  validation.py   the 33 checks
  plotting.py     figures, including the state-driven 3-D view
  common/         vendored foundation: units (Pint at the boundary), contracts, provenance
app/              Streamlit app and theory page
configs/          default.yaml, small_target.yaml
experiments/      source_studies.py: every README figure and table
results/          committed study outputs (CSV, summary.json, validation.csv)
tests/            pytest, AppTest and Playwright tests
```

## Limitations

- **No atomic physics.** The spectrum is prescribed: a Gaussian UTA plus a Planck-shaped
  continuum, with a temperature-dependent share. Ion populations, opacity and line
  transport are not computed. The specification's advanced track (ion populations with
  sourced rate coefficients, comparison with a radiation-hydrodynamics benchmark) is
  not done.
- **Toy equation of state.** U = c_eff N k_B T lumps ionisation into one constant. The
  real energy cost per ion rises steeply with charge state.
- **Lumped, spherical plasma.** There are no gradients, no density profile, no critical
  surface and no laser–plasma absorption physics; the absorptivity is a constant. The
  "gray emissivity" lumps optical depth into one number.
- **No pre-pulse physics.** Target expansion and shaping enter only through the target
  radius at the main pulse.
- **Illustrative inputs.** All defaults are chosen to give plausible magnitudes, not
  fitted to a source, and nothing here describes the operating point of any machine.
  The default CE lands in the few-percent range reported for tin sources only because
  the inputs were chosen that way. The uncertainty study shows the inputs alone span
  0.5–4.6 %.
- **Validation status.** The code is verified (closed forms, conservation, independent
  methods, Monte Carlo statistics). Absolute CE, spectra and angular distributions are
  **not validated** against measured data.
- **Dose model.** Pulses are independent apart from the controller. There are no
  correlated drifts, no laser dynamics, and the energy monitor is perfect.

## Related projects

This engine is one of the standalone LithoSim engines, an open EUV scanner simulator,
and has no dependency on the others. Its `SpectralSource` export is the input of
[EUV Collector Simulator](https://github.com/CommonCapital/EUV-Collector-Simulator).
The other engines so far are
[Stochastic Resist Simulator](https://github.com/CommonCapital/Stochastic-Resist-Simulator)
and [EUV Thermal-Vacuum Simulator](https://github.com/CommonCapital/EUV-Thermal-Vacuum-Simulator).

## References

1. O. O. Versolato, "Physics of laser-driven tin plasma sources of EUV radiation for
   nanolithography", *Plasma Sources Sci. Technol.* **28**, 083001 (2019).
   [doi:10.1088/1361-6595/ab3302](https://doi.org/10.1088/1361-6595/ab3302)
2. V. Y. Banine, K. N. Koshelev, G. H. P. M. Swinkels, "Physical processes in EUV
   sources for microlithography", *J. Phys. D* **44**, 253001 (2011).
   [doi:10.1088/0022-3727/44/25/253001](https://doi.org/10.1088/0022-3727/44/25/253001)
3. G. O'Sullivan et al., "Spectroscopy of highly charged ions and its relevance to EUV
   and soft x-ray source development", *J. Phys. B* **48**, 144025 (2015).
   [doi:10.1088/0953-4075/48/14/144025](https://doi.org/10.1088/0953-4075/48/14/144025)

## Citing, contributing, licence

Cite with [CITATION.cff](CITATION.cff). Contributions are welcome: see
[CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).
Report security issues as described in [SECURITY.md](SECURITY.md). MIT licence,
© CommonCapital.
# EUV-Source-Simulator
