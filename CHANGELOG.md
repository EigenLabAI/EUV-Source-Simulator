# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-06

### Added
- Normalised laser pulse shapes (Gaussian, flat-top with sin² edges, sech²) with
  closed-form cumulative energy and support windows.
- Tin droplet target and the Gaussian-beam overlap on an offset disc (Marcum Q, via
  the non-central chi-squared CDF), checked against 2-D quadrature.
- Lumped plasma energy balance: absorption, gray or linear radiation, adiabatic
  expansion work into ion kinetic energy, an optional further loss; Radau
  integration of the state and of every energy flow, closure re-checked by an
  independent quadrature; negative internal energy is rejected.
- Prescribed tin emission spectrum: a 13.5 nm unresolved transition array plus a
  Planck-shaped continuum with a temperature-dependent share; exact discrete band
  integrals on the wavelength grid.
- Angular emission (quadratic in cos θ, or tabulated) with inverse-CDF sampling of
  photon directions.
- Pulse trains with placement, energy and timing jitter; a bicubic response table
  with a measured interpolation error; an integral dose controller; dose error over
  exposure windows.
- `SourceEngine` behind the common `initialize / advance / observe / checkpoint`
  contract, exporting a `SpectralSource` that a collector engine takes unchanged.
- Validation suite (`euv-source validate`), CLI (`euv-source run`), provenance-stamped
  HDF5/CSV outputs and figures, including a state-driven 3-D view.
- Studies in `experiments/`: laser energy, target and spot size, pulse duration and
  shape, dose stability, targeting sensitivity, convergence and uncertainty.
- Streamlit app with overview, single pulse, 3-D view, pulse train and dose,
  collector export, validation, studies and theory tabs.
- Tests (pytest, Streamlit AppTest, Playwright end-to-end) and CI on Ubuntu and macOS
  with Python 3.11 and 3.12.
