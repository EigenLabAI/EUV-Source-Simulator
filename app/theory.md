### Model (specification §01, reduced fidelity)

**Photon energy.** $E_\gamma = hc/\lambda = 91.84$ eV at 13.5 nm.

**Target.** A liquid-tin droplet, $m = 4\pi\rho r^3/3$. A pre-pulse (not simulated)
expands it; the main pulse meets a target of radius $R$.

**Laser absorption.** Gaussian beam, $I(\rho) \propto \exp(-2\rho^2/w^2)$. The fraction on a
disc of radius $R$ offset by $d$ is a Marcum Q function:

$$F(R,d) = P\left[\chi'^2_2\left(\lambda=(d/s)^2\right) \le (R/s)^2\right],\qquad s = w/2,$$

and $P_\mathrm{abs}(t) = A\,F(R(t), d)\,E_L f(t)$, with $\int f\,dt = 1$.

**Energy balance.**

$$\frac{dU}{dt} = P_\mathrm{abs} - P_\mathrm{rad} - P_\mathrm{exp} - P_\mathrm{other},\qquad U = C_\mathrm{eff} T,\quad C_\mathrm{eff} = c_\mathrm{eff} N k_B.$$

* gray radiation: $P_\mathrm{rad} = \varepsilon\sigma T^4\, 4\pi R^2$; linear: $P_\mathrm{rad} = U/\tau_\mathrm{rad}$;
* expansion work: $p = (\gamma-1)U/V$, $P_\mathrm{exp} = p\,dV/dt = 3(\gamma-1)Uv/R$;
  a uniform sphere with a linear velocity profile has $K = \tfrac{3}{10}Mv^2$, so
  $dv/dt = 5(\gamma-1)U/(MR)$ and $dK/dt = P_\mathrm{exp}$ exactly;
* other losses: $P_\mathrm{other} = U/\tau_\mathrm{other}$.

Energy closes exactly: $E_\mathrm{abs} = \Delta U + K + E_\mathrm{rad} + E_\mathrm{other}$.

**Spectrum (prescribed, not computed).**

$$S(\lambda, T) = f_\mathrm{UTA}(T)\,G(\lambda) + \left(1 - f_\mathrm{UTA}(T)\right) B(\lambda, T),\qquad
f_\mathrm{UTA}(T) = f_\mathrm{max}\exp\left(-\frac{\ln^2(T/T_\mathrm{opt})}{2s^2}\right),$$

with a Gaussian unresolved transition array $G$ at 13.5 nm and a Planck-shaped continuum
$B$, both normalised over the wavelength window. In-band power:
$P_\mathrm{band} = P_\mathrm{rad}\int_\mathrm{band} S\,d\lambda$ (2 % bandwidth).

**Conversion efficiency.** $\mathrm{CE}_{4\pi} = E_\mathrm{band}/E_L$; into the collector
hemisphere $\mathrm{CE} = \mathrm{CE}_{4\pi}\,2\pi\int_{-1}^{0} w(\mu)\,d\mu$.
Photon number $N_\gamma = E_\mathrm{band}/E_\gamma$.

**Angular emission.** $w(\mu) \propto 1 + a\mu + b\mu^2$, normalised over the sphere,
sampled by inverting the cumulative distribution of $\mu = \cos\theta$.

**Pulse trains and dose.** Per pulse: placement error (Gaussian per axis), energy error,
timing error. The dose of an exposure window is the sum of $N$ consecutive in-band
energies; independent pulses give $\sigma_\mathrm{dose}/D = \sigma_1/\sqrt{N}$. Dose control
trims the next pulse: $s_{k+1} = 1 + g\,(kE_\mathrm{ref} - \sum E_i)/E_\mathrm{ref}$.

### What this model is not

No atomic kinetics, no radiation hydrodynamics, no ionisation-resolved equation of
state, no laser-plasma absorption physics beyond a constant absorptivity. The spectral
shape and its temperature dependence are prescribed. Absolute conversion efficiency
is therefore **not validated**; the model is verified (closed forms, conservation,
independent methods), and its trends are what it is for.
