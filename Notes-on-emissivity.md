To calculate the total or spectral emissivity ($\varepsilon$) of an optically thick material from its Density Functional Theory (DFT) derived dielectric function or complex refractive index, you must calculate its directional reflectivity and apply Kirchhoff's Law of Thermal Radiation. [1] 
## 1. Convert Dielectric Function to Complex Refractive Index
If your DFT calculation output the complex dielectric function $\tilde{\varepsilon}(\omega) = \varepsilon_1(\omega) + i\varepsilon_2(\omega)$, convert it into the complex refractive index $\tilde{n}(\omega) = n(\omega) + ik(\omega)$.

$$n = \sqrt{\frac{\sqrt{\varepsilon_1^2 + \varepsilon_2^2} + \varepsilon_1}{2}}$$

$$k = \sqrt{\frac{\sqrt{\varepsilon_1^2 + \varepsilon_2^2} - \varepsilon_1}{2}}$$

## 2. Calculate Directional Reflectivity using Fresnel Equations
For an optically thick (opaque) bulk material, light does not transmit ($\tau = 0$). Compute the reflectance $R(\theta, \omega)$ for both transverse electric (TE/s-polarized) and transverse magnetic (TM/p-polarized) waves at an incidence angle $\theta$ relative to the surface normal. [2, 3] 
First, determine the complex refraction angle term $q$:

$$q = \sqrt{\tilde{n}^2 - \sin^2\theta}$$

Then calculate the polarization-dependent reflectivities:

$$R_s(\theta, \omega) = \left\vert \frac{\cos\theta - q}{\cos\theta + q} \right\vert^2$$

$$R_p(\theta, \omega) = \left\vert \frac{\tilde{n}^2\cos\theta - q}{\tilde{n}^2\cos\theta + q} \right\vert^2$$

The unpolarized directional reflectivity is the average of both components:

$$R(\theta, \omega) = \frac{R_s(\theta, \omega) + R_p(\theta, \omega)}{2}$$

(Note: For normal incidence where $\theta = 0$, this simplifies to the standard normal reflectivity equation: $R(0, \omega) = \frac{(n-1)^2 + k^2}{(n+1)^2 + k^2}$).
## 3. Apply Kirchhoff's Law for Spectral Directional Emissivity [4] 
According to Kirchhoff's Law, local thermodynamic equilibrium dictates that directional spectral absorptivity equals directional spectral emissivity. For an opaque material: [5] 

$$\varepsilon(\theta, \omega) = 1 - R(\theta, \omega)$$

## 4. Integrate to Find Hemispherical and Total Emissivity [6] 
To compare your DFT data to macro-scale experimental measurements, integrate the directional and spectral data into usable macroscopic properties.

* Spectral Hemispherical Emissivity $\varepsilon(\omega)$: Integrate over all solid angles in the hemisphere to remove the directional dependence:

$$\varepsilon(\omega) = 2 \int_0^{\pi/2} \varepsilon(\theta, \omega) \cos\theta \sin\theta \, d\theta$$

* Total Hemispherical Emissivity $\varepsilon(T)$: To find the actual emissivity at a specific operating temperature $T$, weight the spectral emissivity against the Planck radiation distribution function $I_{bb}(\omega, T)$ and integrate over all frequencies:

$$\varepsilon(T) = \frac{\int_0^\infty \varepsilon(\omega) I_{bb}(\omega, T) \, d\omega}{\int_0^\infty I_{bb}(\omega, T) \, d\omega}$$

Where Planck's blackbody spectral intensity is defined as:

$$I_{bb}(\omega, T) = \frac{\hbar \omega^3}{4\pi^3 c^2} \frac{1}{\exp\left(\frac{\hbar \omega}{k_B T}\right) - 1}$$

## ✅ Summary of Result
The macroscopic emissivity is calculated by finding the polarization-averaged Fresnel reflection coefficients from your DFT-derived complex refractive index, subtracting this reflectivity from 1 to find the spectral emissivity ($\varepsilon = 1 - R$), and integrating the result over the upper hemisphere and Planck's blackbody spectrum for a given target temperature.
Are you scripting this calculation in Python or MATLAB? I can provide a code snippet to automate the Fresnel equations and hemispherical integration steps using your raw DFT data array.

[1] [https://ieeexplore.ieee.org](https://ieeexplore.ieee.org/iel7/10391857/10391858/10393660.pdf)
[2] [https://www.nist.gov](https://www.nist.gov/system/files/documents/calibrations/NIST-SP-250-94.pdf)
[3] [https://www.sciencedirect.com](https://www.sciencedirect.com/science/chapter/bookseries/pii/S1079404209042039)
[4] [https://www.sciencedirect.com](https://www.sciencedirect.com/science/article/abs/pii/S0022407312005560)
[5] [https://www.sciencedirect.com](https://www.sciencedirect.com/science/article/abs/pii/S0022407312005560)
[6] [https://elearn.psgcas.ac.in](http://elearn.psgcas.ac.in/nptel/courses/video/112106155/lec11.pdf)

---

# Implementation in PAOFLOW

The four formula stages above were implemented as an extension of the existing
dielectric-tensor / complex-refractive-index machinery in PAOFLOW. The
emissivity is built directly from the diagonal complex permittivity
$\tilde\varepsilon = \varepsilon_1 + i\varepsilon_2$ already produced by the
optical module, so no new electronic-structure calculation is required.

## 1. Code changes

### `src/PAOFLOW/response/do_epsilon.py`

Four new functions were added next to the existing `refractive_index` routine:

| Function | Formula stage | Returns |
|----------|---------------|---------|
| `directional_reflectivity(epsr, epsi, theta)` | §2 Fresnel | $R(\theta,\omega)$, s/p-averaged, array over $\omega$ |
| `spectral_hemispherical_emissivity(epsr, epsi, ntheta)` | §3–§4 | $\varepsilon(\omega)$, array over $\omega$ |
| `total_hemispherical_emissivity(ene, emis_w, temperature)` | §4 | $\varepsilon(T)$, scalar |
| `write_emissivity(...)` | driver | writes all output files |

Key implementation points:

* **Complex permittivity, not $n,\kappa$.** The Fresnel terms use
  $\tilde n^2 = \varepsilon_1 + i\varepsilon_2$ directly via
  `n2 = epsr + 1j*epsi` and `q = np.sqrt(n2 - sin^2 θ)`. This avoids
  branch-cut ambiguities that arise from reconstructing $\tilde n = n+i\kappa$
  and squaring back. At $\theta = 0$ the result is identical to the existing
  normal-incidence reflectivity to machine precision (verified to $1.7\times10^{-16}$).
* **Hemispherical integral.** $\varepsilon(\omega) = 2\int_0^{\pi/2}
  (1-R)\cos\theta\sin\theta\,d\theta$ is evaluated by trapezoidal quadrature
  on a uniform grid of `emis_ntheta` polar angles (default 90).
* **Planck weighting.** Because $\varepsilon(T)$ is a ratio, the constant
  prefactor $\hbar/(4\pi^3c^2)$ cancels and the angular frequency is replaced
  by photon energy $E=\hbar\omega$ (eV). The weight reduces to
  $w(E)=E^3/(e^{E/k_BT}-1)$ with $k_BT$ in eV
  ($k_B = $ `K_BOLTZMAN_SI/ELECTRONVOLT_SI` $\approx 8.617\times10^{-5}$ eV/K).
  The exponential is guarded against overflow for $E\gg k_BT$ (negligible weight).
* **Diagonal components only.** Emissivity is well defined per principal axis;
  off-diagonal permittivity would require tensor diagonalisation and is out of
  scope. The calls are gated inside the `ipol == jpol` branches of
  `do_dielectric_tensor` and only run when `emissivity=True`. Spin-polarised
  runs produce `_0` / `_1` variants.

### `src/PAOFLOW/PAOFLOW.py`

The public `dielectric_tensor()` method gained four optional arguments:

```python
pf.dielectric_tensor(
    d_tensor='diag',
    emissivity=True,
    emis_angles=(0.0, 30.0, 60.0),   # incidence angles (degrees)
    emis_ntheta=90,                   # polar-angle samples for the hemisphere
    emis_temperature=300.0,           # K; scalar or list
)
```

These are stored on the `data_controller` attributes and consumed by
`write_emissivity`.

## 2. Output files

Written to `opath` for each diagonal component `ii` (`xx`, `yy`, `zz`), with a
`_0`/`_1` spin suffix when `nspin = 2`:

| File | Quantity |
|------|----------|
| `refl_th{deg}_{ii}.dat` | Directional reflectivity $R(\theta,\omega)$ at each angle |
| `emis_th{deg}_{ii}.dat` | Directional emissivity $\varepsilon(\theta,\omega)=1-R$ |
| `emish_{ii}.dat` | Spectral hemispherical emissivity $\varepsilon(\omega)$ |
| `emist_{ii}.dat` | Total hemispherical emissivity, two columns `(T, ε(T))` |

## 3. Validation

A numerical self-test on a synthetic Lorentzian permittivity confirmed:

* $\theta = 0$ directional reflectivity matches the analytic normal-incidence
  formula to $\sim10^{-16}$;
* $0 \le R(\theta,\omega) \le 1$ at all angles, with $R$ increasing toward
  grazing incidence ($\theta = 85^\circ$) as physically expected;
* $0 \le \varepsilon(\omega) \le 1$ and $0 \le \varepsilon(T) \le 1$.

## 4. Results analysis

| Material | Type | $\varepsilon(T{=}300\,\mathrm{K})$ | Expected |
|----------|------|-----------------------------------|----------|
| **Si** (bulk) | dielectric | **0.648** | ✅ reasonable |
| **Al** (bulk) | free-electron metal | **0.0095** | ✅ expected |

**Silicon ($\varepsilon \approx 0.65$).** At 300 K the Planck weight
$E^3/(e^{E/k_BT}-1)$ peaks near $E\approx2.82\,k_BT\approx0.073$ eV and carries
essentially all its weight below $\sim0.3$ eV — far below silicon's $\sim1.1$ eV
gap. There $\varepsilon_2\approx0$ and the real index is nearly constant,
$n\approx3.4$ ($\varepsilon_1\approx11.7$). The normal-incidence Fresnel
reflectivity is

$$R = \frac{(n-1)^2}{(n+1)^2} \approx \frac{2.4^2}{4.4^2} \approx 0.30
\;\Rightarrow\; \varepsilon(0) \approx 0.70,$$

and the hemispherical average (reflectivity rises toward grazing incidence)
lowers it to $\approx0.65$, matching the computed 0.648 and consistent with
engineering tables for silicon ($\sim0.5$–$0.7$).

**Aluminium ($\varepsilon \approx 0.01$).** Al is a near-ideal free-electron
(Drude) metal: as $\omega\to0$ its reflectivity approaches 1 (Hagen–Rubens
regime), so $\varepsilon = 1-R$ collapses toward zero exactly where the 300 K
Planck weight lives. The computed 0.0095 is the signature of a clean metal.
Engineering tables quote polished Al at $\sim0.03$–$0.06$, but those samples
carry a thin Al₂O₃ layer and surface roughness that raise the emissivity; for
pristine bulk Drude Al the value is correctly a few times lower.

The qualitative ordering — high emissivity for the dielectric (Si) and very low
for the metal (Al) — and both magnitudes are physically sensible for this
opaque-Fresnel definition.

## 5. Caveats

1. **Opaque assumption ($\tau = 0$).** Kirchhoff's law is applied with zero
   transmission. Real lightly-doped bulk Si is semi-transparent in the IR, so a
   finite slab would *emit less* than this opaque limit; the model value is an
   upper-bound-style estimate.
2. **Energy-window coverage.** The total-emissivity integral runs only over the
   supplied `[emin, emax]` grid. Since the Planck peak sits at low energy
   ($\lesssim0.3$ eV at 300 K), the window should start near zero and resolve
   that range (e.g. `emin=0, emax=2, ne=1000`) for a converged $\varepsilon(T)$.
3. **Drude broadening.** For metals, $\varepsilon(T)$ depends on the scattering
   rate (`intrasmear`/`degauss`); a larger rate raises the emissivity.
4. **Per-principal-axis only.** Off-diagonal/anisotropic emissivity is excluded
   by design.
