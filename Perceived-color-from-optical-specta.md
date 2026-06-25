# Visible Color from Optical Spectra

PAOFLOW can translate a material's computed optical response into the **color a
human observer would perceive**, expressed as an sRGB triple and a hex string,
and render it as a color swatch in the graphics output.

The color is derived from the **normal-incidence reflectivity** `R(E)` that the
dielectric-tensor module already writes (`refl_<component>.dat`). This page
documents the physics, the numerical pipeline, the public API, and the
limitations.

---

## 1. Background: why reflectance gives color

The perceived color of an opaque material under illumination is set by the
fraction of light it reflects at each wavelength. PAOFLOW computes the complex
dielectric function $\varepsilon(\omega)=\varepsilon_1+i\varepsilon_2$, from
which the complex refractive index $\tilde n = n + i\kappa$ and the
normal-incidence reflectivity follow:

$$ n = \sqrt{\tfrac{1}{2}\big(|\varepsilon| + \varepsilon_1\big)}, \qquad \kappa = \sqrt{\tfrac{1}{2}\big(|\varepsilon| - \varepsilon_1\big)}, \qquad R(\omega) = \frac{(n-1)^2 + \kappa^2}{(n+1)^2 + \kappa^2}. $$

This $R(\omega)$ (written to `refl_*.dat`, energy in eV vs. $R\in[0,1]$) is the
input to the color pipeline. Reflectance color is the appropriate model for
opaque bulk solids — it is what makes gold yellow, copper red, and silver
neutral.

---

## 2. The colorimetric pipeline

The conversion follows the standard CIE → sRGB chain:

$$ R(\lambda)\ \times\ \text{illuminant}\ \longrightarrow\ \text{CIE XYZ}\ \longrightarrow\ \text{linear sRGB}\ \longrightarrow\ \text{gamma sRGB}. $$

```mermaid
flowchart LR
    A["refl_*.dat<br/>R(E), E in eV"] --> B["E -> lambda<br/>lambda = 1239.84/E"]
    B --> C["resample R(lambda)<br/>380-780 nm"]
    C --> D["X,Y,Z = integral of<br/>R . S . CMF dlambda"]
    D --> E["von Kries<br/>white balance"]
    E --> F["XYZ -> linear sRGB"]
    F --> G["gamma encode<br/>-> RGB / hex"]
```

### 2.1 Energy to wavelength

The reflectivity is sampled on a photon-energy grid in eV. Wavelengths in
nanometers follow from

$$ \lambda\,[\text{nm}] = \frac{1239.84198}{E\,[\text{eV}]}. $$

The visible band $380$–$780$ nm corresponds to roughly $1.59$–$3.26$ eV. The
spectrum is resampled onto a uniform $5$ nm wavelength grid by linear
interpolation in energy; values are clipped to $[0,1]$.

### 2.2 CIE tristimulus values

The CIE 1931 2° standard observer is described by three **color-matching
functions** (CMFs) $\bar x(\lambda),\bar y(\lambda),\bar z(\lambda)$. Under an
illuminant with relative spectral power distribution $S(\lambda)$, a reflectance
$R(\lambda)$ produces the tristimulus values

$$ X = \frac{1}{N}\int R(\lambda)\,S(\lambda)\,\bar x(\lambda)\,d\lambda, \quad Y = \frac{1}{N}\int R(\lambda)\,S(\lambda)\,\bar y(\lambda)\,d\lambda, \quad Z = \frac{1}{N}\int R(\lambda)\,S(\lambda)\,\bar z(\lambda)\,d\lambda, $$

with the normalization

$$ N = \int S(\lambda)\,\bar y(\lambda)\,d\lambda, $$

so that a perfect reflector ($R\equiv 1$) yields $Y=1$. Integrals are evaluated
by the trapezoidal rule on the $5$ nm grid.

### 2.3 Analytic color-matching functions

To stay dependency-free (no tabulated data files), the CMFs use the compact
**multi-lobe Gaussian fit** of Wyman, Sloan & Shirley (2013). Each lobe is an
asymmetric Gaussian

$$ g(\lambda;\mu,\sigma_1,\sigma_2) = \exp\!\Big[-\tfrac{1}{2}\big((\lambda-\mu)/\sigma\big)^2\Big], \quad \sigma = \sigma_1\ \text{if}\ \lambda<\mu,\ \ \sigma=\sigma_2\ \text{if}\ \lambda\ge\mu $$

and

$$ \bar x(\lambda) = 1.056\,g(599.8,37.9,31.0) + 0.362\,g(442.0,16.0,26.7) - 0.065\,g(501.1,20.4,26.2) $$

$$ \bar y(\lambda) = 0.821\,g(568.8,46.9,40.5) + 0.286\,g(530.9,16.3,31.1) $$

$$ \bar z(\lambda) = 1.217\,g(437.0,11.8,36.0) + 0.681\,g(459.0,26.0,13.8) $$

(arguments $\mu,\sigma_1,\sigma_2$ in nm). This reproduces the tabulated CMFs to
within a few percent — far below the precision needed for a perceptual swatch.

### 2.4 Illuminants

The illuminant SPD $S(\lambda)$ sets the lighting under which the color is
observed:

| Option | Meaning |
|--------|---------|
| `'E'` (default) | Equal-energy illuminant, $S(\lambda)=1$. Gives the material's **intrinsic** color, independent of any light source. |
| `'D65'` | A $6504$ K Planckian (daylight) approximation. |
| float | A blackbody temperature in kelvin, $S(\lambda)\propto \lambda^{-5}/(e^{hc/\lambda k_B T}-1)$. |

A true CIE D65 SPD has minor structure beyond a pure Planckian; the Planckian
approximation is intentional to avoid embedding tables and is more than adequate
for a perceptual swatch.

### 2.5 White balancing (von Kries)

Because the analytic CMFs do not integrate to a perfectly neutral white, the
tristimulus values are **adapted to the illuminant's own white point**. With
$(X_w,Y_w,Z_w)$ the tristimulus of a perfect reflector ($R\equiv1$) under the
chosen illuminant, the adapted values are

$$ (X',Y',Z') = \Big(\tfrac{X}{X_w},\tfrac{Y}{Y_w},\tfrac{Z}{Z_w}\Big)\cdot (X_{D65},Y_{D65},Z_{D65}), $$

with the sRGB reference white $(X_{D65},Y_{D65},Z_{D65})=(0.95047,1,1.08883)$.
This guarantees that a white/flat reflector maps to neutral white and a flat
gray maps to neutral gray, independent of the illuminant.

### 2.6 XYZ to sRGB

Adapted XYZ are converted to linear sRGB with the IEC 61966-2-1 (D65) matrix

$$ \begin{pmatrix} R_\text{lin}\\ G_\text{lin}\\ B_\text{lin} \end{pmatrix} = \begin{pmatrix} 3.2406 & -1.5372 & -0.4986\\ -0.9689 & 1.8758 & 0.0415\\ 0.0557 & -0.2040 & 1.0570 \end{pmatrix} \begin{pmatrix} X'\\ Y'\\ Z' \end{pmatrix}. $$

Out-of-gamut negative components are clipped to zero; if the brightest channel
exceeds 1 the triple is scaled down to preserve hue. Finally the sRGB gamma
transfer is applied,

$$ c_\text{sRGB} = 12.92\,c \ \ \text{if}\ c \le 0.0031308, \qquad c_\text{sRGB} = 1.055\,c^{1/2.4} - 0.055 \ \ \text{if}\ c > 0.0031308, $$

and the result is scaled to 8-bit `[0,255]` integers and a `#rrggbb` hex string.

---

## 3. Public API

### 3.1 `GPAO.optical_color`

The user-facing entry point reads the reflectivity files and shows the swatch.

```python
from PAOFLOW import GPAO

g = GPAO.GPAO()
rgb01, rgb255, hexstr = g.optical_color(
    path='output',       # directory with refl_*.dat
    component='avg',     # 'avg' (xx,yy,zz mean) or 'xx'/'yy'/'zz'
    spin=None,           # 0 or 1 for spin-polarized runs
    illuminant='E',      # 'E', 'D65', or a temperature in K
    title='Perceived color',
    label='Au',          # optional text on the swatch
    show=True,           # set False to only return the color
)
print(hexstr)            # e.g. '#f5d8a2'
```

**Returns** `(rgb01, rgb255, hexstr)`:
- `rgb01` — gamma-encoded sRGB floats in `[0,1]`,
- `rgb255` — 8-bit integer sRGB in `[0,255]`,
- `hexstr` — `'#rrggbb'`.

For anisotropic crystals each diagonal component carries its own color; pass a
specific `component` to inspect them individually, or use `'avg'` for an
orientation-averaged estimate.

### 3.2 Color core (`PAOFLOW.graphics.color`)

The numerical core is independent of matplotlib and unit-testable:

| Function | Purpose |
|----------|---------|
| `reflectance_to_srgb(ene, refl, illuminant='E')` | Full pipeline: `R(E)` → `(rgb01, rgb255, hex)`. |
| `cie_cmf(lam)` | Analytic $\bar x,\bar y,\bar z$ on a wavelength grid (nm). |
| `illuminant_spd(lam, illuminant)` | Relative SPD for `'E'`, `'D65'`, or a temperature. |
| `xyz_to_srgb(xyz)` | CIE XYZ → gamma-encoded sRGB in `[0,1]`. |
| `visible_grid_covered(ene)` | True if the energy grid spans 380–780 nm. |

```python
import numpy as np
from PAOFLOW.graphics.color import reflectance_to_srgb

ene = np.linspace(0.05, 6.0, 600)
refl = 0.3 + 0.6 / (1.0 + np.exp((ene - 2.4) / 0.2))  # gold-like
rgb01, rgb255, hexstr = reflectance_to_srgb(ene, refl, illuminant='E')
```

### 3.3 Swatch renderer (`PAOFLOW.graphics.plot_functions`)

`plot_color_swatch(rgb01, hexstr=None, title=None, label=None)` draws a filled
patch of the color with an automatically contrasting text annotation
(black/white chosen from the swatch luminance).

---

## 4. Graphics output / generated plot menu

When a driver script is generated for an optical run, the interactive `plot.py`
menu gains a top-level entry:

```
Visible color (sRGB swatch)
```

Selecting it reads `refl_*.dat` from the output directory, averages the
available diagonal components, and displays the swatch under the equal-energy
illuminant. The reflectivity spectrum itself remains available under its own
"Reflectivity" entry.

---

## 5. Output files consumed

| File | Content |
|------|---------|
| `refl_xx.dat`, `refl_yy.dat`, `refl_zz.dat` | Normal-incidence reflectivity per principal axis (energy in eV vs. $R$). |
| `refl_xx_0.dat`, `refl_xx_1.dat`, … | Spin-resolved variants for spin-polarized runs. |

No new files are written by the color step; it is pure post-processing of the
existing reflectivity output.

---

## 6. Caveats and limitations

1. **Energy-grid coverage.** The reflectivity must span the full visible band
   (about $1.59$–$3.26$ eV). If the optical run used a smaller `emax`, the
   integral is truncated and the color is biased; `optical_color` prints a
   warning. Re-run `dielectric_tensor` with `emax` ≳ $3.3$ eV and a fine grid.
2. **Opaque-bulk model.** Only reflectance color is provided. Transmission color
   for transparent/thin films (via $e^{-\alpha d}$) is not implemented.
3. **Normal incidence.** $R$ is the normal-incidence reflectivity; angular and
   surface-roughness effects are ignored.
4. **Per-principal-axis.** Off-diagonal/optically active responses are not used;
   anisotropy is handled only through the diagonal components.
5. **Approximations.** The analytic CMFs (Wyman et al.) and the Planckian D65
   are perceptual approximations, not metrological standards.
6. **Quality of $\varepsilon(\omega)$.** The color is only as good as the
   computed dielectric function (basis, broadening `delta`, k-grid density,
   scissor/level alignment all matter).

---

## 7. Validation

The unit tests in `tests/unit/graphics/test_color.py` check:
- a perfect reflector → white `#ffffff`, a perfect absorber → black `#000000`;
- a flat gray reflectance → neutral (equal R, G, B);
- a long-wavelength reflectance band → red-dominant; short-wavelength → blue;
- output components within range; the D65 white point maps to near-white;
- CMF $\bar y$ peaks near 555 nm; visible-grid coverage detection.

A gold-like reflectance (high in the red, rolling off in the blue) yields a warm
gold such as `#f5d8a2`, consistent with expectation.

---

## 8. References

- T. Smith and J. Guild, *The C.I.E. colorimetric standards and their use*,
  Trans. Opt. Soc. **33**, 73 (1931).
- C. Wyman, P.-P. Sloan, and P. Shirley, *Simple Analytic Approximations to the
  CIE XYZ Color Matching Functions*, Journal of Computer Graphics Techniques
  **2**(2), 1 (2013).
- IEC 61966-2-1:1999, *Multimedia systems and equipment — Colour measurement and
  management — Part 2-1: Colour management — Default RGB colour space — sRGB*.

---

## 9. Conveying "shininess" (gloss) — design notes for future work

A recurring question is whether the **shininess** of a material can be added to
the color output. The short answer: the *specular* part is derivable from the
existing optical constants, but **perceptual gloss cannot be encoded in a flat
color swatch**, and *true* gloss is partly beyond the bulk dielectric function.
This section records the reasoning so the trade-offs do not have to be
rediscovered.

### 9.1 What "shininess" actually is

Perceived shininess combines two physically distinct ingredients:

1. **Specular reflectance strength and spectral tint** — how much light is
   mirror-reflected and what color that reflection has. This *is* fully
   contained in the bulk optical constants already computed ($R(\omega)$,
   $n$, $\kappa$).
2. **Surface microgeometry (roughness / BRDF)** — how *tightly* the reflection
   is concentrated into the specular lobe versus scattered diffusely. A polished
   versus a matte sample of the *same* material differ *only* here. This is
   **not** in the bulk dielectric function: the DFT calculation assumes an ideal
   flat surface, so it implicitly always describes a perfect mirror.

So a computed "gloss number" (gloss units, lobe width) is out of scope, but a
defensible "how mirror-like and how bright/tinted the reflection is" *is*
available from existing data.

### 9.2 Quantities that *are* derivable from current spectra

- **Luminous specular reflectance** $Y_R \in [0,1]$ — the CIE $\bar y$-weighted,
  illuminant-weighted reflectance, i.e. the photometric brightness of the mirror
  reflection. $Y_R \approx 0.04$ for glass, $\approx 0.9$ for polished metal.

  $$ Y_R = \frac{\int \bar y(\lambda)\,S(\lambda)\,R(\lambda)\,d\lambda}{\int \bar y(\lambda)\,S(\lambda)\,d\lambda} $$

- **Metallic vs. dielectric character** — a heuristic from the visible-window
  means of $n$ and $\kappa$ (metallic when $\bar\kappa \gtrsim \bar n$, i.e.
  absorption-dominated), or equivalently the free-carrier/Drude weight.
- **Specular-highlight tint** — the color of the highlight itself, already
  produced by the existing $R(\omega)\rightarrow$ sRGB pipeline (white for
  dielectrics, gold/copper-tinted for metals).

These reuse the CMF and illuminant machinery in `graphics/color.py` and could be
added as scalars printed alongside the swatch — **not** baked into the swatch
fill.

### 9.3 Why a flat swatch cannot show gloss

A uniform RGB patch has already collapsed all directional information into a
single diffuse-looking color. Gloss is *not* a color: it is how incident light
is redistributed by the surface. Conveying it visually therefore requires
**shading with an implied light source and geometry**, which a flat fill does
not have.

### 9.4 Ways to actually depict shininess (illustrative, not computed)

Listed from most faithful to cheapest. All require an **assumed** light position
and roughness, so they illustrate rather than measure gloss.

1. **Shaded sphere (preferred).** Render a sphere of the body color lit by one
   light, using $Y_R$ / the metallic flag to set the specular-highlight size and
   intensity. A tight bright highlight on a darker body reads as "shiny metal";
   no highlight reads as "matte." This is how material-editor swatches convey
   gloss and is the recommended future enhancement. It would be a self-contained
   addition to `plot_color_swatch` taking the color plus a gloss scalar
   (e.g. a Phong/Blinn–Phong or Cook–Torrance/GGX highlight, with roughness as an
   external input and the Fresnel term supplied by $R(\theta,\omega)$ from
   [`directional_reflectivity`](https://github.com/marcobn/PAOFLOW)).
2. **Gradient + highlight strip.** A vertical luminance gradient of the body
   color with a bright specular band whose width/intensity scales with $Y_R$.
   Conveys gloss without a full 3D render.
3. **Environment reflection.** Tint a small synthetic environment (e.g. a horizon
   gradient) by $R(\omega)$ and composite it onto the shape. Most "real"-looking
   for metals, but the most work and the most assumptions.

### 9.5 What stays out of reach

Anything requiring a **surface-roughness model or a measured/assumed BRDF**:
gloss units (e.g. ASTM D523 60° gloss), specular-lobe width, haze, orange-peel.
The standard route for a rendered look is a Cook–Torrance/GGX microfacet model
that takes the Fresnel $R(\theta,\omega)$ as its $F$ term plus an *external*
roughness parameter — the roughness is an input, not a PAOFLOW-computed quantity.

### 9.6 Recommendation

Keep reporting the honest, computed quantity — the **body color** — optionally
augmented with $Y_R$ and the metallic/dielectric character as **printed
numbers**. If a visual gloss cue is later desired, implement the **shaded-sphere**
swatch (9.4.1) as an opt-in rendering mode, clearly documented as illustrative
(assumed light + roughness), not a computed gloss measurement.
