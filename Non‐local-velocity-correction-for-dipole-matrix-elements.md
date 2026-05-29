# Non-local pseudopotential velocity correction

**Status:**
- **Scalar / spinless path (Phases 1–4):** LANDED — `nonlocal_velocity=True`
  produces cubic-isotropic $\varepsilon_{\alpha\alpha}$ on Cu matching
  `epsilon.x` (peak ≈ 32 near 1.7 eV, secondary ≈ 20 near 4.5 eV). Default
  injection sign calibrated to **+1**.
- **Ad-hoc SOC path (`pf.spin_orbit(...)` on a scalar-relativistic UPF):**
  LANDED — same scalar Δp is tiled block-diagonally in spin inside
  `inject_into_dHksp` (`spinor=True` branch). Verified on Pt via adhoc-SO.
  Default injection sign **+1**.
- **Fully-relativistic UPF (`dftSO=True` w/o adhoc_SO): LANDED (Option A,
  jm-kspace).** Δp is now built **directly in the $(j, m_j)$-coupled basis**
  by `build_nonlocal_velocity_jm_kspace` and is the **default** path for
  fully-relativistic UPFs (`compute_nonlocal_velocity_jm_on_grid`). After the
  `_jm_shell_transform` conjugation fix (covariance alignment with the bare
  $H_k$, see Phase E) it restores **cubic isotropy to machine precision**
  ($\varepsilon_{xx}=\varepsilon_{yy}=\varepsilon_{zz}$, 0.00% spread) and
  reproduces QE `epsilon.x` $\varepsilon(\omega)$ **and** the spin-Hall
  conductivity on Pt_REL. The jm-kspace path uses injection **sign $=-1$**
  (auto-selected; opposite convention from the scalar path — see Phase E).
  Two legacy paths remain reachable for diagnostics: `NL_SCALAR_TILE=1`
  (scalar Δp tiled block-diagonally; an approximation) and `NL_JM_ROTATION=1`
  (Phase D scalar→jm spin-trace; breaks cubic isotropy).


**Owners:** —
**Related tickets:** —
**Related examples:** [examples/qe_examples/example17_Al_epsilon](../examples/qe_examples) (baseline OK), example17_Cu_epsilon (motivating case, now matches QE), Pt_REL (fully-relativistic; lives in personal workspace, not in repo)

## Problem statement

PAOFLOW's velocity / momentum-matrix-element operator is built from the
$\mathbf{k}$-derivative of the projected PAO Hamiltonian:

$$
p_{nm,\alpha}^{\mathrm{PAO}}(\mathbf{k})
   = \langle n_\mathbf{k}|\, \partial H^{\mathrm{PAO}}/\partial k_\alpha \,|m_\mathbf{k}\rangle
$$

(see [src/PAOFLOW/hamiltonian/do_gradient.py](../src/PAOFLOW/hamiltonian/do_gradient.py),
[src/PAOFLOW/hamiltonian/do_momentum.py](../src/PAOFLOW/hamiltonian/do_momentum.py)).

For a **non-local** pseudopotential the gauge-invariant momentum operator that
enters the optical, Hall, and Boltzmann matrix elements is

$$
\hat{\mathbf{p}}^{\mathrm{full}} = \hat{\mathbf{p}}
    + \frac{m}{i\hbar}\bigl[\hat V_{\mathrm{NL}},\hat{\mathbf{r}}\bigr]
$$

The second term is **absent** from $\partial H^{\mathrm{PAO}}/\partial \mathbf{k}$
because $V_{\mathrm{NL}}$ is non-local in real space and the projection onto the
PAO subspace does not reproduce $[V_{\mathrm{NL}},\mathbf{r}]$ correctly.
Empirically this manifests as a ~2× underprediction of the Cu $d\!\to\! s$
$\varepsilon_2$ peak at 1.7 eV against `epsilon.x` (Quantum ESPRESSO), and is
expected to affect AHC/SHC for heavy elements as well.

## What needs to change

Add an optional correction term to `arrays['dHksp']` between the
`gradient()` and `momenta()` steps:

$$
\Delta p_{\mu\nu,\alpha}(\mathbf{k})
   = \frac{m}{i\hbar}\,\bigl\langle \varphi^{\mathrm{PAO}}_{\mu,\mathbf{k}} \big|
       \bigl[V_{\mathrm{NL}},\,r_\alpha\bigr] \big|
       \varphi^{\mathrm{PAO}}_{\nu,\mathbf{k}}\bigr\rangle
$$

For a separable Kleinman-Bylander form
$V_{\mathrm{NL}}=\sum_{ij}|\beta_i\rangle D_{ij}\langle\beta_j|$ this is

$$
\Delta p_{\mu\nu,\alpha}(\mathbf{k})
   = \frac{m}{i\hbar} \sum_{ij} D_{ij}\!\left[
       \langle\beta_i|\varphi_{\mu,\mathbf{k}}\rangle\,
       \langle r_\alpha \beta_j|\varphi_{\nu,\mathbf{k}}\rangle^{*}
     - \langle r_\alpha \beta_i|\varphi_{\mu,\mathbf{k}}\rangle\,
       \langle\beta_j|\varphi_{\nu,\mathbf{k}}\rangle^{*}
     \right]
$$

## Scope

| Property | File | Sensitivity |
|---|---|---|
| ε₁, ε₂, EELS, ε(iω) | [response/do_epsilon.py](../src/PAOFLOW/response/do_epsilon.py) | HIGH for d-metals |
| Anomalous + Spin Hall σ | [response/do_Hall.py](../src/PAOFLOW/response/do_Hall.py) | HIGH |
| Rashba-Edelstein | [response/do_rashba_edelstein.py](../src/PAOFLOW/response/do_rashba_edelstein.py) | MED |
| k·p effective mass | [spectrum/do_band_curvature.py](../src/PAOFLOW/spectrum/do_band_curvature.py) | MED |
| Adaptive smearing | [spectrum/do_adaptive_smearing.py](../src/PAOFLOW/spectrum/do_adaptive_smearing.py) | LOW (diagonal only) |
| BoltzTraP2 export | [writers/write4bt2.py](../src/PAOFLOW/writers/write4bt2.py) | MED-HIGH |
| Boltzmann velkp | [PAOFLOW.py](../src/PAOFLOW/PAOFLOW.py) (≈L1950) | LOW-MED |
| k-path velocity / mass | [topology/do_topology.py](../src/PAOFLOW/topology/do_topology.py) | MED |

**Invariants** to assert in regression tests:
- Group velocity $dE_n/d\mathbf{k}$ is unchanged (Hellmann-Feynman: the
  diagonal of `pksp` only sees the local part).
- f-sum-rule plasmon $\omega_p$ is conserved (oscillator-strength
  redistribution only).
- TRS: $p_{nm}(-\mathbf{k}) = p_{nm}^{*}(\mathbf{k})$ in non-magnetic systems.

## Implementation outline (as built)

All phases were carried out in the module
[src/PAOFLOW/hamiltonian/nonlocal_velocity.py](../src/PAOFLOW/hamiltonian/nonlocal_velocity.py)
(single file, not the originally-planned `do_nonlocal_velocity.py`) plus a
driver method on `PAOFLOW`.  No split of `gradient_and_momenta()` was needed:
the correction is injected between `do_gradient` and `do_momentum` *inside*
that method, gated by `attr['nonlocal_velocity']`.

Key design choices that survived contact with the code:
- **Real-space two-center route** (Phase 3b) was chosen over re-using
  QE's projected `betapsi`; the PAO basis is built independently of the
  scf wavefunctions and the two-center integral is tractable analytically
  through the spherical-harmonic expansion.
- **The PAO catalog reads from `arry['atomic_basis']`** (the basis PAOFLOW
  actually builds, e.g. 31 orbitals for Cu `extended`), not from `upf.pswfc`.
  Mismatched catalogs were the cause of an early shape error on injection.
- **MPI partitioning** uses `scatter_full` from rank 0; the original
  `gather_scatter` attempt double-counted ranks because every rank held a
  full copy of $\Delta p$.
- **Sign / prefactor** are pinned via two `attr` knobs
  (`nonlocal_velocity_inject`, `nonlocal_velocity_sign`) plus method
  kwargs. `nonlocal_velocity_sign` is **unset by default** and auto-resolves
  per path (`+1` scalar / ad-hoc-SO, `-1` fully-relativistic jm-kspace);
  set it explicitly only to override the calibrated per-path default.

See the **Development log** below for the chronological breakdown.

## Public API

```python
# enable directly from the gradient_and_momenta() call (preferred)
pf = PAOFLOW.PAOFLOW(savedir=..., outputdir=...)
pf.projections(configuration='extended', basispath=..., internal=True)
pf.projectability()
pf.pao_hamiltonian()
pf.pao_eigh()

pf.gradient_and_momenta(
    nonlocal_velocity=True,          # build Δp and inject it (inject
                                     # defaults to True when enabled here)
    # nonlocal_velocity_inject=True, # explicit; defaults to nonlocal_velocity
    # nonlocal_velocity_sign=None,   # None -> per-path default
)
pf.dielectric_tensor(...)
```

Legacy DataController-driven enablement (still supported; explicit
`gradient_and_momenta` kwargs override these):

```python
attr = pf.data_controller.data_dicts()[1]
attr['nonlocal_velocity']        = True   # build Δp
attr['nonlocal_velocity_inject'] = True   # add it to dHksp
# attr['nonlocal_velocity_sign']  is unset by default and auto-resolves per
# path: +1 (scalar / ad-hoc-SO) or -1 (fully-relativistic jm-kspace).
# Set it explicitly only to override the calibrated per-path default.

pf.gradient_and_momenta()                 # gate fires here
pf.dielectric_tensor(...)
```


Direct call (no gate):

```python
pf.nonlocal_velocity_correction(
    q_max=15, n_q=300, pao_tol=1e-3,
    units='rydberg', inject=True, sign=None,   # None -> per-path default
)
# arry['Delta_pksp']  : (snktot, 3, nawf, nawf)  complex
# arry['dHksp']       : modified in place when inject=True
```

Low-level helpers (all exported from
[src/PAOFLOW/hamiltonian/nonlocal_velocity.py](../src/PAOFLOW/hamiltonian/nonlocal_velocity.py)):
`load_beta_projectors`, `load_pao_orbitals`, `enumerate_nl_pairs`,
`build_nl_real_space_tables`, `compute_nonlocal_velocity_on_grid`,
`build_nonlocal_velocity_kspace`, `inject_into_dHksp`.

## Development log

### Phase 1 — Harness (landed)
- [tests/unit/hamiltonian/test_velocity_hellmann_feynman.py](../tests/unit/hamiltonian/test_velocity_hellmann_feynman.py) — 4/4 pass.
- [tests/integration/qe/dielectric_metrics.py](../tests/integration/qe/dielectric_metrics.py) + unit harness — 9/9 pass.
- [tests/integration/qe/test_dielectric_vs_qe.py](../tests/integration/qe/test_dielectric_vs_qe.py) — Al + Cu PASS; Si skipped pending QE refs.
- Baseline PF/QE ratios captured in
  [tests/integration/qe/dielectric_baseline.json](../tests/integration/qe/dielectric_baseline.json) (`rel_tol=0.02`):
  - Al $\varepsilon_2$ peak  103.4 / 117.1 = **0.88**
  - Cu $\varepsilon_2$ peak   15.49 / 32.25 = **0.48** ← motivating gap
  - Cu EELS peak              0.633 / 0.332 = **1.91** ← too tall
- Run via `PAOFLOW_DIELECTRIC_BENCHMARK_DIR=/path/to/qe_examples`.

### Phase 3a — UPF β / Dij parser + `load_beta_projectors` (landed)
- [src/PAOFLOW/inputs/read_upf.py](../src/PAOFLOW/inputs/read_upf.py) added
  `_read_nonlocal_v2()`; UPF v2 now exposes `self.beta`
  (list of `{l, wfc, cutoff_index, cutoff_radius, label}`) and `self.dion`
  (`nproj × nproj`, real, **Hartree** — Ry/2 applied on read). UPF v1 is a
  stub (`beta=[]`, `dion=None`) — no v1 sample in repo.
- `nonlocal_velocity.py` defines `BetaSpeciesData`, `BetaSiteData`,
  `BetaCatalog`. `load_beta_projectors(dc)` reads each UPF once from
  `attr['fpath']`, rejects non-NC pseudos, exposes
  `total_nproj_radial = Σ nproj` and `total_nproj_lm = Σ (2l+1)`.
- **QE convention pin:** `PP_BETA` stores $r\,\beta_l(r)$ on its r mesh,
  padded with zeros past `cutoff_index`. The consumer divides by `r`
  (careful at the origin) before integrating.
- Tests: [tests/unit/inputs/test_read_upf_nonlocal.py](../tests/unit/inputs/test_read_upf_nonlocal.py) 14/14
  (Si_ONCV, Si_TM, Mn); [tests/unit/hamiltonian/test_nonlocal_velocity_loader.py](../tests/unit/hamiltonian/test_nonlocal_velocity_loader.py) 7/7.

### Phase 3b — Real-space two-center machinery (landed)
- [src/PAOFLOW/hamiltonian/_two_center.py](../src/PAOFLOW/hamiltonian/_two_center.py):
  - `radial_bessel_transform(r, f, l, q)` → $J_l(q) = \int R(r) j_l(qr) r^2 dr$.
  - `two_center_overlap_ss(rA,fA, rB,fB, R)` → $(2/\pi)\int q^2 J_A J_B j_0(qR) dq$.
  - `real_spherical_harmonic(l, m, vec)` — tesseral (Condon–Shortley
    cancelled), $l \le 6$.
  - `real_gaunt_coefficient(lA,mA, lB,mB, L,M)` (`@lru_cache`) — Gauss-Legendre(32)
    × uniform-φ(65) quadrature on a pre-built sphere grid; selection rules
    (triangle + parity) short-circuit to 0.
  - `two_center_overlap(rA,fA,lA,mA, rB,fB,lB,mB, R, q_max=20, n_q=600)`
    $\to 8 \sum_{LM} i^{l_A-l_B-L} G \cdot Y_{LM}(\hat R)\cdot I_L(R)$;
    $i^{...}$ is real on parity-allowed terms.
  - Dipole-weighted variant for $\langle f_A | r_\alpha | f_B(\cdot-R)\rangle$ done.
- **PAO orbital catalog** (`load_pao_orbitals`):
  - Dataclasses `PAOChannelData`, `PAOSpeciesData`, `PAOOrbitalEntry`,
    `PAOSiteData`, `PAOCatalog`.
  - QE → standard $m$ mapping via `qe_m_index_to_std(qe_m, l)`:
    `1 → 0`, `2k → +k`, `2k+1 → -k`.
  - `_upf_wfc_to_radial` divides $r R$ by $r$ ($l=0$ linear extrap at
    origin; zero for $l\ge 1$). USPP rejected.
  - **Pivot:** the loader was rewritten to read from `arry['atomic_basis']`
    (the basis PAOFLOW actually builds; e.g. Si `extended` = 44 orbitals,
    Cu `extended` = 31 orbitals) rather than `upf.pswfc` (8 orbitals for Si).
    BASIS/<elem>/<shell>.dat files store $r\,R(r)$ just like UPF, so
    `_upf_wfc_to_radial` works for both. Pre-built basis is exposed by
    `projections()` writing `arry['atomic_basis'] = basis`.
  - Helper `_channels_from_atomic_basis` builds channels + a single r-mesh
    per species (raises if mixed meshes); `_trapezoid_weights` synthesises
    `rab`. Legacy `_channels_from_upf` path retained for unit tests.
- **Real-space ΔR enumeration**:
  - `pao_cutoff_radius` (numerical $r_c$ where $|rR|$ drops below
    `tol × peak`), `site_beta_cutoff`, `site_pao_cutoff`,
    `_lattice_search_bounds` (auto $N_1 N_2 N_3$ from interplanar spacings
    $h_i = 1/|b_i|$).
  - `NLPair` frozen dataclass + `enumerate_nl_pairs(...)`.
  - Geometry pin: `a_vectors_cart = arry['a_vectors'] * attr['alat']`.
  - Si diamond at `alat=10.2` Bohr gives 318 pairs across shells
    [0, 4.417, 7.212, 8.457, 10.2, …]; **PAO tail $r_c \sim 15$ Bohr** for
    Si 3P — use `pao_tol=1e-3` to keep the table tractable.
- **Real-space tables**:
  - `NLRealSpaceTables(pairs, S_bp, S_rbp, beta_lm_per_site, pao_per_site)`.
  - `S_bp[k]` shape `(n_β_lm(I), n_PAO(J))`; `S_rbp[k]` shape
    `(3, n_β_lm(I), n_PAO(J))`, already including the geometry term
    $M_\alpha(d) + (\tau_I)_\alpha\,S_{bp}$.
  - `build_nl_real_space_tables(...)` with **caching** of radial Bessel
    transforms per `(species, channel)` (and per `(species, channel, L')`
    with $L' \in \{|l-1|, l+1\}$ for the dipole) on a shared `q_grid`.
  - Without cache the Si crystal would take ~50 min; with cache 17.5 s
    (`q_max=15, n_q=300, pao_tol=1e-3`). Unit test wall-time 9.7 s → 0.74 s
    (~13×). **A second caching layer (per-ΔR-pair memoization of $I_L$,
    $j_L(qR)$, $Y_{LM}$) was later added — see Phase F — cutting the Pt_REL
    correction from 161.5 s to 8.6 s.**
- **Convention pin:** `two_center_overlap` returns the overlap of the
  *full* $\psi = R(r) Y_{lm}$, so synthetic-Gaussian s⊗s gates expect a
  $Y_{00}^2 = 1/(4\pi)$ factor.
- Tests: `test_two_center.py` 9/9, `test_two_center_general.py` 24/24
  (Y_lm orthonormality, Gaunt parity/triangle, 7 brute-force-3D-quadrature
  comparisons), `test_two_center_precomputed.py` 14/14,
  `test_nonlocal_velocity_pairs.py` 15/15,
  `test_nonlocal_velocity_tables.py` 10/10,
  `test_nonlocal_velocity_pao_loader.py` 33/33.

### Phase 3c — k-space NL velocity operator (landed)
- `_dion_lm_expanded(site)` — block-diagonal expansion of $D^I_{ij}$ to LM
  (Kronecker $\delta$ in $l$, scalar in $m$), Hartree units.
- `assemble_beta_projections_k(beta_cat, pao_cat, tables, k_cart) → (P_list, Pα_list)`
  — Fourier-sum `S_bp` / `S_rbp` over $\Delta\mathbf{R}$ (cart k in 1/Bohr,
  $\Delta\mathbf{R}$ in Bohr, no $2\pi$):
  $P_I(\mathbf{k})[i_{lm}, \mu] = \sum e^{i\mathbf{k}\cdot\Delta\mathbf{R}} S_{bp}$.
- `build_nonlocal_velocity_kspace(..., units='hartree'|'rydberg') → dP[nk,3,nawf,nawf]`
  complex — assembles
  $\Delta p_\alpha(\mathbf{k}) = -i\sum_I [P^\dagger D P^\alpha - P^{\alpha\dagger} D P]$
  (Hartree) or $-2i\sum_I[\cdots]$ (Rydberg). Anti-Hermitian bracket × $-i$
  → Hermitian; verified.
- [tests/unit/hamiltonian/test_nonlocal_velocity_kspace.py](../tests/unit/hamiltonian/test_nonlocal_velocity_kspace.py) 14/14: D_lm shape/symmetry,
  `iter_beta_lm` order match, $P(\Gamma)$ = real block sum, $P(-\mathbf{k}) = P(\mathbf{k})^{*}$,
  shape gates, dipole-required gate, bad k shape, $\Delta p$ Hermiticity,
  TRS $\Delta p(-\mathbf{k}) = -\Delta p(\mathbf{k})^{*}$, $\Delta p(\Gamma)$
  purely imaginary, Ry = 2× Ha, linearity in D.

### Phase 3d — driver wiring + gate (landed)
- `compute_nonlocal_velocity_on_grid(beta_cat, pao_cat, tables, kgrid_2pi_alat, alat, *, units='rydberg')`
  — accepts PAOFLOW-native `arry['kgrid']` shape `(3, nktot)` or `(nktot, 3)`,
  multiplies by $2\pi/\mathrm{alat}$ to get $\mathbf{k}$ in 1/Bohr, calls
  `build_nonlocal_velocity_kspace`.
- `PAOFLOW.nonlocal_velocity_correction(q_max=15, n_q=300, pao_tol=1e-3, units='rydberg', inject=False, sign=+1)`:
  - Caches `_NL_beta_catalog`, `_NL_pao_catalog`, `_NL_pairs`, `_NL_tables`
    on the `DataController` for repeat calls.
  - Stores `arry['Delta_pksp']` (per-rank slab).
  - If `inject=True`, calls `inject_into_dHksp` with the calibrated sign.
- `gradient_and_momenta` gate, between `do_gradient` and `do_momentum`:
  ```python
  if attr.get('nonlocal_velocity', False):
      self.nonlocal_velocity_correction(
          inject=attr.get('nonlocal_velocity_inject', False),
          sign=int(attr.get('nonlocal_velocity_sign', +1)),
      )
  ```
- `utils/module_prerequisites.py`: `nonlocal_velocity_correction` requires
  `gradient_and_momenta`.
- [tests/unit/hamiltonian/test_nonlocal_velocity_driver.py](../tests/unit/hamiltonian/test_nonlocal_velocity_driver.py) — 11/11 (prereq registration,
  `(3,N)` layout acceptance, low-level equivalence, Ha vs Ry factor-2,
  bad-layout reject, Si 2×2×2 Hermiticity, stubbed PAOFLOW exercises:
  inject toggles, sign toggle, units factor, catalog caching).

### Phase 4 step 1 — `inject_into_dHksp` (landed)
- `RYDBERG_IN_EV = 13.605693122994`.
- `inject_into_dHksp(dHksp, delta_pksp, *, units='rydberg', sign=+1)`
  adds `sign * λ * delta_pksp` to every spin channel of `dHksp` in place;
  $\lambda = $ `RYDBERG_IN_EV` (Ry) or $2\lambda$ (Ha). Validates
  units / sign / rank / shape.
- [tests/unit/hamiltonian/test_nonlocal_velocity_inject.py](../tests/unit/hamiltonian/test_nonlocal_velocity_inject.py) — 13/13.

### Phase 4 step 2 — gate plumbing (landed)
- `attr['nonlocal_velocity_inject']` (bool, default `False`) → `inject` kwarg.
- `attr['nonlocal_velocity_sign']` (int ±1, default `+1` after calibration)
  → `sign` kwarg.
- Driver test count 6 → 11.

### Phase 4 step 3 — empirical calibration (landed)
Driver: [scripts/calibrate_nonlocal_velocity.py](../scripts/calibrate_nonlocal_velocity.py) (patches `main.py` per-label outputdir;
QE refs in `examples/qe_examples/{example15, example17_Al_epsilon, example17_Cu_epsilon}`).

Initial sweep (before the Y_lm fix below):

| System | baseline | sign = −1 | sign = +1 |
|---|---|---|---|
| Si  (example15)         | 0.8698 | 0.8987 | 0.8444 |
| Cu  (example17_Cu_eps)  | 0.4803 | **0.7487** | 0.4500 |
| Al  (example17_Al_eps)  | — (semi-local UPF; loader rejects non-NC) | | |

This suggested `sign = -1` and motivated digging deeper into Cu (target ≥ 0.85).
The missing 0.10 was traced to a basis-convention bug (next two phases).

### Phase 4 step 4 — Cu cubic-symmetry bug + MPI (landed)

**Symptoms.** Cu `eps_xx`, `eps_yy`, `eps_zz` were unequal (FCC ⇒ should be
identical) once the NL correction was on. The naive MPI port also hit
`shape mismatch: dHksp[:4]=(341, 3, 31, 31) vs delta_pksp=(4092, 3, 31, 31)`.

**MPI fix** (in `PAOFLOW.nonlocal_velocity_correction`): the original code
used `gather_scatter`, which assumes each rank holds a *different* chunk of
the array; in our case every rank holds an identical full $\Delta p$ copy,
so the output came out `size × per_rank` (12× too big). Replaced with:

```python
from .utils.communication import scatter_full
if attr.get('mpisize', 1) > 1:
    if self.rank == 0:
        dP_local = scatter_full(np.ascontiguousarray(dP), attr['npool'])
    else:
        dP_local = scatter_full(None, attr['npool'])
else:
    dP_local = dP
arry['Delta_pksp'] = dP_local
```

`scatter_full(arr, npool, sroot=0)` broadcasts the shape from `sroot` and
chunks axis 0 via the canonical `load_balancing` idiom — the correct
primitive when the source array lives on rank 0 only. After this fix
`mpirun -np 12 python main_nlv.py` runs to completion.

**Y_lm convention bug — root cause.** PAOFLOW's `calc_ylmg`
(`do_atwfc_proj.py`) uses a tesseral convention with the Condon–Shortley
phase **kept**, so for odd $|m|$ the sign flips relative to the standard
tesseral harmonics used everywhere else:

```
Y_{1,+1} = - n1·k_x     (PF)        vs.    + √(3/4π) x/r   (standard)
Y_{1,-1} = - n1·k_y     (PF)        vs.    + √(3/4π) y/r   (standard)
Y_{1, 0} = + n1·k_z     (PF)        vs.    + √(3/4π) z/r   (standard)
```

Same pattern recurs for $d_{xz}, d_{yz}$ and the odd-$|m|$ $f$ orbitals.
Let $D = \mathrm{diag}(s_\mu)$ with $s_\mu = -1$ if $|m_\mu|$ is odd and
$+1$ otherwise. Then PAOFLOW's PAO objects relate to the standard ones by
$H^{\mathrm{PF}} = D\, H^{\mathrm{std}}\, D$, and likewise for `dHksp` and
the band velocities.

The NL module's `_two_center.real_spherical_harmonic` uses the standard
tesseral convention. So $\Delta p$ as built lives in the *standard* basis,
while `dHksp` lives in the *PAOFLOW* basis — mixing them broke cubic
isotropy. The fix is to conjugate $\Delta p$ by $D$ before injecting:

```python
# end of build_nonlocal_velocity_kspace
pao_sign = np.array(
    [-1.0 if (abs(orb.m) % 2 == 1) else 1.0 for orb in pao_catalog.basis],
    dtype=float,
)
dP *= pao_sign[None, None, :, None] * pao_sign[None, None, None, :]
```

**Verification.**
- *Cubic-permutation test.* For $k_0 \to C_3[111]\,k_0$ the norms
  $\|\Delta p_x(k_0)\| = \|\Delta p_y(C_3 k_0)\| = \|\Delta p_z(C_3^2 k_0)\|$
  to machine precision — $\Delta p$ is intrinsically cubic-symmetric.
- *$\Gamma$ s-p matrix element pattern.* Both $\Delta p$ and the native
  `dHksp` show $\langle s | v_x | p_x\rangle = \langle s | v_y | p_y\rangle = -\langle s | v_z | p_z\rangle$
  (the PAOFLOW-basis fingerprint). With the `pao_sign` post-multiply, $\Delta p$
  lands in the same basis as `dHksp`.
- *End-to-end.* Cu $\varepsilon_2$ is cubic-isotropic and matches QE
  `epsilon.x`: peak ≈ 32 near 1.7 eV, secondary ≈ 20 near 4.5 eV.

**Sign re-calibration.** With the Y_lm fix in place the previous sign
verdict was inverted: the correct injection sign is **+1**, not −1. Both
default sites were updated (`inject_into_dHksp(..., sign: int = +1)` and
`attr.get('nonlocal_velocity_sign', +1)` in `gradient_and_momenta`).

### Phase 4 step 5 — ad-hoc SOC support (landed)

**Path.** `pf.spin_orbit(...)` on a scalar-relativistic UPF doubles `dHksp`
from `(nk, 3, n_s, n_s, 1)` to `(nk, 3, 2·n_s, 2·n_s, 1)` by a block-diagonal
spinor tile `diag(H, H)` plus an empirical $\lambda\,L\cdot S$ correction.
The NL Δp is intrinsically spinless (it lives in the scalar tesseral basis),
so the consistent injection is the same tile applied to Δp.

**Implementation.** `inject_into_dHksp` detects the dimension doubling and
branches on `nawf_dH == 2·nawf_dP` → `spinor=True`: it adds
`sign·λ·Δp` into the upper-left and lower-right `n_s × n_s` diagonal
blocks and leaves the off-diagonal spinor blocks untouched. The
spinless branch (`nawf_dH == nawf_dP`) is preserved for non-SOC runs.

**Verification.** Pt FCC with `pf.spin_orbit(...)` + `nonlocal_velocity=True`
reproduces cubic-isotropic $\varepsilon_{\alpha\alpha}$ and matches the
scalar-only Pt reference shape; no convention surprises (the doubled basis
is literally two copies of the scalar tesseral basis, so the `pao_sign`
post-multiply applied in `build_nonlocal_velocity_kspace` carries through
unchanged).

### Phase D — fully-relativistic UPF, jm-rotation attempt (implemented, disabled by default)

**Setup.** `dftSO=True` (without `adhoc_SO`) drives PAOFLOW through
`build_aewfc_basis`, which builds a 62-entry `atomic_basis` for Pt (`twice=2`
per-shell duplicates, $n_s = 31$). `assign_jm` then assigns a composite
$(j, m_j)$ index per basis entry: per shell, the $j = l-\tfrac{1}{2}$
sub-block is laid out first (size $2l$) followed by the $j = l+\tfrac{1}{2}$
sub-block (size $2l+2$). `dHksp` ends up `(nk, 3, 62, 62, 1)` in this
$(j, m_j)$-coupled basis — **not** the `[up; dn] σ-slow` doubling that
the adhoc-SO branch produces.

**Approach.** The scalar Δp built by `build_nonlocal_velocity_kspace`
remains in the $n_s = 31$ scalar tesseral basis. To inject it into the
62-basis $\mathrm{dHksp}$ we constructed a unitary
$T \in \mathbb{C}^{62 \times 62}$ mapping the spinor-doubled scalar basis
$[\text{up}_{n_s}; \text{dn}_{n_s}]$ to the $(j, m_j)$ basis ordered by
`assign_jm`. The rotation is the spin-trace

$$
\Delta p_{jm}(\mathbf{k})
   = T_{\uparrow}\,\Delta p_{\mathrm{scalar}}(\mathbf{k})\,T_{\uparrow}^{\dagger}
   + T_{\downarrow}\,\Delta p_{\mathrm{scalar}}(\mathbf{k})\,T_{\downarrow}^{\dagger},
$$

where $T_\sigma$ is the $\sigma$-spinor row of the global $T$ and
$\Delta p_{\mathrm{scalar}}$ is used in both spin channels (PAOFLOW shares
the same scalar radial PAO between the two $j$ sub-shells, so the
j-averaged scalar Δp is the only consistent choice without a second
radial channel from the rel-UPF).

**Code (gated behind `NL_JM_ROTATION=1`):**

- `hamiltonian/nonlocal_velocity.py::build_jm_transformation_matrix(
  atomic_basis_jm, basis_scalar)` — per-shell:
  $T_{\text{shell}} = C_{l} \cdot \mathrm{block\text{-}diag}(U_l, U_l)$,
  scattered into the global 62-basis using the `[up_{n_s}; dn_{n_s}]`
  spinor convention on input.
- `hamiltonian/nonlocal_velocity.py::rotate_dp_to_jm(dp_scalar, T)` — spin-trace.
- `projection/do_atwfc_proj.py::tesseral_to_ylm_matrix(l)` — per-shell unitary
  $U_l$ from PAOFLOW-tesseral to standard complex $Y_{lm}$, built by
  one-hot probing `calc_ylmg_complex_0`.
- `projection/do_atwfc_proj.py::clebsch_jm_matrix(l)` — per-shell Clebsch–Gordan
  $C_l$ from $|l, m_l, \sigma\rangle$ to $|j, m_j\rangle$, built by one-hot
  probing `calc_ylmg_so`. Output rows ordered as `assign_jm` ($j = l-\tfrac{1}{2}$
  first then $j = l+\tfrac{1}{2}$); columns ordered $(m_l + n_l \sigma)$
  with $\sigma \in \{0 = \uparrow, 1 = \downarrow\}$.
- `PAOFLOW.py::nonlocal_velocity_correction` — drives the rotation when
  `NL_JM_ROTATION=1`; default is the spinless (`spinor=True` tile) path.

**Tests.** 62 unit tests across
[tests/unit/projection/test_jm_helpers.py](../tests/unit/projection/test_jm_helpers.py)
and the Phase C / D driver tests (unitarity of $T_{\text{shell}}$,
per-$l$ block structure, ordering invariants, spin-trace Hermiticity,
$T^{\dagger} T = \mathbb{1}_{62}$, eigenvalue match of
$T \cdot \mathrm{diag}(\Delta p_s, \Delta p_s) \cdot T^{\dagger}$ vs the
spinor-doubled scalar Δp).

**Why it's disabled by default.** On Pt_REL with `Pt.rel-pbe-n-kjpaw_psl`,
fcc, alat = 7.42 Bohr, 12×12×12 k-grid:

| Run | $\omega_p^{xx}$ (eV) | $\omega_p^{yy}$ (eV) | $\omega_p^{zz}$ (eV) |
|---|---|---|---|
| Baseline (no NL)          | 15.720 | 15.720 | 15.720 |
| Scalar tile (default)     | 15.753 | 15.878 | 16.011 |
| Phase D jm-rotation       | **17.937** | **13.904** | **17.937** |
| QE `epsilon.x` ref        | 13.904 | 13.904 | 13.904 |

The jm-rotation hits the QE plasmon frequency on one Cartesian component
($yy$, the $m = -1$ direction in PAOFLOW's tesseral convention) but breaks
cubic isotropy by ~28% (the $x \leftrightarrow z$ symmetric inflation is
the tell-tale of a residual basis mismatch). The scalar-tile path is
within ~1.6% of cubic isotropy and the full $\varepsilon(\omega)$ overlaps
the QE curve, so it ships as the default for fully-relativistic UPFs.

**Suspected root cause** (unresolved; Phase D code kept for follow-up):
the $(j, m_j)$ slot ordering inside `assign_jm` and the spinor layout of
the input to $T$ are by construction consistent with the `[up; dn]`
σ-slow doubling that the rotation expects, **but** `dHksp[:62, :62]`
is not literally that doubling — it is the basis in which
`build_aewfc_basis` already coupled the two $j$ sub-shells. Rotating a
`diag(dp_s, dp_s)` block into that basis is therefore not the identity
spin-trace it would be in a clean σ-slow basis, and the residual cubic
break is the geometric mismatch between the two conventions. A clean
fix requires either (a) building Δp directly in the j-coupled β-projector
basis from the rel-UPF (which carries separate $\beta_{j=l\pm\tfrac{1}{2}}$
channels with proper CG spinor coupling — see *Option A* in **Outstanding
work**), or (b) reconstructing the explicit basis-relation matrix
between PAOFLOW's `atomic_basis` and the σ-slow doubling and folding it
into $T$. Option (a) is the cleaner long-term route; QE's `epsilon.x`
already computes the matrix element directly in the plane-wave basis
and bypasses both.

### Phase E — Option A jm-kspace builder (LANDED, default for `dftSO=True`)

**What changed.** The Phase D follow-up ("Option A") is now implemented and
is the **default** path for fully-relativistic UPFs. Instead of rotating a
scalar Δp into the $(j, m_j)$ basis, Δp is assembled **directly** in the
$(j, m_j)$-coupled relativistic basis used by `dHksp`, so no scalar→jm
spin-trace is needed and the j-dependence of the NL operator is preserved.

**Code:**
- `hamiltonian/nonlocal_velocity.py::build_nonlocal_velocity_jm_kspace`
  — builds $\Delta p_\alpha(\mathbf{k})$ of shape
  `(nk, 3, 2·total_nlm, 2·total_nlm)` directly in the relativistic basis
  ($n_r = 2 n_s$). Applies `dP *= -1j` and the `×2` Rydberg factor.
- `hamiltonian/nonlocal_velocity.py::compute_nonlocal_velocity_jm_on_grid`
  — grid driver (mirrors the scalar `compute_nonlocal_velocity_on_grid`).
- `hamiltonian/nonlocal_velocity.py::_jm_shell_transform(l)` — per-shell
  $(j, m_j)$ transform used by the builder.
- `PAOFLOW.py::nonlocal_velocity_correction` — selects the jm-kspace path
  via `jm_kspace = fully_rel and not NL_SCALAR_TILE and not NL_JM_ROTATION`.

**Covariance / conjugation fix (the cubic-isotropy bug).** The jm Δp built
by the original `_jm_shell_transform` was covariant under
$D_+ = \mathrm{diag}(e^{+i m_j \pi/2})$ while the eigenstates from the bare
$H_k$ are covariant under $D_-$ (the opposite sign). This mismatch left
$\langle\psi|\Delta p|\psi\rangle$ mis-rotated and produced
$\varepsilon_{xx}=\varepsilon_{zz}\neq\varepsilon_{yy}$ (~28–30% spread; the
$x\!\leftrightarrow\!z$ symmetric inflation tell-tale). Root cause: the
Clebsch–Gordan convention used to build $H_k$ takes the complex-conjugate
spinor/$Y_{lm}$ phase relative to `clebsch_jm_matrix` +
`tesseral_to_ylm_matrix`. **Fix:** `_jm_shell_transform` now returns
`np.conj(C @ W_spin)` (was `C @ W_spin`), which flips the Δp covariance
$D_+ \to D_-$ to match $H_k$ (verified to $7.5\times10^{-16}$ on a probe).

**Result (Pt_REL, `Pt_rel.upf` NC ONCV, fcc, dftSO=True, 12×12×12):**
- Cubic isotropy restored to machine precision:
  $\varepsilon_{xx}=\varepsilon_{yy}=\varepsilon_{zz}$ (0.00% spread;
  19.187 @ 3.198 eV; low-E peaks 230.06 @ 0.889 eV).
- EELS peak 7.568 eV on all three components (QE ref ≈ 7.49 eV).
- $\varepsilon_2(\omega)$ overlays QE `epsilon.x` across 0–10 eV.
- Spin-Hall conductivity tracks the QE reference in magnitude and shape
  (including the sharp feature near $-0.4$ eV).

**Injection sign convention (auto-selected per path).** The jm-kspace
builder carries the **opposite** covariance/phase convention from the
scalar builder, so it requires injection **sign $=-1$** to match QE, whereas
the scalar / ad-hoc-SO path keeps the Cu-calibrated **sign $=+1$**.
`nonlocal_velocity_correction(sign=...)` now defaults to `None` and resolves
the calibrated sign per path:

```python
if sign is None:
    sign = -1 if jm_kspace else +1
```

`attr['nonlocal_velocity_sign']` (or the explicit `sign=` kwarg) still
overrides this when set. With the auto-default, a fully-relativistic run
needs **no** manual sign setting:

```python
attr['nonlocal_velocity']        = True
attr['nonlocal_velocity_inject'] = True
# attr['nonlocal_velocity_sign'] is left unset -> resolves to -1 for jm-kspace
```

Symptom of getting the sign wrong (e.g. forcing `+1` on the jm path): the
f-sum plasmon overshoots (Pt_REL $\omega_p$ 17.27 eV vs QE 15.36 eV, excess
concentrated at low energy) and the SHC is inflated ~1.3× (velocity² scaling).
A diagnostic probe confirmed the wrong sign leaves a non-negligible
eigenbasis-**diagonal** $\langle\psi_n|\Delta p|\psi_n\rangle\approx0.88$
eV·Bohr near $E_F$ (group-velocity contamination), violating the
Hellmann–Feynman invariant; sign $=-1$ removes it.

**Tests.**
- `tests/unit/hamiltonian/test_nonlocal_velocity_jm.py` — 11/11. Fixed this
  cycle: (a) `_make_rel_p_system` fixture used invalid PAO `m=2` for $l=1$ →
  now `qe_m_index_to_std(i+1, 1)` $\in\{-1,0,+1\}$; (b)
  `test_jm_shell_transform_s_is_spin_swap` — $T(l=0)$ is a spin-swap
  $\bigl(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr)$, not $\mathbb{1}_2$;
  (c) `test_jm_delta_p_time_reversal` — spinor time reversal is the Kramers
  operator $\Theta = U_T K$ with $\Theta|j,m_j\rangle=(-1)^{j-m_j}|j,-m_j\rangle$,
  asserted as $\Delta p_- = -U_T\,\overline{\Delta p_+}\,U_T^\dagger$
  (holds to $1.6\times10^{-17}$), not bare conjugation.
- `tests/unit/hamiltonian/test_nonlocal_velocity_driver.py` — 12/12. Updated
  for the per-path default sign: the scalar Si stub now resolves to `+1`
  (`test_nlvc_inject_default_sign_adds_lambda_dP`), with an explicit
  `sign=-1` subtract test and the Hartree-factor test updated to `+2λ`.
- Full `tests/unit/hamiltonian/` — 237 passed (2 pre-existing unrelated
  `SyntaxWarning`s in `PAOFLOW.py` docstrings).

### Phase F — performance optimization (LANDED, bit-identical)

**Symptom.** On Pt_REL (fcc, `dftSO=True`, 12×12×12 = 1728 k-points) the NL
velocity correction wall time was **161.5 s** — large enough to dominate the
post-processing.

**Profile-driven diagnosis.** Profiling (not guessing) showed the cost lives
almost entirely in `build_nl_real_space_tables`, **not** in the k-space
contraction. Inside the table build, the three expensive primitives —
the radial integral $I_L=\int q^2 J_A J_B\, j_L(qR)\,dq$ (`simpson`), the
spherical Bessel factor $j_L(qR)$ (`spherical_jn`), and the real spherical
harmonic $Y_{LM}(\hat R)$ — were recomputed for **every** magnetic-index
combination $(m_A, m_B, M)$, even though each depends only on
$(\text{channels}, L)$ / $(L, M, \hat R)$. On a d-shell pair this is ~50×
redundant work.

**Fix (per-ΔR-pair memoization).** `two_center_overlap_precomputed` and
`two_center_dipole_overlap_precomputed`
([_two_center.py](../src/PAOFLOW/hamiltonian/_two_center.py)) gained optional
`cache=dict, keyA=, keyB=` parameters. The cache stores three lazily-built
sub-dicts: `jl[L] = spherical_jn(L, q_grid·|R|)`,
`il[(keyA, keyB, L)] = simpson(qq·J_A·J_B·j_L)`,
`ylm[(L, M)] = real_spherical_harmonic(L, M, R̂)`, plus `qq = q_grid²`.
`build_nl_real_space_tables` creates a fresh `pair_cache = {}` per ΔR pair and
threads it through both calls. Cache-key design avoids collisions: the plain
overlap uses `keyA = ('b', sp_b, ch_b)`, the dipole uses
`keyA = ('g', sp_b, ch_b)` (modified $r\!\cdot\!R$ bra, plus $L'$ on its inner
radial key), and both use `keyB = ('p', sp_p, ch_p)`. `jl` is keyed by $L$
only ($|R|$ is fixed per pair) and `ylm` by $(L, M)$ ($\hat R$ fixed per
pair), so both are safely shared between the overlap and dipole calls of the
same pair. Without a `cache` argument the functions are unchanged
(bit-identical to the original path).

**Result.**

| Run | NL velocity correction wall time |
|---|---|
| Original                              | 161.542 s |
| matmul contraction + rank-0 MPI build | 139.739 s |
| **+ per-pair table caching (Phase F)**| **8.596 s** |

~19× overall (~16× from the caching alone). Microbenchmark on a synthetic
d-system: `build_nl_real_space_tables` 12.98 s → 0.83 s. The matmul change
(einsum → `@` in `build_nonlocal_velocity_kspace` / `_jm_kspace`) targeted the
contraction, which was only ~0.04 s of the build — hence the modest first-pass
14% and the lesson to **profile before optimizing**.

**Verification.** 238/238 `tests/unit/hamiltonian/` pass (suite wall time
~40 s → 7.5 s); numerics are bit-identical, so the Pt_REL cubic isotropy,
$\varepsilon_2$/SHC match, and EELS 7.568 eV are all preserved.

### Outstanding work

- ~~**Phase D follow-up (Option A) — j-coupled β projectors from the
  rel-UPF.**~~ **DONE (Phase E above).** Δp is now built directly in the
  spinor $(j, m_j)$ basis (`build_nonlocal_velocity_jm_kspace`); after the
  `_jm_shell_transform` conjugation fix it gives
  $\varepsilon_{xx}=\varepsilon_{yy}=\varepsilon_{zz}$ matching QE
  `epsilon.x` on Pt_REL to machine precision, plus matching SHC. Default
  for `dftSO=True`; injection sign auto-resolves to $-1$.
- Add `'nonlocal_velocity=True'` rows to
  [tests/integration/qe/dielectric_baseline.json](../tests/integration/qe/dielectric_baseline.json)
  with the Cu numbers (eps2 peak ≈ 32 near 1.7 eV, secondary ≈ 20 near 4.5 eV).
- Unit tests for the Y_lm sign convention fix:
  - Cubic symmetry of $\Delta p$ at a non-trivial $\mathbf{k}$ (norm equality
    under $C_3[111]$ permutation).
  - `pao_sign` post-multiply: synthetic test confirming the sign flip on
    odd-$|m|$ PAO orbitals reproduces the post-multiply factor.
- Cu integration test asserting PF/QE peak-height ratio ≥ 0.85 with
  `nonlocal_velocity=True, nonlocal_velocity_inject=True`.
- Phase 5 docs: update
  [src/PAOFLOW/PAOFLOW.py](../src/PAOFLOW/PAOFLOW.py) `dielectric_tensor`
  docstring ("Limitations / non-local correction") and recommend the
  option as default for d-electron / heavy systems.
- Investigate Al: pseudo `Al.pbe-mt_fhi.UPF` in `example17_Al_epsilon` is
  semi-local (`type='SL'`) and is rejected by the loader. Need an Al ONCV
  pseudo to include Al in the integration sweep.
- Stretch goals (Phase 6+): USPP/PAW augmentation $Q_{ij}$, spin–orbit
  (`dftSO=True`) spinor projectors, ACBN0 stacking benchmark on NiO.

## Phase 2 — Δp derivation for KB pseudopotentials

This section reduces the abstract formula in *What needs to change* to the
exact operations Phase 3 must code up. The derivation is self-contained and
matches the convention used by QE's `commutator_Hx_psi`.

### 2.1 Setup

PAO Bloch orbitals (atom-centered, with $\tau_\mu$ the site of orbital $\mu$):

$$
|\varphi_{\mu,\mathbf{k}}\rangle
   = \frac{1}{\sqrt{N}}\sum_{\mathbf{R}}
       e^{i\mathbf{k}\cdot(\mathbf{R}+\boldsymbol{\tau}_\mu)}
       \,|\varphi_\mu(\mathbf{r}-\mathbf{R}-\boldsymbol{\tau}_\mu)\rangle .
$$

KB projectors (atom $I$, channel $i$):

$$
|\beta_{I,i,\mathbf{k}}\rangle
   = \frac{1}{\sqrt{N}}\sum_{\mathbf{R}}
       e^{i\mathbf{k}\cdot(\mathbf{R}+\boldsymbol{\tau}_I)}
       \,|\beta_{I,i}(\mathbf{r}-\mathbf{R}-\boldsymbol{\tau}_I)\rangle,
\qquad
\hat V_{\mathrm{NL}}
   = \sum_{I,ij}|\beta_{I,i,\mathbf{k}}\rangle D^I_{ij}\langle\beta_{I,j,\mathbf{k}}|.
$$

Band-resolved Bloch states diagonalising $H^{\mathrm{PAO}}(\mathbf{k})$:

$$
|n,\mathbf{k}\rangle = \sum_\mu U^{\mathbf{k}}_{\mu n}\,|\varphi_{\mu,\mathbf{k}}\rangle.
$$

### 2.2 Real-space ingredients

Two displacement-indexed real-space tables fully determine the correction:

$$
S^{(\beta\varphi)}_{Ii,\mu}(\Delta\mathbf{R})
   = \langle\beta_{I,i}(\mathbf{r})\,|\,\varphi_\mu(\mathbf{r}-\Delta\mathbf{R})\rangle,
\qquad
S^{(r\beta\varphi),\alpha}_{Ii,\mu}(\Delta\mathbf{R})
   = \langle\beta_{I,i}(\mathbf{r})\,|\,r_\alpha\,|\,\varphi_\mu(\mathbf{r}-\Delta\mathbf{R})\rangle .
$$

These are scalar integrals over the unit cell, identical in spirit to the
$\langle\varphi_\mu|H|\varphi_\nu\rangle(\Delta\mathbf{R})$ table PAOFLOW
already builds from the QE save. They can be computed once on the NSCF
grid via the same projector/wave-function machinery already used by
[src/PAOFLOW/projection](../src/PAOFLOW/projection) and FFT-interpolated to
the dense $\mathbf{k}$-grid.

Their $\mathbf{k}$-space counterparts are the projector–PAO overlap matrices

$$
P^{\mathbf{k}}_{Ii,\mu}
   = \langle\beta_{I,i,\mathbf{k}}|\varphi_{\mu,\mathbf{k}}\rangle
   = \sum_{\Delta\mathbf{R}} e^{i\mathbf{k}\cdot\Delta\mathbf{R}}
       \,e^{i\mathbf{k}\cdot(\boldsymbol{\tau}_\mu-\boldsymbol{\tau}_I)}
       \,S^{(\beta\varphi)}_{Ii,\mu}(\Delta\mathbf{R})
$$

$$
P^{\mathbf{k},\alpha}_{Ii,\mu}
   = \langle\beta_{I,i,\mathbf{k}}|\,r_\alpha\,|\varphi_{\mu,\mathbf{k}}\rangle
   = \sum_{\Delta\mathbf{R}} e^{i\mathbf{k}\cdot\Delta\mathbf{R}}
       \,e^{i\mathbf{k}\cdot(\boldsymbol{\tau}_\mu-\boldsymbol{\tau}_I)}
       \Bigl[\,
         S^{(r\beta\varphi),\alpha}_{Ii,\mu}(\Delta\mathbf{R})
         + (\boldsymbol{\tau}_I)_\alpha\,S^{(\beta\varphi)}_{Ii,\mu}(\Delta\mathbf{R})
       \Bigr]
$$

The $\tau_I$ shift comes from $r_\alpha = (r-\tau_I)_\alpha + (\tau_I)_\alpha$
inside the integral; it drops out of the commutator below but is recorded
here for completeness.

### 2.3 Commutator in the PAO basis

Translation invariance gives $[\hat V_{\mathrm{NL}},\boldsymbol{\tau}_I] = 0$,
so the constant origin shift cancels and

$$
[\hat V_{\mathrm{NL}},r_\alpha]
   = \sum_{I,ij}\!D^I_{ij}\!\left[
       |\beta_{I,i,\mathbf{k}}\rangle\langle\beta_{I,j,\mathbf{k}}|r_\alpha
       - r_\alpha|\beta_{I,i,\mathbf{k}}\rangle\langle\beta_{I,j,\mathbf{k}}|
     \right].
$$

Projecting between PAO Bloch orbitals:

$$
\boxed{\;
\Delta p^{\mathrm{PAO}}_{\mu\nu,\alpha}(\mathbf{k})
   = \frac{m}{i\hbar}
     \sum_{I,ij} D^I_{ij}\!\left[\;
       (P^{\mathbf{k}}_{Ii,\mu})^{*}\, P^{\mathbf{k},\alpha}_{Ij,\nu}
       \;-\;
       (P^{\mathbf{k},\alpha}_{Ii,\mu})^{*}\, P^{\mathbf{k}}_{Ij,\nu}
     \right]\;}
$$

Equivalently, packing the per-atom projector blocks into matrices
$P_I,\,P^{\alpha}_I\in\mathbb{C}^{n_\beta^I\times n_{\mathrm{PAO}}}$:

$$
\Delta p^{\mathrm{PAO}}_\alpha(\mathbf{k})
   = \frac{m}{i\hbar}\,\sum_I\!\left[
       P_I^{\dagger}\,D^I\,P^{\alpha}_I
     - (P^{\alpha}_I)^{\dagger}\,D^I\,P_I
     \right](\mathbf{k}).
$$

Band-resolved correction:

$$
\Delta p_{nm,\alpha}(\mathbf{k})
   = \bigl(U^{\mathbf{k}}\bigr)^{\dagger}\,
     \Delta p^{\mathrm{PAO}}_\alpha(\mathbf{k})\,
     U^{\mathbf{k}}.
$$

### 2.4 Built-in checks (must hold by construction)

* **Hermiticity in $(\mu,\nu)$.** The two terms are mutual Hermitian conjugates
  (since $D^I_{ij}=D^{I}_{ji}{}^{*}$ for KB tables), so
  $\Delta p^{\mathrm{PAO}}_\alpha = (\Delta p^{\mathrm{PAO}}_\alpha)^{\dagger}$
  ⇒ $\Delta p_{nm,\alpha} = \Delta p_{mn,\alpha}^{*}$.
* **Diagonal vanishes** ⇒ Hellmann–Feynman group velocity untouched:
  for $n=m$ the boxed expression is $\mathrm{Im}(P^\dagger D P^\alpha) - \mathrm{Im}((P^\alpha)^\dagger D P) = 0$.
* **TRS.** Complex conjugation of all overlaps maps
  $P^{-\mathbf{k}}_{Ii,\mu} = (P^{\mathbf{k}}_{Ii,\mu})^{*}$ (and same for $P^\alpha$),
  hence $\Delta p_{nm,\alpha}(-\mathbf{k}) = \Delta p_{nm,\alpha}^{*}(\mathbf{k})$
  in non-magnetic, collinear systems.
* **f-sum rule.** Adding a Hermitian operator that commutes with itself
  rearranges oscillator strength between bands; the trace
  $\sum_n \langle n|p_\alpha^2|n\rangle$ is preserved up to PAO incompleteness.

### 2.5 Implementation checklist (input to Phase 3)

1. **Loader.** `load_beta_projectors(data_controller)` →
   $\{\beta_{I,i}(\mathbf{r}),\,D^I_{ij},\,\boldsymbol{\tau}_I\}$ from UPF
   (`PP_NONLOCAL`, `PP_DIJ`) + `prefix.save/atomic_proj.xml`. NC only in Phase 3.
2. **Real-space overlaps.** Compute and cache
   $S^{(\beta\varphi)}(\Delta\mathbf{R})$ and three Cartesian
   $S^{(r\beta\varphi),\alpha}(\Delta\mathbf{R})$ tables on the same FFT
   $\mathbf{R}$-grid as the PAO Hamiltonian.
3. **$\mathbf{k}$-space assembly.** New routine
   `build_nonlocal_velocity(data_controller)` evaluating the boxed formula
   per $\mathbf{k}$ slab; output shape `(snawf, nk1, nk2, nk3, 3, nspin)`,
   matching `arrays['dHksp']`.
4. **Insertion point.** In `gradient_and_momenta()` (split into
   `gradient()` + `momenta()`): apply `dHksp += dHksp_NL` *before*
   `do_momentum`. Gate on `attr.get('nonlocal_velocity', False)`.
5. **Tests.**
   - Reuse the Phase 1 cubium fixture: with $D^I = 0$, $\Delta p \equiv 0$
     (smoke test on the wiring).
   - Hermiticity / TRS / zero-diagonal asserted on a finite test case.
   - Cu dielectric regression target: PF/QE peak-height ratio
     0.48 → ≥ 0.85.

## Open questions / risks

- **USPP / PAW augmentation $Q_{ij}$** — additional contribution beyond NC.
  Defer to a Phase 6.
- **Spin-orbit (`dftSO=True`)** — $V_{\mathrm{NL}}$ becomes spinor-valued;
  verify `do_epsilon` / `do_Hall` spin paths.
- **ACBN0 stacking** — additive at the operator level in principle; benchmark
  on NiO before declaring done.
- **Performance** — $O(N_k N_\beta N_{\mathrm{PAO}}^2)$ per Cartesian; profile
  early under MPI pools.

## References

1. **Read & Needs**, *Calculation of optical matrix elements with nonlocal
   pseudopotentials*, Phys. Rev. B **44**, 13071 (1991).
   [doi:10.1103/PhysRevB.44.13071](https://doi.org/10.1103/PhysRevB.44.13071)
2. **Hybertsen & Louie**, *Ab initio static dielectric matrices from the
   density-functional approach*, Phys. Rev. B **35**, 5585 (1987).
   [doi:10.1103/PhysRevB.35.5585](https://doi.org/10.1103/PhysRevB.35.5585)
3. **Adolph, Gavrilenko, Tenelsen, Bechstedt, Del Sole**, *Nonlocality and
   many-body effects in the optical properties of semiconductors*,
   Phys. Rev. B **53**, 9797 (1996).
   [doi:10.1103/PhysRevB.53.9797](https://doi.org/10.1103/PhysRevB.53.9797)
   — explicit separable-pseudopotential formulation used by most modern PW codes.
4. **Kageshima & Shiraishi**, *Momentum-matrix-element calculation using
   pseudopotentials*, Phys. Rev. B **56**, 14985 (1997).
   [doi:10.1103/PhysRevB.56.14985](https://doi.org/10.1103/PhysRevB.56.14985)
5. **Pickard & Mauri**, *Nonlocal pseudopotentials and magnetic fields*,
   Phys. Rev. Lett. **88**, 086403 (2002); see also PRB **63**, 245101 (2001)
   for the Berry-connection formulation that is the modern equivalent.
6. **QE epsilon.x** source: `PP/src/epsilon.f90` — the routine
   `dipole_calc` (and the `commutator_Hx_psi` helper it calls) is the
   reference implementation we are matching.
7. **Marzari, Mostofi, Yates, Souza, Vanderbilt**, *Maximally localized
   Wannier functions: Theory and applications*, Rev. Mod. Phys. **84**, 1419
   (2012), §V.A.2 (position operator in a localized basis) — relevant for the
   PAO-basis analogue of the matrix elements.

## Detailed plan

The original chronological session notes are preserved at
`memories/session/plan_nl_velocity.md` (agent-local, session-scoped). The
**Development log** section above is the canonical record promoted from
those notes.

## note on NL velocity correction in other quantities

This is a great question to ground in the actual code paths. Let me check how the velocity/momentum enters the different observables and what the project's own physics notes say. 

Read [](file:///Users/marco/Dropbox%20%28Personal%29/DB-Projects/PAOFLOW/TODOs/nonlocal_velocity_correction.md#1-1), lines 1 to 125

Good — the project's own notes confirm the key invariant. Here's the physics, grounded in how the velocity enters each observable.

## The one fact that drives everything

The correction $\Delta\mathbf{p} = \frac{m}{i\hbar}[V_\mathrm{NL},\mathbf{r}]$ is **purely interband** — it is off‑diagonal in the energy eigenbasis. By Hellmann–Feynman,

$$\langle n_\mathbf{k}|\partial_{k_\alpha} H|n_\mathbf{k}\rangle = \partial_{k_\alpha} E_n(\mathbf{k}),$$

so the *diagonal* (group velocity) is already exact in the Peierls/$\nabla_k H^\mathrm{PAO}$ construction. The nonlocal term only redistributes oscillator strength among **different** bands; it adds nothing to $v_{nn}$. Your nonlocal_velocity_correction.md states exactly this invariant ("the diagonal of `pksp` only sees the local part").

That single fact partitions every PAOFLOW observable into three classes.

## Class 1 — Intraband / group‑velocity only → genuinely unaffected

These use only $\partial_k E_n$ (or $v_{nn}$):

- Boltzmann `transport()` (conductivity, Seebeck, thermal κ), Drude/intraband weight
- `dos()`, `bands()`, `effective_mass()` from $dE/dk$, `adaptive_smearing()`
- BoltzTraP2 export

For these the correction is a **no‑op in principle**. You should *not* enable it there — at best it does nothing, at worst it injects numerical noise into a quantity that is formally exact without it.

## Class 2 — Interband spectral / sum‑rule quantities → must use it

- `dielectric_tensor()` (ε₁, ε₂), EELS, ε(iω), optical conductivity, `jdos`‑weighted absorption

These integrate $|\langle n|\mathbf{v}|m\rangle|^2$ over **all** band pairs and energies. The f‑sum (Thomas–Reiche–Kuhn) rule fixes the *total* oscillator strength, and a large share of it lives at high energy where pseudopotential nonlocality is strongest. Omitting $[V_\mathrm{NL},\mathbf{r}]$ violates the sum rule locally — this is exactly your Cu $d\!\to\!s$ ε₂ being ~2× too small. **This is the quantity the correction was built for, and where it is mandatory.**

## Class 3 — Interband *geometric* / Fermi‑sea quantities → formally affected, numerically tiny

SHC and AHC come from a Kubo–Berry expression of the form

$$\sigma^{s}_{xy}\propto\sum_{n\neq m}\frac{\mathrm{Im}\big[\langle n|j^{s}_x|m\rangle\langle m|v_y|n\rangle\big]}{(E_n-E_m)^2}.$$

They *do* contain interband velocity, so they are not protected by Hellmann–Feynman the way transport is. But three things suppress the correction, explaining why your SHC barely moves:

1. **Energy‑denominator weighting $(E_n-E_m)^{-2}$.** The Berry/spin‑Berry curvature is dominated by near‑degenerate spin–orbit hotspots and band anticrossings close to $E_F$. There the gap is tiny and the *bare* Peierls velocity is large, so $\Delta\mathbf{p}$ is a small relative perturbation. The places where $\Delta\mathbf{p}$ is large — deep semicore / high conduction states with strong nonlocality — sit at large $|E_n-E_m|$ and are quadratically quenched. Optics has no such denominator, which is why the same correction is large there and small here.
2. **Product structure.** SHC multiplies a spin‑current matrix element by a velocity matrix element and takes the imaginary part; the phase/sign structure tends to make the nonlocal contribution partially cancel rather than accumulate, unlike the $|v|^2$ sum in ε₂.
3. **It is a Fermi‑sea geometric object, not a spectral sum**, so it is insensitive to the high‑energy oscillator‑strength redistribution that the correction mainly performs.

## Why "no‑NLV agrees with the literature" is the *expected* result

Wannier‑interpolation codes (Wannier90‑based AHC/SHC, and most published heavy‑metal SHC numbers) compute the velocity from the **covariant derivative of the Wannier/PAO Hamiltonian without an explicit nonlocal‑pseudopotential commutator**. The community baseline *is* the uncorrected (Peierls + Berry‑connection) velocity. So:

- Your no‑NLV SHC matching published Pt/heavy‑metal values is exactly what should happen — you are using the same approximation everyone else does.
- Turning NLV on makes the velocity operator *more complete*, and the fact that SHC stays essentially fixed is a **positive consistency check**: it shows the correction is doing what theory predicts (acting on interband spectral weight, not on the geometric Fermi‑sea response) and that it isn't corrupting a quantity it shouldn't touch.

One caveat tied to your own debugging history: with the **wrong injection sign** you previously saw a spurious eigenbasis‑*diagonal* $\Delta p \approx 0.9$ eV·Bohr near $E_F$ — a Hellmann–Feynman violation that *would* have leaked into transport and the SHC denominators. With the calibrated per‑path sign now in place that diagonal collapses to ~0, which is why SHC is now stable. So "SHC unchanged" is also evidence the sign convention is finally correct.

## Practical recommendation

| Quantity | Enable NLV? | Reason |
|---|---|---|
| ε(ω), EELS, ε(iω), optical σ, JDOS | **Yes** | f‑sum rule; the correction's purpose |
| Transport, Seebeck, κ, DOS, bands, effective mass | **No** | exact via Hellmann–Feynman; NLV is a no‑op/noise |
| SHC, AHC, Berry curvature | **Optional** | formally consistent to include, but ≈unchanged; keep it **off** when benchmarking against Wannier90‑style literature so you compare like‑for‑like |
| Rashba–Edelstein | Optional/test | interband but Fermi‑surface‑weighted; expect small effect, worth a one‑off check |

Bottom line: the nonlocal velocity correction is **essential and physically required for optical response**, **irrelevant by construction for transport/band quantities**, and **negligible‑but‑harmless for SHC/AHC**. Your observations are precisely what the theory predicts — there's no inconsistency, and your no‑NLV Hall numbers agreeing with published data is the correct, expected behavior.

# Feasibility: Non-local velocity (NLV) correction for USPP / PAW

**Status:** Scoping / feasibility — no implementation committed.
**Scope:** Ultrasoft (USPP) **and** PAW.
**Validation target:** reuse a Cu/Si-style example with an ultrasoft pseudopotential.
**Related:** [TODOs/nonlocal_velocity_correction.md](nonlocal_velocity_correction.md),
[src/PAOFLOW/hamiltonian/nonlocal_velocity.py](../src/PAOFLOW/hamiltonian/nonlocal_velocity.py)

## TL;DR

The existing Kleinman–Bylander (KB) velocity correction can be reused almost
verbatim for the **potential** part of USPP/PAW pseudos (they just supply a
different `D_ij`). The blocker is the physically-required **augmentation /
overlap term**, which is *energy-dependent* and therefore cannot be expressed
as a static addition to `dHksp` the way the current correction is. That single
fact separates the "easy" reuse from the "hard" architectural change. Recommend
estimating the magnitude of the augmentation term before committing to the
rewrite.

## Current state

- `nonlocal_velocity.py` implements the separable KB correction
  `Δp = (m/iℏ) Σ_I [P† Dᴵ Pᵅ − h.c.]`, **norm-conserving only**, enforced by
  `_require_nc` (raises on `US`/`PAW`).
- `read_upf.py` parses only `beta` / `dion`. **No augmentation parsing**:
  `PP_AUGMENTATION`, `PP_QIJL`/`PP_QIJ`, `PP_Q`/`qqq`, `PP_RINNER`,
  `PP_QFCOEF`, `nqf`, `nqlc`.
- The correction is injected into `dHksp` (= ∂H/∂k) **before** diagonalization,
  which assumes an orthonormal basis (S = I).

## What carries over unchanged

- The separable structure `Δp = (m/iℏ) Σ_I [P† Dᴵ Pᵅ − h.c.]` is identical for
  USPP; only `D_ij` (screened) differs. Once parsed, the existing scalar and
  `(j,m_j)` k-space builders work as-is. `_require_nc` relaxes to accept
  `US`/`PAW`.
- The two-center radial-Bessel machinery in `_two_center` can compute the
  new `Q`-weighted overlaps with no new math.

## Physics gaps

### USPP

1. **`D_ij` (screened/augmented):** the KB term works as-is once `D` is parsed —
   structure identical to NC.
2. **Overlap operator:** `S = 1 + Σ_ij q_ij |β_i⟩⟨β_j|`, with
   `q_ij = ∫ Q_ij(r) dr`. The eigenproblem becomes generalized,
   `H|ψ⟩ = ε S|ψ⟩`, and the velocity becomes
   `v = ∂H/∂k − ε ∂S/∂k`. The `[r,S]` / augmentation contribution enters
   optical matrix elements with an `(ε_n, ε_m)`-dependent prefactor →
   **band/energy-dependent**, so it cannot be folded into `dHksp` as a static
   operator.

### PAW (additional)

3. **Partial-wave dipole correction:**
   `⟨φ_AE|r|φ_AE⟩ − ⟨φ_PS|r|φ_PS⟩` (intra-atomic). Requires `PP_AEWFC` /
   `PP_PSWFC` and the `PP_PAW` block — another term on top of USPP.

## Architectural crux

PAOFLOW's PAO basis is Löwdin-orthonormalized, so `S ≈ I` *at the Hamiltonian
level*, but the augmentation correction to the *current/velocity* operator is
irreducibly energy-dependent. It must be applied **after** diagonalization in
the band basis (or via a reconstructed `S(k)` and a generalized velocity),
neither of which the current `gradient → inject → momenta` pipeline supports.
This is the high-risk part: it touches the orthonormality assumption baked into
`do_gradient` / `do_momentum`.

## Effort / risk

| Piece | Effort | Risk |
|---|---|---|
| Parse augmentation data + relax NC guard | Moderate | Low |
| Reuse KB term with USPP `D_ij` (partial physics) | Low | Low |
| `Q`-weighted two-center overlaps | Moderate | Low |
| Energy-dependent aug term → band-basis path | High | High |
| PAW partial-wave dipole | Moderate | Medium |
| Validation vs QE `epsilon.x` (USPP Cu/Si) | Moderate | Medium* |

\* **Reference caveat:** QE's `epsilon.x` itself often *omits* the USPP
augmentation in the velocity, so a naive comparison may "agree" only because
both neglect the same term. Reference semantics must be pinned down.

## Recommended phasing

- **P0** — Parse augmentation data (`PP_AUGMENTATION` etc.) + assert/relax the
  `_require_nc` guard.
- **P1** — Reuse the existing KB path with the USPP `D_ij` (cheap partial-physics
  win).
- **P2** — Estimate the **magnitude** of the augmentation term for the target
  (Cu d→s) *before* the architectural change.
- **P3** — If significant, choose post-diagonalization correction vs. generalized
  `v = ∂H/∂k − ε ∂S/∂k`.
- **P4** — PAW partial-wave dipole.
- **P5** — Validate against a GBRV / pslibrary USPP for Cu or Si.

## Key open question (go / no-go)

Is the overlap / augmentation term numerically significant for the target
spectra? For shallow-core ultrasoft sets it may be small enough that **P1 alone**
gets most of the way — which would let the expensive architectural change be
skipped entirely.

## Relevant files

- `src/PAOFLOW/hamiltonian/nonlocal_velocity.py` — `_require_nc`, the KB builders
  (`build_nonlocal_velocity_kspace`, `build_nonlocal_velocity_jm_kspace`),
  `_dion_lm_expanded`.
- `src/PAOFLOW/inputs/read_upf.py` — add `PP_AUGMENTATION` / `PP_QIJL` / `PP_Q`
  parsing; PAW `PP_AEWFC`/`PP_PSWFC`/`PP_PAW`.
- `src/PAOFLOW/PAOFLOW.py` — `nonlocal_velocity_correction` and the
  `gradient_and_momenta` injection gate.
- `src/PAOFLOW/hamiltonian/do_gradient.py`, `do_momentum.py` — orthonormality
  assumption that the aug term breaks.
