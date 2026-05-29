# PAOFLOW `ACBN0` module — architecture reference

**Path:** `src/PAOFLOW/ACBN0.py` (single file, develop-marco branch).
**Purpose:** self-consistent determination of Hubbard `U` (ACBN0) and intersite Hubbard `V` (eACBN0) corrections for DFT+U/+U+V calculations driven by Quantum ESPRESSO 7.4+ and post-processed by PAOFLOW.

---

## 1. References (the *only* two papers needed to read the code)

| Tag | Citation | What it provides |
|-----|----------|------------------|
| **Agapito 2015** | L. A. Agapito, S. Curtarolo, M. Buongiorno Nardelli, *Reformulation of DFT+U as a Pseudohybrid Hubbard Density Functional for Accelerated Materials Discovery*, **Phys. Rev. X 5, 011006 (2015)** | ACBN0 formulas (Eqs. 7-11): `U = (U_num/U_den)`, `J = (J_num/J_den)`, `U_eff = U − J`. |
| **Lee & Son 2020** | S.-H. Lee & Y.-W. Son, *First-principles approach with a pseudohybrid density functional for extended Hubbard interactions*, **Phys. Rev. Research 2, 043410 (2020)** | eACBN0 formulas (Eqs. 2-8): renormalized pair density matrices `P^{IJ}(R)`, intersite `V^{IJ}(R)`. |

All variable names in the code track the symbols in these two papers.

---

## 2. Top-level architecture

```
ACBN0.py
│
├── _HartreeKernel               ← abstract MPI worker (loads pickle, holds comm)
│     ├── ACBN0_Hartree         ← evaluates U/J numerator   →  tmp_uj.pkl
│     └── eACBN0_Hartree        ← evaluates V numerator     →  tmp_v.pkl
│
├── ACBN0                        ← driver for self-consistent U loop
│     • orchestrates pw.x → projwfc.x → PAOFLOW → ACBN0_Hartree
│     • writes the QE HUBBARD card each iteration
│
└── eACBN0(ACBN0)                ← extends driver to joint U+V loop
      • adds pair enumeration, pair density-matrix construction,
        eACBN0_Hartree launcher, optimize_hubbard_UV()
```

Two **distinct execution contexts** live in the same file:

1. **Driver context** (rank-0 Python process): orchestration, file I/O, pw.x/projwfc.x/PAOFLOW launches, HUBBARD-card emission, convergence check. This is what the user's `main.py` instantiates.
2. **Worker context** (independent `mpirun -np N` Python process): the auto-generated stub `compute_hartree.py` (or `compute_hartree_v.py`) imports `ACBN0_Hartree` / `eACBN0_Hartree`, calls `.hartree_energy(...)` or `.intersite_energy(...)`, writes a small pickle, and exits. The driver waits for it via `subprocess.run`.

The driver and the worker communicate **only** through pickle files in `outputdir/`. No mpi4py is imported in the driver process.

---

## 3. The `_HartreeKernel` base class (lines ~178-260)

A minimal MPI-aware base that all integral workers share.

```python
class _HartreeKernel:
    def __init__(self, datafile):
        from mpi4py import MPI
        self.comm = MPI.COMM_WORLD
        self.rank = self.comm.Get_rank()
        self.size = self.comm.Get_size()
        # rank 0 unpickles ``datafile`` then bcasts to all ranks
        ...
        self.data = self.comm.bcast(data, root=0)
```

### Provided utilities
- **`coulomb(a, b, c, d)`** — wrapper around `PAOFLOW.defs.pyints.contr_coulomb`. Computes the chemist-notation two-electron integral `(ab|cd)` between four contracted Cartesian Gaussians. **Returns a real Python float** (essential — see §7, “Type discipline”).
- **`_scatter_indices(*iterables)`** — legacy helper: builds the Cartesian product on rank 0, `array_split` into `self.size` chunks, scatters. Still used by the eACBN0 worker's older code paths but **deprecated** in favor of the explicit `unique_keys` + `allgather` pattern (see §4.2 and §5.2).
- **`_reduce_and_dump(payload, outputdir, filename)`** — `MPI.SUM` reduce over ranks then pickle on rank 0. **Use only when each rank contributes a *distinct partial sum*.** With the new “every rank holds full eri_dict + does the full einsum” pattern, this would over-count by `self.size` and is *not* used.

---

## 4. `ACBN0_Hartree.hartree_energy` — the on-site U/J numerator

### 4.1 Mathematical content

For a single Hubbard manifold (e.g. Zn-3d) with index set `basis_2e`, evaluate

$$
U_{\text{num}} = \sum_{abcd}(ab|cd)\,D^{\text{tot}}_{ab}\,D^{\text{tot}}_{cd}\,,\qquad D^{\text{tot}} = D^{\uparrow} + D^{\downarrow}
$$

$$
J_{\text{num}} = \sum_{abcd}(ac|bd)\Big[D^{\uparrow}_{ab}\,D^{\uparrow}_{cd} + D^{\downarrow}_{ab}\,D^{\downarrow}_{cd}\Big]
$$

with `D` the renormalized real-space density-matrix sub-block on the Hubbard manifold (built by `DR(Dk, kwght)` in the driver).

> **Convention chosen and validated.** The “strict Eq. 11” form that excludes the `(m,n)==(k,l)` self-exchange (see commit `b694de34`) was tested and gives Zn-3d ≈ 16.6 eV, O-2p ≈ 10.6 eV for ZnO — *not* matching the Lee & Son benchmark. The **master formula above (no exclusion) is the validated form** and reproduces Zn-3d = 15.47 eV, O-2p = 7.33 eV with ortho-atomic projection.

### 4.2 Implementation (P6: 8-fold symmetry + einsum)

The four-index sum has 8-fold permutation symmetry for real Cartesian Gaussians:

`(ab|cd) = (ba|cd) = (ab|dc) = (cd|ab)` (and combinations).

The kernel:

1. Enumerates **unique keys** `(a, b, c, d)` with `a ≤ b, c ≤ d, (a,b) ≤ (c,d)` lexicographic — reduces 5⁴ = 625 d-shell evaluations to ≈ 78.
2. `comm.scatter` distributes unique keys across ranks.
3. Each rank evaluates `coulomb(...)` for its chunk and stores results in `local_vals: dict[(a,b,c,d) → float]`.
4. `comm.allgather` so **every rank holds the full `eri_dict`**.
5. Each rank unfolds `eri_dict` into the full `(n_2e)⁴` `ERI` tensor (cost: 625 dict lookups — negligible). **`ERI` is allocated `dtype=float`.**
6. `D_up, D_dn = .real`-coerced sub-blocks via `np.ix_(idx, idx)`. `D_tot = D_up + D_dn`.
7. U and J via `np.einsum` (the spin sum for U factorizes through `D_tot`; J is the like-spin sum on the `(ac|bd) = ERI.transpose(0, 2, 1, 3)` layout).
8. Both results coerced with `float(...)`.
9. **Rank 0 only** writes `pickle.dump({'U': tmp_U, 'J': tmp_J}, ...)`. *No MPI reduce* — the einsum is replicated on every rank, so a SUM reduce would over-count by `self.size`.

**Measured speedup:** 158 s → 27 s on ZnO Zn-3d (≈ 5.9× over the original `itertools.product` loop, at `-np 4`).

---

## 5. `eACBN0_Hartree.intersite_energy` — the intersite V numerator

### 5.1 Mathematical content

For each registered pair `(I, J, R)` (atom I in the home cell, atom J translated by minimum-image lattice vector `R`):

$$
\text{num}^{IJ}(R) = \sum_{\sigma\sigma'}\sum_{ikjl}\Big[\underbrace{P^{II\sigma}_{ik}\,P^{JJ\sigma'}_{jl}}_{\text{direct}} - \delta_{\sigma\sigma'}\underbrace{P^{IJ\sigma}_{il}\,P^{JI\sigma}_{jk}}_{\text{exchange}}\Big](ik|jl)
$$

where:
- `i, k` index Gaussians on atom I (`n_I` of them),
- `j, l` index Gaussians on atom J translated by `+R*` (`n_J` of them),
- `P^{XY,σ}` are the **renormalized pair density matrices** (Eq. 5 of Lee & Son), produced by `eACBN0._pair_density_matrices`,
- the integral `(ik|jl)` is the chemist-notation Coulomb between two electron pairs.

After spin summation:

$$
\text{direct} = \sum_{ikjl} (ik|jl)\,P^{II,\text{sum}}_{ik}\,P^{JJ,\text{sum}}_{jl}\,,\qquad P^{XX,\text{sum}} = P^{XX,\uparrow} + P^{XX,\downarrow}
$$

$$
\text{exchange} = \sum_{ikjl}(ik|jl)\Big[P^{IJ,\uparrow}_{il}\,P^{JI,\uparrow}_{jk} + P^{IJ,\downarrow}_{il}\,P^{JI,\downarrow}_{jk}\Big]
$$

`tmp = direct − exchange` is the (unnormalized) numerator pickled to `tmp_v.pkl`. The factor of 1/2 in `V = (1/2) num/den` is applied on the driver side together with the denominator.

### 5.2 Implementation (P5: 4-fold symmetry + einsum)

Because I and J are **distinct atomic sites** (with independent basis lists `gauss_I`, `gauss_J`), the electron-swap symmetry `(ik|jl) = (jl|ik)` does **not** apply. Only the within-electron swaps survive:

`(ik|jl) = (ki|jl) = (ik|lj)` → 4-fold reduction.

Implementation mirrors `hartree_energy`:

1. Unique keys: `i ≤ k`, `j ≤ l`.
2. Scatter unique keys, evaluate `coulomb`, allgather → full `eri_dict` on every rank.
3. Unfold to `ERI[n_I, n_I, n_J, n_J]` (`dtype=float`).
4. Density matrices `P_XX` are complex (carry Bloch phases) — kept complex; contractions produce a complex `tmp`.
5. `direct = einsum('ikjl,ik,jl->', ERI, PII_sum, PJJ_sum)`.
6. `exchange = einsum('ikjl,il,jk->', ERI, P_IJ_σ, P_JI_σ)` summed over σ.
7. Rank 0 writes `pickle.dump({'num': complex(direct − exchange)}, ...)`. **No MPI reduce.**

For a d-d pair (n_I = n_J = 5) this is 225 unique integrals vs 625 — a ~2.8× saving. For p-p it's ~2.25×. The einsum cost is negligible.

---

## 6. `ACBN0` — the U-only driver (lines ~659-1336)

### 6.1 State

| Attribute | Meaning |
|-----------|---------|
| `self.blocks, self.cards` | Parsed QE input template (`{prefix}.scf.in`). |
| `self.nspin` | Auto-detected from the `system` block. |
| `self.expand_wedge` | Auto-detected: `not (nosym and noinv)`. If true, `open_grid_wrapper` (in `defs/pao_sym.py`) expands Hks, Sks, and **overwrites `kpnts`/`kpnts_wght`** to the full BZ with uniform weights `1/nktot`. |
| `self.projection` | `'ortho-atomic'` (default, matches QE +U literature) or `'atomic'`. Drives the `HUBBARD ({projection})` tag emitted in `scf.in`. |
| `self.uVals` | `dict[str, float]` — current U values keyed by `"Element-nl"` (e.g. `"Zn-3d"`). |
| `self.vVals` | `dict[(label1, label2, atom_idx1, atom_idx2), float]` — current V values (eACBN0 only). |
| `self.mpi_qe, self.mpi_python, self.mpi_hartree` | MPI launchers for pw.x, generic Python, and the Hartree subprocess respectively. `mpi_hartree` defaults to `mpi_python` if not given. |

### 6.2 Public API

| Method | Purpose |
|--------|---------|
| `set_hubbard_parameters(hubbard)` | Register initial U values from a list/dict. |
| `set_intersite_V_parameters(vpairs)` | Register initial V values (eACBN0). |
| `optimize_hubbard_U(convergence_threshold=0.01)` | Main entry point for the U loop. |
| `optimize_hubbard_UV(...)` | Joint U+V loop (lives on `eACBN0`). |

### 6.3 The U self-consistent loop — `optimize_hubbard_U`

```
while not converged:
    run_dft(prefix, uspecies, uVals)          # writes scf.in / nscf.in / projwfc.in
                                              # with current HUBBARD card, then runs
                                              # pw.x(scf) → pw.x(nscf) → projwfc.x

    run_paoflow(prefix, save_prefix)          # spawns mpirun python acbn0.py
                                              # → produces H(k), S(k), k.txt, wk.txt

    new_U = run_acbn0(prefix)                 # see §6.4

    check |new_U[k] - uVals[k]| < threshold for all k
    self.uVals = new_U                        # update for next iteration
```

`run_dft` and `run_paoflow` shell out via `exec_QE` / `exec_PAOFLOW` to:

```
mpirun -np 8 pw.x      -npool 4 < scf.in   > scf.out
mpirun -np 8 pw.x      -npool 4 < nscf.in  > nscf.out
mpirun -np 8 projwfc.x -nd 1 -npool 4 < projwfc.in > projwfc.out
mpirun -np 4 python acbn0.py > paoflow.out         # writes H(k), S(k) to outputdir
mpirun -np N python compute_hartree.py             # the ACBN0_Hartree worker
```

### 6.4 `run_acbn0` — assembling U from PAOFLOW output

For each orbital `orb` in `self.uVals.keys()`:

1. Parse `projwfc.out` to find PAO indices for the manifold (`ostates`, `ustates`, `sstates` → `basis_2e`).
2. Build the contracted-Gaussian basis on every atom (`getbasis`).
3. **Cache** the generalized eigendecomposition once per spin channel: `eigvec_up = self._eigh_all_k(Hks_up, Sks)` (and `eigvec_dn` if `nspin==2`). This avoids re-diagonalizing H(k), S(k) per orbital.
4. `Dk(basis_dm, basis_2e, Hks_σ, Sks, eigvec_cache=...)` → per-k DM + per-k weights `nlm`.
5. `Nmm(nlm, Hks, kwght)` → BZ-averaged manifold occupations.
6. `DR(Dk, kwght)` → real-space density matrix at R=0 (real-valued).
7. `_acbn0_denominator(nlm_up, nlm_dn)` → `(den_U, den_J)`.
8. Pickle `{'DR_up', 'DR_dn', 'basis', 'basis_2e'}` to `outputdir/data.pkl`.
9. Spawn `compute_hartree.py` subprocess (which runs `ACBN0_Hartree.hartree_energy`).
10. Unpickle `outputdir/tmp_uj.pkl` → `num_U, num_J`.
11. `U = U_eff = hartree_to_eV * num_U / den_U`; if `den_J != 0` then `J = hartree_to_eV * num_J / den_J` and `U_eff -= J`.
12. Write `{orb}_UJ.txt`; populate `uVals[orb] = U_eff`.

Returns the populated `uVals` to the loop.

### 6.5 The HUBBARD card — `hubbard_card`

Concatenates `HUBBARD ({projection})` with `U {label} {value}` lines from `self.uVals` and `V {label1} {label2} {i1} {i2} {value}` lines from `self.vVals`. The V emission also collapses each unordered atom pair / unordered (n,l) manifold pair to a single channel (QE's `card_hubbard` parser is unforgiving about duplicates).

### 6.6 Type discipline (a real foot-gun, learned the hard way)

The downstream QE `card_hubbard` parser **cannot accept** complex-formatted numbers. A stray `complex(...)` cast anywhere in the Hartree pipeline ends up writing `U Zn-3d (10.55+0j)` to `scf.in`, and pw.x aborts on iter 2 with:

```
Error in routine card_hubbard (1): Error while parsing Hubbard parameters
```

Invariants to preserve along the whole on-site (U) path:

1. `contr_coulomb` returns **real** scalars (real Cartesian Gaussians).
2. `ERI` is allocated `dtype=float`.
3. `D_up`, `D_dn` sub-blocks are explicitly `.real`-coerced (`DR()` already does this, but be defensive).
4. `tmp_U`, `tmp_J` are wrapped in `float(...)` after the einsum.
5. `tmp_uj.pkl` stores **real Python floats**, **not** `complex(...)`.
6. `_acbn0_denominator` already takes `.real` of `Naa, Nbb, Nab` → `den_U, den_J` are real.

The V path (eACBN0) is *allowed* to be complex because the density matrices `P^{IJ}(R)` carry Bloch phases and the imaginary part of the numerator carries genuine information; `tmp_v.pkl` stores `{'num': complex}`.

---

## 7. `eACBN0` — the U+V driver (lines ~1338-end)

`eACBN0` subclasses `ACBN0` and adds the machinery to compute intersite V parameters along with U.

### 7.1 Pair registration — `set_intersite_pairs`

Two modes:

**Explicit:** `pairs=[(label1, label2, atom_idx1, atom_idx2), ...]` — user names every directed pair they want. All Bravais images are searched; only the **minimum-image** representative is kept per `(l1, l2, i1, i2)`.

**Cutoff:** `cutoff=r_max_angstrom` + optional `atom_labels` mask. Enumerates all neighbour pairs within `cutoff`, optionally restricted to atoms whose label appears in `atom_labels` (a dict mapping atom index → list of `"nl"` shells).

Internally `vPairs` is a dict keyed by the full image-aware tuple `(l1, l2, i1, i2, na, nb, nc)` with metadata `{R_cart, distance, V_init}`.

### 7.2 Pair density matrices — `_pair_density_matrices`

Implements Lee & Son Eqs. (2, 4, 5). For each pair (I, J, R*):

For each k-point:
- `eig, vec = eigh(H(k), S(k))` (or, when `eigvec_cache` is supplied, reuse the cached decomposition — see §7.4).
- Select occupied bands (`eig <= 0`, since PAOFLOW shifts Fermi to 0).
- Compute the proper Mulliken amplitudes — **both** `c` and `Sc` are needed in the non-orthonormal PAO basis to avoid orbital-character-dependent S·D·S artefacts.
- Manifold weight `N_w[m] = Σ_{α∈I+J} Re(c*_α · (Sc)_α)` (Eq. 4) — the band-by-band fraction lying on the (I+J) manifold.
- Accumulate the four block flavours (II, JJ, IJ, JI) Hermitianised with the `0.5·(c·Sc^† + Sc·c^†)` symmetrisation, weighted by `N_w` for the **renormalized** P-blocks and not weighted for the **bare** n-blocks.

Returns `{P_II, P_JJ, P_IJ, P_JI, n_II, n_JJ, n_IJ, n_JI}` — eight matrices per spin channel.

### 7.3 V loop — `run_eacbn0_V`

For each minimum-image pair:

1. Build basis-index lists `basis_I`, `basis_J` from `projwfc.out`.
2. `up = _pair_density_matrices(basis_I, basis_J, Hks_up, Sks, k_cart, kwght, R_bohr, eigvec_cache=eigvec_up)`.
3. Same for `dn` (or copy of `up` for spin-restricted; the spin pre-factors in `intersite_energy` then reproduce the spin-restricted limit automatically).
4. Build atom-I and atom-J contracted Gaussian bases (`_atom_shell_gaussians`); translate atom-J by `R*`.
5. Pickle `{gauss_I, gauss_J, P_II_up, P_II_dn, P_JJ_up, P_JJ_dn, P_IJ_up, P_IJ_dn, P_JI_up, P_JI_dn}` to `outputdir/data_v.pkl`.
6. Spawn `compute_hartree_v.py` subprocess → runs `eACBN0_Hartree.intersite_energy` → produces `tmp_v.pkl`.
7. Build the **denominator** from the *bare* `n_*` matrices (this asymmetry — numerator uses renormalized P, denominator uses bare n — is the defining trick of ACBN0).
8. `V[(l1, l2, i1, i2)] = 0.5 * hartree_to_eV * num / den`.

### 7.4 Performance — `_eigh_all_k` cache (P5)

`Hks_up`, `Hks_dn`, `Sks` are constant across the V-pair loop. The generalized eigendecomposition is **prebuilt once per spin channel** before the pair loop:

```python
eigvec_up = self._eigh_all_k(Hks_up, Sks)
eigvec_dn = self._eigh_all_k(Hks_dn, Sks) if self.nspin == 2 else eigvec_up
```

and threaded through `_pair_density_matrices(..., eigvec_cache=eigvec_up)`. The kwarg defaults to `None`, falling back to inline `eigh` so the method remains usable in isolation. Speedup proportional to (#V pairs × nspin); for a typical 10-pair, spin-polarized run this is ~10×.

### 7.5 Joint U+V loop — `optimize_hubbard_UV`

```
while not converged and itr < max_iter:
    run_dft(...)                              # writes both U and V into HUBBARD card
    run_paoflow(...)

    new_U = run_acbn0(prefix)                 # on-site U (uses ortho-atomic projector)
    new_V = run_eacbn0_V(...)                 # intersite V (uses bare PAO basis)

    apply linear mixing (parameter `mixing`, default 1.0):
        mixed = mixing*new + (1-mixing)*old
    convergence: |mixed - old| < threshold for ALL U and V
    self.uVals, self.vVals ← mixed values
```

The mixing knob is essential when V is small and oscillatory; `mixing=0.5` is a safe default for problematic systems.

---

## 8. Data-flow summary

```
                     ┌────────────────────────────────────────┐
                     │ user main.py:                          │
                     │   a = ACBN0(...)  or  eACBN0(...)      │
                     │   a.set_hubbard_parameters(...)        │
                     │   a.set_intersite_pairs(...)           │  (eACBN0 only)
                     │   a.optimize_hubbard_U(...)            │
                     │      or .optimize_hubbard_UV(...)      │
                     └────────────────────────────────────────┘
                                       │
                                       ▼
              ┌──────────────────────────────────────────────┐
              │  driver loop (rank-0 Python)                 │
              │                                              │
              │  iter N:                                     │
              │    1. write {prefix}.scf.in (HUBBARD card)   │
              │    2. mpirun pw.x scf  → scf.out             │
              │       mpirun pw.x nscf → nscf.out            │
              │       mpirun projwfc.x → projwfc.out         │
              │    3. mpirun python acbn0.py                 │
              │           (PAOFLOW: H(k), S(k))              │
              │    4. for each U orbital:                    │
              │         build D(R=0), pickle data.pkl        │
              │         mpirun python compute_hartree.py     │
              │           → tmp_uj.pkl  (real floats)        │
              │         U = hartree_to_eV * num_U/den_U      │
              │         J = hartree_to_eV * num_J/den_J      │
              │         U_eff = U − J                        │
              │    5. for each V pair (eACBN0 only):         │
              │         build P_II, P_JJ, P_IJ, P_JI         │
              │         pickle data_v.pkl                    │
              │         mpirun python compute_hartree_v.py   │
              │           → tmp_v.pkl  (complex)             │
              │         V = 0.5 * hartree_to_eV * num/den    │
              │    6. convergence check + mixing             │
              │                                              │
              │  end loop → final uVals, vVals               │
              └──────────────────────────────────────────────┘
```

---

## 9. Validation reference (regression suite)

| System | Method | Quantity | Value | Source |
|--------|--------|----------|-------|--------|
| Si  | ACBN0  | U(Si-3s) | 4.15 eV | matches published ACBN0 |
| Si  | ACBN0  | U(Si-3p) | 1.47 eV | matches published ACBN0 |
| Si  | eACBN0 | U(3p)    | 1.59 eV | Lee & Son 2020 |
| Si  | eACBN0 | V(3p,3p,1,2) | 1.70 eV | Lee & Son 2020 |
| ZnO | ACBN0  | U(Zn-3d) ortho-atomic | **15.47 eV** | Lee & Son 2020 |
| ZnO | ACBN0  | U(O-2p)  ortho-atomic |  **7.33 eV** | Lee & Son 2020 |

`Si` IBZ + `expand_wedge` and full-BZ (`nosym=noinv=.t.`) paths produce identical numbers — see §6.1.

---

## 10. Active optimisations and provenance

| Tag | What | Where | Speedup |
|-----|------|-------|---------|
| P1  | Vectorize `DR`, `Nmm` via `np.tensordot` | `ACBN0` driver | negligible on ZnO (not on critical path) |
| P2  | `_eigh_all_k` cache in `run_acbn0` | `ACBN0` driver | ~3× per orbital (Dk/eigh from ~10s to ~0.01s) |
| P5a | 4-fold ERI symmetry + einsum in V worker | `eACBN0_Hartree.intersite_energy` | ~2.5-4× per pair |
| P5b | `_eigh_all_k` cache in V loop | `eACBN0.run_eacbn0_V` + `_pair_density_matrices(..., eigvec_cache=)` | ~(N_pairs × nspin)× |
| P6  | 8-fold ERI symmetry + einsum in U worker | `ACBN0_Hartree.hartree_energy` | **5.9× on ZnO Zn-3d (158s → 27s)** |

**Deferred:** P3 batched eigh via Cholesky, P4 MPI-parallel k-loop in the driver. These would matter only if profiling on a larger eACBN0 run identifies the driver as the new bottleneck.

---

## 11. Common pitfalls

1. **Complex U values reach `scf.in`** → pw.x aborts in `card_hubbard`. See §6.6.
2. **Old `_reduce_and_dump` semantics** (MPI.SUM reduce) are *incompatible* with the new “every rank holds the full ERI dict” pattern. Don't mix. The U and V workers now both write from rank 0 only.
3. **Sks transpose convention**: `arry['Sks']` straight out of `read_QE_xml` is column-major (effectively `S(k)^T`). Symmetry expansion requires the proper Hermitian layout — `pao_sym.open_grid_wrapper` transposes before expansion and back afterwards to preserve the raw-QE contract. Forgetting this gives wrong U values on `expand_wedge=True` runs.
4. **`expand_wedge`** auto-detection reads `nosym`/`noinv` from the *nscf* input (not scf). If you only set them in `scf.in` you'll silently get the wedge path; results will differ from the full-BZ path until `pao_sym` is invoked.
5. **MPI launcher mismatch**: `mpi_hartree` is independent of `mpi_python` so that the (CPU-heavy) Hartree subprocess can use a different `-np` than the (memory-light) PAOFLOW step. Set it explicitly to the number of physical cores for big d-shell systems.
6. **Strict Eq. 11 J exclusion** was the previous default but produces wrong (~16-17 eV for Zn-3d) values. **Do not re-enable** without thorough re-validation against the Lee & Son benchmarks.

---

## 12. Files in `outputdir/` that the driver consumes/produces

| File | Producer | Consumer | Content |
|------|----------|----------|---------|
| `H(k), S(k), k.txt, wk.txt` | `acbn0.py` (PAOFLOW driver) | `run_acbn0`, `run_eacbn0_V` via `read_ham_data` | k-resolved Hamiltonian/overlap on the (expanded) BZ. |
| `data.pkl` | `run_acbn0` per orbital | `ACBN0_Hartree.hartree_energy` (subprocess) | `{DR_up, DR_dn, basis, basis_2e}`. |
| `tmp_uj.pkl` | `ACBN0_Hartree.hartree_energy` | `run_acbn0` | `{'U': float, 'J': float}`. **Real floats only.** |
| `data_v.pkl` | `run_eacbn0_V` per pair | `eACBN0_Hartree.intersite_energy` (subprocess) | `{gauss_I, gauss_J, P_II_*, P_JJ_*, P_IJ_*, P_JI_*}`. |
| `tmp_v.pkl` | `eACBN0_Hartree.intersite_energy` | `run_eacbn0_V` | `{'num': complex}`. |
| `{orb}_UJ.txt` | `run_acbn0` | (user-readable log) | `U, J, U_eff` per Hubbard orbital. |

**Short answer:** mathematically and operationally yes; *physically*, ACBN0 is well-suited to **FM insulators and half-metals**, less so to **itinerant FM metals**, and you should be cautious near a **Stoner instability**.

Here's the physics reasoning, by regime:

### 1. What ACBN0 actually computes (and what it doesn't)
ACBN0 takes the *bare* four-centre Coulomb integrals on the PAO Hubbard orbitals and "screens" them only through the Mulliken renormalisation weight $N_w$ that measures how much of the occupied subspace lives on those orbitals (Agapito, PRX 5, 011006 (2015), Eqs. 4–5). It does **not** include the dynamical/metallic screening that cRPA puts in by construction. The validity domain of ACBN0 therefore mirrors that of cRPA's "static, local" limit:

| Regime | Physics | ACBN0 verdict |
|---|---|---|
| AFM/PM Mott or charge-transfer insulator | localized $d$/$f$, on-site screening dominated by the manifold | **Appropriate** — original validation domain (NiO, MnO, TiO$_2$, ZnO …). |
| FM insulator / half-metal (CrI$_3$, CrBr$_3$, Cr$_2$Ge$_2$Te$_6$, LaMnO$_3$, EuO …) | same local screening physics as AFM insulators, just with parallel-spin moments | **Appropriate** — published eACBN0 results on 2D magnets reproduce ordering and gaps reasonably. |
| Itinerant FM metal (bcc Fe, fcc Co, fcc Ni) | strong $sd/sp$–$d$ hybridisation, **non-local metallic screening** of $U$ | **Use with caution.** ACBN0 typically yields $U \sim 4\text{–}6\,\mathrm{eV}$ on the 3$d$ shell, whereas cRPA gives $\sim 1\text{–}3\,\mathrm{eV}$ because of efficient itinerant screening that ACBN0 cannot see. Moments and ground-state ordering usually come out right, but $d$-band widths/exchange splittings are over-corrected. |
| Stoner ferromagnet near instability (ZrZn$_2$, Pd-doped systems, weak itinerant magnets) | magnetism *driven* by the on-site Coulomb itself | **Risky.** Self-consistency in $U$ feeds back into the very Stoner criterion you are trying to evaluate — you can iterate into a spurious magnetic state, or oscillate between phases. |
| Hund's metals (Sr$_2$RuO$_4$, FeSe, FeAs-based) | the relevant scale is **$J$**, not $U$ | ACBN0 returns both. Use $J$ separately and treat $U_\mathrm{eff} = U - J$ critically; the scheme reproduces Hund's $J$ correctly, but you may want a Hund's-only DFT+U+J variant for the Hamiltonian. |

### 2. Why the up/dn asymmetry of FM is not a problem
The ACBN0 numerator already mixes the four spin pairings $\alpha\alpha,\beta\beta,\alpha\beta,\beta\alpha$ symmetrically; the denominator $\sum_{i\neq j} n_i^\sigma n_j^{\sigma'}$ uses per-site, per-spin occupations directly. Nothing in the derivation requires $n^\uparrow = n^\downarrow$ on the same site (as it would be for PM) or on the same sublattice pair (as for collinear AFM with full sublattice symmetry). The "saturation" limits of the formula are healthy:
- if a $d$-shell is half-filled and fully polarised ($n^\uparrow = 5$, $n^\downarrow = 0$), $N_{aa}$ and $N_{ab}$ remain well defined and the resulting $U$ is the bare on-site Coulomb of the half-occupied manifold — physically reasonable.
- the $(m,n)=(k,l)$ exclusion in the $J$ sum (Agapito Eq. 11) is what prevents $U_\mathrm{eff}=U-J$ from collapsing in the high-spin FM case.

### 3. Double-counting with the XC functional
This is the subtler issue and it is **identical in FM and AFM**: ACBN0 computes the Hund's $J$ from bare integrals on the same orbitals that LSDA already polarises via its exchange. The standard DFT+U "around mean field" / "fully localized limit" double-counting subtracts a mean-field $J$, which is consistent with what ACBN0 returns. For FM insulators this is well behaved; for FM metals the cancellation is less clean and is one source of the $U$-overestimate above.

### 4. Self-consistency cycle in FM
Two practical pitfalls — both occur regardless of FM/AFM but tend to bite harder in FM:
1. **Magnetic-state hysteresis.** The fixed-point of `optimize_hubbard_U` depends on the magnetic occupations from the previous iteration. If your seed `starting_magnetization` accidentally lands in the wrong basin (e.g. low-spin instead of high-spin Mn$^{3+}$), the scheme will lock in self-consistently. Always check the final moments.
2. **Mixing.** For FM metals or marginally-stable FM cases, use the `mixing` parameter (already exposed in `optimize_hubbard_UV`) at 0.3–0.5 and tighten the convergence threshold; bouncing between two values of $U$ across a magnetic transition is the most common failure mode.

### 5. Bottom line
- **FM insulator / half-metal**: go ahead, ACBN0 is the right tool and is well-tested in this regime.
- **FM metal**: the implementation will run cleanly and give sensible-looking numbers, but $U$ is likely an overestimate of what cRPA would give; treat the values as an *upper bound* and validate against the property you care about (moment, exchange splitting, $T_C$ from $J_\mathrm{eff}$).
- **Stoner-instability / weak-itinerant FM**: don't trust ACBN0 quantitatively; use a fixed $U$ scan instead of self-consistent ACBN0.
