# PAOFLOW Memory & Performance Overhaul — September 2026

Session record: diagnosis, changes, measurements, and remaining opportunities.

Branch: `develop-marco`
Commits: `6a4f0b8f` … `d6ce27fc` (7 commits)
Files: 13 source, 5 test (618 insertions, 189 deletions)
Test suite: **920 → 925 passing** (2 pre-existing failures, unrelated: missing UPF fixtures in `test_basis_gen_radial.py`)

---

## Executive summary

Two independent workstreams:

1. **`pyskeaf`** — fixed a memory blow-up, an intermittent hang, and a 2.8× algorithmic
   inefficiency. Production run went from **3550 s → 2900 s**.
2. **PAOFLOW core pipeline** — converted the projection → Hamiltonian → interpolation
   chain from *replicated* to *distributed* MPI arrays. A 24-atom NbSn₂ system
   (`nawf = 440`) that could not run at all on 128 cores now scales across nodes.

The unifying theme in the core pipeline: **large arrays were being broadcast to every
rank even though nearly every consumer was already rank-0 guarded.** Adding ranks made
memory *worse*, not better. After the changes, adding nodes reduces per-node memory as
expected.

---

# Part 1 — pyskeaf

## 1.1 Reporting bug that masked everything (`PAOFLOW.py`)

`finish_execution()` reported "Memory usage on rank 0: 254.1094 GB".

`resource.getrusage().ru_maxrss` is in **kilobytes on Linux but bytes on macOS/BSD**.
The code always divided by `1024²` and printed "GB", so on macOS it printed **MB
mislabelled as GB**. Verified locally: allocating a 200 MB array raised `ru_maxrss` by
200,032,256.

Actual usage was 254 **MB**. Fixed with a platform-aware divisor.

> Note: this counter only measures MPI ranks — it never sees joblib/loky worker
> processes, which is where pyskeaf's memory actually lives.

## 1.2 Per-slice scratch memory (`pyskeaf/slice_ops.py`)

`build_slice` allocated full `(M, 4)` index and weight arrays for all `numx²` points at
once. At `num_interpolation=256` (`numx = 4·255+1 = 1021`, `M ≈ 1.04×10⁶`):

| | peak alloc / slice | time / slice |
|---|---|---|
| before | 376 MB | 0.138 s |
| after | **37 MB** | **0.127 s** |

Fixed by evaluating each slice in row blocks of `_SLICE_BLOCK_POINTS = 1 << 16`. Points
are independent, so results are **bit-identical** (verified with `np.array_equal`
against the unblocked path). Slightly *faster* from better cache locality.

## 1.3 Retained BXSF grids (`pyskeaf/runner.py`)

`SKEAFResult.bxsf` held a reference to the entire `(nx, ny, nz)` energy grid, and
`run_paoflow_bxsf_files` accumulated one `SKEAFResult` per band per Fermi energy. Only
`filename`, `nx`, `ny`, `nz` were ever used downstream (by `_results_header`).

Scanning *N* BXSF files kept all *N* grids alive simultaneously. For a 200³ grid that is
~64 MB per band — 20 bands × 3 energies ≈ 4 GB retained for nothing.

Fixed: results now store a `dataclasses.replace` copy with `energies` emptied, and each
grid is freed before the next file is read.

## 1.4 The hang — loky's idle worker timeout (`pyskeaf/runner.py`)

**Symptom:** run hung for 10+ hours after band 8, preceded by
`UserWarning: A worker stopped while some jobs were given to the executor.`

**Root cause.** joblib's `LokyBackend.configure` passes `timeout=idle_worker_timeout`,
default **300 s**. A worker idle that long exits on its own; if it was mid-handoff, its
future never completes and `Parallel` blocks forever.

The trigger was a timing coincidence: measured per-angle runtime at `numint=256` is
**4–5 minutes**, and with 50 angles over 16 workers the tail of every sweep leaves ~14
workers idle for longer than 300 s. They were reaped on *every* band; bands 7 and 8 won
the race, band 9 lost it.

**Fix:** `idle_worker_timeout=86400` (guarded by an `inspect.signature` check for older
joblib) plus `batch_size=1` so no worker sits on a queue it hasn't started. Verified the
kwarg reaches the live executor (`_executor._timeout == 86400.0`).

**Also added:** `paoflow.pyskeaf(angle_timeout=<seconds>)` → `SkeafConfig.angle_timeout`
→ `Parallel(timeout=...)`. Default `None` preserves existing behaviour; a value turns a
stalled worker into a `TimeoutError` instead of an unbounded hang.

## 1.5 The *other* loky warning — memory-leak heuristic

The same warning text has **two** distinct causes in loky. After fixing the timeout, the
warning persisted on band 9 via the second path:

```python
_MAX_MEMORY_LEAK_SIZE = int(3e8)   # 300 MB
```

After each task, if a worker's RSS grew >300 MB above its post-first-task reference and
a forced `gc.collect()` doesn't recover it, the worker declares itself leaky and exits.

Measured RSS growth (band 9, `numint=96`, successive angles in one process):

```
angle 1:  494.9 MB   <- loky reference
angle 2:  537.3 MB   growth  +42.4 MB
angle 3:  564.5 MB   growth  +69.6 MB
angle 4:  565.8 MB   growth  +70.9 MB
angle 5:  569.6 MB   growth  +74.7 MB
```

It **plateaus** — this is allocator fragmentation from ~10⁵ tiny per-orbit contour
arrays, not a real leak. Scaled to `numint=256` it crosses the 300 MB threshold, which
is why only the orbit-richest band trips it.

**This path is harmless.** From loky's source, `_sendback_result` happens *before* the
memory check, so a worker exiting this way has already delivered its result. No future
is orphaned; loky simply respawns. It cannot cause the hang.

## 1.6 `match_chunks` — 2.8× algorithmic win (`pyskeaf/orbits.py`)

Profile (band 9, `numint=128`, 49,401 orbits) **before**:

| phase | time | share |
|---|---|---|
| `build_slice` | 24.1 s | 21% |
| `find_closed_orbits` | 16.3 s | 14% |
| **`match_chunks`** | **72.8 s** | **64%** |

`builtins.len` alone was called **31.7 million times**.

`_find_best_match` scanned **every** chunk for every orbit — but both its branches
require the chunk's tail to be within `_MAX_MATCH_SLICE_GAP = 3` slices of the query. A
chunk whose tail is older can never match again, *and* can never advance (only a match
advances a tail). So ~8,000 dead chunks were re-examined for all 49,401 orbits.

**Fix:** maintain an ascending `active` list of still-matchable chunk indices, rebuilt
once per slice. Also moved an unused `len(ch)` out of the hot path.

Proven bit-identical by monkeypatching `_find_best_match` back to `range(len(chunks))`:

```
full scan  :  57.0s  8289 chunks
active only:  20.2s  8289 chunks  -> 2.8x
IDENTICAL CHUNKS: True
```

## 1.7 Phase 0 — measured profile at production settings

One angle, band 9, `numint=256`, `numx=1021`, 103,124 orbits, 13,672 chunks:

```
build_slice : index map      29.4s  14.0%
build_slice : lagrange       95.1s  45.4%
build_slice TOTAL           124.5s  59.4%
find_closed_orbits           37.8s  18.0%
match_chunks                 46.9s  22.4%
---- one angle wall         209.6s
```

**`build_slice` is band-independent** (same grid and geometry), so across bands 7/8/9 it
is ~70% of all compute; only contours and matching scale with orbit count.

### The Lagrange kernel is memory-bound, not compute-bound

```
89.4 ns/point   7.16e8 gathers/s   1.88 effective GFLOP/s
grid = 538 KB  (fits L2, not L1)
```

1.88 GFLOP/s against a ~50 GFLOP/s scalar peak means it is **L2-gather-latency bound**.
The kernel is already Numba-JIT'd, so a straight Rust port would gain ~1.2×.

### Implication for a Rust backend

Realistic per-phase factors (1.2× / 25× / 8× / 8×) give

$$0.454/1.2 + 0.224/25 + 0.180/8 + 0.140/8 \approx 0.427$$

**≈ 2.3× overall**, after which ~88% of remaining runtime would still be that one
kernel. **Conclusion: a Rust port does not touch the actual bottleneck.** The levers for
the interpolation kernel are SIMD gather, cache blocking, or GPU — and the cheapest
lever of all is `num_interpolation`, since cost scales as $O(\text{numx}^3)$.

## 1.8 pyskeaf result

Production run (bands 7/8/9, `numint=256`, 50 angles): **3550 s → 2900 s (18%)**.

The smaller-than-expected gain is informative: it implies `match_chunks` was only ~28%
of runtime at `numint=256`, not the 64% measured at 128 — confirmed by the Phase 0
profile above (22.4%).

---

# Part 2 — PAOFLOW core pipeline

Target system: NbSn₂, 24 atoms, **nawf = 440**, Lonestar6 @ TACC (128 cores, 256 GB/node).

## 2.1 A partition trap found before it caused silent corruption

`scatter_full` and `load_balancing` produce **different k partitions**:

```
size=3 mismatches (nk,npool): [(12,2),(12,3),(12,4),(13,2),...,(100,4)]
size=4 mismatches (nk,npool): [(12,2),(12,3),(12,4),(13,2),...,(100,4)]
```

They coincide **only for `npool == 1`**. `projections()` used `load_balancing` while
`build_Hks` uses `scatter_full`. Had this been left alone, every `npool > 1` run would
have silently paired each k-point's projections with the wrong eigenvalues — **wrong
physics, no error message**.

Both now use `scatter_full`, and `Sks` moved from `gather_array` to `gather_full` to
match.

> **Rule for future distributed code:** use `scatter_full`/`gather_full` consistently on
> both ends, and recover global indices via `scatter_full(np.arange(nk), npool)`.

## 2.2 What `npool` actually is

`npool` is **not** QE's `-npool`. It creates no pools of processors. Measured on 4 ranks
with a 0.25 GiB array:

```
npool=  1  per-rank first-dim=[1024, 1024, 1024, 1024]  scatter=0.045s
npool=  4  per-rank first-dim=[1024, 1024, 1024, 1024]  scatter=0.028s
npool= 64  per-rank first-dim=[1024, 1024, 1024, 1024]  scatter=0.028s
```

The per-rank share is identical for every value. `npool` only splits each transfer into
that many sequential `Scatterv`/`Gatherv` calls — a message-size safety valve for MPI
stacks that choke on multi-GB messages. **Leave it at 1.**

## 2.3 `build_Hks` — redundant compute + a doubled allocation

Every rank looped all `nkpnts` producing an identical array, and the function allocated
**two** full-size arrays:

```python
Hksaux = np.zeros((nawf, nawf, nkpnts, nspin), dtype=complex)
Hks    = np.zeros((nawf, nawf, nkpnts, nspin), dtype=complex)   # never used
...
        Hks = Hksaux    # rebound inside the k/spin loop
```

The second `np.zeros` was pure waste **on every rank**.

**Fix:** scatter the k-points, build only the local share, gather on rank 0.

**Verification** — bit-exact against a verbatim transcription of the original serial
algorithm:

```
ranks=1,2,4,7  ×  shift_type=0,1,2  ×  nspin=2   ->  max|diff| = 0.000e+00
```

`nkpnts=37` is divisible by none of those (uneven distribution covered); also tested
`NK=3` and `NK=5` on 6 and 8 ranks so some ranks receive an empty share — all exact.

New tests: `tests/unit/hamiltonian/test_build_hks.py` (4 tests).

## 2.4 `comm.bcast` wastes a full-size transient

Measured, two ranks, 1.5 GiB array:

```
rank 0: comm.bcast delta=+1.50 GiB   Bcast delta=+0.00 GiB
rank 1: comm.bcast delta=+1.50 GiB   Bcast delta=+1.50 GiB
```

`comm.bcast` is pickle-based. **Rank 0 gains nothing** — it already holds the array —
yet pays a full-size serialization buffer. `U` and `Sks` now go through the chunked
buffer-based `broadcast_single_array`.

## 2.5 `U` — distributed end-to-end via explicit accessor

`projections()` computed `U` distributed, gathered it to rank 0, then **broadcast the
full array back to every rank**. For $n_{bnds}{=}300$, $n_{awf}{=}200$, $n_k{=}64000$
that is ~61 GB replicated per rank.

The enabler for removing it: `build_Pn` is a plain sum over k,

$$P_n = \frac{1}{N_k N_\sigma}\sum_{\mathbf{k},\sigma}\sum_i |U_{in\mathbf{k}\sigma}|^2$$

so it reduces exactly via `Allreduce` without ever assembling the full array.

**Changes:**
- `projections()` stores `U_local` only — no gather, no broadcast.
- `do_projectability` gains `build_Pn_distributed()` using `Allreduce`.
- `build_Hks` reads `DataController.local_projections()`.
- New `DataController.full_projections()` assembles it on demand for the documented
  elphon workflow (`docs/internals/Electron-Phonon-Coupling.md`,
  `examples/elphon_example/main.elphon.py`, `gen/paoflow_driver.py`,
  `transport/io/write_debug.py` all updated).

**Verification** across ranks *and* `npool`:

```
ranks=1,2,4 × npool=1,2,3  (nk=37, nspin=2)
  full_projections round-trip = EXACT
  Hks   max|diff| = 0.00e+00
  Pn    max|diff| ≤ 1.4e-14      (reduction-order only; pthr threshold is 0.95)
```

Per-rank `U` drops from the full array to $1/N$ of it.

## 2.6 `pao_sym` — full-BZ broadcast made conditional

The IBZ → full-BZ expansion crashed the job. `symmetrize=False` (the default) was
correctly propagating, but the biggest allocation sat **outside** that guard:

```python
    else:
        Hksp = np.zeros((full_grid.shape[0], nawf, nawf), dtype=complex)
    comm.Bcast(Hksp)          # unconditional, before the symm_grid check
    if symm_grid:
        ...
```

`wedge_to_grid` already gathers the result onto rank 0; this then allocated a full copy
on all X−1 other ranks. With `symmetrize=False` every one of those copies is **dead on
arrival** — `_expand_kspace_hermitian` ends with `if rank == 0: return ... / return None`.

It is genuinely needed only when `symmetrize=True`, because `symmetrize_grid` →
`symmetrize` indexes `Hksp[nki]` with **global** k-indices.

**Fix:** broadcast only when `symm_grid` is true; return `None` off rank 0 otherwise;
guard `A_full[..., np.newaxis]`. Same for the `nspin=2` path.

**Verification.** `pao_sym` had **zero** test coverage. Built a parity harness (synthetic
simple-cubic, one atom, s+p, symmetry {E, I}, 36-point wedge → 64-point full BZ),
captured rank-0 output from the unmodified code, then re-ran:

```
ranks=1: identical=True  max|diff|=0.000e+00   rank 1: NoneType (was ndarray)
ranks=2: identical=True  max|diff|=0.000e+00
ranks=4: identical=True  max|diff|=0.000e+00
```

`symmetrize=True` also exercised at 1/2/4 ranks — no deadlock, rank-independent checksum.
Converted into `tests/unit/hamiltonian/test_pao_sym_expansion.py` (5 tests).

## 2.7 `k -> R` — dead allocation + `Hks` replication

```python
arry['HRs'] = np.zeros_like(arry['Hks'])          # allocated, immediately discarded
arry['HRs'] = FFT.ifftn(arry['Hks'], axes=[2, 3, 4])
```

Same dead-allocation pattern as `build_Hks`. Removed.

`broadcast_single_array('Hks')` was also removed after auditing every consumer:

| consumer | guard |
|---|---|
| `pao_eigh` | `if rank == 0: ... else: arrays['Hks'] = None`, then `scatter_full` |
| `write_Hk_acbn0` | `if self.rank == 0:` |
| `write_HRs` | `if self.rank == 0:` |
| `atmproj_tools.reshape_pao_hamiltonian` | **unguarded** → routed through new accessor |

`pao_eigh` explicitly sets `Hks = None` off rank 0 — it already expected a rank-0-only
array, so the broadcast was vestigial. Added `DataController.full_hamiltonian_k()`.

## 2.8 `interpolated_hamiltonian` — `free_HRs`

`HRs` sat replicated on all ranks straight through the interpolation peak, despite
`do_double_grid` having already taken its scattered copy at the top of the function.

New `free_HRs=True` argument releases it immediately after `do_double_grid`. Safe for
the standard flow: `do_gradient` uses `Hksp` not `HRs`, and `pao_eigh` already does
`del arrays['HRs']` unconditionally — this just moves the deletion one step earlier.
Pass `free_HRs=False` when calling `topology` or `berry_phase` without an intervening
`pao_eigh`.

## 2.9 Projection pipeline — 13.4× on the Löwdin step

`ortho_atwfc_k` had already been optimized, but the **same two patterns survived
untouched** in `read_QE_wfc` and `read_VASP_wfc`, which `calc_proj_k` calls first:

```python
ovp = np.zeros((nbnd, nbnd), dtype=complex)
for n in range(nbnd):
    for m in range(nbnd):
        ovp[n, m] = np.sum(np.conj(wfc[n]).dot(wfc[m]))   # nbnd^2 Python iterations
eigs, eigv = np.linalg.eigh(ovp)                          # eigendecomposition computed...
X = scipy.linalg.sqrtm(ovp)                               # ...then discarded for a Schur sqrtm
owfc = np.linalg.solve(X.T, wfc)
```

Two problems: an $n_{bnd}^2$ Python loop building a Hermitian matrix (computing both
$(n,m)$ and $(m,n)$), and `sqrtm` doing a general Schur square root on a matrix `eigh`
had already diagonalized one line above.

```
nbnd=200 igwx=20000
  overlap: loop   0.687s -> gemm   0.025s   ( 27.7x)
  loewdin: sqrtm  0.139s -> eigh   0.030s   (  4.7x)
  total  :   0.825s ->   0.054s   ( 15.2x)   ovp match=True  owfc match=True
nbnd=400 igwx=40000
  overlap: loop   4.466s -> gemm   0.184s   ( 24.3x)
  loewdin: sqrtm  0.835s -> eigh   0.211s   (  4.0x)
  total  :   5.301s ->   0.395s   ( 13.4x)   ovp match=True  owfc match=True
```

**This is per k-point**, so it multiplies by the local k share.

Applied the identity already documented in `ortho_atwfc_k`: for Hermitian `ovp`,
`solve(sqrtm(ovp).T, wfc) == (ovp^{-1/2}).conj() @ wfc`, built as `U* Λ^{-1/2} Uᵀ`.

**Also cleaned up:**
- Dead `wfc = np.array(wfc) * scalef` before `return` (only `owfc` is returned). It was
  also physically inert — Löwdin orthonormalization makes `owfc` independent of any
  global input scale. Removed with a comment so nobody "restores" it.
- **Latent import bug:** `scipy.linalg.sqrtm` was called but `scipy.linalg` is never
  imported in that module — it only worked by accident via another scipy submodule.

---

# Part 3 — Configuration guidance

## 3.1 Replicated vs distributed arrays

This distinction drives every sizing decision:

- **Replicated** (`HRs`, and formerly `U`/`Hks`): node memory = `ranks_per_node × A`.
  Adding ranks makes it **worse**.
- **Distributed** (`Hksp`, `U_local`, `Hks_local`): node memory = `A / n_nodes`,
  independent of ranks per node. Adding **nodes** helps; ranks-per-node cancels.

## 3.2 Sizing the dense interpolation grid

`interpolated_hamiltonian` **doubles the grid in every direction by default**
(`nfft = 2·nk` when unspecified) — that is **8× the k-points**.

$$\text{dense} = n_{awf}^2 \cdot n_{fft1}n_{fft2}n_{fft3} \cdot n_{spin} \cdot 16\ \text{B}$$

For `nawf = 440`, peak is 2× total (`gather_scatter` holds input and output):

```
nfft   total GiB  | peak GiB per node
                  |   1      2      4      8   nodes
21     26.7       |   53.4    26.7    13.4     6.7
24     39.9       |   79.8    39.9    19.9    10.0
28     63.3       |  126.7    63.3    31.7    15.8
32     94.5       |  189.1    94.5    47.3    23.6
36     134.6      |  269.2   134.6    67.3    33.6
42     213.7      |  427.5   213.7   106.9    53.4
```

**Constraint:** `nfft ≥ nk` in every direction. `zero_pad` *inserts* zeros — it is not a
resampler (`down_samp` exists separately). A smaller `nfft` yields negative padding.

## 3.3 Recommended launch

```bash
#SBATCH -N 8
#SBATCH -n 128
export OMP_NUM_THREADS=8       # ranks_per_node × OMP_NUM_THREADS ≤ cores_per_node
export MKL_NUM_THREADS=8
ibrun python main.py
```

- `npool`: leave at **1**.
- `OMP_NUM_THREADS`: set explicitly — `build_Hks` and `do_non_ortho` call dense BLAS and
  will otherwise oversubscribe.
- Memory scales with **nodes**, so prefer more nodes over more ranks per node.
- **`nawf` is a quadratic lever**: memory ∝ $n_{awf}^2$. `nawf = 440` is 18.3
  orbitals/atom — dropping from `extended`/`standard` to a smaller basis preset would cut
  memory ~4× if it halves `nawf`.

---

# Part 4 — Verification methodology

Every numerical change was validated against a captured reference, not just the test
suite:

| change | method | result |
|---|---|---|
| `build_slice` blocking | `np.array_equal` vs unblocked | bit-identical |
| `match_chunks` active set | monkeypatch `_find_best_match` to full scan | identical chunks |
| `build_Hks` distribution | verbatim serial transcription, 1/2/4/7 ranks × 3 shift types | `max|diff| = 0` |
| `U` distribution | round-trip + `Pn` + `Hks`, 1/2/4 ranks × npool 1/2/3 | exact / ≤1.4e-14 |
| `pao_sym` broadcast | before/after `.npy` capture, 1/2/4 ranks | `max|diff| = 0` |
| Löwdin vectorization | `np.allclose` on `ovp` and `owfc` | match |

Tests added: `test_build_hks.py` (4), `test_pao_sym_expansion.py` (5), plus
`angle_timeout` coverage in `test_paoflow_api.py`.

---

# Part 5 — Open items (found, not fixed)

1. **`enforce_t_rev` does not cover the whole grid.** It loops `i, j, k` over
   `range(nk/2 + 1)` *independently*, covering $\{0,1,2\}^3 \cup \{0,2,3\}^3 = 46$ of 64
   points for `nk=4`. Mixed-index points like `(1,3,0)` are never touched. A test
   asserting $H(-\mathbf{k}) = H(\mathbf{k})^*$ fails because of this. May be harmless if
   the Hamiltonian already satisfies TR by construction, but it is not doing what the
   name claims. **Worth investigating.**

2. **`HRs` is still replicated.** Its broadcast was left in place because
   `do_berry_phase` indexes it unguarded on all ranks. Remaining `X × A` term.

3. **`do_Hks_to_HRs` looks truncated** — ends at `FFT.ifftn(...)` although its docstring
   promises `SRs` handling and a broadcast.

4. **`UU` is a view, not a copy.** In `build_Hks`,
   `np.transpose(U[:, :, ik, ispin])` returns a view, so the normalization writes back
   into `U`. Harmless today (each k touched once, `U` deleted after) but fragile.

5. **pyskeaf contour pooling.** ~10⁵ tiny per-orbit arrays per angle cause the allocator
   fragmentation that trips loky's leak heuristic. Pooling one array per slice would fix
   it. Note: downcasting `contour_xy` to float32 is **not** safe — outlines are written
   `%13.6E` (7 significant digits), at float32's precision limit.

6. **pyskeaf interpolation kernel** — 45% of runtime, L2-gather-bound at 1.88 GFLOP/s.
   SIMD gather / cache blocking / GPU are the levers; a language port is not.

---

*Generated 2026-09-07.*
