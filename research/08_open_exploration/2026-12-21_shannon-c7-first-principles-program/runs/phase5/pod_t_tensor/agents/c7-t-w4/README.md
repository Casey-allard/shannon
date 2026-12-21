# c7-t-w4 — Phase 5: all-T threshold extension, extended D4-failure screen, Q=3 hunt status

Agent `c7-t-w4`, Pod T Phase 5 (`task-76`). All writes are under
`runs/phase5/pod_t_tensor/agents/c7-t-w4/`; phases 0–4 read-only. Lead issued
a final call during the long screen/enumeration runs; unfinished computations
are labelled open below. Exact claims are rational/integer; least-squares
residuals are numerical diagnostics only.

## 1. All-T threshold status (no extension beyond ≤6 proved)

Carried Phase-4 theorem (w5): minimum coordinate-blocking set size is 7 in both
P3 offdiag (56) and F357 offdiag (70), hence **every sound P3/77-fitting
tensor with ≤6 nonzero off-diagonal triples (support ≤13) is coordinate-sealed
and has `Q(T)≥4` for every tensor on the stratum with nonzero diagonal**.

**No all-T `Q(T)≥4` proof beyond ≤6 nonzero off-diagonal triples was completed
in Phase 5.** Observations only (not an extension claim):

* Size-7 escape-free coordinate-blocking supports are numerous (Phase 4 found
  30 P3 + 30 F357; Phase-5 partial MILP enumeration reached **≥475 distinct
  P3 supports** before being stopped at the final call; full classification
  open).
* If a tensor supported on `diag ∪ O` has some zero entry so its effective
  nonzero off-diagonal support is ≤6, it falls under the carried coordinate
  theorem. If `O` contains a monomial hyperedge `E_D` and all `E_D` entries are
  nonzero, `<4> ≤_deg T` gives a degeneration-monotone spectral-point lower
  bound `H(T)≥4`; this is **not** a proof of plain `Q(T)≥4` and is not claimed
  as an all-T threshold extension.

## 2. Extended D4-failure screen (partial; final call)

`scripts/extend_screen.py` planned 594 new candidates: F567/F367 O34
all-ones, extra random coefficients and algebraic coefficient families
(`prod_linear`, `poly_ijk`, `det_moment`, `paley_char`, `legendre_sum`) on the
30+30 size-7 blocking supports, 25×2 new random P3 escape supports,
random-coefficient perturbations of the 31 Phase-2 77 escape supports, and
enumerated blocking supports. The run was stopped at the final call after
processing ~450/594 candidates (`outputs/extend_screen.log`); the final JSON
was not written, so only the log (with group, nnz, mod-rank minima and RMS for
every provisional flag) is captured.

**Provisional low-budget flags:** 55 candidates exceeded `1e-11` RMS with the
2-start, `max_nfev=100` screen; all were algebraic-coefficient tensors
(`prod_linear` / `poly_ijk`) on size-7 blocking supports. They are **not**
Q=3 claims. A higher-budget refinement (`scripts/refine_flags.py`, 12 random
starts, `max_nfev=400`) was completed for the first 24 of these 55 provisional
flags (`outputs/refine_flags.json`): **every one dropped to RMS ≤ 2.17e-10**
(most ≤1e-12; e.g. the largest low-budget flag `alg_p3_22_prod_linear` went
from `2.31e-3` to `5.14e-14`). Thus these flags were optimizer local minima /
conditioning artifacts, consistent with D4 restrictions existing. The remaining
31 provisional flags were not refined before the final call (open; same
algebraic families). w5 independently found P3 variant flags were false
alarms with residuals ~`1e-16`. No confirmed numerical D4 failure was found;
**no Q=3 flag conclusion (none)**.

## 3. Q=3 hunt and new functionals

* No `Q(T)=3` witness, no certified `Q~(T)<theta(C7)=3.3176672073940954`, and no
  new valid monotone multiplicative functional `H<theta` were obtained.
* New-functional attempts remain ruled out by explicit counterexamples:
  Rényi flattening entropies `α=2,3,5,∞` all fail M1 monotonicity on the
  explicit Phase-2 restriction (`H_α(T)<H_α(X)`; `outputs/renyi_probe.json` in
  Phase 4), analytic rank over F2 fails M3 (`ar(<2>)=log2(16/9)=0.830075<2`),
  and the Koszul-ratio candidate fails M2 over F2. No Phase-5 candidate passed
  (M1)–(M3).
* Exact ranks/Koszul checks carried from Phase 4 remain: the exceptional
  `coordblock_p3_23_ones` has ranks `(7,7,7)` and Koszul border LB 7; new
  size-7 blocking supports have exact ranks `(7,7,7)`; all Phase-4 exact
  results unchanged.

## 4. Deliverables / status

| path | contents |
|---|---|
| `scripts/enum_blocking7.py` | (stopped) exhaustive size-7 blocking-support MILP enumeration attempt; log in `outputs/` was not written before stop (stdout in background job only) |
| `scripts/enum_blocking7_escapefree.py` → `outputs/enum_blocking7_escapefree.log` | partial escape-free blocking size-7 enumeration (P3 ≥475 supports found; incomplete) |
| `scripts/extend_screen.py` → `outputs/extend_screen.log` | partial 450/594-candidate extended D4 screen; 55 provisional algebraic flags |
| `scripts/refine_flags.py` → `outputs/refine_flags.json` | 12-start refinement of first 24 provisional flags: all RMS ≤2.17e-10 |
| `scripts/phase4_summary`/`phase4` inputs | Phase-4 count erratum (10 `(7,6,7)` + 2 `(7,7,6)` =12) carried unchanged |
| `outputs/phase5_summary.json` | consolidated Phase-5 numbers, threshold statement, partial run statuses |

**Open/unfinished at final call:** full classification/count of escape-free
blocking size-7 supports and their all-T status; remaining 31 unrefined
provisional flags; full 594-candidate extended screen; full size-7 blocking
enumeration. No `.npy/.npz/__pycache__` outputs.
