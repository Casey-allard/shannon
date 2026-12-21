# c7-t-w4 — Phase 4: constructive hard candidates, D4-failure screening, exact checks, new-functional attempts

Agent `c7-t-w4`, Pod T Phase 4 (`task-69`). All writes are under
`runs/phase4/pod_t_tensor/agents/c7-t-w4/`; Phases 0–3 are read-only inputs.
All exact claims use rational/integer arithmetic or exact finite-field ranks;
least-squares residuals are explicitly **numerical diagnostics only**.

## 0. Erratum fixed (Pod V rank-count slip, 10+2 vs 12)

The Phase-2 README sentence (“12 supports drop one mode-1/2 flattening rank
from 7 to 6 (type `(7,6,7)`), 2 support type `(7,7,6)`”) was a count slip.
Authoritative recount from the Phase-2 raw JSON
(`phase2/.../outputs/escape_search_p3.json`):

* of the 60 P3 maximal random-greedy escape supports (all-ones tensor),
  **exactly 12** drop one flattening rank from 7 to 6,
  **10 of type `(7,6,7)` and 2 of type `(7,7,6)`**;
* the remaining 48 are `(7,7,7)`;
* four sampled `(7,7,7)` supports had neither coordinate nor block
  certificate (these are samples, not part of the 12 rank drops).

This correction is recorded machine-readably in
`outputs/phase4_summary.json` (`rank_count_erratum`) and below in
`submission.json` (claim `P4-W4-C0`). No other Phase-2 number changes.

## 1. Bottom line

* **No `Q(T)=3` witness, no `Q~(T)<theta(C7)=3.3176672073940954`, no new valid
  monotone multiplicative functional `H<theta` found.**
* New **coordinate-blocking size-7 escape supports** were found for both P3
  (30 distinct) and 77-F357 (30 distinct) via ILP. All-ones tensors on all 60
  have exact ranks `(7,7,7)`; 29/30 P3 and 30/30 F357 admit exact `A=B`
  block-partition certificates. The single P3 support
  `coordblock_p3_23_ones` blocks all 35 coordinate projections, escapes all
  P3 monomial hyperedges, has **no** `A=B` block certificate, exact ranks
  `(7,7,7)`, and Koszul border lower bound 7; numerical D4 least-squares RMS is
  `3.44e-16` (diagnostic only, not a proof of Q≥4).
* **Large D4-failure screen (420 sparse candidates): no candidate with a
  positive/large numerical D4 residual.** Maximum RMS `4.54e-12`, median
  `4.20e-15`, minimum `2.61e-17`; zero candidates exceeded the `1e-11` flag.
  This covers baselines, coordinate-blocking families (all-ones + random
  coefficients), Phase-2 P3/77 hard supports, all single-off-diagonal P3
  tensors, translation orbits, and random subsupports/coefficients of
  O20/O34.
* **New functional attempts:** the Phase-2 entropy monotonicity counterexample
  also refutes all Rényi variants `α=2,3,5,∞` (`H_α(X)>H_α(T)` on the same
  explicit restriction `X=(A⊗B⊗C)T`, numerical diagnostic). Together with
  Phase-2 exact failures for analytic rank (M3) and Koszul ratio (M2), no new
  candidate H passes (M1)–(M3).
* **Exact checks on the new hard candidate:** `coordblock_p3_23_ones` ranks
  `(7,7,7)` over Q; Koszul border lower bound 7 (exact mod 2,3,5 ranks).

## 2. Coordinate-blocking escape supports (new)

A support `O` (non-diagonal triples) blocks all coordinate-projection D4
certificates iff for every 4-subset `W⊂{0..6}` there is a non-diagonal
`t∈O` with all coordinates in `W` (then `T|_{W^3}` is not diagonal for any
nonzero coefficients). We solved MILP independent-set problems with
*blocking constraints* for all 35 `W` plus *escape constraints*
`Σ_{t∈E_D} x_t ≤ |E_D|-1` for all monomial-degeneration hyperedges (P3: 7,952;
F357: 3,752), using 30 random-weight solves per family
(`scripts/coord_blocking_search.py`, `outputs/coord_blocking_p3.json`,
`outputs/coord_blocking_77.json`).

* **P3:** 30 distinct supports, all size **7** (minimum); by construction all
  block all 35 W and contain no P3 hyperedge `E_D`.
* **F357:** 30 distinct supports, all size **7**; all block all 35 W and
  contain no 77 hyperedge.
* Exact all-ones checks (`scripts/coord_blocking_exact.py`,
  `outputs/coord_blocking_exact.json`):
  * P3: all 30 rank `(7,7,7)`; 29/30 admit exact `A=B` block-partition
    certificate (rational C solved over Q); **1/30 has no block certificate**.
  * F357: all 30 rank `(7,7,7)`; all 30 admit exact `A=B` block certificate.
* The exceptional support:
  `coordblock_p3_23_ones` with
  `O = [(0,6,0),(1,1,0),(2,1,2),(3,2,3),(3,4,3),(4,5,4),(5,6,5)]`
  (diag + O = 14 nnz). It is P3-fitting, blocks every coordinate W, escapes
  all P3 monomial degenerations, is not certified by our exhaustive `A=B`
  block-partition test over all 350 unordered 4-block partitions (equivalent
  to all ordered partitions up to row permutation), has exact flattening ranks
  `(7,7,7)`, and Koszul border lower bound **7** (`outputs/koszul_phase4.json`).
  Its numerical D4 RMS is `3.44e-16` (single diagnostic), so it is a hard
  candidate for exact rational map search, not a `Q=3` certificate.
* Exact certificate search for these supports used all 35 coordinate subsets
  and all 350 unordered 4-block partitions with `A=B` 0/1 block indicators and
  C solved exactly over Q. This is **not** a general-map infeasibility proof.

## 3. Large D4-restriction failure screen (420 candidates)

`scripts/hard_screen.py` → `outputs/hard_screen.json`, `hard_screen.log`.
Each candidate is a diagonal-1 sparse tensor on an allowed P3/77 support. For
each, we computed exact/modular flattening ranks (mod 2,3,5,7,101) and ran an
analytic-Jacobian (`trf`) least-squares solve for `(A⊗B⊗C)T=D4`, 2 random
starts each (`scripts/d4_fail_lib.py`; calibration on lead O20 gives RMS
`4.4e-17` in 0.23 s for 3 starts). Candidate groups:

| group | count | max RMS | median RMS |
|---|---:|---:|---:|
| baselines (lead O20, O34, T_Q4) | 3 | 2.0e-14 | 1.9e-14 |
| coordinate-blocking supports (all-ones + 2 random coeff patterns each) | 180 | 7.4e-13 | 3.3e-15 |
| Phase-2 P3 rank-drop records (all-ones) | 16 | 8.6e-15 | 1.8e-15 |
| Phase-2 77 MILP escape supports (all-ones) | 31 | 7.9e-13 | 5.0e-15 |
| single off-diagonal P3 triples (±1) | 112 | 6.5e-13 | 4.2e-15 |
| P3/F357 translation orbits (ones & alternating signs) | 36 | 6.6e-13 | 6.0e-15 |
| random subsupports/coefficients of O20/O34 | 42 | 4.5e-12 | 7.0e-15 |

**No candidate exceeded RMS `1e-11`; maximum was `4.54e-12`**
(`rndsub_O20_sz8_1`). Thus within this broad sparse catalogue we found **no
numerical indication of D4-restriction failure**; all are consistent with
`Q(T)≥4`. This is diagnostic only (least-squares minima near zero are not
exact certificates; a nonzero residual from finite starts would not by itself
prove infeasibility).

## 4. New monotone multiplicative functional attempts (Phase-4 additions)

Using the explicit Phase-2 restriction counterexample arrays
(`T`, `A`,`B`,`C` in `phase2/.../outputs/functionals_probe.json`), we tested
Rényi flattening entropies:
`H_α(T)=2^{(1/(1-α)) log2 Σ p_i^α}` (and `α=∞`, min-entropy) on the mode-1
flattening, where `X=(A⊗B⊗C)T`.
`scripts/renyi_probe.py` → `outputs/renyi_probe.json`:

| α | `H_α(T)` | `H_α(X)` | restriction-increases (M1 fail) |
|---:|---:|---:|---|
| 2 | 1.20050 | 1.99726 | yes |
| 3 | 1.15112 | 1.99590 | yes |
| 5 | 1.12456 | 1.99319 | yes |
| ∞ | 1.09846 | 1.92855 | yes |

All Rényi variants fail monotonicity on the same explicit restriction
(numerical, strict large gaps). Together with Phase-2 exact counterexamples
(analytic rank over F2 fails M3; Koszul-ratio candidate fails M2), the natural
new functional candidates remain ruled out. No valid `H` below theta exists in
our tests.

## 5. Exact checks / calibration

* New exact rank/Koszul results as above; no exact `Q(T)` determination for
  the new hard candidates (beyond floor `Q~≥Theta` and any known certificates
  inherited from Phase-1/2).
* Carried calibration: `C5=√5`, `G27 Haemers rank 7<9`, `K2/edgeless`, C7
  corridor `3.2588407547461085 ≤ Theta(C7) ≤ 3.3176672073940954`,
  `H_f(C7)=3.5`, `alpha(C7)=3`. No finite-level Theta claim.
* `T_Q4` (`Q=Q~=4` exact) and lead `O7` exact certificate remain as recorded
  in Phase 0–2; not re-proved here beyond baselines.

## 6. Files

| path | contents |
|---|---|
| `scripts/d4_fail_lib.py` | fast analytic-Jacobian D4 least-squares diagnostic |
| `scripts/coord_blocking_search.py` → `outputs/coord_blocking_p3.json`, `coord_blocking_77.json` | 30+30 size-7 coordinate-blocking escape supports (MILP) |
| `scripts/coord_blocking_exact.py` → `outputs/coord_blocking_exact.json` | exact ranks + coordinate/block certificate search for all 60 supports |
| `scripts/hard_screen.py` → `outputs/hard_screen.json`, `hard_screen.log` | 420-candidate D4 failure screen with exact/mod ranks and RMS diagnostics |
| `scripts/renyi_probe.py` → `outputs/renyi_probe.json` | Rényi entropy candidate M1 counterexamples |
| `scripts/phase4_summary.py` → `outputs/phase4_summary.json` | consolidated numbers + rank-count erratum |
| `scripts/koszul_phase4.py` → `outputs/koszul_phase4.json` | Koszul LB for exceptional blocking support |

All outputs are text/JSON; no `.npy/.npz`/`__pycache__` binaries. Pinned
command: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
