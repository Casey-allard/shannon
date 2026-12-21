# R2-5 seat 10 (`lq-p4u-w10`) — projection-rank strip theorem and restricted dual ansatz

Round 2, task-32 / SYNC_01 §R2-5, pod `pod4_upper_r2`. **Honest status: no proof
of the general projection theorem; no exact counterexample; no restricted dual
certificate obtained or tested.** This is a short partial/negative report.

## (a) Projection theorem `Σ_{b∈Z7} rank P_b ≤ 3d` for orthogonal projections with `P_b P_{b+1}=0`

All statements below are about the **orthogonal-projection subfamily only**
(`P_b=P_b^*=P_b²`, `P_bP_{b+1}=0`, cyclic indices, acting on `C^d`). It does
not by itself cover general PSD strip operators `C_{i,b}` or the POVM protocol.
Script: `projection_rank.py`; output `outputs/projection_rank.json`;
numerical search code kept in `search_rank_patterns_recorded.py`.

### Exact facts established

1. **Sharpness:** `Σ rank P_b = 3d` is attained for every `d≥1`. Explicit
   construction: `V_0=C^d`, `V_1=V_6=0`, `V_2=V_4=X`, `V_3=V_5=X^⊥` for any
   subspace `X` (e.g. `dim X=⌊d/2⌋`). Dimensions sum to
   `d+0+a+(d−a)+a+(d−a)+0 = 3d`; all consecutive pairs are orthogonal.
   Checked numerically for `d=1..8` (all `orthogonality_ok=True`).
2. **Trivial upper bound:** `P_b+P_{b+1}` is an orthogonal projection `≤ I`;
   summing the 7 inequalities gives `2Σrank P_b ≤ 7d`, i.e. `3.5d`. The
   target `3d` is strictly stronger by `d/2`.
3. **Dimension-wise necessary condition:** `r_b+r_{b+1}≤d` for every `b`,
   where `r_b=rank P_b`. Enumeration of all integer rank patterns in
   `{0..d}^7` satisfying this:
   - `d=2`: 1 pattern with sum `>3d`: `(1,1,1,1,1,1,1)` (sum 7). **Exactly
     impossible:** in `C²`, `V_{i+1}=V_i^⊥` forces alternation
     `V_1=V_3=V_5=V_0^⊥`, `V_0=V_2=V_4=V_6`, and `V_6⊥V_0` gives
     `V_0⊥V_0`, contradiction.
   - `d=3`: 7 patterns with sum `10` (`>9`). **All 7 are exactly impossible**
     by the saturated-edge closure below.
   - `d=4`: 29 patterns with sum `>12` (28 of sum 13, 1 of sum 14 = all 2s).
   - `d=5`: 91 patterns (84 sum 16, 7 sum 17).
   - `d=6`: 239 patterns (210 sum 19, 28 sum 20, 1 sum 21).
   - Hence the theorem is **proved exactly for `d≤3`** (d=1: independent set
     of C7, max 3; d=2: above; d=3: saturation closure).
4. **Exact saturated-edge closure:** if `r_i+r_{i+1}=d` then
   `V_{i+1}=V_i^⊥`. Propagating these equalities around the 7-cycle with
   parity (`V_i=W` or `W^⊥`) gives an exact contradiction whenever two
   adjacent positive-dimensional subspaces are forced equal (then
   `V_i⊥V_i`). Counts of killed patterns:
   - `d=2`: 1/1 killed; `d=3`: 7/7 killed; `d=4`: 8/29 killed, 21 survive;
     `d=5`: 14/91 killed, 77 survive; `d=6`: 15/239 killed, 224 survive.
   The survivors need strictly more geometry than pairwise dimension
   saturation.

### Numerical evidence (not proof)

`search_rank_patterns_recorded.py` (projected-gradient descent on orthonormal
subspace frames, penalty `Σ_b ||U_b^† U_{b+1}||_F²`):
- known feasible sum-`3d` patterns reach penalty `~1e-14` (validated on
  `d=3` pattern `(2,1,2,1,2,1,0)` and `d=2` pattern `(1,1,1,0,1,1,1)`);
- **all 7** `d=3` >`3d` patterns and **all 29** `d=4` >`3d` patterns
  converged only to penalty `0.346608962341533` (the all-2 `d=4` pattern to
  `0.693217924683066`), i.e. **0 realizations found**.
This supports the conjecture but a nonzero penalty of a nonconvex local search
is **not** a proof of non-existence. No counterexample found; no proof for
general `d` found. The general theorem remains **open** here.

### Scope warning

Even if proved, `Σ rank P_b ≤ 3d` bounds only configurations of orthogonal
projections with `P_bP_{b+1}=0`. The strip inequality
`Tr V_{P_a} ≤ 3` concerns general positive operators
`C_{i,b}=A_i^{(a,b)}+A_i^{(a+1,b)}` with cross-message orthogonality
`C_{i,b}C_{j,b'}=0` (`i≠j`, `|b−b'|≤1`) and non-equal totals
`Σ_b C_{i,b}=M_i`; sums `Σ_i C_{i,b}` need not be projections. Therefore a
proof of the projection theorem would not prove `α*(C7⊠²)≤10`, and no such
claim is made.

## (b) Restricted dual ansatz for the degree-4 K-lift SDP

**Not obtained and not tested numerically in this seat; no certificate claim.**

What is known from Round 1 (read-only; w02/w05/w06):
- minimal explicit `2×2` clique-localizer K-lift at `m=11`: **4,957
  variables** (new `X`: 20 real, `E`: 1463 real, `T`: 3082 real);
  realified doubled blocks `[42,20,12,6,24,12,24,12,48,24]`;
- the underlying site-localizer symmetry blocks are the ten Hermitian blocks
  `[21,10,6,3,12,6,12,6,24,12]` (stabilizer `S_{10}×D4`, 1666 real invariant
  parameters before the K doubling);
- a restricted ansatz would set each doubled block's dual PSD matrix to a
  low-dimensional affine family (e.g. a scalar multiple of a fixed
  PSD matrix or a small number of structured rank-one/commuting terms).
  Candidate count: 10 block scalars per localizer type; the K-lift has ten
  doubled blocks, so a 10-scalar ansatz is the smallest natural trial.

No candidate dual point was constructed, and therefore no primal/dual value,
PSD margin or receipt could be evaluated here. The full K-lift solve and
`npa_degree4` manifest are owned by seats w02/w04/w05/w06/w11. **This seat
claims no `alpha*(C7²)≤10` result and no SDP certificate.**

## Files and deliverable status

- `projection_rank.py` — fast exact enumerations, explicit 3d construction,
  saturated-edge closure audit (run: exit 0, 0.75 s).
- `search_rank_patterns_recorded.py` — recorded nonconvex subspace search
  (not re-run in the finalization; results quoted above and in the JSON).
- `outputs/projection_rank.json` — full audit, candidate counts, recorded
  numerical penalties, scope/conclusion text.
- `submission.json`, `README.md`.

Environment used for the recorded run:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error projection_rank.py`.
No CLARABEL SDP was solved in this seat's R2 work (no SDP certificate is
claimed), so no SCS-only claim arises; no `__pycache__`/`.pyc` written.
