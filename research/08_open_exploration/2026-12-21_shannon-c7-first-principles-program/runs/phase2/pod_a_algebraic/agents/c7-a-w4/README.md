# c7-a-w4 — Phase 2: `G_p(C7)` search and lower-bound attempts

**Agent:** `c7-a-w4` (Pod A, direct worker), task-62.
**Date:** 2026-12-21 (Phase 2). **Write scope:** this directory only.
**Focus:** ONLY the fractional Schatten-p block functional
`G_p(C7)=inf_{d≥1, M d-repr} ||M||_p^p/d` for `0<p<1`.
**Status: no strict Θ(C7) bound below ϑ(C7)=3.3176672073940954; no d-representation
with G_p(C7)<θ found; G_p≥H_f and G_p≥θ remain open.**
Corridor: `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`,
`H_f(C7;F)=7/2` for every field, `α(C7)=3, α(C7²)=10, α(C7³)=33`.
Phase-1 correction retained: `G_p≥n^p` is **open/unrefuted** (the Phase-1
"counterexample" was withdrawn); the trace argument only gives
`(1/d)Σσ_i^p ≥ n^p d^{p-1}`.

## 0. Exact facts carried into Phase 2

- `G_p` is normalized (`≥α`), induced-subgraph monotone, strong-product
  submultiplicative; `G_p(G)=n` for p≥1; `G_p→H_f` as p→0+.
- Exact clique-partition d=2 witness `N_7` (`P_i={(i,0),(i+1,1)}`,
  `N_7=Σ 1_{P_i}1_{P_i}^T`, integer-verified `N_7²=2N_7`, `tr N_7=14`,
  singular values `2` (×7), rank 7) gives the rigorous upper bound
  `G_p(C7) ≤ (7/2)·2^p` (Phase 0/1 certificate).
- Rigorous lower bound: `G_p(C7) ≥ 3.2588407547461085` (via `G_p(C7)^m ≥ α(C7^m)`
  and the certified Θ lower bound).  Window `[3.2588407547461085, 3.5·2^p]`.
- Every value of the clique bound `3.5·2^p` is `> θ` for all p>0.

---

## 1. Phase 2 expanded search for a better d-representation

All numerical objectives use exact singular values (thresholded at `1e-10`),
analytic gradients for the general complex search, and deterministic seeds.
All values below are **upper bounds on the infimum** (certified by the stated
representation), never finite-level Θ claims.

### 1.1 d=2 full multi-start local optimization with eps-homotopy
`scripts/gp_round2_d2.py` → `outputs/gp_round2_d2.json`.
General non-block-circulant complex d=2 (112 real parameters, arbitrary 2×2
edge blocks per directed edge; no symmetry).  At each p∈{0.005,0.02,0.05,0.1,
0.2,0.35,0.5,0.7,0.9}: 19 seeds = identity, witness, 5 witness perturbations
(scales .05..2), 2 random block-diagonal similarities `D N_7 D^{-1}`, 8 random
Gaussian/sparse(random-rounded) starts; each optimized by homotopy
`ε=1e-2→1e-4→1e-6` on `Σ(σ²+ε²)^{p/2}` then exact `Σσ^p` L-BFGS-B.
Result: **no seed improved the witness at any p** (`improved=false` all p).
Best values equal `3.5·2^p`: p=.005→3.512151, .02→3.548858, .05→3.623427,
.1→3.751207, .2→4.020444, .35→4.460962, .5→4.949747, .7→5.685767,
.9→6.531231.  Several random starts converged to the witness basin but none
below it; no singular-value profile with small σ_i<1 produced a lower value.

### 1.2 General d=3,4,5,6 (structured seeds: direct sums and padded witness)
`scripts/gp_round2_dims.py` → `outputs/gp_round2_dims.json`.
Seeds per d: identity; direct sum `N_2⊕I_{d-2}` (valid d-rep, extra identity
coordinates); padded clique `N_2⊗I_{d/2}` for even d; 3 perturbations of the
base seed and 1–2 random starts; p=.02,.1,.3,.5.
| d | base seed | p=.02 | .1 | .3 | .5 | best found |
|---:|---|---:|---:|---:|---:|---|
| 3 | direct sum `N2⊕I1` | 4.699239 | 4.834138 | 5.206004 | 5.633165 | =base (no improvement) |
| 4 | padded `N2⊗I2` | 3.548858 | 3.751207 | 4.309005 | 4.949747 | =witness (no improvement) |
| 5 | direct sum `N2⊕I3` | 5.619543 | 5.700483 | 5.923602 | 6.179899 | 6.099162 at p=.5 (still >clique) |
| 6 | padded `N2⊗I3` | 3.548858 | 3.751207 | 4.309005 | 4.949747 | =witness (no improvement) |
No d=3,4,5,6 seed beat the d=2 clique witness; even d (padded) reproduce it.

### 1.3 Hermitian / PSD vs general complex, d=2
`scripts/gp_round2_hermitian.py` → `outputs/gp_round2_hermitian.json`.
Hermitian d=2 representations `M=M^*` with diagonal blocks `I_2` and edge
blocks `B_i` / `B_i^*` (the clique witness is real symmetric, hence included):
seeds witness, identity, 3 witness perturbations, 10 random starts, L-BFGS-B on
`(1/2)Σ|λ_i|^p`, p=.02,.1,.3,.5.  Result: **witness is the best at every p**
(3.548858, 3.751207, 4.309005, 4.949747); no Hermitian/indefinite improvement.
PSD weighted fractional-clique covers were already exhausted in Phase 1
(d=2 and d=4, no improvement).  General complex (non-Hermitian) search §1.1
also found nothing.

### 1.4 Rank-deficient targets (alternating projection)
`scripts/gp_rank_targets.py` → `outputs/gp_rank_targets.json`.
Alternating projection onto `{rank ≤ r}` ∩ {d-representation affine space} for
d=2 ranks r=7..14 (10 trials each, 1500 steps) and d=3 ranks
r=11,12,14,16,18,21 (5 trials, 800 steps).
- d=2: exact rank r≥11 reached (tails ~1e-12), near-rank r=8 tail 1.9e-2,
  r=10 tail 7.7e-5, r=7 tail 5.0e-2.  All resulting profiles are far above the
  clique witness because the low-rank solutions have huge norm: e.g. exact
  r=11: p=.02→5.7553, .1→6.9107, .2→8.714, .5→17.8319; r=12: 6.2775, 7.5413,
  9.537, 19.9505.  No low-profile rank-deficient solution exists in this search.
- d=3: exact r=18 and r=21 reached; profiles p=.02→6.343/7.371, .1→7.937/9.094,
  .5→25.24/27.96 (huge norms).  No improvement.
Thus targeted rank-deficient low-norm representatives were not found; the
clique witness (rank 7, singular values exactly 2) remains the best profile.

### 1.5 Gauge / phase twists of the clique witness (analytic)
Give the clique witness edge entries phases `z_i,w_i` (`|z_i|=|w_i|=1`); after
permuting coordinates into the matched pairs `P_i`, each 2×2 block is
`[[1,z_i],[w_i,1]]` with `M^*M` having trace 4, so its two singular values
satisfy `σ_1²+σ_2²=4` and `σ_1σ_2=|1-z_iw_i|`.  For `0<p<2`, the concave
function `x↦x^{p/2}` makes `σ_1^p+σ_2^p=(σ_1²)^{p/2}+(σ_2²)^{p/2}` smallest
at the extreme `(σ_1²,σ_2²)=(4,0)` (phases aligned, `z_i=\bar w_i`), which is
exactly the clique witness value `2^p` per pair.  Anti-aligned phases
`(σ_1²,σ_2²)=(2,2)` increase it (`2·2^{p/2}>2^p` for p<2).  So phase twists
cannot improve the clique witness.  More general complex phases are covered by
the full d=2 search §1.1.

---

## 2. Lower-bound attempts

### 2.1 Candidate block-identity Schatten inequality (new open lemma)
Numerically test `scripts/test_block_np.py` → `outputs/test_block_np.txt`:
for `M∈C^{nd×nd}` with all `d×d` **diagonal blocks** `=I_d` (no other
constraints), minimize `Σσ_i(M)^p` by multi-start analytic-gradient L-BFGS-B
for (n,d)∈{(2,2),(3,2),(2,3),(3,3),(4,2)}, p∈{0.1,0.5,0.9}.
**No violation** of the candidate bound
```
Σ_i σ_i(M)^p ≥ d · n^p        (0<p≤1)
```
was found (15 starts per case; e.g. n=2,d=2,p=.5: best 2.838808 vs `d n^p`=
2.828427; n=4,d=2,p=.5: 6.707329 vs 4.0).  `M=J_n⊗I_d` attains equality
(singular values `n` with multiplicity d) and `M=I_{nd}` gives `nd≥d n^p`.
Equivalently, `Σσ_i(M)^p ≥ d n^p` for every d-representation M would imply
`G_p(G)≥n^p` for all G,p∈(0,1).  For C7 this gives the **conditional** lower
bound `G_p(C7)≥7^p`, which exceeds θ for `p ≥ log_7 θ ≈ 0.6163`; it would close
the entire range p∈[0.6163,1).  We could not prove this block-identity
inequality: it is a Schatten-p (p<1) "non-commutative" lower bound from block
diagonal identities; pinching gives the opposite (upper) inequality and
scalar diagonal versions only yield `(nd)^p` after dividing by d.  Recorded as
the sharpest new open lemma found in Phase 2.

### 2.2 Necessary spectral constraints are insufficient
`scripts/lower_bound_relaxation.py` → `outputs/lower_bound_relaxation.json`,
`scripts/relaxation_global.py` → `outputs/relaxation_global.json`.
For d=2, any d-representation has (i) `Σσ_i≥|tr M|=14`, (ii) `Σσ_i²≥14`,
(iii) rank≥7, (iv) from an independent set of size 3 (`M_II=I_6`):
`∏_{i≤k}σ_i≥1` for k≤6 (log-majorization).  Globally minimizing
`(1/2)Σσ_i^p` over spectra satisfying these necessary constraints (top six
values with sum 14 and product ≥1; differential evolution) gives:
| p | .02 | .1 | .2 | .35 | .5 |
|---|---:|---:|---:|---:|---:|
| relaxed inf | 3.0009 | 3.0188 | 3.0792 | 3.2693 | 3.6195 |
So the constraints allow values **below θ** for p≤0.35 (and near θ at .35);
at p=.5 the extreme one-large pattern `(A,b,b,b,b,b)` (`A b^5=1, A+5b=14`,
A≈10.899,b≈0.620) gives 3.6195 >θ.  For general d the one-large pattern
`A+(3d−1)A^{−1/(3d−1)}=7d` tends to **3** as d→∞ for every fixed p∈(0,1)
(e.g. p=.5: d=2→3.6195, d=4→3.5091, d=10→3.3838, d=50→3.2144, d=200→3.1204;
p=.1→3.0183,3.0133,3.0085,3.0034,3.0014).  Hence trace/Frobenius/rank/
top-product constraints alone can never prove a uniform lower bound ≥θ (or
≥H_f) over all d; a proof must use more of the matrix/block structure.
(The earlier local SLSQP values in `lower_bound_relaxation.json` are local
minima only; the global DE values above supersede them.)

### 2.3 Other routes checked (analytic obstructions)
- **Nuclear/trace:** `Σσ_i≥|tr M|=nd` gives only `(1/d)Σσ_i^p≥n^p d^{p-1}`,
  weak for d>1; cannot reach θ.
- **Fan k-norms / compression:** `M_II=I_{3d}` gives only top sums ≥3d and
  `Σσ^p≥3d` (i.e. `G_p≥α=3`); concentrating spectra compatible with these
  bounds keep the relaxed value near 3 (§2.2).
- **Weyl eigenvalue majorization:** `Σ|λ_i(M)|^p≤Σσ_i(M)^p`; eigenvalues of a
  block-tridiagonal identity-diagonal matrix are not sign/real constrained
  enough to give a θ-level lower bound.
- **Determinant/AM-GM:** `Σσ_i^p≥r|det|` (on the support) requires a lower
  bound on the pseudo-determinant of a rank-deficient d-representation;
  no such lower bound was found (rank-deficient solutions have very small
  product of nonzero singular values in AP search, §1.4).
- **Interpolation `H_f^{1-p/2}n^{p/2}`:** Phase-1 attempt remains invalid
  at the matrix level (power mean gives the opposite direction); not used.

### 2.4 Small-singular-value (<1) constructions
The relaxation analysis shows why small singular values are the danger: for
p<1, `σ_i^p` is reduced by `σ_i<1` and concentration patterns compatible with
basic constraints can drop below θ.  In actual d-representations searched
(§1.1–1.4), spectra with small σ_i (e.g. AP rank-target solutions, random
sparse starts) always came with very large leading singular values, raising
`Σσ^p` far above the clique witness.  No d-representation with a benign
small-σ tail was found.

---

## 3. Verdict / missing lemma

**Verdict (Phase 2):** No `d`-representation with `G_p(C7) < θ(C7)` found; no
proof of `G_p(G)≥H_f(G)` or `G_p(C7)≥θ(C7)`.  The rigorous window remains
`[3.2588407547461085, 3.5·2^p]` for all p∈(0,1), and the exact clique witness
`N_7` (singular values 2×7) remains the best found representation.  Expanded
Phase 2 searches (d=2 full multi-start homotopy with 19 seeds per p, general
non-block-circulant d=3,4,5,6 with direct-sum/padded/random seeds, Hermitian
vs complex d=2, rank-deficient alternating projections to r=7..14, phase-twist
analysis) all fail to beat it.  Lower-bound attempts: a new block-identity
Schatten inequality `Σσ^p≥d n^p` (0<p≤1) is numerically well-supported and
would imply `G_p(C7)≥7^p` (closing p≥log_7θ≈0.6163) but is unproved;
necessary spectral constraints are shown insufficient (relaxed inf →3 as
d→∞).

**Missing lemmas (precise):**
1. **Block-identity Schatten lemma:** prove `Σ_i σ_i(M)^p ≥ d n^p` for all
   `M∈C^{nd×nd}` with `d×d` diagonal blocks `I_d`, `0<p≤1` (would give
   `G_p(G)≥n^p`, hence `G_p(C7)≥7^p≥θ` for p≥0.6163).
2. **Form A:** prove `G_p(G) ≥ H_f(G)` for all G,p∈(0,1) (gives `G_p(C7)≥3.5>θ`).
3. **Form B:** prove directly `G_p(C7) ≥ θ(C7)` using block-tridiagonal
   structure beyond trace/Fan/determinant.
4. **Disproof:** exhibit an explicit d-representation (non-PSD allowed) with
   `Σσ_i(M)^p/d < θ(C7)` for some p∈(0,1), certified in rational/interval arithmetic.

---

## 4. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/gp_round2_d2.py` | `outputs/gp_round2_d2.json` | d=2 full multi-start homotopy (19 seeds/p) |
| `scripts/gp_round2_dims.py` | `outputs/gp_round2_dims.json` | general d=3,4,5,6 search |
| `scripts/gp_round2_hermitian.py` | `outputs/gp_round2_hermitian.json` | Hermitian d=2 vs complex |
| `scripts/gp_rank_targets.py` | `outputs/gp_rank_targets.json` | rank-deficient AP targets d=2,3 |
| `scripts/test_block_np.py` | `outputs/test_block_np.txt` | block-identity `Σσ^p≥d n^p` numerical test |
| `scripts/lower_bound_relaxation.py` | `outputs/lower_bound_relaxation.json` | local SLSQP spectral relaxation (superseded by global) |
| `scripts/relaxation_global.py` | `outputs/relaxation_global.json` | global relaxed inf d=2 and d→∞ one-large pattern |
| `scripts/validate_deliverables.py` | — | JSON/artifact validation |
