# c7-a-w4 — Phase 6: top-k singular-product conjecture and small-p `G_p(C7)`

**Agent:** `c7-a-w4` (Pod A), task-81. **Date:** 2026-12-21 (Phase 6).
**Scope:** `G_p(C7)` for `0<p<p*=0.12381820485186351`, and the top-k
singular-product conjecture. **Write scope:** this directory only.
**Status: no new lower-bound inequality closing `p<p*` was proved; top-k
product conjecture remains open. Proved a partial case: top-7 product ≥128
on the rank-7 d=2 stratum. No counterexample to the conjecture found.**

Known context: `G_p(C7) ≥ B(p)=2^{p-1}(5+2^p) ≥ θ(C7)` for `p≥p*` (Phase 5 DP),
`G_p(C7) ≤ 3.5·2^p`, upper witness `N_7`. Top-k conjecture: for every
d-representation `M` of C7, `∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ 1`; if proved, AM-GM
gives `G_p(C7) ≥ ⌈7d/2⌉/d → 7/2` for all p>0, closing all p.

---

## 1. Top-k singular-product conjecture: counterexample search

`scripts/topk_product_search.py` → `outputs/topk_product_search.json`.
Minimized `F(M) = -Σ_{i=1}^{k} log σ_i(M)` (analytic gradient, gradient of
top-k log-product) over all d-representations of C7 for
`d=1 (k=4)`, `d=2 (k=7)`, `d=3 (k=11)`, with many seeds: identity, identity
perturbations at scales `.01,.05,.2,.5,1.0`, and 8–60 random/sparse/rounded
complex matrices at scales `10^{-3}..10^{0.5}`.
- **d=1, k=4:** min top-4 product = `1.000000000000`, attained at identity
  (σ=(1,…,1)); `below_one=False`.
- **d=2, k=7:** min top-7 product = `1.000000000000`, attained at identity;
  `below_one=False`.
- **d=3, k=11:** min top-11 product = `1.000000000000`, attained at identity;
  `below_one=False`.
- Explicit one-edge-block `t=1.1` d=2 representation (product of *all*
  nonzero σ can be 0.0441): σ=(2.1,2.1,1×10,0.1,0.1), top-7 product = **4.41**
  > 1.  Consistent with the conjecture using the top-k cutoff (not all-σ
  product).
No counterexample was found; the identity appears to be the global minimizer
(product=1) in every tested d. This is numerical evidence only.

### Partial result: rank-7 d=2 stratum (proved)
`scripts/topk_rank7_similarity.py` → `outputs/topk_rank7_similarity.json`.
If `M` is a d=2 representation of C7 of rank 7, the Phase-2 classification
(quoted in Phase-5 synthesis) gives `M = D N_7 D^{-1}` for block-diagonal D
(2×2 blocks).  Similarity preserves eigenvalues: `M` has seven eigenvalues
`2` and seven eigenvalues `0` (same as `N_7`, whose eigenvalues are 2 on its
rank-7 range and 0 on the kernel).  By Weyl's multiplicative majorization
`∏_{i=1}^7 |λ_i(M)| ≤ ∏_{i=1}^7 σ_i(M)`, hence
```
∏_{i=1}^7 σ_i(M) ≥ 2^7 = 128 ≥ 1.
```
Sample check over 5000 random block-diagonal similarities gives min sampled
top-7 product `245.30 ≥ 128`.  This proves the top-k conjecture on the whole
rank-7 d=2 stratum (not just at N_7); it does **not** cover rank≥8 at d=2 or
d≥3.

---

## 2. Attempts to close `0<p<p*=0.12381820485186351`

No new valid lower-bound inequality beyond Phase-5 DP was found. Attempts
recorded:
- **Combine rank/H_f=3.5 with pinching.**  Rank gives only `rank(M)≥3.5d` and
  DP/block identity gives `G_p≥n^p` or `B(p)`.  Spectral relaxation with
  `rank≥7`, trace/nuclear `=14`, Frobenius `≥14`, top-6 product `≥1` still
  allows values `<θ` for small p (Phase 2 global relaxation; the one-large
  pattern (A,b⁵) with A≈10.9,b≈0.62 gives 3.619 at p=.5 and approaches 3 as
  d→∞).  Rank is an integer but can be approached in the closure (extra
  singular values →0), so it cannot lift the infimum bound by itself.
- **Weighted / non-orthogonal decompositions.**  The phase-average proof of
  `||E(M)||_p^p≤k^{1-p}||M||_p^p` is sharp at the constant `k^{1-p}` even for
  unequal ranks (Phase 5 ranks[1,2]); extra phase powers / non-uniform weights
  cannot lower the minimal `Σ|w|^p` for p<1 (concavity concentrates at the
  minimal k-character support, uniform weights).  No non-orthogonal
  decomposition with a better constant found.
- **Exterior-power / compound/minor route.**  Top-k product is
  `||Λ^k M||_op`.  On the rank-7 d=2 stratum Weyl + eigenvalue information
  proves it (above).  For general M, the compound does not have diagonal
  blocks `I` (only the 3d-dimensional independent-set minor is `I_{3d}`),
  so the block-identity/pinching theorem does not apply; no valid
  minor-determinant lower bound `|det M_{I,J}|≥1` was found.  (Specific
  principal minors can be <1, e.g. `1-ab` for a single edge block; the
  conjecture is a norm/compound statement, not a single-minor statement.)
- **Dual certificates.**  The concave tangent variational formula
  `x^p = min_{t>0}[p t^{p-1}x+(1-p)t^p]` yields upper bounds for fixed
  tangents; no lower-bound dual certificate was obtained.
- **DP saturation.**  The partition/DP method with current base rules
  saturates at p* (`B(p)`); pushing lower requires a genuinely new
  non-partition inequality on d-representations of C7 or the top-k product
  conjecture (or `G_p≥H_f`).

---

## 3. Missing lemmas / status

- **Top-k product conjecture (open):** prove
  `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every d-representation of C7 (equivalently
  `||Λ^{⌈7d/2⌉}M||≥1`).  Proved for the rank-7 d=2 stratum (≥128).  Would
  imply `G_p(C7)≥7/2` for all p>0 and close the entire G_p question.
- **Falsifier:** a d-representation at d=2 (rank≥8) or d≥3 with top-k
  product<1; none found (search §1).
- **Small-p lower bound:** no improvement on
  `G_p(C7) ≥ max(B(p), 3.2588407547461085, 7^p)` for `p<p*`; open whether
  `G_p(C7)≥θ` / `G_p≥H_f` for those p.

## 4. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/topk_product_search.py` | `outputs/topk_product_search.json` | minimize top-k product for d=1,2,3; no counterexample |
| `scripts/topk_rank7_similarity.py` | `outputs/topk_rank7_similarity.json` | rank-7 d=2 stratum: Weyl ≥128, sampled min≥128 |
| `scripts/validate_deliverables.py` | — | submission/artifact validation |
