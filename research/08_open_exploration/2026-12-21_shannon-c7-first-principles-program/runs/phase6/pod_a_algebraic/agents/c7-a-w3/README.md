# c7-a-w3 Phase 6 — pushing the top-k singular-product conjecture for C7 d-representations

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-81.
**Write scope:** `runs/phase6/pod_a_algebraic/agents/c7-a-w3/`.
**Scope:** `G_p(C7)` for `0<p<p*` and the top-k singular-product conjecture.

**Verdict (one paragraph).** The conjecture
\[
\prod_{i=1}^{\lceil 7d/2\rceil}\sigma_i(M)\ \ge\ 1
\qquad\text{for every d-representation }M\text{ of }C_7
\tag{★}
\]
survives all tests in Phase 6: no product `<1` was found in d=2 (dense/sparse/
unitary/translational/block-similarity families, plus 112-parameter L-BFGS-B
minimization of `log prod top-7` — minimum exactly `1.000000` at the identity),
d=3 or d=4 structured families, or d=1 minor tests. It remains **unproved**
(numerical evidence only). We also identify a much weaker exponential version
`∏_{i≤⌈7d/2⌉}σ_i ≥ e^{-d}` which would already close the entire remaining
`p<0.123818` window (giving `G_p≥3.5 e^{-p/3.5}≥θ` for `p≤0.1873`). No proof of
either version was obtained; the exact missing lemma is a uniform lower bound on
the top `⌈7d/2⌉` singular-value product / a `⌈7d/2⌉×⌈7d/2⌉` minor determinant
below (e.g. a fractional-Haemers/exterior-algebra strengthening of the
subspace-intersection rank proof). No `G_p(C7)<θ` candidate was found.

---

## 0. Setup and the implications of (★)

`G_p(G)=inf_d inf_{M d-rep} ||M||_p^p/d`, `||M||_p^p=Σ_iσ_i(M)^p`; for C7
`n=7, α=3, H_f(C7)=7/2, θ=3.3176672073940954, Θ_lo=3.2588407547461085`.
Block-identity: `G_p(C7)≥7^p`; lead DP: `G_p(C7)≥θ` for `p≥0.123818359375`;
upper witness `N_7` gives `G_p(C7)≤(7/2)2^p`.

**Lemma (★) ⇒ everything.** Let `k=⌈7d/2⌉`. If `∏_{i=1}^kσ_i(M)≥1`, then by
AM-GM on the top k singular values, for every `p>0`
\[
\sum_i σ_i(M)^p\ \ge\ \sum_{i=1}^k σ_i^p\ \ge\ k\Bigl(\prod_{i=1}^k σ_i(M)\Bigr)^{p/k}\ \ge\ k .
\]
Dividing by `d` and taking the inf over d: `G_p(C7)≥k/d≥7/2` for all `p>0`.
Hence `G_p(C7)≥H_f=7/2>θ`, `lim_{p→0}G_p=7/2`, and the entire `p<p*` window
(and the whole G_p lead) is closed.

**Weaker exponential form (★_c).** If `∏_{i=1}^kσ_i(M)≥e^{-cd}` for all d-reps,
then `G_p(C7)≥ (k/d)e^{-cpd/k}` → `(7/2)e^{-2cp/7}`. Requiring this `≥θ`:
`e^{-2cp/7}≥θ/3.5=0.947905` ⇒ `p≤ (7/(2c))·0.05350 = 0.18725/c`.
With `c=1`: **any uniform proof of `∏_{i=1}^kσ_i(M)≥e^{-d}` would close the
remaining `p≤0.123818` window** (and in fact `p≤0.187`), because
`G_p≥3.5 e^{-2p/7}`: at p=.02 gives 3.480>θ; p=.1 gives 3.403>θ; p=.1238
gives 3.378>θ. This is a much weaker, potentially more accessible target than (★).

---

## 1. (a) Numerical/analytic tests (`scripts/phase6_topk_push.py`, `outputs/phase6_topk_push.json`)

All tests compute `prod_{i=1}^{⌈7d/2⌉}σ_i(M)` of explicit valid d-representations
(`M_vv=I_d`, zero nonadjacent blocks; only the 14 cyclic nearest-neighbour blocks
free: d×d complex matrices).

### 1.1 d=2, k=7 (49? no, 14×14 matrices)

| family | samples | min product top-7 |
|---|---:|---:|
| dense complex, scales 0.005..10 | 400 each | 1.0439 (min over scales) |
| sparse random edge support | 300–300–200 | **1.000000** (scale→0, identity limit; 1.0 at sparse zero) |
| unitary edge blocks, scales .5,1,2 | 200–200–100 | 15.449 |
| two-vertex symmetric edge block `tI2` both ways, t=.1..3 | 8 | 1.2100 (at t=.1; 64 at t=3) |
| translation-invariant (same B± on all 7 cycle edges) | 200 | 368.17 |
| `N7` padded/block-similar `D N7 D^{-1}` | 101 | 127.99999999999997 (N7 product) |
| **full 112-parameter L-BFGS-B minimization of `log ∏_{1..7}σ_i`** | 5 starts | **min log-product `4.65e-14`**, product **`1.00000000000005`**, x-norm 0 (identity) |

The random dense families approach 1 from above as scale→0; the optimizer from
random starts converges to the identity with product exactly1 and no local
minimum below1. Rank-deficient structured cases (e.g. the symmetric edge-block
family at t=1 has singular values 2,0 per two-vertex block, rank 12) also give
products >1. Across sampled ranks/families no product `<1`.

### 1.2 d=3, k=11

| family | min product top-11 |
|---|---:|
| dense complex, scales .005..10 | 1.0958 |
| sparse random edges | 1.000000 |
| unitary edge blocks | 73.658 |
| two-vertex symmetric t | 1.331 |
| translation-invariant | 609,638 |

### 1.3 d=4, k=14

| family | min product top-14 |
|---|---:|
| dense complex, scales .005..10 | 1.1531 |
| sparse random edges | 1.000000 |
| unitary edge blocks | 303.30 |
| two-vertex symmetric t | 1.4641 |
| translation-invariant | 5.25e8 |
| `N7⊗I2` pad and block-similar | 16384 (pad product) |

### 1.4 d=1 minor test (stronger minor conjecture)

For d=1, k=4, random real/complex edge entries and scales .01,.1,.5,1: the
maximum absolute 4×4 minor over all `C(7,4)^2=1225` pairs was
`1.00004, 1.011, 1.240, 7.81` respectively (minimum over 15 samples per scale).
Thus even the stronger statement "some k×k minor has |det|≥1" survives d=1.
(Exhaustive minor tests for d≥2 are expensive: `C(14,7)^2≈1.17e7` for d=2; the
full product was tested instead.)

No adversarial construction (large edge blocks, sparse support, unitary phases,
translational symmetry, block-diagonal similarity, rank-deficient t-patterns)
gave a product below1.

---

## 2. (b) Proof attempts and exact missing lemma

1. **Subspace-intersection proof of H_f(C7)=7/2** (Cycle-21 Thm A21.1): for a
   rank-R factorization `M=UW^T` one gets `dim(U_v)=d`, `dim(W_v^⊥)=R−d`, and
   independent-set subspace sums force `R≥⌈7d/2⌉`. This is a dimension/rank
   argument; it says nothing about singular-value magnitudes, so it does not
   amplify to (★). An exterior-power/volume strengthening (replacing
   `dim(∩)`/`dim(+)` bounds by Gram-determinant/principal-angle inequalities)
   is the natural missing step, but was not completed.
2. **Minors / compound matrices.** `(★)` is equivalent to
   `||∧^k M||_{op}≥1`; a stronger sufficient condition is: some `k×k` minor has
   `|det|≥1` (since `||∧^k M||≥max|minor|`). Independent sets of size3 give only
   `3d` principal identity minors (`det=1`), i.e. the `3d` product bound; getting
   the extra `⌈d/2⌉` dimensions requires a genuinely new minor/determinant
   statement. No fixed `k×k` minor is identically1 (edge variables cancel in
   principal minors on >3 vertices); a minor-counting/Cauchy–Binet or
   Hadamard–Fischer argument was attempted but not found.
3. **Deformation/KKT.** For d=1, 15-start L-BFGS-B on
   `Σ_{i≤4} log σ_i` gives global min `log=2.6e-14` at the identity (product 1);
   d=2 5-start gives min at identity. Identity is a local min of log top-product
   with boundary value1; no deformation below1 found. A KKT/global argument for
   all edge blocks was not completed.
4. **Reduction to known H_f/rank inequalities.** Rank/H_f, trace, Frobenius, Fan
   (`σ_1..σ_{3d}≥1`), block-identity and pinching are all satisfied by abstract
   singular-value profiles with `(1/d)Σσ^p<3.5` for small p (Phase-2 explicit
   `(9,1,1,1,1,1,ε)` and `(41,1×29,ε×5)` profiles), so none of these known
   inequalities implies (★) or `G_p≥3.5` without new structure.
5. **Hadamard/Fischer.** Principal determinant/Fischer inequalities bound
   `|det M|` from above using diagonal blocks, not from below across arbitrary
   edge blocks; the product of all nonzero singular values can be `<1` for valid
   representations (Phase-2 `t=1.1` edge-block example: singular values
   `(2.1,2.1,0.1,0.1,1×10)`, product 0.0441), so any proof must genuinely use the
   top `⌈7d/2⌉` cutoff, not the full determinant.

**Exact missing lemma (choose one):**
- (M1) prove `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for all C7 d-representations (or the weaker
  `≥e^{-d}` version (★_c), which already closes `p<0.123818`);
- (M2) prove some `⌈7d/2⌉×⌈7d/2⌉` minor has `|det|≥1`;
- (M3) find an explicit d-representation with top-k product `<1` (refutes (★)).

---

## 3. (c) No product<1 candidate; (d) weaker sufficient inequality

* No candidate matrix with top-k product `<1` was found; therefore no new `G_p`
  value or sub-θ `G_p` candidate. All sampled products are `≥1`.
* As shown in §0, a much weaker uniform bound `∏_{i≤⌈7d/2⌉}σ_i(M)≥e^{-cd}`
  suffices for `G_p(C7)≥θ` up to `p≤0.18725/c`; `c=1` covers `p≤0.187`, hence the
  whole open `p<0.123818` window. This weaker target may be more tractable than
  (★) and is recorded as the sharpened missing lemma (★_c).
* Alternative sufficient lower bound: any inequality of the form
  `Σ_{i≤⌈7d/2⌉}σ_i^p ≥ θ d` for `p<0.1238` directly; equivalent in scale to a weak
  product/AM-GM bound.

---

## 4. Status table

| item | status |
|---|---|
| (★) `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1`, all d-reps of C7 | **CONJECTURE**; survives d=1,2,3,4 numerical stress tests + 112-param optimization (min=1 at identity); **unproved** |
| (★_c) `∏_{i≤⌈7d/2⌉}σ_i(M)≥e^{-d}` | **sufficient** for `G_p(C7)≥θ` on `p≤0.187` (hence `p<0.123818`); unproved |
| product of *all* nonzero σ≥1 | **FALSE** (`t=1.1` example product 0.0441) |
| `G_p(C7)≥H_f` / `lim_{p→0}G_p=H_f` | open; no proof, no counterexample |
| `G_p(C7)` for `p<0.123818` | open; rigorous lower `max(7^p,3,Θ_lo)`; DP gives θ for ≥0.123818 |
| `G_p(C7)` sub-θ candidate | none found |

---

## 5. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase6_topk_push.py
```

Artifacts: `outputs/phase6_topk_push.json` (+ `.run.log`).
No finite-level or conjectural value is claimed as a Θ(C7) bound.
