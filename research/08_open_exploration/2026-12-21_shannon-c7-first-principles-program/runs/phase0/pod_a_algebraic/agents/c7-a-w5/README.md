# c7-a-w5 — combinatorial / entropy / fractional / homomorphism invariants

**Worker:** c7-a-w5 (Pod A direct worker; lead c7-pod-a).
**Timeline:** tree-6be26c8968d658d3; **shared task:** task-50.
**Write scope:** `runs/phase0/pod_a_algebraic/agents/c7-a-w5/` only (no writes elsewhere).
**Status:** FINAL (Phase 0 deliverable). All scripts deterministic; all receipts captured.

**Certified ground truth (unchanged):**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 7cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954`.
No finite-level number below is claimed as a Theta bound.

---

## 0. One-screen verdict

No combinatorial / entropy / fractional / homomorphism invariant tested here gives an
all-n multiplicative bound below `vartheta(C7)`; the lane is mapped exactly:

1. **Fractional clique cover / fractional packing `theta_f`** is the canonical valid all-n
   multiplicative alpha-upper bound from clique covers: `alpha <= theta_f`,
   `theta_f(G boxtimes H) <= theta_f(G) theta_f(H)` (product cliques), and for
   vertex-transitive G, `theta_f(G)=|V|/omega(G)`. Values: **C5 2.5, C7 3.5, G27 9**.
   It **passes the C5 gate** (`2.5 >= sqrt5`), hits the **3.5 wall** on C7
   (`3.5 > 3.317667...`), and does **not separate G27** (equals `vartheta(G27)=9`, above
   the `Theta(G27)<=7` Haemers value). Not a lead for beating theta.
2. **Fractional chromatic number `chi_f`** (the dual/LP-packing side) is submultiplicative
   but **fails normalization `F >= alpha`**: `chi_f(C7)=7/3 < 3 = alpha(C7)`,
   `chi_f(G27)=9/2 < 6 = alpha(G27)`. It is a lower-bound side invariant, not an upper
   bound; concrete falsifier of the naive "chi_f upper-bounds Theta" reading.
3. **Korner graph entropy** at uniform P is `H_K(G,U)=log chi_f(G)=log(n/alpha(G))`
   (record normalization): `log(5/2)`, `log(7/3)`, `log(9/2)` on C5, C7, G27. The
   upper-bound ghost `phi_K(G)=exp(max_P H_K(complement G,P)) = chi_f(complement G)
   = theta_f(G)` (values 2.5, 3.5, 9). Thus the **entropy upper bound collapses exactly to
   the 3.5 wall**, independently of the SDP/LP route.
4. **Marton's lambda / theta-corner entropy** satisfies `lambda(G,P) <= H_K(comp G,P)` and
   `max_P lambda(G,P) = log vartheta(G)` (C5 log sqrt5, C7 log 3.317667..., G27 log 9).
   It is **theta-tight**: no max-entropy or single-letter entropy inequality of this form
   can go below theta.
5. **Shearer / fractional-cover block-Marton (FI-4)** is an open theta-strength entropy
   inequality: its RHS is `sum_j alpha_j Lambda_{B_j}(q) <= n log theta(G)`, with equality
   possible at the iid uniform theta-design, so even a proof gives only `Theta <= theta`,
   never strictness. Prior numerics: survives 33-code (+0.03489785), two more orbits,
   108-code (+0.108763); the weight-only Holder/Shearer proof (FS-theta) is numerically
   refuted in the prior record. This lane is *not* a strict route without a new defect term.
6. **Homomorphism counts / subgraph densities / flag-algebra bounds**: a bounded-degree
   hom-count or density inequality is a linear/conic functional; it does not tensorize under
   the strong product (`hom(F,G boxtimes H)` is not `hom(F,G) hom(F,H)`), and its conic
   closure is the Delsarte/theta relaxation already proved to collapse to
   `theta'(C7^n) >= theta(C7)^n` (w2, cross-checked below). No multiplicative strict lead.
7. **New all-n multiplicative constructions tried here (definitions + proofs/falsifiers):**
   - **N1 distributional/fractional-cover clique cover** `F_p(G)=1/min_v sum_{C ni v}p_C`:
     each `F_p` is **exactly multiplicative** under the product distribution on product
     cliques, `F=inf_p F_p` is submultiplicative and `alpha<=F<=theta_f`; in fact
     `F=theta_f` exactly (proved). **Collapses to the 3.5 wall.**
   - **N2 nonlinear hard-core partition function** `Z_G(lambda)=sum_{I indep}lambda^{|I|}`:
     `alpha(G)=lim_{lambda->inf} log Z_G(lambda)/log lambda`, but `Z` is
     **supermultiplicative** on strong products (product independent sets) and not
     submultiplicative. Exact falsifier: coefficient of `lambda^2` in `Z_{C5^2}` is
     **200** versus **35** in `Z_{C5}^2` (and all coefficients nonnegative), so no raw
     `Z`-based root is an all-n upper bound.

**Calibration anchors (independently checked; see receipts):**

| quantity | C5 | C7 | G27 |
|---|---:|---:|---:|
| n, edges | 5, 5 | 7, 7 | 27, 135 |
| omega | 2 | 2 | 3 |
| alpha (exact MILP + enumeration) | 2 | 3 | 6 |
| theta_f = LP primal = LP dual = n/omega | 2.5 | 3.5 | 9.0 |
| chi_f = n/alpha | 2.5 | 2.333333 | 4.5 |
| vartheta (CLARABEL SDP) | 2.23606797749997 | 3.31766720739440 | 9.00000000000923 |
| vartheta closed form / spectral | sqrt5 | 7cos(pi/7)/(1+cos(pi/7)) | 9 |
| |SDP-closed| | 1.84e-13 | 3.02e-13 | 9.23e-12 |
| H_K(G,U)=log chi_f(G) | log(5/2)=0.9162907 | log(7/3)=0.8472979 | log(9/2)=1.5040774 |
| upper ghost phi_K=theta_f | 2.5 | 3.5 | 9.0 |
| max_P lambda(G,P)=log theta | 0.8047190 | 1.1992619 | 2.1972246 |

The `theta_f` values agree independently with w3's hypergraph-conflict valuation output
(C5 2.5, C7 3.5, C5^2 6.25, C7^2 12.25, G27 9). W32.3 window:
`vartheta(complement C7)=7/vartheta(C7)=2.109916264... < sqrt5=2.2360679775...`.

---

## 1. Definitions and laws

### 1.1 Fractional clique cover / fractional packing number `theta_f`
For a finite graph `G=(V,E)`:
```
theta_f(G) = min { sum_C w_C : w_C >= 0, cliques C of G, sum_{C ni v} w_C >= 1 for all v }
           = max { sum_v x_v : x_v >= 0, sum_{v in C} x_v <= 1 for every clique C of G }  (LP dual).
```
`theta_f` is Shannon's fractional packing number `alpha^*(G)` and equals
`chi_f(complement G)`.
- **Normalization** `alpha(G) <= theta_f(G)`: any clique meets an independent set in at most
  one vertex, so `|I| <= sum_C w_C |C cap I| <= sum_C w_C`; dual form:
  `sum_{v in I} x_v <= sum_{v in I} sum_{C ni v}...` directly from clique constraints.
- **Submultiplicativity under strong product**: if `C` is a clique of `G` and `D` a clique
  of `H`, then `C x D` is a clique of `G boxtimes H`; multiplying fractional covers
  (weights `w_C z_D`) covers every `(u,v)` with weight
  `(sum_{C ni u} w_C)(sum_{D ni v} z_D) >= 1`, total `theta_f(G)theta_f(H)`.
  Hence `Theta(G) <= theta_f(G)` by Fekete.
- **Vertex-transitive identity**: `theta_f(G)=|V|/omega(G)` (uniform primal weight
  `1/omega` on max cliques, dual `x=1/omega`); confirmed by exact HiGHS LP primal=dual.
- Is a known spectral point in the record (`bar chi_f`, point `(3.5, 7/3)`), monotone for
  the co-homomorphism order because `chi_f` is homomorphism-monotone.
- Values: C5 2.5, C7 3.5, G27 9. No beat of theta; does not separate G27 below 9.

### 1.2 Fractional chromatic number `chi_f`
`chi_f(G) = max{ sum_v x_v : x_v>=0, sum_{v in I}x_v <= 1 for every independent set I }`.
- Submultiplicative on `boxtimes`; homomorphism-monotone (increasing).
- **FAILS `F>=alpha`**: for vertex-transitive G, `chi_f(G)=|V|/alpha(G)`. C7: `7/3<3`;
  G27: `9/2<6`. In general `n/chi_f(G) <= alpha(G)` (the dual fractional-coloring bound),
  so chi_f is a lower-bound side invariant, never an upper bound on `Theta`.

### 1.3 Korner graph entropy and the 3.5 wall
`H_K(G,P) = min{ I(X;Y) : X~P, Y a random independent set of G containing X }` in the
record's normalization. Known/used identities (record W1-IT / field-information):
- `max_P H_K(G,P) = log chi_f(G)`; for vertex-transitive G and uniform P,
  `H_K(G,U)=log(|V|/alpha(G))`: C5 log(5/2), C7 log(7/3), G27 log(9/2).
- The upper-bound ghost is `H_K(complement G,P)`:
  `exp(max_P H_K(comp G,P)) = chi_f(comp G) = theta_f(G)`.
  Numerically C5 2.5, C7 3.5, G27 9 — exactly the fractional clique-cover wall.
- Marton `lambda(G,P) <= H_K(comp G,P)` and `max_P lambda(G,P) = log vartheta(G)`.
  Hence any tight single-letter entropy bound is theta-tight; the only sub-theta
  entropy opening is a nonlinear/type-refined defect, not a pointwise entropy functional.

### 1.4 Shearer / fractional-cover block-Marton (FI-4; prior open card)
For independent `C subset V(G)^n`, U uniform on C, `q_B` the B-marginal, and a fractional
coordinate cover `(B_j, alpha_j)` of `[n]` (`sum_{j: i in B_j} alpha_j=1`):
```
log |C| <= sum_j alpha_j Lambda_{B_j}(q_{B_j}),
Lambda_B(q) = H(q) + max_{x in TH(G^B)} sum_v q_v log x_v.
```
Since `Lambda_B(q) <= |B| log theta(G)`, RHS `<= n log theta(G)`: theta-strength only.
No strictness can follow from this inequality alone at the iid uniform theta-design.
Prior numerics (record, not rerun here): n=3 33-code +0.03489785, two further orbits,
n=4 108-code +0.108763; weight-only FS-theta Holder proof numerically refuted.
Missing lemma: a **code-aware Shearer defect charge** (allocate theta-savings to CMI).

### 1.5 Homomorphism counts / subgraph densities / flag algebras (screen)
- For strong products, `hom(F,G boxtimes H)` counts pairs of maps to G,H that are each
  "strong" along edges and not both collapsed, so it is **not** `hom(F,G)hom(F,H)`.
  Bounded-degree hom-count/density linear inequalities therefore do not automatically
  tensorize; the natural conic closure is the Delsarte/theta relaxation, which w2 proved
  equals `theta'(C7^n) ~ theta(C7)^n` (see sibling recheck PASS) and thus gives no
  strict sub-theta bound. A nonlinear partition-function route is tested as N2 below.

### 1.6 N1 — distributional / fractional-cover clique cover (new explicit construction)
For a distribution `p` over the cliques of G (including singletons), define coverage
`c_p(v)=sum_{C ni v} p_C` and `F_p(G)=1/min_v c_p(v)` (∞ if some coverage is 0).
- **Validity `alpha(G)<=F_p(G)`**: for independent I,
  `sum_{v in I} c_p(v) = sum_C p_C |C cap I| <= sum_C p_C = 1`, so
  `min_v c_p(v) * |I| <= 1`.
- **Exact strong-product multiplicativity of each F_p**: for `p` on cliques of G and `q`
  on cliques of H, the product distribution `p tensor q` on product cliques has
  `c_{p tensor q}(u,v)=c_p(u)c_q(v)`, hence
  `F_{p tensor q}(G boxtimes H)=F_p(G)F_q(H)`.
- **Submultiplicativity of the infimum** `F(G)=inf_p F_p(G)`:
  `F(G boxtimes H) <= inf_{p,q} F_p(G)F_q(H) = F(G)F(H)`.
- **Collapse theorem `F=theta_f`**: normalize `w=p/W`; `theta_f=min sum w_C` s.t.
  coverage≥1. For any `p` with `c=min_v c_p(v)>0`, `w=p/c` is a fractional clique cover of
  total `1/c`, so `theta_f <= 1/c = F_p`; conversely a minimum cover normalized by its
  weight gives `min_v c_p(v) >= 1/theta_f`, so `inf_p F_p <= theta_f`. Hence equality.
- Values: C5 2.5, C7 3.5, G27 9. **Entropy of p adds no strict gain**: it is this LP optimum.
  Verdict: collapses to theta_f / the 3.5 wall; fails to beat theta.

### 1.7 N2 — nonlinear hard-core partition function (new explicit construction)
`Z_G(lambda) = sum_{I independent in G} lambda^{|I|}`; for `lambda>1`,
`alpha(G) = lim_{lambda->inf} log Z_G(lambda)/log lambda`.
- **Supermultiplicativity**: product of independent sets is independent in `G boxtimes H`,
  so `Z_{G boxtimes H}(lambda) >= Z_G(lambda) Z_H(lambda)`; roots are lower-bound side.
- **Exact falsifier of submultiplicativity on C5^2**: independence polynomials
  `Z_{C5}(lambda)=1+5lambda+5lambda^2`; `Z_{C5^2}(lambda)=1+25lambda+200lambda^2+600lambda^3+575lambda^4+10lambda^5`
  (from exact row-DP counts in `part_b_verification.json`). The `lambda^2` coefficient
  **200 > 35** (coefficient of `Z_{C5}^2`), all coefficients nonnegative, so
  `Z_{C5^2} > Z_{C5}^2` for every lambda>0. No raw `Z^{1/k}` or reciprocal-root can bound
  Theta from above. Verdict: invalid as an all-n upper-bound construction.

---

## 2. Part B independent verification (all PASS)

Receipts: `outputs/part_b_verification.json`, `outputs/part_b_verification.log`.
Script: `scripts/part_b_verifier.py` (standalone, self-contained; ~85 s CPU).

### 2.1 Exact alpha values + explicit witnesses
- `alpha(C5)=2`: witness `[(0,),(3,)]` zero conflicts; exact enumeration of 2^5 subsets
  gives counts `{0:1,1:5,2:5}` max nonzero 2; MILP agrees.
- `alpha(C5^2)=5`: explicit witness `[(0,2),(1,0),(2,3),(3,1),(4,4)]` zero conflicts;
  exact row-transfer independence counts `{0:1,1:25,2:200,3:600,4:575,5:10}` max 5; MILP agrees.
- `alpha(C7)=3`: witness `[(0,),(3,),(5,)]`; exact 2^7 enumeration max 3; MILP agrees.
- `alpha(C7^2)=10`: **explicit independent-set witness of size 10**:
  `[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]` (verified pairwise
  zero conflicts); exact row-transfer independence polynomial counts
  `{0:1,1:49,2:980,3:10388,4:63553,5:229908,6:486668,7:576856,8:346381,9:81095,10:980}`
  -> max 10; MILP agrees. This is the recurring identity used by all-n failure arguments.
- `alpha(C7^3)=33`: explicit 33-coordinate witness (re-verified zero conflicts; the
  coordinates are listed in `outputs/part_b_verification.json` and embedded in the script,
  originally from operation_c7_crash `d3_33code_sa_results.json` max_0 and re-verified
  here) **plus independent exact upper bound <=33**:
  1. Slice trap: if some slice `s_t<=3`, remaining `P6 boxtimes C7^2` has
     `alpha <= 3*10=30` (pair the six path layers into three adjacent pairs, each union
     independent in C7^2 <=10), so `|I|<=33`. For `|I|>=34`, every `s_t in {4,5,6}` and
     `s_t+s_{t+1}<=10`.
  2. Integer profiles with sum>=34: exactly one sum-35 profile `(5^7)` and 28 sum-34
     profiles, which reduce under dihedral symmetry to four representatives
     `(4,6,4,6,4,6,4)`, `(5,5,5,5,5,5,4)`, `(6,4,5,5,5,5,4)`, `(6,4,6,4,5,5,4)`.
  3. Sum 35: build `five_adj` (60,760 5-subset vertices, 123,480 edges from the 980
     10-sets of C7^2). Exhaustive check that no vertex has a closed odd walk of length
     3, 5 or 7 (intersections `R1&R2`, `R2&R3`, `R3&R4` all empty) -> no 7-cycle -> M=35
     impossible.
  4. Sum 34: exhaustive constrained transfer over the four patterns using the exact
     10-sets (980), 9-sets (81,095) of C7^2, translation-orbit reduction and restricted
     9-band adjacency: **0 valid 34-cycles in all four cases** (P1..P4 hits 0/0/0/0).
  Therefore `alpha(C7^3)=33` exactly. Runtime ~71 s for the whole C7^3 proof.

### 2.2 vartheta values
CLARABEL SDP (tight tolerances) vs exact closed form and vs the independent
Hoffman spectral formula `n(-lambda_min)/(d-lambda_min)` (valid here as all three are
regular vertex-transitive):
- C5: SDP `2.2360679774999737`, closed `sqrt5=2.23606797749979`, diff `1.84e-13`.
- C7: SDP `3.3176672073943982`, closed `3.317667207394096`, diff `3.02e-13`.
- G27: SDP `9.000000000009234`, closed `9.0`, diff `9.23e-12`.
SDP X min eigenvalues `-2.98e-14`, `-7.93e-14`, `-4.29e-14`; trace errors `0,0,1.1e-16`.

### 2.3 minrank(G27) <= 7, two independent exact methods (+ extras)
`M = I - A(G27)` is a Haemers fitting matrix (nonzero diagonal, zero on edges).
- `rank_numpy_svd = 7` and exact rational Gaussian elimination `rank_Q = 7`;
- rank over F_p = 7 for p in {2,3,5,7,11};
- **explicit exact rational factorization** `M = B X` with `B` = first 7 pivot columns
  (`pivots [0,1,2,3,4,5,6]`) and rational `X`, verified `M=BX` entrywise over Q.
Hence `minrank(G27) <= 7`, `alpha(G27^n)<=7^n`, `Theta(G27)<=7 < 9=vartheta(G27)`.

### 2.4 Read-only sibling rechecks (w1..w4) — all PASS
Receipt: `outputs/sibling_rechecks.json`, script `scripts/recheck_siblings.py`.
No sibling file was modified; no sibling script that rewrites its outputs was executed.
- **c7-a-w1**: alpha and vartheta calibration numbers match; `02_obstructions.json`
  submultiplicativity failure `Phi_Box(C7)^2=9<10=alpha(C7^2)` consistent; saved
  sign-rank witnesses `witness_C5sq_r6.npy` (25x6) and `witness_G27_r8.npy` (27x8)
  re-evaluated from arrays: PSD Gram rank 6 / 8, max non-edge dot **-0.118388** /
  **-0.023199** (<0), integer-rounded max non-edge dot **-117513** / **-23624** (<0).
- **c7-a-w2**: calibration anchors match (theta C5/C7, rankQ(I-A(G27))=7, odd-cycle
  fractional Haemers C5=2.5, C7=3.5); Delsarte discrete LP n=1,2 equals theta(C7)^n;
  Fourier lemma n=1 no violations; cyclotomic M10 feasible / size-10 validation.
- **c7-a-w3**: replicated its output assertions read-only on all four JSONs:
  Q-valuation floor 5^d (C7) and 3^d (C5), histograms, weight tests, alpha exact values
  incl. G27 alpha=6 omega=3, C7^2 size-10 code, fractional clique cover
  (C5 2.5, C7 3.5, C5^2 6.25, C7^2 12.25, G27 9), kappa non-submultiplicativity,
  Delsarte U2 LP values, tropical ranks (C5 3, C7 5); its `verify_summary.log` says
  `ALL OUTPUT ASSERTIONS PASS`.
- **c7-a-w4**: submission structure and all 29 listed artifacts exist; stablerank
  counterexample has srank 1.000000000018 < 3 with diag/nonedge flags true; output JSONs
  (Schatten gradient, block-representation, etc.) load consistently.

---

## 3. Proofs / falsifiers summary (quick reference)

- `theta_f` normalization + submultiplicativity: product-clique counting and product covers
  (proved above); values exact LP primal=dual.
- `chi_f` invalid as upper bound: explicit values below alpha (C7 7/3<3; G27 4.5<6).
- N1 collapse: `inf_p F_p = theta_f` proof above; C7 value 3.5.
- N2 falsifier: exact `lambda^2` coefficient 200 vs 35 on C5^2 (and product-set
  supermultiplicativity).
- Entropy: `phi_K = theta_f` (3.5 wall); Marton `max lambda = log theta`.
- FI-4: RHS bounded by `n log theta`; only theta-strength, needs new defect lemma.
- Hom counts / flag algebra: not multiplicative under strong product; conic closure is the
  Delsarte/theta relaxation (w2 collapse, independent recheck PASS).

## 4. Sharp missing lemma

For the entropy/combinatorial lane the exact missing objects are:

1. **Nonlinear tensorizing entropy defect (sharpest for Theta(C7))**: find
   `s0 in (u1, 3/5)` and `c>0` such that for every n and every global minimizer p of
   `m_n(s0)=min_{q in Delta} q^T W_{s0}^{tensor n} q`,
   `Delta_n(s0)=(1/n)[H(p)+log m_n(s0)] >= c` (entropy floor SP), or the equivalent
   nonlinear SDPI upper bound `Lambda_n(s0) <= G(Delta_n(s0))` with
   `F_{s0}(G(x)) <= x-epsilon`. Together with the recorded Gibbs identity this yields
   `Theta(C7) < vartheta(C7)`. This is genuinely nonlinear and not conic; it is the only
   unspent entropy slot after the theta-tight wall above.
2. **Strict Marton fixed-type gap**: exhibit a full-support type P on C5 (weighted
   pentagon C5[q]) with `C(C5,P) < lambda(C5,P)`, equivalently `Theta(C7[q])<theta_w(q)`
   for some q. (Prior recorded reduction: one such P implies Theta(C7)<vartheta.)
3. **Shearer defect charge**: prove FI-4 with a code-aware allocation of theta-savings
   to conditional mutual information, with strictness away from the iid theta-design. A
   mere proof of FI-4 gives only `Theta <= theta`.

None is supplied by any fractional/entropy/homomorphism invariant computed here.

## 5. Artifacts and reproduction

All commands from this worker directory; deterministic; write only here.
Use `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| artifact | content |
|---|---|
| `scripts/calibrate_fractional.py` -> `outputs/calibrate_fractional.json` | n,edges,omega,alpha(MILP), theta_f LP primal/dual, chi_f, vartheta SDP vs closed form, W32.3 |
| `scripts/entropy_calibration.py` -> `outputs/entropy_calibration.json` | H_K, complement ghost, Marton lambda max, N1/N2 calibration checks |
| `scripts/part_b_verifier.py` -> `outputs/part_b_verification.json`, `.log` | exact alpha(C5),C5^2,C7,C7^2,C7^3 witnesses + upper proof; vartheta; minrank G27 <=7 |
| `scripts/recheck_siblings.py` -> `outputs/sibling_rechecks.json` | read-only recheck of w1..w4 deliverables (all PASS) |

Temporary exploration scripts were removed; only the four deterministic deliverable
scripts remain. No writes outside this worker directory; no `__pycache__` (run with `-B`).
