# Pod L — PHASE 1 BLOCKER: θ-tight block system (L★), sharpened

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-56`.
**Status:** no θ-tight block system found; no all-`m` impossibility proved; no
finite candidate promoted. Corridor unchanged.

---

## 1. The one missing lemma (unchanged statement, sharpened)

> **L★ (θ-tight block system).** There exist `m≥1` and a width-`m` block system
> `A=(A_1,…,A_s)` of pairwise disjoint nonempty independent sets in `C7^m`
> with `R_m(A)=θ(C7)`, where
> ```
> R_m(A)=sup_{N≥1} ( max_{W indep. in G_A^⊠N}
>          Σ_{w∈W} ∏_j |A_{w_j}| )^{1/(mN)},
> ```
> `G_A` the simple conflict graph on `[s]` (`a~b` iff `A_a` not separated from
> `A_b`). Equivalently: independent `W_N` with weighted size
> `(Σ_w∏|A_{w_j}|)^{1/(mN)} ≥ θ−o(1)`.

**Sharpened necessary conditions (proved Phase 1).**
1. `θ_w(G_A)=θ(C7)^m` where `θ_w` is the vertex-weighted Lovász theta with
   weights `w_a=|A_a|` (Theorem A: compression ceiling
   `θ_w(G_A)≤θ^m` for all realized block systems).
2. `G_A` is **non-perfect** (Theorem B; in particular `s≥5`); for perfect
   `G_A`, `θ_w=α_w≤α_m<θ^m`.
3. Weighted capacity equals weighted theta: `R(G_A,w)=θ_w(G_A)=θ^m`, and the
   umbrella handle defect vanishes along extremal `W_N` (w3 Theorem D).
4. At `m=1`, condition 1 already forces `A` = all 7 singletons
   (`R_1=Θ(C7)`), so `m=1` is equivalent to the original problem. For `m≥2`,
   condition 1 is necessary but **not sufficient**: single separated-pair
   merges at `m=2` and 8 coset-line systems at `m=3` satisfy `θ_w=θ^m`
   (numerically), yet their weighted capacity is unknown.

No `(m,A)` satisfying the weighted-capacity condition is known.

---

## 2. Proved Phase-1 results constraining L★

| id | statement | evidence |
|---|---|---|
| P1-1 | Weighted theta basis SDP & blow-up equivalence; calibrations C5=√5, C7=θ, K2=max, edgeless=sum | lead `weighted_theta.py`; w4 |
| P1-2 | **Compression ceiling:** `θ_w(G_A)≤θ(C7)^m`, `R_m(A)≤θ`; proof `Z=W X W^T` with `W_{v,a}=1_{v∈A_a}/√w_a` orthonormal columns | lead; w3 Theorem B |
| P1-3 | **Perfect-graph no-go:** `G_A` perfect ⇒ `R_m(A)≤α_m^{1/m}<θ`; covers `s≤4`, bipartite, chordal, comparability, disjoint unions of cliques | w3 Theorem C |
| P1-4 | **`m=1` equality classification:** `θ_w(G_A)=θ` iff all-7-singleton; exhaustive 1317 families/72 types, unique max, second best `1+√5=3.236068`; analytic via unique optimal primal `X*` | lead; w3; w4 |
| P1-5 | **Refuted no-go class:** `{version sizes ≤α_m/2}` contains universal singleton system; excluding it proves `Θ(C7)<θ`; no uniform spectral-gap exclusion of all `m` | w3 Prop. E |
| P1-6 | **Umbrella equality architecture:** `1−|S|/θ^n=‖C^{⊗n}−proj_{span U_x}C^{⊗n}‖²`; `R_m=θ` requires `θ_w=θ^m` + vanishing handle defect; product-code defect identity is tautological | w3 Theorem D, §4 |
| P1-7 | **Noninteger weights:** `θ_λ(G_A)≤θ^m max_a(λ_a/w_a)`; fractional reweighting gives no new tight realized system; unrealizable reweighting can exceed `θ^m` | w3 Prop. G; w5; w1 |
| P1-8 | **`m=2` exact catalog:** 83,181 maximal codes `{7:28,8:9016,9:73157,10:980}`; 980 max sets = 3 Aut orbits (392,392,196); disjoint max-code families max size 4, all complete conflict ⇒ `R_2=√10`; induced singleton subsets `|U|≤45` screen `<θ`, full 49 reaches `θ²` | w4; lead |
| P1-9 | **`m=2` θ_w-tight beyond singletons:** single separated-pair merges keep `θ_w=θ²` (within ~2e-8; optimal-face block-constancy feasible); merging 10-code `10.88362`, line7 `11.00506`; random pair partition `9.01277`; random partial colorings max root `3.01693<θ`; many SDP-tight `θ_w=α_w` | lead; w1; w3; w4 |
| P1-10 | **`m=3` coset target:** 8 lines `H=⟨(1,b,c)⟩`, `bc≡±1 mod 7` give `θ_w=θ³`; quotient `Q_H` on `Z7²` has degree 26, `θ(Q_H)=θ³/7≈5.2167547527`, `α(Q_H)=4` exact; **if `Θ(Q_H)=θ(Q_H)` then `Θ(C7)=θ`**; greedy 16-set in `Q_H^⊠2` lifts to 784-word code in `C7^6` (rate 3.036589) | w5 |
| P1-11 | Recursive products: `θ_w` multiplicative (`θ_w(A×B)=θ_w(A)θ_w(B)`), root `√(r_A r_B)≤max`; no product/re-encoding recursion beats its base | w5; consistent with Phase-0 Lemma 2.1 |
| P1-12 | Exact engine/milestones: MILP exact weights `N=1,2,3` for small systems (C7 singletons `3,10,31` time-limited vs 33 external witness; C5 `2,5,10`; splits etc.); rational PSD certificates `s≤12` | w4 |
| P1-13 | Arithmetic: systematic reduction `H={(u,uB)}`; `D_7(5)∈{12,13}` still open (best residual R=8 nondegenerate; MILP timeout); row-type set-cover reduction **INVALID** (do not cite); no density >2.5; affine tests only weak | w2 |

---

## 3. Exact gap / blockers

1. **No construction:** no `(m,A)` with `R_m(A)=θ`; all tested exact finite
   systems have either `θ_w<θ^m` (screened) or `θ_w=θ^m` but unproved
   capacity tightness.
2. **θ_w-tight list is nonempty at `m=2,3`:** single pair merges (`m=2`) and
   8 coset lines (`m=3`). The missing step is a **weighted-capacity upper
   bound below `θ^m`** for these graphs (or a proof of tightness).
3. **Finite target `Q_H` (49 vertices):** deciding `Θ(Q_H)=θ(Q_H)` would
   settle equality (if true); proving `Θ(Q_H)<θ(Q_H)` needs a new
   multiplicative bound (weighted clique-cover/Haemers/umbrella defect).
4. **No all-`m` impossibility** (would imply `Θ(C7)<θ` via universal singleton
   system). Any strong no-go must be conditional on `Θ<θ` or exclude only
   non-universal classes.
5. **Computational:** exact weighted MIS for `N=2,3` at large `s` timed out
   (`s=22`, pair partition N=2); SDP values numerical (CLARABEL/SCS ~1e-8);
   rational PSD dual certificates only for `s≤12`.
6. **Data:** preprint ancillary bundle (`bpz_seed.json`, etc.) still absent;
   `J_k,Q_k` external only.
7. **Arithmetic:** `D_7(5)` open; no density `2.606193906` construction or
   `(5/2)m+O(1)` upper bound.

---

## 4. Equivalent / next missing sub-lemmas (Phase 2)

- **L★-quotient:** `Θ(Q_H)=θ³/7` for any of the 8 lines `H=⟨(1,b,c)⟩`,
  `bc≡±1`. (Sufficient for equality; finite 49-vertex graph.)
- **L★-capacity:** for every candidate with `θ_w(G_A)=θ^m`, prove
  `R(G_A,w)<θ^m` via a weighted clique-cover/Haemers/umbrella-defect bound.
- **L★-classification:** classify all `(m,A)` with `θ_w(G_A)=θ^m` at
  `m=2,3`; show all are re-encodings/coarsenings whose rate is controlled by
  a smaller graph.
- **Analytic:** uniform Fourier-defect / Booleanity gap (Phase-0 w3).
- **Arithmetic:** `D_7(5)` and density `2.606193906…` vs `(5/2)m+O(1)`.

**Bottom line.** Same single missing lemma L★, now with a proved ceiling
(`θ_w≤θ^m`), a perfect-conflict no-go, `m=1` classification, and a concrete
49-vertex finite target `Q_H`. No solution; corridor unchanged.
