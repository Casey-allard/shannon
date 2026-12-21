# Pod L — PHASE 1 RESULTS: θ-tight block systems, weighted-theta ceiling, and small-width screens

**Pod:** `c7-pod-l` (+ same five workers `c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-56` (`solve-p1-l`).
**Phase-1 dir:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_l_lower/`.
**Date:** 2026-12-21. **Phase-0 input:** `runs/phase0/pod_l_lower/` and campaign `PHASE0_SYNTHESIS.md`.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7) = 3.3176672073940954`.
  No θ-tight block system (Lemma L★) was found; **no finite candidate is
  promoted to a capacity proof**. `Θ(C7)` remains open.
- **Phase-1 obligation addressed.** VBP/L★ was turned into a concrete finite
  test. We proved a universal **weighted-theta ceiling**
  `θ_w(G_A) ≤ θ(C7)^m` for every realized block system, a **perfect-graph
  no-go** (no block system with perfect conflict graph is θ-tight), exact
  `m=1` classification (only the universal singleton system reaches `θ`), and
  ran exact/numerical screens at `m=2` (all 980 maximum 10-codes, disjoint
  families, single merges, pair partitions, induced subsets, orbits) and
  `m=3` (coset systems). One new finite θ-tightness target was identified:
  eight 49-vertex quotient graphs `Q_H` with `θ(Q_H)=θ³/7≈5.2167547527`,
  `α(Q_H)=4`.
- **No all-`m` impossibility was proved, and none is expected without settling
  the strict branch:** the universal singleton block system has
  `θ_w=θ^m`, `R_m=Θ(C7)` at every `m`, so an unconditional exclusion would
  prove `Θ(C7)<θ` (w3 Prop. E).

---

## 1. Central theorem: weighted-theta ceiling (compression)

Let `A=(A_1,…,A_s)` be a width-`m` block system: pairwise disjoint,
nonempty independent sets `A_a⊂C7^m`, weights `w_a=|A_a|`. Let `G_A` be the
simple **conflict graph** on `[s]`: distinct `a,b` are adjacent iff
`A_a ⊁ A_b` (not separated). Let
```
θ_λ(G) = max { Σ_{a,b} √(λ_aλ_b) X_ab : X≽0, Tr X=1, X_ab=0 ∀ab∈E(G) }
```
be the vertex-weighted Lovász theta (basis SDP; equals the independent-blow-up
theta for integer weights), and
`R(G,λ)=sup_N (max_{W indep. G^⊠N} Σ_w ∏_j λ_{w_j})^{1/N}` the weighted
Shannon capacity.

> **Theorem A (w3 Theorem B; lead compression proof).** For every block system
> `A` in `C7^m`:
> ```
> θ_w(G_A) ≤ θ(C7)^m,     R_m(A) = R(G_A,w)^{1/m} ≤ θ_w(G_A)^{1/m} ≤ θ(C7).
> ```

*Compression proof (lead).* Let `X` be feasible for `θ_w(G_A)`, i.e.
`X≽0`, `Tr X=1`, `X_ab=0` on conflict edges. Define
`W_{v,a}=1_{v∈A_a}/√w_a ∈ R^{7^m×s}`. Since the `A_a` are pairwise disjoint,
`W^T W=I`. Set `Z=W X W^T`. Then `Z≽0`, `Tr Z=1`. If `v~u` are related in
`C7^m`: if `v∈A_a,u∈A_b` with `a=b`, this contradicts independence of `A_a`;
if `a≠b`, then `A_a⊁A_b`, so `ab` is a conflict edge and `X_ab=0`, hence
`Z_vu=0`; uncovered points make `Z` zero. Thus `Z` is feasible for the theta
SDP of `C7^m`, and
`<J,Z>=Σ_{a,b}X_ab w_aw_b/√(w_aw_b)=Σ_{a,b}√(w_aw_b)X_ab`.
Taking the maximum gives `θ_w(G_A)≤θ(C7^m)=θ^m`. ∎

*Orthonormal-representation proof (w3).* From the exact optimal dual `M*` one
has a flat orthonormal representation `G_m=G_1^{⊗m}`,
`G_1=I+(y/θ)A(C7)` (`y=(7−θ)/2`), rank `5^m`, and a unit handle `c` with
`c·U_x=θ^{-m/2}` for every `x`. For each version
`v_a=w_a^{-1/2}Σ_{x∈A_a}U_x` is a unit vector, orthogonal across separated
versions, and `c·v_a=√(w_a/θ^m)`, so `θ_w(G_A)≤max_a w_a/(c·v_a)^2=θ^m`.
∎

**Consequence (necessary condition for L★).** If `R_m(A)=θ(C7)` then
(a) `θ_w(G_A)=θ^m` and `R(G_A,w)=θ^m` (weighted capacity equals weighted
theta), (b) `G_A` is non-perfect, (c) the umbrella/handle defect vanishes
along extremal `W_N` (w3 Theorem D).

### Exact equality architecture (w3)

For every independent `S⊂C7^n` and `C=c^{⊗n}`,
```
1 − |S|/θ^n = || C^{⊗n} − proj_{span{U_x:x∈S}} C^{⊗n} ||^2      (umbrella identity)
```
and for every independent `W` in `G_A^⊠N`, with `S=C_W(A)` and
`V_w=v_{w_1}⊗…⊗v_{w_N}`,
```
1 − |C_W(A)|/θ^{mN} = || C^{⊗N} − proj_{span{V_w:w∈W}} C^{⊗N} ||^2.
```
Thus `R_m(A)=θ` requires `θ_w(G_A)=θ^m` **and** vanishing handle defect for
extremal `W_N`. The Phase-0 defect identity (★) applied to product codes is a
tautology (`D(C_W(A))=θ^{mN}|S|−|S|²`; w3 §4); it gives no new lower bound on
the Fourier defect from single-version data.

---

## 2. Proved no-go classes (new in Phase 1)

> **Theorem B (perfect-conflict no-go; w3 Theorem C).** If `G_A` is perfect
> (bipartite, chordal, comparability/co-comparability, disjoint union of
> cliques, or any graph on `s≤4` vertices), then
> `θ_w(G_A)=α_w(G_A)≤α_m≤floor(θ^m)<θ^m`, so `R_m(A)≤α_m^{1/m}<θ`.
> No θ-tight block system can have a perfect conflict graph.

Proof: for perfect `G`, fractional clique-cover LP duality gives
`θ_λ(G)=α_λ(G)` for every nonnegative weight `λ`; `α_w(G_A)` is the size of
a union of pairwise separated versions = an independent set in `C7^m`, hence
`≤α_m<θ^m`. In particular **`s≤4` is impossible** (all graphs on ≤4 vertices
are perfect).

**Exact `m=1` classification (lead + w3 + w4, independent).**
`θ_w(G_A)=θ` iff `A` is the all-7-singleton system.
- Exhaustive enumeration of all block systems at `m=1`: **1317 families**
  reduce to **72 isomorphism types**; unique maximum at the singleton
  `C7` type (`θ_w=θ` within SDP tolerance), all other 71 types have
  `θ_w≤3.2360679777=1+√5` (w3: `≤3.23608`; lead/w4 reproduce
  `3.236068037/3.2360679777`). 68 perfect types have `θ_w=α_w≤3` exactly.
- Analytic proof (lead): for `m=1`, equality forces the compressed `Z` to be
  the unique optimal primal `X*` (w3 Phase 0). Block-constancy
  `Z_vu=X_aa/w_a=1/7` for `v≠u∈A_a` contradicts
  `X*_{vu}∈{f2=0.1145625…, f3=0.0509851…}` for non-related pairs; hence every
  version is a singleton and all 7 points are covered.

**Refuted proposed no-go class (w3 Prop. E).**
`{all versions have size ≤α_m/2}` contains the universal singleton system at
every `m` (weights 1), with `θ_w=θ^m` and `R_m(A)=Θ(C7)`. So a no-go for this
class would prove `Θ(C7)<θ`. Likewise no uniform exclusion of all finite `m`
from the spectral gap `(α/θ,β/θ)` can exist. What is proved is only the
ceiling `θ_w≤θ^m` and equality `θ_w=θ^m` as necessary (never sufficient).

**Noninteger weights (w3 Prop. G; w5 §3).** For real `λ≥0`,
`θ_λ(G_A) ≤ θ^m · max_a(λ_a/w_a)`. Trivial scaling `λ=cw` gives no new
information; under `λ≤w` with strict max ratio `<1`, the bound is strictly
below `θ^m`. Re-weighted graphs without realizability constraints can exceed
`θ^m` (w1: up to root 5.29 for `m=2`) — such weights are not realized block
weights. No new θ-tight system comes from fractional weights.

---

## 3. Small-width search results (finite candidates, labelled)

### 3.1 `m=2` exact catalog (w4 + lead)

- `C7^2` has `83,181` maximal codes with size histogram
  `{7:28, 8:9016, 9:73157, 10:980}`. The `980` maximum 10-codes fall in
  **3 Aut(C7^2)-orbits** of sizes `392, 392, 196`.
- Disjoint families of maximum 10-codes: totals of `2,3,4` codes have
  `85,946 / 974,316 / 1,537,718` families (Burnside orbits
  `244 / 2498 / 3993`); max family size 4. Every disjoint maximal family has
  complete looped `H_A` ⇒ `R_2=√10` exactly, `θ_w=10` (rational PSD upper
  `≈10.000002`).
- Singleton-induced systems on subsets `U⊂Z7^2` (`|U|=15,20,25,30,35,40,45,
  49`): `θ_w=9.99999994, 9.99999990, 10.03713388, 10.04142323, 10.68803301,
  10.90765621, 10.97384479, 11.00691584`. Exact `θ²>11.00646976`, so all
  proper subsets tested are strictly screened below `θ`; only the full
  49-singleton system reaches `θ²=11.006915699`.
- `α(C7^2)=10` re-proved by exact MILP; normalized weighted theta matches
  `θ(C7²)=11.0069156990` (error `2.6e-8`); controls K3/edgeless exact.

### 3.2 `m=2` θ_w-tight systems exist but are not capacity-tight

- **Single separated-pair merges:** merging any two non-related points into
  one weight-2 version gives `θ_w=θ²` within numerical error
  (`11.00691572`, tolerance `~2e-8`); optimal-face SDP with block-constancy
  constraints reaches `11.006915697` vs `θ²=11.006915699` (four pair types:
  difference types 2,3,4; lead `merge_diag.py`, `optimal_face_m2.py`; w3
  `m2_merge_check.py`; w1/w4 agree `≤2.3e-7`). So `m=2` equality
  `θ_w(G_A)=θ²` is **not** limited to singletons; classification must use
  weighted capacity, not θ_w alone.
- **Merging larger codes lowers θ_w:** merge one full 10-code:
  `θ_w=10.883620` (or `10.869763/10.861340` for other orbits); merge one
  independent line (7-code): `θ_w=11.005058`; merge `k=6,9` points of a
  10-code: roots `3.316588, 3.310558`; whole 10-code root `3.296932`; nine
  partition shapes of a 10-code give roots `3.29693–3.31361 < θ`.
- **Random/partial colorings / small systems:** w1 tested 66 random partial
  colorings (`3≤s≤23`): max `θ_w^{1/2}=3.01693<θ`; 60/66 SDP-tight
  `θ_w=α_w` (so `R_2=θ_w^{1/2}` exactly for those); all 10 small systems
  `s=4..8` have `θ_w=α_w`; exact N=1,2,3 lower bounds equal powers of
  `α_w` (rates `3, 2.828427, 2.645751`).
- **Pair partition** (24 separated pairs + 1 singleton, random): conflict
  graph 158 edges/300; `θ_w=9.012767` (root `3.0021`), exact `N=1` weighted
  MIS=9; `N=2` MILP hit time limit (incumbent 6 on 625-vertex graph), so no
  rate gain. Dense random partitions are far below `θ²`.
- **Orbits/cosets:** line-coset partitions at `m=2` (`s=7,w=7`): `θ_w=7`,
  root `√7=2.64575`; 24 random translation-orbit systems `s=6..12` max root
  `3.00000007` (23/24 SDP-tight). Induced subsets `|U|=44`: root `3.309963<θ`;
  `|U|≤40`: ≤3.2717.
- **Non-tight near cases:** exact `N=2` weighted MIS: `s=17`: 52, root
  2.68535 vs `θ_w^{1/2}=2.690829` (0.2% gap); `s=19`: 65 root 2.83941 vs
  2.85058; `s=18`: 49; `s=22` hit 120 s MILP limit. These are finite
  near-tight laboratory data only.

### 3.3 `m=3` coset systems — new finite θ-tightness target (w5)

For the 44 independent lines `H⊂F7^3`, the coset block system (7 points per
coset; 49 cosets? — for line `H`, `Z7^3/H ≅ Z7^2` has 49 cosets each of size
7) was screened. Roots split
`12×2.853056, 12×3.188734, 12×3.309516, 8×θ=3.317667`.
The **8 θ-screen-tight coset systems** are exactly
`H=⟨(1,b,c)⟩` with `bc≡±1 mod 7`, `b,c∈{2,3,4,5}`:
`(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`.
For each, the quotient conflict graph `Q_H` on `Z7²` (49 vertices) has
`|S_H|=26` (degree 26), computed `θ(Q_H)=θ³/7=5.216754752741`, `α(Q_H)=4`
exact (HiGHS optimal for all 8), spectrum range `[-6.4058132074, 26]`,
Hoffman ratio bound `9.686066`. Coset weights `w=7` give
`θ_w(G_A)=7θ(Q_H)=θ³=36.51728298` (root exactly `θ`).
**Conditional theorem:** `R_3(A)=(7·Θ(Q_H))^{1/3}≤θ`, with equality iff
`Θ(Q_H)=θ(Q_H)=θ³/7`; **if any `Q_H` is theta-tight then
`Θ(C7)≥R_3(A)=θ`, hence `Θ(C7)=θ`.** This is a finite 49-vertex sufficient
target (not proved). A greedy independent 16-set in `Q_H^⊠2` for
`H=⟨(1,2,3)⟩` lifts to a verified 784-word code in `C7^6`
(rate `784^{1/6}=3.036589`); upper screen `θ(Q_H)^2=27.21453`.
This is the most concrete finite θ-tightness target found in Phase 1.

### 3.4 Recursive products / orthonormal/primal weights (w5, w3)

- `H_{A×B}=H_A⊠H_B` verified on a 21-version product; `θ_w` multiplicative
  (`63.000000001=9·7`); root `√(r_A r_B)≤max` ⇒ products/re-encodings cannot
  exceed the largest primitive base root. No product recursion beats its base
  (consistent with Phase-0 Lemma 2.1).
- Deterministic nonuniform theta/dual-derived weights on `C7` all collapse
  `θ_w=α_w`: `X*` row scaled → 2.603875; dual-kernel inverse DFT → 3.682333;
  Delsarte primal type → 3.207751; dual multiplier → 11.996542; uniform gives
  `θ_w=θ, α_w=3`. At `m=2`, tensor-product weights multiply; theta-weight
  level-set block systems at `m=2,3` give root exactly 3.
- Fractional random Dirichlet weights on `C7`: 39/40 have `θ_w=α_w`; with one
  zero coordinate 40/40 collapse. Delsarte fractional `m=2` weights give roots
  `4.951005, 1.859594, 13.679818`, none θ-tight.
- Gauge/orbit screens: signed-perm orbit partitions `m=2,3` root 3; sign-flip
  independent-orbit systems root ≤3; coordinate-permutation orbits
  `3.234606` (m2), `3.168826` (m3).

### 3.5 Exact calibration / engine (w4)

- Exact engine: per-point independence, disjointness, separation, looped
  `H_A`, weight rule, canonicalization `Aut(C7^m)` (orders 14/392/16464);
  MILP exact weights at `N=1,2,3` via highspy:
  C7 singletons `3,10,31(time-limited; exact external 33-witness separately
  verified)`; C5 `2,5,10`; edgeless triple `3,9,27`; weighted `m1` split
  `3,9,27`; `m2` 10-code `10,100,1000`; `C0+point` `10,100,1000`;
  `C0 split 5+5+point` `10,100,1000`; `m3` splits and two disjoint 33-codes
  `33,1089,35937`. All non-time-limited MILPs optimal gap 0.
- Exact rational Fraction-LDL dual PSD certificates `=true` for all small
  systems (`s≤12`).
- Two weighted-theta formulations agree on all 72 `m=1` types (max diff
  `1.0e−7`) and merge systems (`≤2.1e−7`).
- Compression checks: baseline 49 singletons `11.00691584`; separated-pair
  merges diff 2/3/4 `11.00691573/74/74`; 10-code merges C0/C1/C2
  `10.88361983/10.86976286/10.86133961`; line7 `11.00505821`;
  `Z=WXW^T` checks trace=1, ambient edge entries `≤2e−11`,
  `sum Z=` spectral value, excess over exact `θ² ≤2.3e−7` (tolerance only).
- Cross-worker checks: w1's 10 small + 66 random valid systems θ diff
  `≤6.1e−7`, max root `3.016928<θ`; w2's witnesses verified; w3's m1 counts
  reproduced; w5's 8 m3 coset tight candidates reconstructed valid `s=49,w=7`,
  `θ_w=36.51728344` vs reported `36.51728327` (`≈θ³`, diff `1.7e−7`), exact
  N1 weight 28 root 3.036589 `<θ` (weighted-theta tight only, not capacity).

### 3.6 Arithmetic / dissociated family (w2)

- Systematic-form reduction: with `L=n−m`, a box-avoiding linear code with an
  `L`-information set is `H={(u,uB):u∈F7^L}`; independence iff
  `uB∉{−1,0,1}^m` for every nonzero `u∈{−1,0,1}^L`. Verified systematic
  witnesses `(m,L)=(4,6), n=10, 7^6=117649` and `(5,7), n=12, 7^7=823543`
  (recover known `D_7(4)=10, D_7(5)≥12`).
- **`D_7(5)∈{12,13}` still OPEN.** No 13-witness; best nondegenerate 5×8
  systematic matrix has residual `R=8` bad vectors (4 ± pairs), strict
  1-entry local minimum. Exact MILP cutting-plane implemented but did not
  converge (even known-feasible m=5,n=12 undecided after 8 cuts/70 s). **The
  row-type set-cover reduction was found INVALID for exact conclusions** (it
  false-negatives known feasible cases; do not cite its bounds).
- No density `>2.5` improvement found (`D_7(7)≥18` search residual 216/260);
  proven bounds remain `floor(5m/2)≤D_7(m)≤floor(2.606193906m)`.
- Affine/algebraic tests: coset `a+H` independent iff `H∩{−2..2}^n={0}`;
  no line in `F7^2` avoids `D_2`; 8/57 lines in `F7^3` avoid `D_3`
  (e.g. `span{(1,2,3)}`, rate `7^{1/3}`); no 3×2 matrix maps `D_3\{0}`
  outside `D_2` (all `7^6` checked). Quadratic/trace/RS nonlinear fibres not
  positively constructed. Alon–Füredi gives only `D_7(m)≤3m`.

---

## 4. What changed relative to Phase 0

| Phase-0 item | Phase-1 update |
|---|---|
| `θ_w` screen was informal (blow-up formula) | vertex-weighted theta basis SDP calibrated; blow-up equivalence verified |
| VBP/L★ | weighted-theta ceiling `θ_w(G_A)≤θ^m` proved (lead + w3); equality forces `θ_w=θ^m` and weighted capacity=theta |
| No-go classes | perfect-conflict-graph no-go (`s≤4`, bipartite, chordal, …); `m=1` equality iff singletons; refuted `{size≤α_m/2}` class |
| `m=2` untested | full 10-code catalog (980 sets, 3 orbits); singleton subsets; single-pair merges θ_w-tight; 10-code/line merges; pair partition; random systems; all below θ except θ_w-tight cases |
| `m=3` untested | 44 coset systems; 8 θ_w-tight lines `H=<1,b,c>`, `bc=±1`; quotient target `Q_H` with `θ(Q_H)=θ³/7` |
| Arithmetic `D_7` | systematic reduction; `D_7(5)` still open; set-cover reduction invalidated; no density >2.5 |
| Fourier-defect identity | umbrella identity (w3) gives exact handle-defect; product-code defect tautology |
| Blockers | L★ unchanged, now sharpened: `θ_w=θ^m` necessary, not sufficient for `m≥2`; finite target `Q_H` |

---

## 5. Blockers / honest limitations

1. **L★ remains open:** no `(m,A)` with `R_m(A)=θ`; `m=1` only singleton
   (which gives `R_1=Θ(C7)`, equivalent to the original problem).
2. **`θ_w=θ^m` is necessary, not sufficient for `m≥2`:** single separated-pair
   merges at `m=2` and the 8 coset systems at `m=3` satisfy the θ-screen
   exactly (numerically), so `θ_w` cannot by itself exclude them. Their
   weighted capacity / umbrella tightness is open.
3. **Weighted-capacity gap:** for general graphs `R<θ_w` (e.g., G27).
   Proving `R(G_A,w)<θ^m` for the θ_w-tight candidates needs a new bound
   (weighted fractional clique cover, weighted Haemers, umbrella defect).
4. **No all-`m` impossibility:** would imply `Θ(C7)<θ` (singleton system).
5. **Finite computational limits:** exact `N=2,3` weighted MIS for large `s`
   timed out (s=22, pair-partition N=2); SDP values numerical
   (CLARABEL/SCS tol ~1e-8); `α(C7^3)=33` upper cited from Lean/Baumert;
   preprint ancillary bundle still absent.
6. **`D_7(5)` open; set-cover reduction invalid** (flagged in w2 README).

---

## 6. Recommended next steps (Phase 2)

1. **Attack the 49-vertex quotient `Q_H`** (`H=⟨(1,b,c)⟩`, `bc≡±1`):
   compute its weighted/Shannon capacity; look for a proof that
   `Θ(Q_H)=θ(Q_H)=θ³/7` (then `Θ(C7)=θ`), or prove strict `<` by a new
   multiplicative bound. This is the only finite object found that is
   θ-screen-tight at a non-singleton width and would settle equality if tight.
2. **Classify `θ_w(G_A)=θ^m` for `m=2,3`:** solve optimal-face block-constancy
   feasibility at scale; determine whether all such systems are coarsenings
   with a known weighted-capacity obstruction (e.g., quotient of C7^m with
   fractional clique cover `<θ^m`).
3. **Weighted capacity upper bounds:** weighted fractional chromatic/clique
   cover LP, weighted Haemers rank, or the umbrella-defect hierarchy on the
   θ_w-tight conflict graphs; any `<θ^m` proves the candidate not θ-tight.
4. **Uniform Fourier-defect / Booleanity gap** (Phase-0 w3): unchanged
   analytic route to `Θ<θ`.
5. **Algorithmic improvement:** symmetry-reduced/weighted MIS MILP for
   `N=2,3`; certify SDP values with rational dual eigen bounds.
