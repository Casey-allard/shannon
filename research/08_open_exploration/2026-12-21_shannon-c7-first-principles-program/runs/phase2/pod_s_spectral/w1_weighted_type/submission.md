# Phase 2 submission — `c7-s-w1`: weighted-type / type-adaptive spectral points beyond θ

**Scope:** Phase 2, Pod S, task `task-61`. Inputs read-only: Phase-0 audit
(`runs/phase0/pod_s_spectral/w1_weighted_c5/`), Phase-1 synthesis and
`w2_h3_submultiplicativity`, `w4_alternative_closure` outputs. All writes in
`runs/phase2/pod_s_spectral/w1_weighted_type/`.

**Bottom line.** (1) A strict weighted-pentagon fixed-type gap produces, by the
G-join formula and Zuiddam, a spectral point separating the weighted blow-up
`C5[q]` from `θ(C5[q])`, but it does **not** produce a spectral point with
`f(C7)<θ(C7)`. We isolate this as a formal obstruction, including exact
crossing values of two known spectral points and the W32.3 complement-sacrifice
no-go. (2) Finite fixed-type quantities on all exact types with `n≤4` and on
the named small types n=5,6,7 are computed; `θ` is alpha-tight on all 120 exact
`n≤4` types and on n=6 `(2,1,1,1,1)`, while at n=5 uniform type class
Schrijver's `θ'` gives a new strict finite separation `29.0018117 < 30`.
(3) The new candidate is the **Schrijver theta-prime type refinement**
`F_{θ'}`: exact uniform-C5 pin, upper bound, and graph-level cohomomorphism
monotonicity (proved); G27 positive control fails (`θ'(G27)=9`), P1–P4 and the
asymptotic gap lemma are open. No new point with `f(C7)<θ` is obtained.

Natural logarithm everywhere. `p*` is the theta-optimal type of
`q=(359,19,8,8,348)` from Phase 0; `λ(C5,P)` is Marton's theta-body entropy
(standard edge-orthogonal `TH(C5)`).

---

## 1. Formal Vrana refinement analysis

### 1.1 Framework (from Vrana 1903.01857, verified against the text)

- `Δ(𝒢)` = spectral points: functions `f` on finite simple graphs with
  `f(G⊔H)=f(G)+f(H)`, `f(G⊠H)=f(G)f(H)`, `f(K1)=1`, and monotone under the
  cohomomorphism order (`G≤_c H` iff `hom(Gbar→Hbar)` ⇒ `f(G)≤f(H)`); (S1)-(S4).
- For `f∈Δ` and `P∈P(V(G))`, the **logarithmic probabilistic refinement** is
  `F_f(G,P)=lim_{ε→0}limsup_n (1/n)log f(G^n[T_ε^n(P)]) = lim_n (1/n)log f(G^n[T_{P_n}^n])`
  for any rational `P_n→P` (Vrana Prop 3.4; Thm 1.1). It satisfies:
  - (P1) `P↦F_f(G,P)` concave;
  - (P2) if `G,H` graphs and `P∈P(V(G)×V(H))`,
    `F_f(G⊠H,P)≤F_f(G,P_G)+F_f(H,P_H)≤F_f(G⊠H,P)+I(G:H)_P`;
  - (P3) `F_f(G⊔H,pP⊕(1-p)Q)=pF_f(G,P)+(1-p)F_f(H,Q)+h(p)`;
  - (P4) `φ:H→G` cohomomorphism ⇒ `F_f(H,P)≤F_f(G,φ_*P)`.
  - `f(G)=max_{P∈P(V(G))} exp F_f(G,P)` (Prop 3.5); and conversely
    (Vrana Thm 1.2) any `F:Gprob→R` satisfying (P1)-(P4) defines
    `f_F(G)=max_P exp F(G,P)∈Δ` whose refinement is `F`.
- The fixed-type capacity is `Θ(G,P)=lim_{ε→0}lim_n α(G^n[T_ε^n(P)])^{1/n}`
  and `C(G,P)=log Θ(G,P)`. Vrana eq. (7):
  ```
  Θ(G,P) = min_{f∈Δ} f(G,P),        C(G,P) = min_{f∈Δ} F_f(G,P).
  ```
  This is an infimum over spectral points, not the refinement of a single
  spectral point in general.

### 1.2 What a strict weighted-type gap does prove

**Proposition 1 (weighted-category point).** Let `q=(q_i)` be positive integer
weights and `P*` a maximizer of `λ(C5,P)+ΣP_i log q_i`. Suppose
`C(C5,P*)<λ(C5,P*)` and assume `P*` is the unique maximizer (or the gap holds
at all maximizers). Then:
```
log Theta(C5[q]) = max_P [C(C5,P)+ΣP_i log q_i] < log theta(C5[q])
= max_P [λ(C5,P)+ΣP_i log q_i].
```
Consequently `Θ_w(C5[q])<θ(C5[q])` and, by Zuiddam's theorem applied to the
finite graph `C5[q]`, there exists a spectral point `f∈Δ` with
`f(C5[q]) = Θ(C5[q]) < θ(C5[q])`.

*Proof.* The first equality is the G-join formula (Vrana Prop 3.10) with
`C5[q]=C5∘(E_{q_i})`; its `C`-form follows by decomposing independent sets of
`C5[q]^m` by the exact type of their `C5^m`-label word and using
`alpha(C5^m[T_P^m])≈e^{m C(C5,P)}`; the θ-form is Prop 3.10 with
`F_θ(E_q,P_v)=H(P_v)` and uniform conditional types. Since `C≤λ`, every term
is `≤` the corresponding λ-term; strictness at the unique maximizer plus
continuity/compactness upgrades the maximum to be strictly below
`log θ(C5[q])`. Zuiddam then gives the point. ∎

This is the complete positive content of a strict weighted-C5 gap: a new
spectral point on the weighted blow-up category `C5[q]` (a graph of 742
vertices), not on C7.

### 1.3 Why it does not give `f(C7)<θ(C7)` (obstruction)

**(a) `C` is an infimum, not a refinement; the minimizer depends on the
graph.** `C=min_f F_f` is a pointwise infimum of P1–P4 functions. The converse
Vrana Thm 1.2 applies to a *single* global `F` satisfying P1–P4; it cannot be
applied to `C` without proving P1–P4 for `C` itself (the infimum of sums is not
the sum of infima; in particular (P3) for `C` would require a common minimizer
of two graphs' refinements, which is not known and generally false for known
families). Concretely, the minimizing spectral point differs by graph:
```
C5:    theta(C5)=sqrt5=2.2360679775 < 2.5=H_f^F(C5)  (theta is better),
G27:   H_f^F(G27) <= rank_Q(I-A_G27)=7 < 9=theta(G27)  (H_f is better),
C7:    theta(C7)=3.3176672074 < 3.5=H_f^F(C7).
```
The rank `rank_Q(I-A)=7` is checked by exact rational Gaussian elimination
(`01_vrana_obstruction.json`); `I-A` is a fitting matrix (diagonal 1, zero on
nonedges). Thus no single known point realizes `min_f f(G)` for both C5 and
G27; data/inequalities on C5 types do not select the minimizer on C7.

**(b) Even if a global refinement exists, its value on C7 is uncontrolled.**
Suppose one constructs a continuous `F:P(Gprob)→R` satisfying (P1)-(P4) with
`F(C5,P)≤λ(C5,P)` and strict at `p*`. Vrana Thm 1.2 gives a spectral point
`f_F` and Proposition 1 gives `f_F(C5[q])<θ(C5[q])`. But
`f_F(C7)=max_Q exp F(C7,Q)`; no hypothesis bounds this maximum except the
universal `f_F(C7)≥Θ(C7)`. In particular the measure of `F` at one type of C5
does not constrain `F(C7,Q)` for any `Q`.

**(c) W32.3 complement sacrifice.** Let `f` be any spectral point with
`f(G)≤θ(G)` for all finite graphs `G` (all θ-strengthenings: θ', Lasserre
rates, `F_pin`, etc.). Then
`f(C7bar)≤θ(C7bar)=7/θ(C7)`, while `f(C7)f(C7bar)≥α(C7⊠C7bar)=7`
(actually `≥f(K7)=7`), so `f(C7)≥θ(C7)`; hence `f(C7)=θ(C7)`. Therefore a
strict C7 point must satisfy `f(C7bar)>θ(C7bar)=2.109916264...` (the W32.3
window: `y∈(7/x, min(f(C5),7/3)]`). The weighted-C5 gap supplies no such value.

**(d) No recorded inequality links C7 to the weighted blow-up at the spectral
level.** The Phase-0 audit already showed that the Step-19 letter inequality is
`Θ(C7)^5 ≥ Θ_w(H6)` (a lower bound on Θ(C7)), while Thm D2 upper-bounds the
weighted pentagon `P*`/`H6` capacities; neither gives `f(C7)` from
`f(C5[q])`. The statement "strict weighted-C5 gap ⇒ Θ(C7)<θ(C7)" is not
established; this phase adds no new link.

**Conclusion for Task 1.** The weighted-type route can at best produce a new
spectral point for the weighted category (`C5[q]`), not a point with
`f(C7)<θ(C7)`. A strict C7 point requires an additional object with
`f(C7)<θ(C7)` and necessarily `f(C7bar)>θ(C7bar)`; no such object is
constructed from type data on C5.

### 1.4 What the missing global object would look like

If `F:Gprob→R` satisfies (P1)-(P4), is continuous, `F(C5,P)≤λ(C5,P)` with strict
at the unique maximizer `p*` of `λ+P·log q`, then `f_F∈Δ` and
`f_F(C5[q])<θ(C5[q])`. If in addition one proves directly
`f_F(C7)<θ(C7)` (or `F(C7,Q)` bounds below `logθ` for all Q), then and only
then does the type-adaptive route give Θ(C7)<θ. The exact missing lemma is
therefore a **global P1–P4 extension with a C7 bound**, not merely a pointwise
type inequality at C5.

---

## 2. Fixed-type computations on small C5 types

Notation: for counts `c=(c_0..c_4)`, `n=Σc`, `P=c/n`,
`H_n(P)=C5^{⊠n}[T_P^n]`. Type-class graphs are vertex-transitive under `S_n`
(permuting coordinates). `θ` is the Lovász SDP, `θ'` the Schrijver SDP
(`X≥0` added), `λ` Marton's theta-body entropy, `α` exact independence number.

### 2.1 All exact types n=2,3,4 (120 types)

`scripts/02_small_types_n4.py` → `outputs/02_small_types_n4.json`.

| quantity | result |
| :--- | :--- |
| types checked | 15 (n=2) + 35 (n=3) + 70 (n=4) = 120 |
| max `|θ(H_n(P))−α(H_n(P))|` | `1.98e-10` |
| max `|θ'(H_n(P))−θ(H_n(P))|` | `1.54e-10` |
| types with θ above α by >1e-6 | 0 |
| finite deficit `log θ/n − λ` | min `-0.34657359`, max `+9.8e-9` (solver noise) |
| ratio `θ/e^{nλ}` | min `0.375`, max `1.00000004` |
| types with `θ>e^{nλ}` (beyond noise) | 0 |
| fractional clique cover `N/ω` below θ | 0 (all `≥θ`) |

Representative rows:

| n | counts | N | α=θ=θ' | λ | e^{nλ} | θ/e^{nλ} |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 2 | (1,0,1,0,0) (nonedge pair) | 2 | 2 | log2=0.693147 | 4 | 0.5 |
| 3 | (1,1,1,0,0) (P3 support) | 6 | 3 | 0.462098 | 4 | 0.75 |
| 4 | (1,1,1,1,0) (P4 support) | 24 | 6 | log2=0.693147 | 16 | 0.375 |

**Interpretation.** On all exact types n≤4, the type-class theta (and Schrijver
theta') equals the exact independence number: no relaxation `R≤θ` can improve
at those finite levels. The strict finite-level deficits
`θ(H_n(P))<e^{nλ(P)}` are real (e.g. `6` vs `16` at n=4) but are finite-level
values; Vrana Prop 3.4 gives
```
lim_{k→∞} (1/(kn)) log θ(H_{kn}(P)) = λ(C5,P),
```
so they are convergence to the Marton limit, not asymptotic upper bounds below
λ. They must not be quoted as Θ bounds.

### 2.2 Named small-denominator types n=5,6,7

`scripts/03_named_types.py` → `outputs/03_named_types.json`;
`03b_named_n7.py` → `outputs/03b_named_n7.json`;
`03c_n7_alpha.py` → `outputs/03c_n7_alpha.json`.

| P (counts/n) | N | edges | α exact | θ (SCS orbital) | θ' (SCS orbital) | λ | e^{nλ} |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (1,1,1,1,1)/5 | 120 | 720 | **25** (HiGHS gap 0) | 30.0000000 | **29.0018117** | 0.8047189562 (=log√5) | 55.9016994 |
| (2,1,1,1,1)/6 | 360 | 4320 | **45** (HiGHS gap 0) | 45.0003081 | 45.0000 (SCS 44.9999991, within tol) | 0.7803552045 | 108.0000000 |
| (2,2,1,1,1)/7 | 1260 | 38430 | not closed (best 67, dual bound 105; HiGHS 90 s) | not recomputed (Track-W SCS 104.99952) | — | 0.7599959553 | 204.3780953 |
| (3,1,1,1,1)/7 | 840 | 16800 | **63** (HiGHS gap 0) | not computed (wrap budget) | — | 0.7375381555 | 174.6470515 |

Notes:
- **n=5 uniform:** `θ=30` is far above `α=25` while `λ=log√5` gives
  `e^{5λ}=55.90`; finite root `30^{1/5}=1.9744 < e^λ=2.2361`. The type class is
  vertex-transitive and `S_5`-orbital `θ` is 30 (SCS); exact α=25 by MILP.
  **Schrijver θ' is strictly smaller: 29.0018117** (SCS stable across
  eps=1e-5,1e-6,1e-7; full non-orbital SDP SCS cross-check
  `θ=29.9999922`, `θ'=29.0018386`, `05_crosscheck_h5u.json`), the first strict
  type-class separation found; still
  `α=25<29.0018` and still far from the asymptotic limit. This is finite-level
  laboratory data, not an asymptotic bound.
- **n=6 (2,1,1,1,1):** reproduces Track-W `θ≈45.0003`; `α=45` exact; finite
  root `45^{1/6}=1.8860` vs `e^λ=2.1822` (ratio 0.4167). At this type `θ` is
  alpha-tight up to solver tolerance; `θ'` is within 1e-6 of 45.
- **n=7 types:** `λ` values are in `03b_named_n7.json`:
  `λ(2,2,1,1,1)=0.7599959553` and `λ(3,1,1,1,1)=0.7375381555`. The orbital SCS
  theta solve for n=7 did not complete in the wrap budget; no n=7 theta claim
  is made here (Track-W SCS gives 104.99952 for (2,2,1,1,1)/7). Exact α:
  `(3,1,1,1,1)/7`: 63 (HiGHS gap 0, 26.8 s); `(2,2,1,1,1)/7`: not closed by
  the 90 s MILP (best 67, dual bound 105, gap 0.567). Finite roots remain below
  the Marton limit; no finite value is an asymptotic upper bound.

### 2.3 Search for a valid upper bound `<λ`

We checked, on all n≤4 types and named n=5,6 types:
- `θ(H_n(P))` (asymptotic rate `e^{λ(P)}` by Vrana Prop 3.4, never `<λ` in the
  limit);
- `θ'(H_n(P))` (strictly `<θ` at H_5(U), but no all-n limit theorem; finite
  values only);
- fractional clique cover `N/ω` (all `≥θ` on n≤4 types; not below λ);
- fractional Haemers: W-01/H22 found `H_f^F(H_n(P))=α(H_n(P))=θ(H_n(P))` for
  all exact n=2,3 types; no improvement at these types; not recomputed for
  n=5+.
- `rho_2` restricted to type classes was explicitly excluded from this phase
  (Phase-1 instruction: do not rerun finite rho2); Phase-0/1 finite theorem
  says `rho_2≤θ` and all n≤4 type classes are already alpha-tight.
No type was found where a **valid asymptotic** upper bound is strictly below
`λ`. The only strict inequalities observed are finite-level (`θ'<θ` at n=5,
`θ/e^{nλ}<1` everywhere); they do not persist in rate to `<λ` by any proved
theorem.

---

## 3. New type-adaptive candidate: Schrijver `θ'` refinement `F_{θ'}`

### 3.1 Definition

For a finite graph `H`,
```
θ'(H) = max { <J,X> : X≽0, tr X=1, X_ij=0 for every edge ij of H, X≥0 entrywise }.
```
This is Schrijver's theta prime; `α(H)≤θ'(H)≤θ(H)` for every graph (the rank-one
indicator matrix of an independent set is nonnegative PSD). For `P∈P(V(C5))`
and rational `P_n→P`, define
```
F_{θ'}(C5,P) := limsup_{n→∞} (1/n) log θ'( C5^{⊠n}[T_{P_n}^n] ).
```
(For a refinement language one would also define `F_{θ'}(G,P)` on all finite
`G`; here we restrict to C5 types.)

### 3.2 Laws proved

1. **Upper bound and pin.** Since `α≤θ'≤θ` pointwise:
   ```
   C(C5,P) ≤ F_{θ'}(C5,P) ≤ limsup_n (1/n) log θ(H_n(P_n)) = λ(C5,P).
   ```
   At `P=U` (uniform), `C(C5,U)=λ(C5,U)=log√5`, hence
   **`F_{θ'}(C5,U)=log√5` exactly** — uniform-C5 calibration is automatic, no
   pin correction needed.
2. **Graph-level cohomomorphism monotonicity of `θ'` (new proof).** Let
   `φ:Gbar→Hbar` be a cohomomorphism. For a feasible `X` for `θ'(G)`, define
   `Y = P X P^T`, where `P` is the 0/1 fiber-indicator matrix
   (`P_{h,g}=1` iff `φ(g)=h`). Then:
   - `Y≽0` and `Y≥0` (congruence and nonnegativity);
   - fibers of `φ` are cliques in `G`. Hence for `h≠h'`, all pairs
     `g∈φ^{-1}(h), g'∈φ^{-1}(h')` are edges of `G` if `h~_H h'`, so
     `Y_{h,h'}=0` for edges of `H`. On a fiber, `X_{g,g'}=0` for `g≠g'`
     (clique edge), so `tr Y=Σ_h Σ_{g,g'∈fiber h}X_{g,g'}=Σ_g X_{g,g}=tr X=1`;
   - `<J,Y>=Σ_{h,h'}Σ_{g∈h,g'∈h'}X_{g,g'}=<J,X>`.
   Thus `Y` is feasible for `θ'(H)` with the same objective, proving
   `θ'(G)≤θ'(H)`. Consequently `F_{θ'}` is invariant under `D5` type
   relabellings (and monotone along graph-level cohomomorphisms); full
   probabilistic P4 is not claimed but the finite-level θ' value is monotone.
3. **New finite-level separation.** At `P=U_n=(1,1,1,1,1)/5`:
   ```
   θ(H_5(U))=30.0000000 (SCS orbital),  θ'(H_5(U))=29.0018117 (SCS orbital),
   α(H_5(U))=25 (exact HiGHS MILP, gap 0).
   ```
   So `θ'` strictly improves on `θ` on a type-class graph (not on C5, C7, G27,
   or any exact n≤4 type, where `θ'=θ`). This is the first type-class strict
   separation in the record. It is a finite-level value, not a verified
   asymptotic bound.
4. **G27 calibration.** `θ'(G27)=9=θ(G27)` (Phase-0/1 computations; no strict
   improvement); the positive-control target `≤7` is **not met** (fractional
   Haemers gives `≤7` via `rank(I-A)=7`). Thus `θ'` is not better than θ on
   G27 and would be dominated there by the fractional-Haemers spectral point if
   it were spectral.

### 3.3 Laws not proved / exact missing lemma

- **P1–P4 for `F_{θ'}`.** `θ'` is not known to be a spectral point; in
  particular strong-product subadditivity / additivity under disjoint union /
  concavity of the type refinement are open. The proof of graph-level cohom
  monotonicity (above) is the analogue of Phase-1 H2 for `θ'`, but H3-type
  product control is missing. Hence `F_{θ'}` is a **type-adaptive candidate**,
  not a verified spectral point.
- **Missing evaluation lemma (Eʹ).** Need some `P` (candidate `p*`) and ε>0 such
  that for all large `n` and rational `P_n→P`:
  ```
  θ'( C5^{⊠n}[T_{P_n}^n] ) ≤ exp( n (λ(C5,P) − ε) ).
  ```
  The finite separation at n=5 uniform (29<30) is far from this scale: the
  finite root `29.0018^{1/5}=1.9610` is still far below `e^λ=2.2361`, and
  `θ'` is squeezed between α (root `25^{1/5}=1.9037`) and θ (root
  `30^{1/5}=1.9744`); the asymptotic rate of `θ'` on type classes is unknown.
  Even if (Eʹ) held, it would only give a spectral point (if P1–P4 hold) with
  `f(C5[q])<θ(C5[q])`; W32.3 still blocks a pointwise θ-dominated point from
  having `f(C7)<θ(C7)`, and θ'(G27)=9>7 is a negative quality signal.
- **No new `C7<θ` point.** `F_{θ'}` is at best a weighted-category candidate;
  it does not solve the C7 strict branch.

### 3.4 Previous candidate `F_pin` (Phase 0) — status recap

`F_pin=min(F_θ,F_{H_f^{F2}})`, `f_pin(G)=max_P e^{F_pin(G,P)}`. Phase-0
proved the α upper bound, exact uniform-C5 pin (`F_pin(C5,U)=log√5`,
`f_pin(C5)=√5`), concavity, monotonicity, and `f_pin(G27)≤7<9`. It fails
Vrana (P2) (pointwise minimum does not inherit subadditivity) and is pointwise
`≤θ`, so W32.3 forbids `f_pin(C7)<θ(C7)` if it were a spectral point. Its
evaluation lemma remains open. It is not revived here; `F_{θ'}` is a different
object (Schrijver nonnegative SDP, not a min with θ/H_f).

---

## 3.5 Coordination with Phase-1 w2 and w4

- **w2 (`w2_h3_submultiplicativity`)** proved `rho_2(C5^2)=5` exact, H2 and
  supermultiplicativity; H3 (upper bound) remains open with `C≥5/4`. Thus the
  Lasserre closure `F_2` is supermultiplicative but not submultiplicative and
  cannot be used with finite values to beat θ. Our `F_{θ'}` is a different
  local relaxation (Schrijver nonnegativity, not Lasserre-2) and is not covered
  by the `rho_2` supermultiplicativity proof.
- **w4 (`w4_alternative_closure`)** proved every fixed-level closure is
  θ-tight in rate (prior Bucket-27) and that a finite pointwise min of
  θ-tight relaxations remains θ-tight. Hence `F_pin`, `F_2` and all fixed-level
  θ-strengthening closures cannot be strict C7 routes. `F_{θ'}` is a new
  finite-level separation on a type class, but its asymptotic rate could still
  be θ-tight; the missing lemma (Eʹ) is exactly to rule that out.
- No results from other pods were modified; their outputs were read only.

## 4. Files and reproduction

- `scripts/typelib.py` — type-class construction, exact α MILP, full θ/θ' SDPs,
  sparse orbital θ/θ', Marton λ SDP, fractional clique cover.
- `scripts/01_vrana_obstruction.py` — exact rank-7 G27 fitting witness,
  θ/H_f crossing facts.
- `scripts/02_small_types_n4.py` — all exact n=2,3,4 types (120 rows).
- `scripts/03_named_types.py` — n=5 uniform, n=6 (2,1,1,1,1): λ, θ, θ', α.
- `scripts/03b_named_n7.py` — n=7 types: λ (CLARABEL+SCS); theta attempt recorded not completed.
- `scripts/03c_n7_alpha.py` — time-limited MILP for n=7 type alpha.
- `scripts/04_make_summary.py` — aggregate `outputs/summary.json`.
- `scripts/05_crosscheck_h5u.py` — full SDP cross-check of θ,θ' on H_5(U).
- `outputs/01_vrana_obstruction.json`, `02_small_types_n4.json`,
  `03_named_types.json`, `03b_named_n7.json`, `03c_n7_alpha.json`,
  `05_crosscheck_h5u.json`, `summary.json`.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w1_weighted_type/scripts
for s in 01_vrana_obstruction.py 02_small_types_n4.py 03_named_types.py \
         03b_named_n7.py 03c_n7_alpha.py 04_make_summary.py 05_crosscheck_h5u.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

No files outside the write scope were modified; no git, no installs, no
compiled artifacts, no `__pycache__`.

### Honest status table

| statement | status |
| :--- | :--- |
| Vrana P1–P4, `f(G)=max_P e^F`, converse Thm 1.2, `C=min_f F_f` | cited/verified from Vrana |
| strict weighted-C5 gap ⇒ `Θ_w(C5[q])<θ_w(C5[q])` and new point on `C5[q]` | proved (conditional on `P*` maximizer uniqueness) |
| strict weighted-C5 gap ⇒ `f(C7)<θ(C7)` | **not proved / no implication**; W32.3 and crossing obstructions |
| all 120 exact types n≤4: α=θ=θ' | verified (max gap 2e-10); finite deficits only |
| n=5 uniform: α=25, θ=30, θ'=29.0018117 | α exact; θ,θ' SCS stable; finite separation, not asymptotic |
| n=6 (2,1,1,1,1): α=45, θ=45.000308, θ'≈45 | verified (Track-W calibration) |
| n=7 types λ; α for (3,1,1,1,1) | λ verified CLARABEL+SCS; α=63 exact; (2,2,1,1,1) α not closed (67..105); n=7 θ not computed (wrap budget) |
| `F_{θ'}` candidate | live finite-level; G27 fails ≤7; P1–P4 and asymptotic gap open |
| `F_pin` | valid upper/pin/monotone; P2 fails; W32.3 excludes as C7 engine |
| new spectral point with `f(C7)<θ(C7)` | **none produced** |
