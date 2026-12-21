# OBJECT.md — Pod A: nonconic algebraic/combinatorial invariants for Θ(C₇)

**Pod:** `pod_a_algebraic` (lead `c7-pod-a`; workers `c7-a-w1..w5`)
**Timeline:** tree-6be26c8968d658d3 · shared task-50
**Status:** Phase 0 definition-first report. No all-n proof of Θ(C₇) < θ(C₇) and no
all-n lower-bound construction is claimed.

## 0. Setting, normalizations, admissibility

For a finite simple graph `G=(V,E)` let `α(G)` be its independence number and
`G ⊠ H` its strong product: `(g,h) ~ (g',h')` iff in each coordinate the two
entries are equal or adjacent and the two vertices are not equal. Recall
`α(G⊠H) ≥ α(G)α(H)` and
`Θ(G) = lim_{n→∞} α(G^{⊠n})^{1/n} = sup_n α(G^{⊠n})^{1/n}`.

**Admissible multiplicative upper-bound invariant.** A map `F : finite graphs → ℝ_{≥1}`
is *admissible* if
- **(N) normalization:** `F(G) ≥ α(G)` for all `G` (equivalently `F(G) ≥ Θ(G)` is enough for capacity);
- **(M) monotonicity:** `G → H` homomorphism ⇒ `F(G) ≤ F(H)` (induced-subgraph monotonicity suffices for all our objects);
- **(S) strong-product submultiplicativity:** `F(G⊠H) ≤ F(G)F(H)` for all finite `G,H` (or `F(G^{⊠n}) ≤ F(G)^n` for all `n`).

Then `Θ(G) ≤ F(G)` for every `G`. A *capacity-closure* object `F` is allowed to be
defined directly through strong powers; then it only needs to satisfy
`F(G) ≥ Θ(G)` to be a valid upper bound, and (S) does not have to be established
separately. We label such objects `CAPACITY-CLOSURE` and never present them as
single-copy spectral points.

**Certified C₇ target corridor** (prior audited state):
`3.2588407547461085 ≤ Θ(C₇) ≤ θ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954`.
A strict-branch result needs an admissible object with `F(C₇) < 3.3176672073940954`.

**Calibration quartet used throughout Pod A**

| graph | exact facts | role |
|---|---|---|
| `C5` | `α=2`, `α(C5²)=5`, `α(C5³)=10`, `Θ(C5)=θ(C5)=√5=2.2360679775` | candidate must have `F(C5) ≥ √5`; over-killing C5 is an immediate refutation |
| `C5²` | `α=5`, `θ=5` | submultiplicativity gate: `F(C5²) ≥ 5`, and `F(C5)² ≥ 5` if (S) |
| `G27 = SRG(27,10,1,5)` (27 lines) | `α=6` (MILP exact here), `θ=9`, Haemers minrank `=7` (`rank(I−A)=7` over Q and over F₂) | positive control: a useful upper bound should give `6 ≤ F(G27) ≤ 7` (or at least not exceed 9) |
| `C7` | `α=3`, `α(C7²)=10` (MILP exact here), `α(C7³)=33` (independently proved exact in this pod by w5; lead MILP only incumbent 33), `θ=7cos(π/7)/(1+cos(π/7))` | target: `F(C7) ≥ 3.25884…`, want `< 3.317667…` |

**Lemma A (integrality obstruction — why a continuous object is unavoidable).**
If `F` is integer-valued and `F ≥ α`, then `F(C₇) ≥ α(C₇)=3`; the only values are
`3` (which is `< 3.25884… ≤ Θ(C₇)`, hence invalid as an all-n bound because
`α(C7²)^{1/2}=√10>3`) or `≥ 4 > θ(C₇)`. Similarly on `C5`, an integer `F ≥ α`
is either `2 < √5` (invalid) or `≥ 3 > √5`. Therefore **no integer-valued
algebraic invariant (minrank, rank, orthogonal rank, chromatic-type, …) can
produce a strict sub-θ value on C₇**; the strict branch requires a genuinely
fractional/irrational object. This is the single most important design filter
for the pod.

---

## 1. Lead object L1 — box-secant rank and box-secant capacity

### 1.1 Definition

For a finite graph `G=(V,E)`:
```
r_+(G) = min { rank X : X ∈ S_+^V,  X_ii > 0 ∀i,  X_ij < 0 ∀ i≠j with ij ∉ E(G) } ,
Φ_box(G) = 1 + r_+(G) .
```
Equivalently (after the positive diagonal scaling `D^{-1/2} X D^{-1/2}`) one may
impose `X_ii = 1`. This is the PSD sign-rank / box-secant rank of Track H
(`2026-12-19_psd-signrank-and-trackm-nondnn`); here it is embedded in a proposed
all-`n` closure and pushed through the new calibration below.

```
Θ_box(G) = liminf_{n→∞} (1 + r_+(G^{⊠n}))^{1/n}        (CAPACITY-CLOSURE)
```

The `liminf` is the candidate upper-bound object. (`limsup` and
`sup_n (1+r_+(G^{⊠n}))^{1/n}` are also valid upper bounds; `liminf` is the
strongest and the one comparable to `√11`.)

### 1.2 Laws and obstructions

- **L1.1 (normalization) `α(G) ≤ 1 + r_+(G)` — PROVED.** Let `S` be an
  independent set of size `m` and `X` a PSD matrix fitting `G`. The principal
  submatrix `X_SS` is PSD with positive diagonal and strictly negative
  off-diagonal. Write `D=diag(X_SS)`, `D^{-1/2}X_SSD^{-1/2}=I−B`, where `B` is
  symmetric nonnegative with zero diagonal and strictly positive off-diagonal
  entries (irreducible). PSD of `X_SS` means `λ_max(B) ≤ 1`. By
  Perron–Frobenius the eigenvalue `1` of the irreducible nonnegative `B` is
  simple if it is present; hence `nullity(I−B) ≤ 1` and `rank(X_SS) ≥ m−1`.
  Therefore `rank(X) ≥ rank(X_SS) ≥ m−1`, i.e. `m ≤ 1+rank(X)`.
  (Equivalently: a Gram matrix of vectors with all pairwise inner products
  strictly negative has rank ≥ m−1.)
- **L1.2 (monotonicity) — PROVED.** Induced subgraphs restrict the principal
  submatrix; signs on the remaining non-edges persist. Hence `r_+(H) ≤ r_+(G)`
  for every induced subgraph `H ⊆ G`, and `Φ_box`, `Θ_box` are induced-subgraph
  monotone.
- **L1.3 (failure of submultiplicativity) — PROVED.**
  `r_+(C5)=2` and `r_+(C7)=2` (exact: regular pentagon/heptagon Gram matrices;
  rank 1 is impossible because the non-edge graph contains an odd cycle —
  `C5` for `C5`, and the triangle `0-2-4` for `C7`). But
  `α(C7²)=10` gives `r_+(C7²) ≥ α(C7²)−1 = 9 > 2² = r_+(C7)²`, and even the
  shifted version fails: `1+r_+(C7²) ≥ 10 > 3² = (1+r_+(C7))²`.
  The naive Kronecker construction also fails for a structural reason: on a
  pair non-adjacent in both coordinates, `(X⊗Y)_{(u,u'),(v,v')} = X_uv Y_u'v' > 0`
  (product of two negatives), whereas the sign requirement is `<0`.
  Hence `Φ_box` is **not** an all-n invariant and cannot be used as `F(C7)`.
- **L1.4 (asymptotic closure is an upper bound) — PROVED.**
  `Θ_box(G) ≥ Θ(G)`. Indeed for every `n`,
  `α(G^{⊠n})^{1/n} ≤ (1+r_+(G^{⊠n}))^{1/n}` by L1.1; taking `liminf` and using
  `lim_n α(G^{⊠n})^{1/n} = Θ(G)` gives the claim. Consequently, if there is a
  constant `c` and an infinite set of `n` with
  `1+r_+(G^{⊠n}) ≤ c^n`, then `Θ(G) ≤ c` and `Θ_box(G) ≤ c`.
  *This is the precise all-n obligation of the object.*
- **L1.5 (candidate target) — CONDITIONAL / OPEN.** If
  `r_+(C7^{⊠2k}) ≤ 11^k − 1` for infinitely many `k`, then
  `Θ(C7) ≤ Θ_box(C7) ≤ √11 = 3.3166247903554 < θ(C7)`, which would prove the
  strict branch. No such power-law bound and no multiplicative product
  construction for sign matrices is known (the naive tensor product fails by
  L1.3).
- **L1.6 (finite-level data, NOT a Θ bound).** See `CALIBRATION.md` §1:
  `r_+(C7)=2`, `r_+(C7²) ∈ [9,10]` (verified rank-10 witness), so
  `Φ_box(C7²)^{1/2} ∈ [√10, √11] = [3.16227766, 3.31662479]`; the upper end is
  strictly below `θ(C7)=3.31766721` by `1.0424×10⁻³`. At `n=3`, `α(C7³)=33` exact (w5 independent proof), so `r_+≥32`; the
  prior (Track H / w1) rank-41 block witness gives `Φ_box(C7³)^{1/3} ≤ 42^{1/3} = 3.4760 > θ(C7)`.
  The sequence `3, 3.31662, 3.4760` is increasing; nothing suggests the
  all-n limit stays below `θ`. This finite beat is a laboratory datum only.

### 1.3 Metrics for evaluating box-secant candidates

1. **Exactness/gap:** for a claimed `F(C7) < θ`, require `F(C7) ≥ 3.2588407547461085`
   (corridor) and a certified proof/interval for `F(C7) < θ` with exact
   arithmetic where possible.
2. **C5 gate:** `F(C5) ≥ √5`; equality is expected for spectral-width objects,
   strict overshoot is measured.
3. **G27 gate:** `6 ≤ F(G27)`; a useful object should satisfy `F(G27) ≤ 7`
   (matching Haemers) and must certainly give `≤ 9`.
4. **All-n law:** whether (S) is proved, open, or has an explicit counterexample.
5. **Collapse status:** equals θ / Schrijver θ′ / fractional Haemers / integer
   minrank / other recorded closure.
6. **No finite-level claim as Θ.**

---

## 2. Supporting lead results (calibration map)

- **Sign-restricted theta collapse (numerical, CLARABEL).** Standard theta SDP
  (`max ⟨J,X⟩`, `Tr X=1`, `X_ij=0` on edges) with the extra constraint
  `X_ij ≥ 0` for all non-edges gives `2.2360679775` on C5, `3.3176672081` on C7
  and `9.0000000002` on G27 — the θ values to `~1e-9`; the opposite constraint
  `X_ij ≤ 0` collapses to `1.0000000000` (and is not a valid upper bound).
  Entrywise sign constraints inside the theta cone do not separate C7.
- **PSD min-rank `R_PSD` (integer, submultiplicative).**
  `R_PSD(G)=min{rank X: X ⪰ 0, X_ii>0, X_ij=0 for every non-edge ij}`.
  Proved: `α(G) ≤ R_PSD(G)` (an independent-set principal submatrix is diagonal
  positive) and `R_PSD(G⊠H) ≤ R_PSD(G)R_PSD(H)` (the Kronecker product is zero
  on every non-edge of the strong product because at least one coordinate is a
  non-edge). Numerical calibration: `R_PSD(C5)=3` (rank 2 infeasible,
  residual 0.309; rank 3 feasible to 7e-10), `R_PSD(C7)=4` (rank 3 best
  residual 0.2525; rank 4 feasible to 1.5e-8). Both integers exceed θ; this is
  the rank analogue of Lemma A. Its optimal value is not θ and no sub-θ
  fractional closure of this exact pattern is claimed here.

---

## 3. Worker-object portfolio (definitions and law status)

All worker directories are under `agents/<member>/` and contain `README.md`,
`submission.json`, `scripts/`, `outputs/`. The authoritative per-object
definitions are in those READMEs; the table records the primary object and the
status of its laws.

| member | primary objects (definition in member README) | normalization / monotonicity | submultiplicativity or collapse | calibration | verdict |
|---|---|---|---|---|---|
| `c7-a-w1` | PSD sign-rank `r_+`, `Φ_box`; `Φ_op(G)=sup_H Φ_box(G⊠H)/Φ_box(H)`; `R(G)=limsup_n Φ_box(G^n)^{1/n}`; nonnegative Schur-polynomial lifts; PSD contraction lift on rank-3 tensor features | `α≤1+r_+` proved; `Φ_op≥α` via empty graphs; `R≥Θ` proved; induced-subgraph monotone | `Φ_box` FAILS at C7²: `Φ_box(C7)^2=9<10≤Φ_box(C7²)`. `Φ_op` PROVED submultiplicative but overkills C7 (`≥10/3>θ`) and C5 (`≥7/3>√5`). `R` closed under the capacity definition; its submultiplicativity/all-n bound OPEN. Schur-polynomial lift no-go proved. PSD contraction ansatz falsified for C7² (`m*=−(1−cos(π/7))/2<0`, dual certificate) while C5² feasible m*=0.25. | `r_+(C5)=r_+(C7)=2`, `Φ_box=3`; `Φ_box(C5²)=7`; `10≤Φ_box(C7²)≤11`; G27 numerical `r_+=8` (`Φ_box≤9`) | no all-n sub-θ bound; exact obstruction of PSD sign-rank route |
| `c7-a-w2` | association-scheme / coherent-configuration Delsarte LP `LP_C(n)`; semisimple-algebra inner-rank `H_A(G)` ("noncommutative Haemers"); cyclotomic totally-positive algebraic-integer Fourier profile `K_n`; full-support lemma | `LP_C(n)≥α(C7^n)`; `α≤H_A`; `α(C7^n)≤K_n≤θ^n`; `H_A` induced-subgraph monotone; full-support lemma PROVED (`hat 1_I(y)=0`, `y≠0` ⇒ `7\mid|I|`) | Scheme LP COLLAPSE: `LP_C(n)≥LP_disc(n)=θ'(C7^n)≥θ(C7)^n`; `LP_disc(n)=θ^n` numerically n=1..8 (max abs diff 2.4e-10). Inner-rank COLLAPSE: for semisimple `A`, `H_A=max_i h_{d_i}≥H_f^C(C7)=7/2>θ`; group algebras `≥minrank_C(C7)=4`. `K_n` finite-level only, no multiplicativity claimed. | `LP_disc(1)=θ`, `LP_disc(2)=θ²=11.0069156990`; `H_f(C5)=5/2`, `H_f(C7)=7/2`; F₂ minrank C5=3, C7=4; G27 rank 7, θ=9; `K_1=3`, `K_2=10` (M=11,12 MILP-infeasible, float caveat); `Λ_n=floor(θ^n)` n≤6 | exact collapses to θ and to `7/2`; finite-level arithmetic object; no sub-θ |
| `c7-a-w3` | Q-valuation translate-rank `τ_d` with rational weights (`in_w` initial forms); conflict-hypergraph fractional clique cover `θ_f`; α-weighted cover `κ`; Gowers/analytic-rank screen; tropical rank | `τ` all-d normalization `α(C7^d)≤τ_d`; `θ_f≥α`; `κ=α` | Q-valuation floor PROVED for all `d` and all rational `w`: `τ_w(P)≥(q−2)^d`, attained by product polynomial ⇒ `τ_d=(q−2)^d`, submultiplicative rate; C7 value `5>θ`, C5 value `3>√5`. `θ_f=(q/2)^d`: 2.5, 3.5, 9. `κ≡α` proved and NOT submultiplicative (`9<10`). `U²`=Delsarte=θ; higher `U^k` no small-norm law; tropical rank integer ≥5 (C7), ≥3 (C5). | C5/C7/C5²/C7²/G27 exact values in member README; `α`-cover collapse; Gowers/tropical screens | valid all-n bounds all above θ; no sub-θ invariant; `5^d` Q-valuation barrier sharpened |
| `c7-a-w4` | Schatten-p fitting `F_p(G)=inf_M Σσ_i(M)^p` (`M_ii=1`, nonedge zeros); fractional block `G_p`; Hermitian spectral `H_p`; asymptotic minrank `H_a`; anisotropic orthogonal rank; noncommutative rank; stable/effective rank | `α≤F_p` (log-majorization) proved, induced-subgraph monotone; same for `G_p`, `H_p`; `H_a≥H_f`; anisotropic orthogonal rank `≥minrank`; noncommutative rank `≥generic rank` | `F_p`, `G_p`, `H_p` PROVED submultiplicative under ⊠; exact collapses `F_p=n`, `G_p=n` for `p≥1`; `F_p→minrank_C` and `G_p→H_f` as `p→0+`; `H_a∈[7/2,4]`; stable/effective rank fail normalization (explicit C7 witness `srank≈1<3`); simultaneous/field-adaptive minrank collapses | C5 gate passes; `F_p(C7)` numeric upper bounds `5.57–6.16` (p∈[0.1,0.75]); explicit 2×2 fractional witness `H_f(C7)≤7/2`; G27 p→0 limit 7<9 | new multiplicative nonconvex rank families but values far above θ; exact collapses/refutations; no sub-θ |
| `c7-a-w5` | fractional clique cover `θ_f`; fractional chromatic `χ_f`; Körner entropy / Marton λ; Shearer block-Marton FI-4; Shearerized clique-cover closure N1; hard-core partition function N2; independent calibration | `θ_f≥α`, submultiplicative; `χ_f` fails `F≥α` (C7 7/3<3) so not an upper bound; Marton `max_P λ=log θ`; N2 supermultiplicative (C5² coefficient 200>35) so not an upper bound | `θ_f(G)=|V|/ω(G)=3.5` on C7 (the 3.5 wall); N1 collapses to `θ_f`; Shearer FI-4 at best `Θ≤θ`; entropy route ends at θ/θ_f | independent receipts: `α(C5)=2, α(C5²)=5, α(C7)=3, α(C7²)=10, α(C7³)=33` exact (incl. exhaustive C7³ upper proof), `α(G27)=6`; `θ_f=2.5,3.5,9`; `χ_f=2.5,7/3,9/2`; `θ` SDP matches closed forms to ≤1e-11 (G27 9.2e-12); minrank(G27)=7 exact rational; sibling rechecks w1..w4 all PASS | no combinatorial/entropy improvement; clean collapse to `θ_f=3.5` or `θ` |

---

## 4. What counts as the single missing object

The pod did not produce an admissible all-n upper-bound invariant with
`F(C7) < θ(C7)`. The two sharpest open obligations are:
1. **Box-secant power law** (L1.5): `r_+(C7^{⊠2k}) ≤ 11^k − 1` for infinitely
   many `k`, or an equivalent closed formula for `Θ_box(C7)`.
2. Representative worker obligations are listed in `BLOCKER.md` and `LEDGER.md`.
