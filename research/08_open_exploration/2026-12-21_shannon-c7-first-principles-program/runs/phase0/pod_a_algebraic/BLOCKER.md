# BLOCKER.md — Pod A: the single missing lemma (and exact falsifiers)

No member of Pod A produced an admissible all-n upper-bound invariant with a
rigorous value strictly below `θ(C7)=3.3176672073940954`, and none produced a
falsifier of the strict branch either. This file states the one sharp missing
lemma for the lead object and the exact missing lemma/falsifier for each worker
object.

## Primary missing lemma — box-secant strong-product power law

**Missing Lemma (MSL / box-secant power law).** For `r_+(G) = min{rank X : X⪰0,
X_ii>0, X_ij<0 on non-edges}` there exist a constant
`c < θ(C7) = 3.3176672073940954` and infinitely many `n` with
```
1 + r_+(C7^{⊠n}) ≤ c^n .
```
Equivalently `Θ_box(C7) := liminf_{n→∞} (1+r_+(C7^{⊠n}))^{1/n} < θ(C7)`.
The sharp numerical target is `c = √11`:
```
r_+(C7^{⊠2k}) ≤ 11^k − 1   for all (or infinitely many) k .
```
If MSL holds, then `Θ(C7) ≤ Θ_box(C7) ≤ c < θ(C7)` (proved in OBJECT.md L1.4),
which proves the strict branch. Its **falsifier** is
`liminf_n (1+r_+(C7^{⊠n}))^{1/n} ≥ θ(C7)` (for instance a matching lower bound
on `r_+` or a product inequality showing no constant `c<θ` can work).

**Why exactly MSL is missing (all-`n` evidence and dead ends).**
- `n=1`: `r_+(C7)=2` exactly (regular heptagon Gram; rank 1 impossible because
  the non-edge graph contains triangle `0-2-4`), so `1+r_+=3`.
- `n=2`: `α(C7²)=10` exact ⇒ `r_+≥9`; the verified rank-10 PSD witness gives
  `r_+≤10`. Hence `r_+∈{9,10}` and `Φ_box(C7²)^{1/2} ≤ √11=3.3166247904 < θ`.
- `n=3`: `α(C7³)=33` (prior exact) ⇒ `r_+≥32`; the prior rank-41 block witness
  gives `1+r_+≤42`, so `Φ_box(C7³)^{1/3}≤3.4760>θ`. The finite data
  `3, 3.31662, 3.4760` increase; there is **no** indication the all-n limit
  stays below θ, and no submultiplicative closure exists.
- The naive Kronecker product `X⊗Y` puts `(−)(−)>0` on pairs that are
  non-edges in both coordinates (proved failure).
- Rank budget: `C7²` needs rank ≥9, but tensor rank 4, affine-sum kernel
  `x+y−c` rank ≤5, and Schur-homogenized lift rank 8 are all impossible (w1).
- No nonnegative-coefficient bivariate polynomial entrywise lift can turn the
  negative-obtuse pattern into a strong-product strict Gram matrix (w1, proved).
- The canonical rank-3 augmented-feature PSD contraction ansatz is infeasible
  for `C7²`: SDP optimum `m* = −(1−cos(π/7))/2 = −0.0495155660 < 0`, verified
  dual certificate; `C5²` is feasible in the same ansatz (m*=0.25) (w1).
- The semiring operator-norm closure `Φ_op(G)=sup_H Φ_box(G⊠H)/Φ_box(H)` is
  submultiplicative but overkills: `Φ_op(C7)≥10/3>θ` (and `Φ_op(C5)≥7/3>√5`).
- `R(G)=limsup_n Φ_box(G^n)^{1/n}` is sound and `R(C7)≥√10=3.1623<θ`, but has
  no proved submultiplicativity or all-n upper bound.

**Equivalently**, MSL asks for a tensor-compatible strictification of
negative-obtuse Gram matrices: PSD `X_n` fitting `C7^{⊠n}` with
`limsup_n (1+rank X_n)^{1/n} < θ(C7)`, or a constant-factor product inequality
`Φ_box(X⊠Y) ≤ C Φ_box(X) Φ_box(Y)` plus an all-n upper bound. The `+1` in
`1+r_+` and the sign product `(−)(−)>0` are the exact places all current
closures die.

## Sharp blocker / falsifier per worker object

| object | the single missing lemma or falsifier |
|---|---|
| `r_+` / `Φ_box` / `Θ_box` (L1, w1) | MSL above (or its falsifier). |
| `Φ_op` (w1) | No missing law; **closed negative result**: overkills `C7` by `10/3>θ`. |
| `R=limsup Φ_box(G^n)^{1/n}` (w1) | Missing a constant-factor product inequality for `Φ_box` + an all-n bound `R(C7)<θ`; falsifier `R(C7)≥θ`. |
| association-scheme / Delsarte LP (w2) | **Proved collapse**: every compatible scheme LP `≥θ'(C7^n)≥θ(C7)^n`; no missing lemma, closed. |
| semisimple inner-rank `H_A` (w2) | **Proved collapse**: `H_A≥H_f^C(C7)=7/2>θ` for semisimple `A`; group algebras `≥minrank_C(C7)=4`. To escape one needs a non-semisimple/derived/non-conic rank notion with normalized inner rank `<7/2` on `C7` (impossible for semisimple algebras). |
| cyclotomic profile `K_n` (w2) | Prove `lim_n K_n^{1/n}<θ` (only `K_2=10` numerically; `K_n` not known multiplicative; `K_2` MILP float, exact certificate pending), or independence-specific Fourier-support bound `|\mathrm{supp}\,\hat 1_I|\ge c^n` with `c>7/\theta=2.109916` ⇒ `Θ≤7/c<θ`. |
| Q-valuation translate rank `τ_d` (w3) | **Proved all-d floor**: `τ_d=(q−2)^d`, so `C7` value `5>θ`; nothing missing, closed as a barrier (falsifier would be a feasible `P` with rank `<5^d`). |
| fractional covers `θ_f`, `κ` (w3/w5) | `θ_f(C7)=7/2>θ` (3.5 wall); `κ≡α` proved and not submultiplicative (`9<10`). Closed. |
| Gowers/analytic-rank screen (w3) | `U²` equals Delsarte/θ; missing a genuinely higher-order independence constraint (no small-norm law at `k≥3`). |
| tropical rank (w3) | Integer values `≥5` (C7), `≥3` (C5); far above θ; missing an all-n submultiplicativity proof and any reason to dip below θ. |
| Schatten-p `F_p`, `G_p`, `H_p` (w4) | Decide `inf_{0<p<1} F_p(C7)<θ` or `inf_{0<p<1} G_p(C7)<θ`. Sufficient closing lemmas: Schatten–minrank dominance `F_p(G)≥minrank(G)` for all `p>0` (⇒ `F_p(C7)≥4>θ`, numerically no counterexample on 10 small graphs), or `G_p≥H_f` (⇒ `≥7/2`), or exhibit a `d`-representation with `Σσ_i(M)^p < d·θ`. Current rigorous window `G_p(C7)∈[3.25884075, 3.5·2^p]` for each `p`; numeric `F_p(C7)≈5.6–6.2`, `G_p(C7)≈3.55–4.95` for `p∈[0.02,0.75]`. |
| anisotropic orthogonal rank / noncommutative rank / stable & effective rank (w4) | **Collapsed/refuted**: anisotropic Gram minrank `≥minrank` pointwise ⇒ asymptotic closure `≥H_a(C7)≥H_f(C7)=7/2>θ` (the single-level `ξ(C7²)≥12` is only an upper datum for the closure); noncommutative rank `≥generic rank`; stable/effective rank fail normalization (`srank≈1<3` on an explicit `C7` fitting matrix). |
| fractional clique cover / Körner / Marton / Shearer FI-4 (w5) | `θ_f(C7)=3.5>θ`; Marton `max λ=log θ`; FI-4 at best `Θ≤θ`. Missing a **code-aware Shearer defect charge** `D_Sh−S≥0` with strict gap beyond θ, or a nonlinear tensorizing entropy inequality strictly stronger than the theta-body ceiling. |
| Shearerized cover N1, hard-core partition N2 (w5) | N1 collapses to `θ_f`; N2 refuted (supermultiplicative; `C5²` `λ²` coefficient `200>35`). |

## What is *not* a blocker (settled negative facts)

- Any **integer-valued** invariant is dead for the strict branch (Lemma A:
  `F(C7)≥4>θ`).
- All conic/rank/tensor closures tested in the prior record (Lovász θ, Schrijver
  θ′ and entrywise sign variants, fractional Haemers `7/2`, minrank `4`,
  Delsarte LP, Q-valuation `5^d`, fractional clique cover `3.5`, quantum
  functionals, slice/partition rank) are `≥θ` or finite-level only; nothing in
  Pod A overturns that map.
