# c7-l-w3 — Phase 1: weighted theta, flat representation, equality architecture and no-go classes for VBP/L*

Worker: `c7-l-w3` (Pod L, lower/equality architecture), task `task-56`.
Scope: structural analysis and impossibility/no-go for θ-tight block systems
(VBP/L*) using the exact theta dual `M*`/`M_n`, the orthonormal representation,
weighted-theta theory, the defect identity (★), and noninteger weights.
No value of `Θ(C7)` is claimed. Everything below is labelled proved /
computer-assisted / conjecture.

Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.
Reproduce each script from this member dir with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

---

## 0. Summary of new results (Phase 1)

1. **Weighted-theta ceiling for every block system.** From the exact dual
   `M*` one gets a flat orthonormal representation of `C7^m` (Gram matrix
   `G_m = (G_1)^{⊗m}`, `G_1 = I + (y/θ)A = (M*+J)/θ`, rank `5^m`) with unit
   handle `c` and `c·u_x=θ^{-m/2}` for all `x`. For every block system
   `A=(A_1,…,A_s)` of width `m` with weights `w_a=|A_a|`, the vectors
   `v_a=(1/√w_a) Σ_{x∈A_a} u_x` are an orthonormal representation of the
   simple conflict graph `G_A` and satisfy `c·v_a=√(w_a/θ^m)`. Hence
   ```
   θ_w(G_A) ≤ θ^m  for every block system A,
   R_m(A) ≤ θ_w(G_A)^{1/m} ≤ θ.
   ```
   (Theorem B below.)
2. **Exact equality architecture / umbrella identity.** For every independent
   `W` in `G_A^{⊠N}`,
   ```
   1 − |C_W(A)|/θ^{mN} = || C^{⊗N} − proj_{span{V_w: w∈W}} C^{⊗N} ||^2 ,
   ```
   where `V_w=v_{w_1}⊗…⊗v_{w_N}`, `C=c^{⊗N}`. Thus `R_m(A)=θ` is equivalent
   to the tensor handle being asymptotically captured by independent-set
   tensor vectors, plus `θ_w(G_A)=θ^m`. (Theorem D.)
3. **Proved no-go classes.** No θ-tight block system (in either the
   weighted-theta sense `θ_w=θ^m` or the capacity sense `R_m=θ`) can have
   - `s ≤ 4` versions, or more generally
   - a **perfect** simple conflict graph `G_A` (this includes bipartite,
     chordal, comparability/co-comparability, disjoint unions of cliques,
     and all graphs on ≤4 vertices).
   Reason: for perfect `G_A`, `θ_w(G_A)=α_w(G_A)` (proved via weighted
   fractional clique cover), and `α_w(G_A)` is the size of an independent set
   of `C7^m`, hence `α_w≤α_m≤floor(θ^m)<θ^m`. (Theorem C.)
4. **Refutation of two proposed no-go classes.** The class
   `{all versions have size ≤ α_m/2}` contains, for every `m`, the universal
   singleton block system `A_a={a}` (`a∈Z7^m`, `w_a=1≤α_m/2`), for which
   `θ_w=θ^m` and `R_m(A)=Θ(C7)`. Proving this class has no θ-tight system
   would be proving `Θ(C7)<θ`. Likewise any unconditional exclusion of all
   finite `m` is impossible: the `m=1` singleton system is θ-tight iff
   `Θ(C7)=θ`. Therefore no uniform `m`-bound from `α/θ,β/θ` can exist without
   settling the strict branch. (Proposition E; finite `m=1` check below.)
5. **Exhaustive width-1 weighted-theta screen (computer-assisted).** All
   `1317` families of disjoint independent subsets of `C7` reduce to `72`
   isomorphism types of `(G_A,w)`. The maximum `θ_w` equals `θ` (within SDP
   tolerance `4e-5`) and is attained uniquely by the universal 7-singleton
   system (`G_A=C7`); all other 71 types have `θ_w≤3.23608<θ`. Among the 68
   perfect types `θ_w=α_w≤3` exactly (consistent with Theorem C).
6. **Direction (2) is a tautology at the block level.** Applying the defect
   identity (★) to a product code `C_W(A)`, with the block factorization of
   `hat 1_{C_W(A)}`, gives
   ```
   D(C_W(A)) = θ^{mN}|S| − |S|^2  identically for every independent W.
   ```
   The only non-tautological ingredient is the umbrella inequality
   `|S|≤θ^{mN}`. There is no lower bound on `φ_{mN}(C_W(A))` in terms of
   single-version defects from (★) alone; cross-row terms in the unweighted
   Fourier energy have no sign. We give the exact block matrices `K,C,E` and
   a verified instance in dimension `mN=4`. (Section 4.)
7. **Noninteger weights.** Weighted theta is homogeneous, monotone and
   multiplicatively subadditive on strong products; any orthonormal
   representation/handle is a dual potential. For every real `λ≥0`,
   ```
   θ_λ(G_A) ≤ θ^m · max_a (λ_a/w_a).
   ```
   Fractional weights do not create new tight systems: scaling `λ=cw` gives
   `θ_{cw}=cθ_w` trivially; under the meaningful normalization `λ≤w`, the
   bound is strictly `<θ^m` whenever `max_a λ_a/w_a<1`. (Proposition G,
   numerical examples.)

---

## 1. Weighted-theta calculus (definitions/proved facts)

For a finite simple graph `G` and weights `λ_a≥0`, define
```
θ_λ(G) = inf over orthonormal representations (u_a) of G
         (u_a unit, u_a·u_b=0 for distinct NON-adjacent a,b)
         and unit handles c
         of max_a λ_a/(c·u_a)^2.
```
Elementary facts:
* **Weighted independence bound.** For any independent `S` in `G`,
  `Σ_{a∈S}λ_a ≤ θ_λ(G)` (since `{u_a:a∈S}` are pairwise orthogonal and
  `Σ_{a∈S}(c·u_a)^2≤||c||^2=1`).
* **Weighted Shannon capacity.** With
  `R(G,λ)=sup_N (max_{W indep. in G^{⊠N}} Σ_{w∈W}∏_j λ_{w_j})^{1/N}`,
  tensor representations `U_w=⊗u_{w_j}`, `C=⊗c` give
  `R(G,λ)≤θ_λ(G)` and `θ_{λ⊗μ}(G⊠H)≤θ_λ(G)θ_μ(H)`.
* **Dual potentials.** Any explicit orthonormal representation `(u_a)` and
  handle `c` (with `c·u_a≠0`) proves `θ_λ(G)≤max_a λ_a/(c·u_a)^2`.
  Another valid potential is a fractional clique cover: nonnegative `β_C`
  indexed by cliques with `Σ_{C∋a}β_C≥λ_a` gives `θ_λ(G)≤Σ_Cβ_C`
  (construction: `u_a=(Σ_{C∋a}β_C)^{-1/2}Σ_{C∋a}√β_C e_C`,
  `c=Σ_C√(β_C/Y)e_C`, `Y=Σβ_C`; non-adjacent vertices have disjoint clique
  supports, hence orthogonal).
* **Perfect graphs.** If `G` is perfect, the fractional clique-cover LP
  equals `α_λ(G)` by LP duality of the stable-set/clique polytope; combined
  with the clique-cover potential and `α_λ≤θ_λ` this proves
  `θ_λ(G)=α_λ(G)` for every nonnegative weight `λ`.
* **Computational SDP (used only for numerical checks).** `t` is feasible for
  `θ_λ(G)≤t` iff there are a PSD Gram matrix `G_ab=u_a·u_b` (diag1, zeros on
  non-adjacent distinct pairs) and `z_a=c·u_a` with
  `[[G,z],[z^T,1]]⪰0` and `z_a≥√(λ_a/t)`. Bisection on `t` uses CLARABEL
  (`scripts/wtheta_lib.py`).

---

## 2. Flat orthonormal representation of `C7^m` (proved, exact from `M*`)

Let `y=(7−θ)/2=1.8411663963…`. From Phase 0, `M*=θI−J+yA(C7)` and
`X* 1=(θ/7)1`. Define
```
G_1 = I + (y/θ) A(C7) = (M* + J)/θ.
```
Properties (exact `Q(θ)` arithmetic in `theta_exact.py` / numerically in
`flat_rep_umbrella.py`):
* `(G_1)_{xx}=1`; `(G_1)_{xz}=y/θ=(7−θ)/(2θ)=0.5549581321…` for adjacent
  `x~z`; `(G_1)_{xz}=0` for non-adjacent distinct pairs.
* Eigenvalues of `G_1`: `7/θ=2.109916…` (mode 0, mult 1),
  `α/θ=1.692021…` (modes ±1, mult 2), `β/θ=0.753020…` (modes ±2, mult 2),
  `0` (modes ±3, mult 2). Hence `G_1⪰0`, `rank G_1=5`.
* Tensoring: `G_m=G_1^{⊗m}` is PSD of rank `5^m`, with
  `(G_m)_{xz}=(y/θ)^{d_H(x,z)}` if `x~z` (coordinatewise related) and 0
  otherwise; in particular positive on all related pairs.
* Choose `U` (7×5) with `U U^T=G_1`, rows `u_x` unit. Because
  `1^T G_1^+ 1 = 7·(θ/7)=θ`, the vector `z=θ^{-1/2}1` satisfies
  `z^T G_1^+ z=1`; hence the minimum-norm solution `c` of `U^T c=z` has
  `||c||=1` and `c·u_x=1/√θ` for all `x`. For `m`, set
  `U_x=u_{x_1}⊗…⊗u_{x_m}` and `C=c^{⊗m}`: `C·U_x=θ^{-m/2}`;
  `U_x⊥U_z` whenever `x,z` are distinct and not related.
* Numerical verification: `rank=5`, `||c||=1`, `c·U_min/max=0.5490142158…`
  (`1/√θ`), non-related Gram entries `<1e-15`; for `m=2`,
  `C_2·U_x=0.3014166092…=1/θ`, dim 36.

---

## 3. Weighted-theta ceiling and equality/no-go for block systems

Let `A=(A_1,…,A_s)` be a block system of width `m`: pairwise disjoint
nonempty independent sets in `C7^m`, weights `w_a=|A_a|`. Let `G_A` be the
**simple** conflict graph on `[s]`: distinct `a,b` are adjacent iff
`A_a ⊥̸ A_b` (not separated). (The looped graph `H_A` has the same underlying
simple graph; theta uses the simple graph with loops ignored.) `R_m(A)=
R(G_A,w)^{1/m}`.

**Theorem B (flat-representation ceiling).** For every block system `A`,
```
θ_w(G_A) ≤ θ^m,   hence R_m(A) ≤ θ_w(G_A)^{1/m} ≤ θ.
```
*Proof.* For each version set `v_a=w_a^{-1/2}Σ_{x∈A_a}U_x`.
- `||v_a||^2=w_a^{-1}Σ_{x,z∈A_a}U_x·U_z=1`, because distinct elements of
  the independent set `A_a` are non-related → orthogonal, diagonal 1.
- If `a,b` are separated, every `x∈A_a,z∈A_b` is non-related → `U_x⊥U_z`,
  so `v_a·v_b=0`. Thus `(v_a)` is an orthonormal representation of `G_A`.
- For the handle `C` of `C7^m`, `C·v_a=w_a^{-1/2}Σ_{x∈A_a}θ^{-m/2}=
  √(w_a/θ^m)`. Hence `w_a/(C·v_a)^2=θ^m` for every `a`, so the definition
  of `θ_w` gives `θ_w(G_A)≤θ^m`. ∎

Also for any real `λ∈R_+^s`,
```
θ_λ(G_A) ≤ θ^m · max_a (λ_a/w_a).                           (λ-bound)
```
(same representation).

**Theorem C (perfect-graph no-go).** If `G_A` is perfect (in particular if
`s≤4`, or `G_A` is bipartite, chordal, a disjoint union of cliques,
comparability or co-comparability), then
```
θ_w(G_A)=α_w(G_A)=max{Σ_{a∈I}w_a : I independent in G_A}≤α_m<θ^m,
and R_m(A)≤α_m^{1/m}<θ.
```
So no perfect-conflict block system is θ-tight. ∎
*Proof of `θ_w=α_w` for perfect graphs* is in §1 (fractional clique cover
duality). `α_w(G_A)` is the maximum size of a union of pairwise separated
versions, which is an independent set of `C7^m`, hence `≤α_m≤floor(θ^m)<θ^m`.

**Corollary (s≤2, s≤4).** All graphs on at most four vertices are perfect,
so every block system with `s≤4` is excluded. For `s=1,2` this can also be
seen directly (`s=2`: edgeless → `θ_w=w_1+w_2≤α_m`; one edge → `θ_w=max
(w_1,w_2)≤α_m`).

**Proposition E (which proposed classes cannot be excluded).**
1. The class `{all versions have size ≤α_m/2}` contains the universal
   singleton block system `A_a={a}` (`a∈Z7^m`), with `w_a=1`, conflict graph
   `G_A=C7^m`, `θ_w=θ^m` and `R_m(A)=Θ(C7)` (since
   `R(G_A,1)=sup_N α(C7^{mN})^{1/N}=Θ(C7)^m`). Hence a no-go for this class
   would prove `Θ(C7)<θ`.
2. Any class containing the singleton systems contains a θ-tight system iff
   `Θ(C7)=θ`; in particular an unconditional exclusion of all finite `m`
   from the spectral gap `α/θ, β/θ` is impossible (it would solve the strict
   branch).
What *is* proved is only conditional on `Θ<θ`: `θ_w` can never exceed `θ^m`,
and equality `θ_w=θ^m` is necessary for `R_m=θ`, never sufficient (the
universal singleton system always has `θ_w=θ^m` for the trivial reason
`θ(C7^m)=θ^m`).

**Exact equality conditions for capacity-tight systems.**
If `R_m(A)=θ`, then:
(a) `θ_w(G_A)=θ^m` and `R(G_A,w)=θ^m`;
(b) the canonical representation `(v_a,C)` is an optimal orthonormal
representation of `(G_A,w)`;
(c) `G_A` is non-perfect (Theorem C);
(d) for extremal independent `W_N` the umbrella identity of Theorem D holds
with defect `→0`;
(e) the separation-pair matrix `E` defined in §4 is PSD with
`diag(E)=w`, `rank E≤5^m`, and `E_{ab}=0` iff `a,b` are distinct separated
versions.

**Finite width-1 screen (computer-assisted; `m1_theta_check.py`,
`m1_perfect_check.py`, outputs).** Enumeration of all `1317` disjoint-version
families of `C7` (28 nonempty independent subsets) yields `72` isomorphism
types. SDP bisection (`tol≈4e-5`) gives:
* `max θ_w = 3.317703` at the unique type `s=7`, weights `(1^7)`, conflict
  graph `C7` (expected exact `θ=3.317667`; value within tolerance);
* second largest `θ_w=3.23608` (type `s=6`, weights `(1^5,2)`), all other
  non-singleton types `<θ`;
* 68 types are perfect and satisfy `θ_w=α_w` (`max α_w=3`); the 4 non-perfect
  types are the singleton `C7`, two types containing an induced `C5`, and one
  with an induced `C5`/odd hole.
At `m=1`, the only possible width-1 θ-tight system (at the `θ_w` level) is
the universal singleton system itself. This does not decide `R_1`.

---

## 4. Direction (2): defect identity on product codes is a tautology at block level

Let `S=C_W(A)` with `W` independent in `G_A^{⊠N}`, so `|S|=Σ_{w∈W}∏_j w_{w_j}`.
Let `m` be the block width. Define `\tilde μ_m(k)=∏_{i=1}^m w(k_i)` for all
`k∈(Z7)^m` (so `\tilde μ_m(0)=7^m`, and `\tilde μ_m(k)=\hat μ_m(k)` for
`k≠0`; `\tilde μ_m=\hat μ_m+7^mδ_{k,0}`). For the block system define
```
C_{ab} = 1_{A_a}^T Y_m 1_{A_b} = Σ_{x∈A_a,z∈A_b} g(z−x),
K_{ab} = Σ_{k∈(Z7)^m} \tilde μ_m(k) \hat 1_{A_a}(k) \overline{\hat 1_{A_b}(k)}
       = 7^m ( θ^m w_a δ_{ab} + C_{ab} ) ,
E_{ab} = w_a δ_{ab} + C_{ab}/θ^m = K_{ab}/(7^m θ^m).
```
`C_{aa}=0`; for `a≠b`, `C_{ab}>0` iff `A_a,A_b` conflict and `C_{ab}=0` iff
they are separated. `K` is a Gram matrix for the nonnegative measure
`\tilde μ_m` on the frequency set `B_0^m` (`5^m` frequencies), hence
`K⪰0`, `E⪰0`, `rank E≤5^m`.

**Theorem F (block-level defect tautology; proved).** For every independent
`W` in `G_A^{⊠N}`,
```
(1/7^{mN}) Σ_{a∈B_0^{mN}\{0}} \hat μ_{mN}(a) |\hat 1_{C_W(A)}(a)|^2
    = |S|(θ^{mN}−|S|) = θ^{mN}|S|−|S|^2.
```
The Fourier factorization `\hat 1_{C_W(A)}(a_1,…,a_N)=Σ_{w∈W}∏_j
\hat 1_{A_{w_j}}(a_j)` and `K_{ab}=0` for separated pairs give the identity
without using any bound on `|S|`. ∎

Consequences:
* The defect identity for product codes imposes **no constraint** beyond
  `|S|≤θ^{mN}`; there is **no positive lower bound** on `φ_{mN}(C_W(A))`
  following from single-version defects: cross-row terms in the unweighted
  band energy can cancel, while the weighted defect identity is identically
  saturated.
* The only non-tautological input is the umbrella bound/identity (Theorem D):
  `|S|≤θ^{mN}` with equality defect `||C^{⊗N}−proj C^{⊗N}||^2`. Proving
  `Θ<θ` requires a new uniform lower bound on that distance (or the
  equivalent Fourier/Booleanity defect); no quantitative recursion follows
  from (★) alone.
* In the language of weights, the block system's own "defect" is already
  encoded in the PSD matrix `E=D_w+C/θ^m` and the canonical representation;
  its exact dual is the flat representation, not a scalar recursion.

**Verified instance (`product_defect_check.py`).** Width `m=2` in `C7^2`,
versions `A_0={0}×{0,2,4}`, `A_1={2}×{0,2,4}`, `A_2={4}×{0,2,4}`,
`A_3={1}×{0,2,4}` (all size 3; simple conflict graph edges `0-3,1-3`,
a perfect graph). Computed:
`M_2` min eig `≈0`, `C` positive exactly on conflicts, `K_vs_direct_DFT`
error `6.8e-13`, `E` eig `[0.6455,3,3,5.3545]` (PSD), `rank 4≤25`,
exact zeros on separated pairs. The maximum-weight independent `W={0,1,2}^2`
(9 rows) gives `S=C_W(A)` a code in `C7^4` of size `81`; defect identity
weighted sum `3252.327649628631`, RHS `3252.327649628648` (error `1.7e-11`);
`φ_4(S)=0.0389037` inside bounds `[0.020853,1.030745]`.

---

## 5. Direction (3): noninteger / fractional weights

Theorem G collects the weighted-theta facts (proved in §1):
1. `θ_{cλ}=cθ_λ` (`c>0`); `λ≤μ ⇒ θ_λ≤θ_μ`; `θ_{λ⊗μ}(G⊠H)≤θ_λ(G)θ_μ(H)`;
   `R(G,λ)≤θ_λ(G)`.
2. `λ`-bound: `θ_λ(G_A)≤θ^m max_a(λ_a/w_a)` for the actual block sizes `w`.
3. Any orthonormal representation `(u_a,c)` gives the dual potential
   `θ_λ(G_A)≤max_a λ_a/(c·u_a)^2`; clique-cover potentials give
   `θ_λ≤Σ_Cβ_C` whenever `Σ_{C∋a}β_C≥λ_a`.

**Interpretation of fractional weights.** Let `λ` be arbitrary positive real
weights on the versions.
* `λ=cw` rescales trivially: `θ_{cw}=cθ_w`. Choosing `c=θ^m/θ_w≥1` always
  makes `θ_{cw}=θ^m`, but `c>1` weights overcount the actual code words
  (`λ_a>w_a`); it is not a valid test of the integer construction.
* For the meaningful normalized case `λ_a≤w_a`:
  - if `max_a λ_a/w_a<1`, then `θ_λ(G_A)≤θ^m max(λ/w)<θ^m`: strictly
    dominated fractional weights can never be θ-tight;
  - in particular a strict loss of any weight at a vertex, together with all
    ratios `≤1`, gives a strict theta screen on this bound.
  We tested the borderline cases numerically: for the universal `C7`
  singleton system, halving one weight gives `θ_λ≈3.1248<θ=3.3177`; raising
  one weight to `1.2` gives `θ_λ≈3.4205>θ`. For `C5` unit weights,
  `θ_w=√5=2.2361>α_w=2`; with weights `(1,1.2,1,1.2,1)` `θ_w≈2.4496>
  α_w=2.4` (non-perfect graph can still have a strict theta gap). All in
  `weighted_theta_examples.json`.
* **Conclusion.** Fractional weights alone do not reach `θ` where integer
  ones cannot: after removing trivial rescaling, the canonical flat
  representation yields the certificate `θ_λ≤θ^m max_a(λ_a/w_a)`, and the
  only un-dominated choice is `λ_a≥w_a` (which overcounts). This is a dual
  potential/no-go statement, not a proof about `R_m(A)` at `λ=w`; the
  remaining open case is exactly `λ=w` and the umbrella defect.

---


---

## 5bis. Lead compression theorem and m=2 merged-pair check (verified independently)

The weighted theta used in this note is equivalent to the SDP formulation
(lead compression / standard weighted theta):
```
theta_w(G_A) = max { sum_{a,b} sqrt(w_a w_b) X_ab :
                     X >= 0, Tr X = 1, X_ab = 0 for ab in E(G_A) }.
```
(For edgeless two vertices weights (1,2) this is lambda_max(sqrt(w)sqrt(w)^T)=3,
matching the orthonormal-representation definition; the two definitions agree in
all numerical checks.)

**Compression proof (lead; independently checked).** Let W_{v,a}=1_{v in A_a}/sqrt(w_a).
The columns of W are orthonormal (versions disjoint, each size w_a). For feasible
X, Z=W X W^T is PSD, Tr Z=Tr(X W^T W)=Tr X=1, and for related distinct v,u one
has v in A_a,u in A_b with a,b conflicting, so X_ab=0 and Z_vu=0; hence Z is
feasible for the theta SDP of C7^m with <J,Z>=Sigma_{a,b}sqrt(w_a w_b)X_ab.
Therefore theta_w(G_A)<=theta^m. This is the same inequality as Theorem B via
the flat representation; the two proofs are independent.

**m=1 equality classification (lead; checked against phase-0 unique X*).**
If theta_w(G_A)=theta then Z must equal the unique optimal primal X* of C7.
For v in A_a, Z_vv=X_aa/w_a=1/7; for distinct v,u in A_a, Z_vu=X_aa/w_a=1/7.
But X*_{vu} for distinct v,u in an independent version is f2=0.1145625... or
f3=0.0509851... (non-related distances), neither equal to 1/7. Hence every
|A_a|=1. Then Z supported on the chosen singletons must cover all 7 diagonal
entries of X*, so all 7 singletons are present: only the universal singleton
system. (The exhaustive numerical screen agrees.)

**m=2 merged-pair check (`m2_merge_check.py`, `outputs/m2_merge_check.json`).**
None of the four symmetry types of non-related pairs in C7^2 can be ruled out at
the weighted-theta level: merging a separated pair into a weight-2 version
(47 singleton versions of weight1 remaining) gives theta_w(G_A)=theta^2 within
1e-7..2.2e-7 in CLARABEL (above theta^2 only by solver tolerance; the theorem
forces <=theta^2). Moreover the optimal-face block-constancy SDP for C7^2,
asking for an optimal primal Z (PSD, TrZ=1, <J,Z>=theta^2, zero on related
pairs) with Z_vv=Z_uu=Z_vu, is feasible with residual ~1e-11 and objective sum
theta^2-2e-11. Thus non-singleton m=2 block systems can satisfy theta_w=theta^2,
and a classification of theta-tight systems must use weighted-capacity
tightness / umbrella defect R=theta_w, not theta_w=theta^m alone. In particular
the compression equality criterion is necessary but not sufficient: exactly as
in Proposition E, the weighted capacity R_m(A) remains bounded by theta_w and
the gap is governed by Theorem D/F umbrella distance.

## 6. Files and status

Scripts:
* `wtheta_lib.py` — weighted theta bisection SDP.
* `m1_theta_check.py` — exhaustive width-1 block-system screen (72 types).
* `m1_perfect_check.py` — perfectness cross-check (68 perfect types).
* `flat_rep_umbrella.py` — flat Gram/handle construction, `m=2` checks,
  umbrella identity for exact max independent sets (`n=1,2`).
* `product_defect_check.py` — block Gram `K,C,E`, product-code defect
  tautology, `mN=4` verification.
* `weighted_theta_examples.py` — calibration and fractional-weight examples.
* `m2_merge_check.py` — lead compression SDP equivalence and merged-pair
  theta_w=theta^2 / optimal-face block-constancy check for four pair types.

Outputs: `m1_theta_check.json`, `m1_perfect_check.json`,
`flat_rep_umbrella.json`, `product_defect_check.json`,
`weighted_theta_examples.json`, `m2_merge_check.json` (plus `*_stdout.txt`).

**Blockers / open.**
* `R_m(A)=θ` remains equivalent to `Θ(C7)=θ`; no θ-tight block system is
  constructed and no unconditional exclusion of all block systems is proved.
* The uniform umbrella/Fourier-defect lower bound (Phase 0 C1) is still the
  missing analytic lemma; Theorem F shows the defect identity (★) alone cannot
  supply it (tautology for product codes).
* C1-type open sub-question: can one prove `θ_w(G_A)<θ^m` for all
  non-universal block systems? At `m=1` numerically yes (only the universal
  singleton system attains `θ`). For arbitrary `m` this is open; it is weaker
  than `Θ<θ` only if the universal system is excluded by some structural
  condition.
* The spectral gap `β/θ=0.753020…`, `α/θ=1.692021…`, `7/θ=2.109916…` enters
  the Fourier-defect bounds with exponential powers, but no unconditional
  finite-`m` bound is possible (Proposition E).
