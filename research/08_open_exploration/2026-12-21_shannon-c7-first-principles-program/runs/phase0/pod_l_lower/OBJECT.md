# Pod L — OBJECT: versioned block-product codes and the θ-tight block-system obligation

**Pod:** `c7-pod-l` (lead) + 5 direct workers (`c7-l-w1` … `c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-48`.
**Status of this object:** definition-first; the equivalence and rate identities below
are proved; the existence of a θ-tight block system is **open** and is the single
missing lemma in `BLOCKER.md`. No finite witness is presented as a capacity proof.

---

## 0. Setting and notation

- `C7` is the Cayley graph on `Z7` with edges `±1`. For words `x,y ∈ Z7^n`,
  `x ~ y` iff every coordinate difference `x_i − y_i` is in `{0,1,−1}` (mod 7).
  This convention includes equality.
- A **code** in `C7^⊠n` is a set `C ⊂ Z7^n` with no two distinct related words.
  `α_n := α(C7^⊠n)`, `Θ(C7) := sup_{n≥1} α_n^{1/n}`.
- `θ := ϑ(C7) = 7cos(π/7)/(1+cos(π/7)) = 3.317667207394095392733208...`.
  It is the unique root `> 7/3` of `p(x) = x^3 + 7x^2 − 49x + 49` (exact
  rational brackets in `CALIBRATION.md`). `θ` is an irrational algebraic
  integer of degree 3 and is **not** a Perron number (Proposition 3.3).
- `B := 3.2588407547461085` is the certified lower-bound checkpoint;
  the external row-dependent report gives `3.258840854198368...`. Both are
  below `θ`; `(B/θ)^700 ≈ 3.64·10^{−6}`. Closing the gap is exponential, not a
  finite-record polish (see `CALIBRATION.md` §3).

---

## 1. The exact construction family: versioned block products (VBP)

The whole row-dependent-substitution architecture (Abdul-Hadi, Sections 2–5) is a
special case of one finite object. This abstraction is the pod's candidate
"construction family"; it makes the rate functional and its recurrence exact.

### Definition 1.1 (block system at width m)

Fix `m ≥ 1`. A **block system** is a finite tuple
`A = (A_1, …, A_s)` of **pairwise disjoint** independent sets
`A_a ⊂ Z7^m` (`1 ≤ a ≤ s`), called **versions**, with sizes `w_a := |A_a| ≥ 0`
(drop empty versions).

For versions `a,b` write `A_a ⊥ A_b` when no `x ∈ A_a`, `y ∈ A_b` satisfy
`x ~ y`. Since `x ~ x`, `A_a ⊥ A_a` is false for nonempty `A_a`.
Define the **looped conflict graph** `H_A` on `[s]`:
`a ~_A b  ⟺  ¬(A_a ⊥ A_b)` (so every nonempty vertex has a loop).

### Definition 1.2 (row codes / versioned products)

For `N ≥ 1` let `H_A^⊠N` be the strong product of the looped graph `H_A`
(vertices `[s]^N`; two distinct words `w,w'` are adjacent iff for every
coordinate `j`, `w_j ~_A w'_j`, where equality counts as a loop-adjacency).
An **independent set `W` of `H_A^⊠N`** is a set of words such that any two
distinct `w,w' ∈ W` have a coordinate `j` with `A_{w_j} ⊥ A_{w'_j}`.
Define the **row code**
```
C_W(A) := ⋃_{w ∈ W} A_{w_1} × A_{w_2} × … × A_{w_N}  ⊂  Z7^{mN}.
```

### Lemma 1.3 (block separation and weight formula; cf. preprint Lemma 2.1, eq. (2))

If `W` is independent in `H_A^⊠N`, then `C_W(A)` is a code in `C7^⊠(mN)` and
```
|C_W(A)| = Σ_{w ∈ W} ∏_{j=1}^N w_{w_j}.                                   (1)
```
*Proof.* (i) Independence. Let `x,y ∈ C_W(A)` be distinct, represented by
`w,w' ∈ W`. If `w = w'`, some coordinate `j` has `x_j ≠ y_j` in the independent
version `A_{w_j}`, so a coordinate of `x_j − y_j` is outside `{0,±1}`.
If `w ≠ w'`, independence of `W` gives `j` with `A_{w_j} ⊥ A_{w'_j}`, and
`x_j ∈ A_{w_j}`, `y_j ∈ A_{w'_j}` are separated. (ii) Size. For `w ≠ w'`
pick `j` with `w_j ≠ w'_j`; versions are pairwise disjoint, so
`A_{w_j} ∩ A_{w'_j} = ∅` and the two Cartesian products are disjoint. ∎

Equation (1) is exactly the paper's weight rule (2): the "columns" are the
block versions, the "rows" are words `w ∈ W`, and the pairwise separation test
is the independence test of `W` in `H_A^⊠N`. The paper's grammar of tokens,
binary/ternary rules and heterogeneous instructions is a compact description
of particular block systems and their version sets; the inside/outside split
`E_k, R_k`, the primed alternatives `I'_k, U'_k`, and the "copies" field are
particular versions with a finite separation table (preprint Lemma 3.2,
Lemma 4.1).

### Definition 1.4 (the rate functional)

```
R_m(A) := sup_{N ≥ 1}  ( max_{W indep. in H_A^⊠N}  Σ_{w ∈ W} ∏_j w_{w_j} )^{1/(mN)}.
                                                                           (2)
```

### Definition 1.5 (weighted-theta screen; standard)

Write `H := H_A` and `w := (w_a)`. The **vertex-weighted Lovász theta** `θ_w(H)`
is the weighted theta-body optimum
`max { Σ_a w_a x_a : x ∈ TH(H) }`, where `TH(H) = {x ≥ 0 : ∃ M ⪰ 0, M_{aa}=x_a,
M_{ab}=0 for ab ∈ E(H)` (and `M_{ab}` unconstrained for non-edges; diagonal
entries of `M` are `x_a`). Standard theta-body arguments give the weighted
Shannon-capacity inequality
```
R(H,w)^{1/1} := sup_{N≥1} ( max_{W indep. in H^⊠N} Σ_{w∈W} ∏_j w_{w_j} )^{1/N}
             ≤ θ_w(H),                                                 (3a)
```
and `R_m(A) = R(H_A,w)^{1/m}` by (2). The unconditional screening inequality
is `R_m(A) ≤ θ(C7)`: every `C_W(A)` is a code in `C7^⊠(mN)`, and the Lovász
bound gives `|C_W(A)| ≤ θ^{mN}`. The weighted-theta bound is a finite
computable bound (an SDP on `s` vertices with coefficient vector `w`), useful
for ruling individual candidate block systems out; it is not needed for the
main equivalence (4).

### Base identities (proved in `CALIBRATION.md`)

| # | block system | `H_A` / weights | identity |
|---|---|---|---|
| B1 | `m=1`, `A_a={a}`, `a∈Z7` | `H_A` = looped `C7`, weights 1 | `R_1(A) = Θ(C7)` (tautological identity; `sup_N α_N^{1/N}`) |
| B2 | `m=1`, `a∈Z5` (C5 control) | looped `C5` | `R_1 = Θ(C5) = √5`, attained at `N=2` by the pentagon code `{(i,2i)}` of size 5; one-shot `N=1` only gives `α(C5)=2` |
| B3 | any `A`, `N=1` | `H_A`, weights `w` | `R_m(A) ≥ α_w(H_A)^{1/m}`, `α_w(H_A) := max_{W indep. H_A} Σ_{a∈W} w_a` (one-shot, `N=1`) |
| B4 | `s=1`, `A_1` a code | single vertex with weight `w_1` | `R_m ≥ w_1^{1/m}`; equality `= w_1^{1/m}` |
| B5 | `H_A` edgeless apart from loops (all distinct versions pairwise separated) | `H_A^⊠N` edgeless for every `N` | every `W` is independent, max weight `(Σ_a w_a)^N`, so `R_m = (Σ_a w_a)^{1/m}`; the union `⋃A_a` is a code |
| B6 | `m=1`, `A_a={a}` for `a∈Z7`, `N=2` | code of 10 pairs | `R_1 ≥ 10^{1/2}` (and `N=5` gives `367^{1/5}`; `N=10` gives `134753^{1/10}`) |
| B7 | any `A` | weighted Lovász theta screen | `R_m(A) ≤ θ_w(H_A)^{1/m}`, and unconditionally `R_m(A) ≤ θ(C7)`. If the computed `θ_w(H_A)^{1/m} < θ`, then `A` is ruled out as θ-tight (an SDP on `s` vertices with coefficient vector `w`). |

(For B3 note `R_m(A)` is a sup over `N`; the `N=1` term is `α_w(H_A)^{1/m}`.)

### Base identities for the paper's row-dependent object

The preprint's `k`-block side codes have sizes `J_k`, outside counts `Q_k`;
an occurrence in an outside context contributes `Q_k`-type words and an inside
context contributes `(J_k − Q_k)`-type words. With context multiplicities
`a` (inside contexts, coefficient of `J_k`) and `b` (outside contexts, so
`b − a` is the coefficient of `Q_k`) the total weight is
`a J_k + (b − a) Q_k` (preprint §5.2, eq. (7); equivalently
`(x−y)ΔQ + yΔJ` with `y=a` inside, `x=b` outside), and a substitution is
profitable iff its `(ΔJ, ΔQ)` change has
`a ΔJ + (b − a) ΔQ > 0`, i.e. `ΔQ / (−ΔJ) > a / (b − a)` for `ΔJ < 0`.
(Label convention checked against worker `c7-l-w4`'s exact calculator; with
the opposite reading of `a,b` the paper's normalization is `λ_paper=b/(a−b)`.)
Those `(a,b,Q_k,J_k)` data are the on-disk realizations of `w_a`, `H_A`
and the closure/min-cut constraints of §5.1–5.2. This is an exact instance of
Definition 1.1 with versions = unprimed / primed / `E_k,R_k` splits.

---

## 2. Rate recurrence (renormalization)

### Lemma 2.1 (representation monotonicity)

Let `A` be a block system at width `m`. Let `B = (B_1,…,B_t)` be a block
system at width `mN` such that every `B_b = C_{W_b}(A)` for some independent
`W_b` of `H_A^⊠N` (and the `B_b` are pairwise disjoint). Then
```
R_{mN}(B) ≤ R_m(A).                                                        (5)
```
*Proof.* Let `M ≥ 1` and `W` independent in `H_B^⊠M`. By Lemma 1.3 applied
to `B`, `C_W(B)` is a code of size `Σ_{w∈W} ∏_b (Σ_{u∈W_b}∏_j w_{u_j})`.
Expanding, `C_W(B)` equals `C_{Ŵ}(A)` for the set `Ŵ` of all concatenations of
words from the chosen `W_{w_i}`; the total weight is exactly the product sum.
Since each `W_b` is independent and `W` is independent, `Ŵ` is independent in
`H_A^⊠(NM)`: two distinct concatenated rows differ in some outer coordinate
with separated versions (or inside a `W_b`). Hence the weight is a term of the
supremum defining `R_m(A)` at `N' = NM`. Taking `M`-th roots and sup over `M`
gives (5). ∎

Consequences:
- **Renormalization invariance.** Replacing every block by a versioned
  product of older blocks cannot increase the rate functional. Iterating
  row-dependent substitution (or any union-of-products re-encoding) inside a
  fixed base `A` is a renormalization `A → B` and is bounded by `R_m(A)`.
- **No free tower.** An "infinite recursive tower" whose level `k+1` is
  built only by re-encoding level `k` has rate `≤ R_{m_0}(A_0)` of its base
  block system. To reach `θ` one needs a base block system that is already
  θ-tight, or base widths `m_k → ∞` with a new block construction at each
  scale (equivalently the missing lemma below).
- The equality case of (5) is the only way an iterated scheme can keep a
  strictly improving rate: every row of `A` at level `N` must be realizable
  as a `B`-version system without losing weight asymptotically.

Formally, the **rate recurrence** of the architecture is
```
R^{(0)}_m(A) = R_m(A)  as in (2),
R^{(k+1)}      = R_{mN}(B)   with B built from A-rows,   giving R^{(k+1)} ≤ R^{(k)}.
```
Thus the fixed point of the recursive closure is the sup of base-level
functionals, not a new number: `lim_k R^{(k)} = R_{m_0}(A_0)`.

### Lemma 2.2 (row-multiplicity ceiling)

Let `A` be a block system at width `m` with all version sizes `|A_a| ≤ ρ^m`
for some `ρ>0`. For any `N` and any `W` independent in `H_A^⊠N`,
```
Σ_{w∈W} ∏_{j=1}^N |A_{w_j}| ≤ |W| · ρ^{mN},
```
because each of the `|W|` rows contributes at most `ρ^{mN}`. Hence along any
witness sequence `W_N`,
```
( Σ_w ∏_j |A_{w_j}| )^{1/(mN)} ≤ ρ · |W_N|^{1/(mN)}.
```
In particular:
- if the row count is subexponential in the coordinate length
  (`|W_N| = exp(o(mN))`), then the rate is `≤ ρ`; row-dependent
  substitutions with subexponentially many rows cannot raise the base rate;
- to reach `θ` from a block family of rate `≤ρ` one needs
  `|W_N| ≥ (θ/ρ)^{mN}` rows, an exponential row count with base `θ/ρ` per
  coordinate.

For the preprint's terminal layout (`L=700`, at most `22001` rows) with the
largest side-code block rate `ρ_side = 3.2585882880711665` (worker `c7-l-w1`,
from the paper's `k=3..9` side data), the ceiling is
`ρ_side · 22001^{1/700} = 3.305468184792 < θ`; reaching `θ` from `ρ_side`
needs at least `N_min = 289955` rows exactly (worker `c7-l-w4` exact integer
threshold; `≈ 289954` real), `13.18×` the actual `22001`.
With `ρ = 367^{1/5} = 3.2578659667835166`, the ceiling is
`3.304735471781 < θ` and one needs `N_min = 338630` rows exactly. (These numbers are exact
finite arithmetic from the layout counts; see `members/c7-l-w1/outputs/rate_ceiling.txt`.)

---

## 3. Structural obstructions (proved)

### Lemma 3.1 (no single-version θ-tightness)

For every code `A ⊂ Z7^m`, `|A| ≤ α_m ≤ floor(θ^m) < θ^m`. Hence a block
system with `s=1` version has `R_m(A)=|A|^{1/m} < θ`; every θ-tight block
system needs genuine mixing (`s≥2` with at least one conflict pair, otherwise
B5 reduces it to a single code).

### Lemma 3.2 (pure products, one-shot and one-version bounds)

`R_m(A) ≥ max( max_a w_a^{1/m}, α_w(H_A)^{1/m} )`, and for any fixed base
block system this is the trivial lower end; in particular the `N=1` (one-shot)
rate of the singleton system is `3`, not `θ`.

### Proposition 3.3 (Perron obstruction: no finite-state integer transfer tower attains θ)

`θ = 3.317667...` is an algebraic integer (root of the monic integer cubic
`p`) with a real Galois conjugate in `(−12,−11)`, whose modulus exceeds `11 > θ`.
Therefore **θ is not a Perron number** and cannot be the spectral radius of any
nonnegative integer (or nonnegative rational) matrix `T`.

Consequently, if a recursive construction encodes its independent sets by
paths/weights of a finite-state automaton with nonnegative integer transition
counts (so the code size is `M_n = u^T T^n v` or a positive linear recurrence
with nonnegative integer coefficients), its exponential rate is `ρ(T)`, and
if it were a valid code family with rate `≥ θ`, the Lovász bound `α_n ≤ θ^n`
would force `ρ(T) = θ` — impossible.
This rules out **finite-state linear integer towers** as equality architectures.
Any equality proof must use a genuinely nonlinear/growing-state recurrence,
non-integer (algebraic/real) weights, or a non-transfer construction.
(It does *not* rule out growing-state towers; those are exactly the missing
lemma.)

### Lemma 3.4 (irrationality of all powers)

For every `d ≥ 1`, `θ^d ∉ Q`; hence `α_d ≤ floor(θ^d) ≤ θ^d − 1` is strict,
and the exact floors for `d ≤ 10` are
`3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557`.
*Proof.* If `θ^d ∈ Q`, all conjugates `σ(θ)^d` equal `θ^d`, so `|σ(θ)| = θ`
for every conjugate, contradicting the real conjugate in `(−12,−11)`. ∎

---

## 4. The precise proof obligation (single missing lemma)

**θ-tightness existence (Block L main lemma).**
```
∃ m ≥ 1 and a width-m block system A = (A_1,…,A_s)  with  R_m(A) = θ,
```
or, equivalently, a sequence `A^{(k)}` at widths `m_k` with `R_{m_k}(A^{(k)}) → θ`.
By (2)–(4) this is the same as asking for a width-`m` block system whose
weighted conflict-graph capacity `R(H_A,w)` equals `θ^m`, i.e. attains the
Lovász ceiling of the ambient `C7^m`.

**Finite-form necessary conditions (screens):**
1. `s ≥ 2` and `H_A` must have at least one non-separated pair outside loops
   (Lemma 3.1, B5).
2. `θ_w(H_A) ≥ θ^m` (else `R_m(A) ≤ θ_w(H_A)^{1/m} < θ` by B7).
3. No finite-state integer transfer matrix can supply the family
   (Proposition 3.3); the witness must have growing state or non-integer
   weights.
4. `R_m(A)=θ` forces the sup in (2) to be attained asymptotically along
   some sequence `W_N` with
   `( Σ_{w∈W_N} ∏_j w_{w_j} )^{1/(mN)} → θ`; no finite `N` can attain
   (Lemma 3.4).

No candidate `(m,A)` with property 4 is known. `BLOCKER.md` states the
lemma and the exact gap in each attempted route; `LEDGER.md` records what is
proved, what is refuted, and what remains live.

---

## 5. Relation to the literature map (prior results used as a map, not a ban)

- The preprint's 700-code is a finite instance of (1) with `m=700` (or with
  its block system at the token widths); its rate
  `3.258840854...` is a lower bound on `R_m(A)` per coordinate, not a
  θ-tight system.
- Gao/BPZ/Tandon heterogeneous compositions are particular block systems at
  `m=5,6,10,…` with `s=1` or small `s`; their rates are bounded by the same
  `R_m` and are below `θ` (prior reports).
- The half-grid rounding lemma (`M_torus(d)=α(C7^⊠d)`) says continuous torus
  packings give no finite-d advantage; they do not affect `R_m(A)`.
- All closed upper-bound buckets remain untouched; this object is
  constructive/lower-bound only.


---

## 6. Worker-verified sub-objects and alternative candidate families

Five direct workers attacked disjoint sub-problems. Their results refine the
map and supply a second concrete candidate family; none proves L★.

### 6.1 Linear / dissociated arithmetic family (candidate family B; worker `c7-l-w2`)

Let `D_7(m)` be the largest size of a **dissociated** set
`S = {c_1,…,c_n} ⊂ F_7^m`: all `2^n` subset sums are distinct, equivalently
no nonzero `x ∈ {−1,0,1}^n` has `Σ x_i c_i = 0`. Let `L_n` be the largest
dimension of an `F_7`-subspace `H ≤ F_7^n` with `(H\{0})∩{−1,0,1}^n = ∅`.
Then exactly
```
L_n = n − min{ m : D_7(m) ≥ n }.
```
Every such `H` is a code of size `7^{L_n}` in `C7^⊠n`, so
`Θ(C7) ≥ 7^{L_n/n}`; the family is a `s=1` block system with
`m=n, |A|=7^{L_n}`.

- **Exact values** (all witnesses independently verified; exact given the
  Lovász/theta bound, which is a theorem): `D_7(1)=2`, `D_7(2)=5`, `D_7(3)=7`,
  `D_7(4)=10`, `D_7(6)=15`, `D_7(8)=20`.
- **All-`m` lower bound:** direct sums of the `D_7(2)=5` block and the
  `D_7(1)=2` block give `D_7(m) ≥ floor(5m/2)`.
- **All-`m` upper bounds:** counting `D_7(m) ≤ floor(m log_2 7) = 2.807m…`;
  Lovász theta `D_7(m) ≤ floor(m/(1−log_7 θ)) = floor(2.606193906…·m)`.
- **Rate:** `3/5 ≤ R_lin := limsup L_n/n ≤ log_7 θ = 0.616298696…`, hence
  `7^{3/5} = 3.214095849… ≤ 7^{R_lin} ≤ θ`. Explicit `n=5` linear code
  `H=ker[[1,0,2,4,1],[0,1,1,1,3]]`, size `343`, verified exhaustively.
- **Conjecture C:** `D_7(m)=floor(5m/2)` for all `m`; then `R_lin=3/5` and the
  linear route is strictly below `θ` (rate `7^{3/5}=3.21410`). Open; the first
  open case is `D_7(5) ∈ {12,13}`. If `D_7(5)=13`, the resulting linear code
  `7^8` in `C7^13` has rate `7^{8/13}=3.311771…` (still below `θ`).
- **Cyclic/power subfamily** `{1,α,…,α^{n−1}} ⊂ F_{7^m}`: exhaustive over
  all monic irreducibles gave none for `(m,n)=(2,5),(4,10),(5,12),(5,13)` and
  one for `(3,7)` (`f=t^3+t^2+t+2`). Not a θ-tight mechanism.

**Missing lemma for family B:** find `S_m` with `D_7(m)/m → 2.606193906…`
(equivalently a sequence of linear codes `7^{L_n}` with rate `→θ`), or prove
`D_7(m) ≤ (5/2+o(1))m`. This is a clean finite-combinatorics reformulation;
the theta upper bound is its only known all-`m` obstruction.

### 6.2 Exact theta dual and Fourier-defect identity (worker `c7-l-w3`)

- `θ` has conjugates `1.274126679…` and `−11.591793886…`; `θ^n∉Q` for all
  `n` (Theorem 1.1, w3).
- Unique optimal single-copy dual `M* = θI − J + ((7−θ)/2)A(C7)` and unique
  optimal primal `X*` (circulant, rank 3, support `{0,±3}`); for every `n`,
  `M_n = θ^n I − J + Y_n` with `(Y_n)_{x,z}=θ^{n−|supp d|} y^{|supp d|}`
  (`d=z−x∈{−1,0,1}^n\{0}`, `y=(7−θ)/2`) is an optimal dual for `C7^⊠n`;
  eigenvalues `μ̂_n(a)=∏_i w(a_i) − 7^n δ_{a,0}`, `w(0)=7, w(±1)=α, w(±2)=β,
  w(±3)=0`, `α=5.6135641506…`, `β=2.4982710752…`.
- **Exact defect identity (proved):** for every independent `S ⊂ Z7^n`,
  ```
  (1/7^n) Σ_{a∈B_0\{0}} μ̂_n(a) |1̂_S(a)|^2 = |S| (θ^n − |S|),   B_0={0,±1,±2}^n.   (★)
  ```
  With `δ_n=1−|S|/θ^n` and `φ_n(S)=Σ_{B_0\{0}}|1̂_S(a)|^2/(7^n|S|)`:
  ```
  (θ/α)(θ/7)^{n−1} δ_n  ≤  φ_n(S)  ≤  (θ/β)^n δ_n.   (★bounds)
  ```
  Hence `Θ=θ` requires independent sets with `δ_n→0` **and** `φ_n→0`:
  a **uniform Fourier-defect / Booleanity-gap lemma** is the analytic
  reformulation of the equality obligation. For `C7`: `φ_1=0.09058`,
  `φ_2=0.06746` (inside the bounds); for `C5` the `n=2` pentagon code has
  `δ_2=φ_2=0` (equality attained).
- **Per-layout mechanism LP:** for a finite layout with configurations `v`
  (one per row), conflicts `E`, weights `w_v`, the exact max is the 0-1
  program `max Σ w_v x_v`, `x_u+x_v≤1` on conflicts, `Σ_{c∈M_r}x_{r,c}=1`;
  its LP dual `U(L)=min Σ_e y_e+Σ_r μ_r` with
  `Σ_{e∋v}y_e+μ_{r(v)}≥w_v, y≥0` bounds all row-dependent substitutions in
  `L`. Calibration: Layout A exact `M=U=9`; Layout B `M=6`, `U=17.5>θ^2`
  (plain conflict LP too weak). Width-1 menus encode every code, so
  `sup_L M(L)^{1/d(L)}=Θ(C7)`. Missing all-`n` extension: a **uniform dual
  potential** with objective `≤(θ−ε)^{d(L)}` for growing layouts (equivalent
  to a new multiplicative upper-bound functional).

### 6.3 Row-budget ceiling and price algebra (worker `c7-l-w1`, `c7-l-w4`)

- For a union of at most `N` product rows of length `L` over blocks of rate
  `≤ρ`: `rate ≤ ρ N^{1/L}` (Lemma 2.2). Self-similar degree-`k` towers with
  `≤M` rows per level: `limsup R_t ≤ R_0 M^{1/(L_0(k−1))}`.
- Paper layout `L=700`, `N=22001`: threshold block rate to reach `θ` is
  `ρ_θ = θ·N^{−1/700} = 3.270614297688…`; certified side-code rate
  `ρ_side=3.258588288…` gives ceiling `3.305468184792<θ`; rigorous
  ordinary-tuple DP bound `3.261376999895` (widths `≤175`) gives
  `3.308297016604<θ`. (The exact mixed-token DP against `ρ_θ` needs the
  preprint's `nodes/representations` table, absent from the repo; a finite
  check, not a conceptual gap.)
- Iterated scaled layout (`k=140`): ceilings `3.305075093874<θ` from
  `R_0=367^{1/5}` and `3.259175759779<θ` from the paper's actual rate.
- Row thresholds to reach `θ`: `N_min=289955` (single level, `ρ_side`),
  `N_min=338630` (`R_0`), `N_min=309192` (iterated `L=695` from `R_0`).
  All exponentially large; subexponential row growth cannot beat `ρ`.
- Exact price algebra/closure/min-cut checks: switch prices match the paper's
  printed values (`18.874601, 15.878019, 13.653242, 11.988526` for `k=3..6`);
  placement price `λ*=15.575061`; width-5 repeat positive change
  `1,435,286.37`; closure/min-cut equivalence verified `40/40` random cases.
- Ordinary (seed) algebra: `|N|=|E_k|=(367^k+277^k)/2`,
  `|R_k|=(367^k−277^k)/2`; `B` super-`367^k` with balanced rate
  `3.2586275363` and universal monotone bound `3.2923503905<θ`; exact
  componentwise DP bound `3.2613769999` for `k≤35`.

### 6.4 Homomorphism/gauge/quotient, circular rounding, Delsarte (worker `c7-l-w5`)

- **Homomorphism correction:** `G→H` does **not** imply `Θ(G)≤Θ(H)`
  (`C5→C3`, `K2→C5`); `θ` is not homomorphism-monotone either. Valid:
  subgraph `H⊆G ⇒ Θ(H)≤Θ(G)`; surjective homomorphism `G↠H ⇒ Θ(H)≤Θ(G)`
  (independent-set pullback); `Θ(G⊠H)≥Θ(G)Θ(H)`. These transfer only lift
  codes already in `C7^{dm}` / evaluate bounds at `C7`; no free asymptotic rate.
- **Delsarte/Fourier LP** over the signed-permutation orbit scheme equals
  `θ(C7)^n` for `n=1..5` (and by the theta-SDP reduction for all `n`), with
  `LP_n=3.317667, 11.006916, 36.517283, 121.152193, 401.942659`; C5 control
  `LP_n=5^{n/2}`. Complementary slackness forces fractional orbit support
  (no integral design); `LP_n > α(C7^n)` strictly at every tested `n`.
- **Appendix-A circular rounding reproduced exactly:** phases
  `(0,14,83,220,379)`, `N=382`, `d=5`: 382 distinct images, conflict graph 31
  edges, HiGHS MIS `=362`; the 362-word code verified independent; rate
  `362^{1/5}=3.248940<367^{1/5}<B`.
- **Phase-averaged rounding bound** `Θ≥(N−E)^{1/d}` (exact
  expected-conflict count over uniform phases): max over scanned power-7
  slopes (`d≤8`) is `3.225373` at `(d,N)=(5,382)`, below `B`. No all-slope
  theorem.
- **Gauge/quotient codes:** exhaustive d=2 best 7, d=3 best 28; d=4 maximum
  translation-invariant code 105 (verified union-of-cosets witness
  `H=⟨(1,2,6,1)⟩`, 15-point quotient MIS); d=5 explicit 343-word `[5,3]`
  linear code with complete quotient. Signed-permutation- and sign-flip-
  invariant codes have optimum `3^d` (`{0,±2}^d`), rate 3.

### 6.5 Calibration laboratory (worker `c7-l-w4`)

- `α(C7)=3` exhaustive; `α(C7^2)=10` independently exact by two exhaustive
  bitset algorithms (branch-and-bound 1061 nodes; Bron–Kerbosch 83,181
  maximal sets, 980 maximum 10-sets), matching our MILP and prior Lean;
  `α(C7^3)≥33` explicit 33-witness verified (`528` pairs, 0 conflicts),
  upper bound `≤33` cited from read-only pure-kernel Lean
  `ShannonC7/AlphaC7Cube.lean:5679` (`alpha_c7_pow3`, line 5632
  `alpha_c7_pow3_le`) and Baumert et al. (not recomputed here); `C5` control
  exact (`α=2`, `α(C5^2)=5`, pentagon code).
- Exact bitset validation of Lemma 2.1 / weight rule (2): all 28 nonempty
  independent subsets of `C7`, all `784` width-2 products, all `306,936` row
  pairs: 0 mismatches; weight rule equals popcount; mixed widths and parity
  histogram identities validated. The real preprint `bpz_seed.json/rules.json/
  code.json/rectangles.json/exchanges.txt` are absent repo-wide, so the
  large finite instances could not be replayed.
- Exact 90-digit θ bracket, exact trig identity `T7(c)+1=(c+1)q(c)^2`, exact
  break-even/price tables, exact row-multiplicity thresholds (all match
  w1/w2/w3/w5 independent computations).

---
