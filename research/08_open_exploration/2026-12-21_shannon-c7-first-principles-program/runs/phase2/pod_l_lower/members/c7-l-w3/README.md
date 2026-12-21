# c7-l-w3 — Phase 2: structural, spectral and theta-tightness theory of the eight 49-vertex quotients Q_H

Worker `c7-l-w3` (Pod L, task-58), Phase 2. Target: the eight quotient graphs
`Q_H` on `Z7^2`, `H=<(1,b,c)>`, `bc=±1 mod 7`, produced by the m=3 coset block
systems of Phase 1 (`|S_H|=26`, `θ(Q_H)=θ(C7)^3/7=5.216754752740535`,
`α(Q_H)=4`). No capacity value is claimed; all statements are labelled.

Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.
Run every script from this member dir with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

---

## 0. Summary

1. **All eight `Q_H` are isomorphic.** Explicit signed coordinate permutations
   of `F7^3` (preserving the cube `{−1,0,1}^3` and the line `H`) map every `H`
   to `H0=<(1,2,3)>` and induce quotient-graph isomorphisms. All eight have
   the same 26-element symmetric connection set up to a linear change.
2. **Exact structure of `Q := Q_{(1,2,3)}`.** `Q` is a **normal Cayley graph**
   on `Z7^2` with `Aut(Q)=Z7^2 ⋊ C6` of order `294` (full automorphism group
   `49×6`; stabilizer of 0 is the 6-element linear stabilizer, cyclic `C6`;
   colour-refinement + backtracking gives exactly 6 stabilizer elements).
   It is **not strongly regular** (11 distinct eigenvalues, not 3; common
   neighbour counts vary on edges), has 3038 triangles, and is not a
   Cartesian/tensor/strong product. The orbits of the linear stabilizer on
   `Z7^2` form a **rank-11 symmetric translation association scheme** (the
   orbit partition is closed under convolution; verified).
3. **Exact spectrum** (values in `Q(u)`, `u=2cos(2π/7)`, `u^3+u^2−2u−1=0`;
   `a+bu+cu^2` written as `(a,b,c)`):
   ```
   value              mult   exact          complement value
   26                 1      (26,0,0)       22
   10.344814282762    2      (1,5,2)        −11.344814282762
   2.740938811152     6      (−1,3,0)       −3.740938811152
   1.801937735805     6      (−1,1,1)       −2.801937735805
   0.445041867913     6      (2,0,−1)       −1.445041867913
   −0.829084811173    2      (−3,−2,3)      −0.170915188827
   −1.246979603717    6      (0,−1,0)        0.246979603717
   −1.515729471589    2      (10,−3,−5)      0.515729471589
   −2.0               6      (−2,0,0)        1.0
   −2.335125603738    6      (−7,0,3)        1.335125603738
   −6.405813207415    6      (2,−3,−3)       5.405813207415
   ```
   Complement degree 22; complement eigenvalues are 22 at the all-ones
   character and `−1−λ` for all other eigenvalues. The spectrum matches the
   Phase-1 FFT list. `Q` is not Paley(49) (degree 24, three eigenvalues).
4. **`θ(Q^2)=θ(Q)^2=27.214530150240957`.** This is exact by the Lovasz
   strong-product multiplicativity `θ(G⊠H)=θ(G)θ(H)` (tensor primal; dual
   tensor), and independently confirmed by the symmetry-reduced invariant LP
   under `Aut(Q^2)` (= translations on both `Z7^2` factors, `H^2`, swap):
   11 orbit types on vertices ⇒ **66 unordered pair orbits**; 20 edge orbit
   types; **45 free variables**; primal LP optimum `27.2145301502392`, dual
   LP optimum `27.2145301502409`, both within `1.8e−12` of `θ(Q)^2`. The
   active Fourier constraints number 45 and their matrix has rank 45, so the
   **optimal invariant primal (and dual) is a unique LP vertex** at level 2.
5. **Equality machinery generalised to abelian normal Cayley graphs.**
   For `Q` the optimal invariant dual LP (`49` characters, `26` connection
   variables) gives `t=θ(Q)` and a non-unique optimal face (33 active
   constraints, rank 14 < 27 variables; one choice used). Its Fourier data
   `w(a)=θ(Q)+Ŷ(a)` takes values `{49,25.270744,14.024205,11.246539,2.227515,0}`
   on `49` characters: `w(0)=49`; 32 characters have `w=0`; the 16 nonzero
   characters with `w>0` are the positive dual eigenvalues, with
   `μ_min=2.227515011`, `μ_max=25.270744108`.
   * **Fourier defect identity** for all powers `Q^N`: with
     `μ̂_N(a_1,…,a_N)=∏_i w(a_i)−49^N δ_{a,0}`,
     ```
     1/49^N Σ_{μ̂_N>0} μ̂_N(a) |hat 1_S(a)|^2 = |S|(θ(Q)^N−|S|)
     ```
     for every independent `S⊂Q^N`. (Generalises the Phase-0 C7 identity;
     proved via the product dual matrix built from `h(0)=θ(Q)`, `h(s)=Y_s`.)
   * **Flat representation** `G=(M+J)/θ(Q)=I+Y/θ(Q)` has rank 17, diag 1,
     zeros on nonedges, and a unit handle c with `c·U_x=1/√θ(Q)=0.4378242272`
     for all x (verified to 1e-15). Hence the **umbrella identity**
     `1−|S|/θ(Q)^N = ||C^{⊗N}−proj_{span U_w}C^{⊗N}||²` holds for every
     independent set, with `C=c^{⊗N}`.
   * **Finite tests.** All `735` maximum independent 4-sets of `Q` (enumerated
     exactly) have `δ=1−4/θ(Q)=0.2332397842`, Fourier energy fraction
     `φ_Q∈[0.0929827,0.1283584]` inside `[0.0481488,0.5462386]`; weighted
     defect identity error `≤2e−14`; umbrella capture `Σ(c·U_x)²=4/θ(Q)=`
     `0.7667602`, defect `0.2332398`. A greedy independent 16-set in `Q^2`
     (verified independent, lifted in Phase 1 to a 784-word code in `C7^6`)
     has `δ_2=1−16/θ(Q)^2=0.4120788`, `φ_2=0.05911824` inside bounded
     `[0.0090566,2.2601632]`; weighted defect `179.432482404` equals
     `16(θ(Q)^2−16)` within `3.4e−13`.
   * **Necessary/sufficient criterion.** `Θ(Q)=θ(Q)` iff there are independent
     `S_N⊂Q^N` with `δ_N→0`, equivalently umbrella distance→0, equivalently
     the Fourier defect φ_N→0 fast enough relative to the explicit bound. The
     finite data (`δ_1=0.233`, `δ_2=0.412`) show `Q` is far from tight at
     level 1–2, but are not an asymptotic refutation. If `Θ(Q)=θ(Q)` then the
     Phase-1 coset lift gives `Θ(C7)=θ(C7)`; this remains open.
6. **No known product/C5 reduction.** `Q` is a rank-11 association-scheme
   Cayley graph of order 49 (normal Cayley, `Aut` order 294), not strongly
   regular, not a product; no decomposition to C5-like pieces found.

---

## 1. Exact structure of `Q_H` (`scripts/q_structure.py`, `outputs/q_structure.json`)

Construction: `H=<(1,b,c)>` with `b,c∈{2,3,4,5}`, `bc≡±1 (mod 7)`:
```
(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4).
```
`π(x)=(x1−b x0, x2−c x0) mod 7`; `S_H=π({−1,0,1}^3\{0})`, `|S_H|=26`,
symmetric. `Q_H=Cay(Z7^2,S_H)`.

* **Isomorphisms.** For every `B` above there is a signed coordinate
  permutation `M` of `F7^3` with `M B ∈ F7^*·(1,2,3)`; explicit 8 maps are in
  `q_structure.json`. They preserve the cube and hence induce
  `Q_B ≅ Q_{(1,2,3)}`. Independent verification: all eight spectra agree
  (exact Fourier sums in `Q(u)`).
* **Automorphism group.** Linear stabilizer in `GL(2,7)` of `S_H` has order 6
  and is cyclic `C6` (element orders 1,2,3,6). Colour refinement of `Q` with
  vertex 0 individualized leaves 11 cells, exactly the 11 orbits of this
  `C6`; a backtracking count of automorphisms fixing 0 gives exactly 6.
  Since `Q` is vertex-transitive, `|Aut(Q)|=49·6=294` and
  `Aut(Q)=Z7^2 ⋊ C6`: Q is a **normal Cayley graph**.
* **Association scheme.** The 11 orbits of `C6` on `Z7^2` (sizes
  `1,2,2,2,6,6,6,6,6,6,6`) form a partition closed under convolution (tested
  on all orbit pairs); hence a symmetric translation association scheme of
  rank 11 (the orbit/Schur ring). `Q` is one relation of it; it is not
  strongly regular (11 distinct eigenvalues; common-neighbour counts on edges
  vary). Triangles `= 3038`.
* **Not a product.** Degree 26 on 49 vertices excludes Cartesian
  (`≤12`), tensor (`2·13` needs degree 13 on 7 vertices) and strong-product
  (`(d1+1)(d2+1)=27` with `d2≤6` impossible) decompositions into two
  7-vertex factors; no clique/twin structure (WL cells >1). No named
  strongly regular graph matches (Paley(49) has degree24).
* **Complement.** 22-regular; spectrum `22` plus `−1−λ` for the ten
  nontrivial eigenvalues (table above).

---

## 2. `θ(Q^2)` symmetry-reduced and optimal faces

**Multiplicativity (proved, Lovász).** For any graphs `G,H`,
`θ(G⊠H)=θ(G)θ(H)`: the tensor product of feasible primal matrices is
feasible (zeros on strong-product edges), giving `≥`; the dual/orthonormal
representation gives `≤`. Hence `θ(Q^N)=θ(Q)^N` for every N. In particular
`θ(Q^2)=θ(Q)^2=27.214530150240957…` exactly.

**Symmetry-reduced invariant LP (`q_squared_lp.py`).** Averaging a primal
optimal `X` over `Aut(Q^2)` gives `X_{xy}=f(y−x)` constant on orbits of
differences `(d1,d2)∈(Z7^2)^2` under `H^2` and swap; there are
`11·12/2=66` orbit types, 20 of them inside the edge difference set
`(S_H∪{0})^2\{0}`, and 1 diagonal type fixed by `Tr X=1` (`f(0)=1/49^2`),
leaving **45 free variables**. The Fourier transform on `Z7^4` diagonalises
the convolution matrix; the invariant primal becomes an LP
`max 49^2 Σ_d f(d)` subject to `\hat f(a)≥0` on the 66 character-orbit types.
Results:
```
primal LP optimum = 27.2145301502392
dual   LP optimum = 27.2145301502409
θ(Q)^2            = 27.214530150240957
|primal−θ²| = 1.8e−12, |dual−θ²| = 5.7e−14
active Fourier constraints = 45 = number of free variables; active rank = 45
min Fourier eigenvalue = −6.6e−17, max = 0.0113346648
```
The active constraint matrix has full rank 45, so the **optimal invariant
primal is a unique LP vertex**; the dual LP (45 active variables) is its
unique dual vertex. The tensor primal `X_Q⊗X_Q` is one point of the optimal
face (included by averaging). Note at level 1 the translation-invariant dual
LP has a non-unique optimal face (33 active constraints, rank 14 < 27
variables), unlike `Q^2`.

---

## 3. Equality machinery applied to Q (`q_theta_defect.py`, `outputs/q_theta_defect.json`)

### 3.1 General product-dual / defect identity for abelian normal Cayley graphs

Let `G=Cay(A,S)` be a finite abelian Cayley graph with invariant optimal dual
`M=θI−J+Y`, `Y` supported on `S`. Put
```
w(a) = θ + \hat Y(a) = θ + Σ_{s∈S}Y_s cos(2π a·s/|A|)  (a∈\hat A),
h(0)=θ, h(s)=Y_s (s∈S), h=0 otherwise.
```
Then `w(a)≥0`, `w(0)=|A|` (from `M1=0`), and for every `N` the matrix
`M_N=conv(h^{*N})−J_{|A|^N}` is an optimal dual of `G^{⊠N}` with eigenvalues
`μ̂_N(a_1,…,a_N)=∏_i w(a_i)−|A|^N δ_{a,0}`. For every independent
`S⊂G^{⊠N}`,
```
(1/|A|^N) Σ_{a: μ̂_N(a)>0} μ̂_N(a) |hat 1_S(a)|^2 = |S|(θ^N−|S|).       (★_G)
```
Proof: `1_S^T M_N 1_S=|S|(θ^N−|S|)` (Y_N supported on edges, S independent,
zero diagonal) and diagonalise by characters. `M_N` is feasible because
`D_N={−1,0,1}`-type sums of connection elements fill exactly the closed
edges of the strong product; positivity from `w≥0`.

### 3.2 Q_H data and tests

One optimal translation-invariant dual of `Q` (LP): `t=θ(Q)` to 1e-14.
The 49 values of `w` are: `49` (mult 1, trivial character), `0` (mult 32),
and positive values `25.270744108` (mult 2), `14.024204947` (mult 6),
`11.246539161` (mult 6), `2.227515011` (mult 2). Excluding the trivial
character, these 16 nonzero characters are the positive dual eigenvalues,
with `μ_min=2.227515011`, `μ_max=25.270744108`. The dual LP face is non-unique (rank14<27); the
identity (★_G) holds for this chosen optimal dual and gives the numerical
bounds below (bounds depend on the choice of dual only through μ_min/max).

* **Flat representation**: `G=(M+J)/θ(Q)=I+Y/θ(Q)` is PSD, rank 17, diag 1,
  zero on nonedges; nonzero eigenvalues are `w(a)/θ(Q)`. Unit handle c with
  `c·U_x=1/√θ(Q)` exists; verified `||c||=1`, `c·U_x=0.4378242272` for all
  `x` (error 1e-15).
* **Umbrella identity** (general, proved): for independent `S⊂Q^N`,
  `1−|S|/θ(Q)^N = ||C^{⊗N}−proj_{span U_w}C^{⊗N}||²`. For `N=1` and an
  alpha=4 set: capture `Σ(c·U_x)²=0.7667602=4/θ(Q)`, defect `0.2332398`.
* **All 735 independent 4-sets**: `φ_Q∈[0.0929827,0.1283584]`, mean
  `0.1021014`, inside `[θδ/μ_max, θδ/μ_min]=[0.0481488,0.5462386]`; weighted
  identity error `≤1.96e−14`.
* **Greedy independent 16-set in `Q^2`**: verified independent; `δ_2=`
  `0.4120788`; `φ_2=0.05911824` inside `[0.0090566,2.2601632]`; weighted
  defect `179.432482403` vs `16(θ(Q)^2−16)=179.432482404`, error `3.4e−13`.
  (The same set lifts in Phase 1 to 784 words in `C7^6`, rate `3.036589`.)
* **Necessary/sufficient conditions.** `Θ(Q)=θ(Q)` iff there exist
  independent `S_N⊂Q^N` with `δ_N→0`; by the umbrella identity this is
  equivalent to handle-distance→0; by (★_G) it requires `φ_N→0` (with explicit
  two-sided bounds from μ_min, μ_max). The finite `N=1,2` data above show
  `Q` is not near-tight at small N; they do not prove `Θ(Q)<θ(Q)`. If
  `Θ(Q)=θ(Q)`, the Phase-1 coset lift gives `Θ(C7)≥(7Θ(Q))^{1/3}=θ(C7)`,
  hence `Θ(C7)=θ(C7)`.

---

## 4. Files

Scripts:
* `q_structure.py` — S_H construction, exact Q(u) spectrum, all-8 isomorphism
  maps, Aut/stabilizer (full backtracking), orbit association-scheme check,
  complement spectrum, triangles.
* `q_theta_defect.py` — dual LP of Q, w/μ spectrum, flat representation,
  alpha-4 enumeration, greedy 16-set in Q^2, Fourier defects/umbrella tests.
* `q_squared_lp.py` — symmetry-reduced invariant LP for θ(Q^2), primal/dual
  values, active rank/uniqueness.

Outputs: `q_structure.json`, `q_theta_defect.json`, `q_squared_lp.json`
(plus `*_stdout.txt`).

**Status/blockers.** `Θ(Q)=θ(Q)` remains open; no finite-level number is a
proof. The exact 49-vertex structural/spectral/theta data are complete for
this round. The missing asymptotic step is a uniform umbrella/Fourier-defect
lower bound or an explicit extremal family; no product/known-graph reduction
of Q was found.
