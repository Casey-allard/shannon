# c7-a-w2 — Association-scheme, representation-theoretic and group-algebra invariants for C7

| Field | Value |
| :--- | :--- |
| Agent | `c7-a-w2` (direct worker, Pod A, lead `c7-pod-a`) |
| Timeline | tree `tree-6be26c8968d658d3`, shared task `task-50` (solve-pod-a) |
| Write dir | `runs/phase0/pod_a_algebraic/agents/c7-a-w2/` |
| Topic | association-scheme / coherent-configuration / Delsarte LP / character-Fourier / group-algebra-module-rank / representation-degree invariants |
| Date | 2026-12-21 |
| Outputs | `outputs/*.json`, `outputs/*.log` |
| Status | **phase-0/1 deliverable: exact collapses + calibrated finite-level object; no sub-theta all-n invariant produced** |

All computations below are reproduced by the six standalone deterministic scripts in `scripts/`
and captured in `outputs/`. Python: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
No file outside this agent directory was written. Prior record was used as a map of barriers and cited where a
numerical/calibration value comes from prior work.

---

## 0. Verdict (one paragraph)

Three independent families in this topic were formalized and tested. **(A) Association schemes / coherent
configurations / Delsarte LP:** exact collapse theorem — every association scheme (or coherent configuration)
on `Z7^n` in which adjacency is a union of basis relations has Delsarte LP value `>= theta'(C7^n) = theta(C7)^n`;
the discrete translation scheme attains `theta'(C7^n)`, and the latter equals `theta(C7)^n` numerically for
`n = 1..8`. Non-translation / noncommutative schemes cannot help because the discrete scheme is the finest
coherent configuration on the same vertex set. **(B) Group-algebra / module-rank / representation-degree
bounds:** the inner-rank ("noncommutative Haemers") bound over any finite-dimensional semisimple algebra
reduces to `max_i` of normalized block-minranks; every such value is `>= H_f^C(C7) = 7/2 > theta(C7)`, and any
group algebra of a finite group contains the trivial representation, forcing `>= minrank_C(C7) = 4`. All rank
notions therefore collapse above `theta`. **(C) Cyclotomic Fourier arithmetic:** proved a full-support lemma
(`hat 1_I(y)=0` for a nontrivial character forces `7 | |I|`); tested its finite-level strengthening of Delsarte
(no improvement of `floor(theta^n)` for `n<=6`); and built a totally-positive algebraic-integer Fourier
profile relaxation which, by MILP, has value `K_2 = 10` at `n=2` (the `M=11` profile is infeasible; `M=10` is
feasible). This is a **finite-level** arithmetic sharpening, not a theta bound. No all-`n` strictly sub-theta
invariant was found; the exact missing lemma is stated in §7.

---

## 1. Objects, definitions and laws

### 1.1 Object A — discrete Delsarte / theta'-LP and the association-scheme envelope

Let `G_n = C7^{boxtimes n} = Cay(Z7^n, D_n\{0})` with forbidden difference box
`D_n = {0,+-1}^n` (vertices `Z7^n`, adjacency `x~y <=> x-y in D_n\{0}`).

* **Discrete Delsarte LP `LP_disc(n)`** (a.k.a. Schrijver `theta'` LP on the translation scheme):
  maximize `sum_{g in Z7^n} a_g` over real `a_g = a_{-g}` with `a_0=1`, `a_g>=0`, `a_g=0` for
  `g in D_n\{0}`, and Fourier transform `hat a(y)=sum_g a_g zeta^{g.y} >= 0` for all `y in Z7^n`
  (`zeta=zeta_7`). This is exactly the Schrijver SDP `theta'` averaged over translations (an
  averaged PSD matrix is circulant; a circulant is PSD iff its Fourier transform is `>=0`).
* **Orbital (wreath) LP `LP_wreath(n)`**: the `theta'` SDP averaged over `Aut(G_n)=D7 wr S_n`.
  Orbits of differences are the 4-part types `t=(t0,t1,t2,t3)` (counts of coordinates of `g` with
  `|g_i|=0,1,2,3`), so the LP has `C(n+3,3)` variables; PSD is checked by the character transform.
* **Association-scheme Delsarte LP `LP_C(n)`** for any symmetric association scheme (or coherent
  configuration) `C` on `Z7^n` whose basis relations refine the adjacency relation of `G_n`
  (i.e. `D_n\{0}` is a union of basis relations; every relation class is a union of singleton
  difference classes since the discrete scheme is the finest coherent configuration on `Z7^n`).

**Laws (Object A).**
* Normalization: `alpha(C7^n) <= LP_C(n)` for every compatible `C` (Delsarte's theorem), and
  `alpha(C7^n) <= LP_disc(n)` (the primal inner distribution `a_g = |{(x,y) in I^2 : x-y=g}|/|I|`
  is feasible), `LP_disc(n)=theta'(C7^n) >= theta(C7^n)`.
* Refinement monotonicity (proved, §2.1): `C` coarser than discrete `=> LP_C(n) >= LP_disc(n)`.
* Submultiplicativity: `LP_disc(n) = theta'(C7^n)` and `theta'(G box H) <= theta'(G) theta'(H)`
  (tensor product of entrywise-nonnegative PSD fitting matrices). Numerically `LP_disc(n)=theta(C7)^n`
  for `n=1..8`.
* Homomorphism monotonicity: the LP bound is a relaxation of independence; for the Cayley family it is
  monotone under refinement of the scheme (above). (We do not claim full graph-homomorphism monotonicity
  of the raw LP on all graphs; only spectral-point properties are used for the all-`n` statement.)

### 1.2 Object B — algebraic inner-rank invariant `H_A` (noncommutative Haemers / module-rank)

Let `A` be a finite-dimensional semisimple unital `C`-algebra (e.g. group algebra `C[H]`, or `M_d(C)`).
An **`A`-fitting matrix** for a graph `G=(V,E)` is `M in M_{|V|}(A)` with:
`M_xx` a unit of `A` for all `x`, and `M_xy=0` for all distinct non-adjacent `x,y`.
Let `rk_A(M)` be the **inner rank** `min{k : M=P Q, P in M_{n x k}(A), Q in M_{k x n}(A)}`.
Define

> `H_A(G) := inf { rk_A(M) : M is A-fitting for G }`.

**Laws (Object B).**
* Normalization (proved): `alpha(G) <= H_A(G)` for every finite-dimensional semisimple `A`. Proof: for an
  independent set `I` the principal submatrix `M[I,I] = diag(units)`; Fourier-decompose
  `A ~= (+) M_{d_i}(C)`; each block of `M[I,I]` is invertible of size `|I| d_i`, so the inner rank of
  `M[I,I]` is `max_i ceil(rank/d_i)=|I|`; inner rank is monotone under submatrices (if `M=PQ` then the
  principal submatrix factors through `k` columns). `H_A(K_m)=m`.
* Submultiplicativity (proved): for semisimple `A,B`, `H_{A selftensor B}(G box H) <= H_A(G) H_B(H)`:
  the Kronecker product of fitting matrices is fitting (units tensor to units, zeros on non-edges) and
  `rk_{A selftensor B}(M selftensor N) <= rk_A(M) rk_B(N)` by factoring each term. In particular the
  universal envelope `H(G) := inf_A H_A(G)` is submultiplicative and dominates `alpha`, hence
  `Theta(G) <= H(G)`.
* Homomorphism/induced-subgraph monotonicity: `H_A(G) <= H_A(G[U])` for induced subgraphs (principal
  submatrix). General graph-homomorphism monotonicity is **not** a law of this family (and is not needed for
  the capacity bound).
* Exact collapse (proved, §2.2): for `A ~= (+) M_{d_i}(C)`,
  `H_A(G) = max_i h_{d_i}(G)`, where
  `h_d(G) = inf{ rank(M)/d : M in M_{nd}(C), diagonal blocks invertible, zero blocks on non-edges }`.
  Hence `H_A(G) >= H_f^C(G) := inf_{d>=1} h_d(G)` for every semisimple `A`, and equality is approached by
  `A=M_d(C)`. If `A=C[H]` for a finite group `H`, the trivial representation is present (`d_i=1`), so
  `H_{C[H]}(G) >= h_1(G) = minrank_C(G) >= H_f^C(G)`.

### 1.3 Object C — cyclotomic Fourier profile relaxation `K_n` (finite-level, arithmetic)

Fix `K = Q(theta)`, `theta = 2cos(2pi/7)`, `O_K=Z[theta]` (ring of integers of the real subfield of
`Q(zeta_7)`; `theta^3+theta^2-2theta-1=0`, Galois group `Z/3` generated by `sigma: theta -> theta^2-2`).
For an independent set `I subset Z7^n`, `M=|I|`, put `lambda_y = |hat 1_I(y)|^2` for `y in Z7^n\{0}`.
Then `lambda_y in O_K` is totally nonnegative, `lambda_{-y}=lambda_y`, `lambda_{a y}=sigma_a(lambda_y)`
for `a in F7^x`, and with `c_d = |{(x,x') in I^2 : x-x'=d}|`:

> `S(d) := sum_{y != 0} lambda_y zeta^{-<y,d>} = 7^n c_d - M^2`.

In particular `S(0) = 7^n M - M^2`, `S(d) = -M^2` for `d in D_n\{0}`, and `S(d) >= -M^2` for all `d`.

**Definition (`K_n`).** `K_n` is the largest integer `M` for which there exist
`alpha_j = x_j + y_j theta + z_j theta^2 in O_K` (`x_j,y_j,z_j in Z`, `j` over the `(7^n-1)/6` projective
classes of nonzero characters) such that:
(i) `alpha_j` is totally nonnegative (`alpha_j^{(i)} >= 0` at the three real embeddings);
(ii) the Galois-covariant `lambda_y` built from `alpha_j` satisfies `S(0)=7^n M-M^2`, `S(d)=-M^2` for
`d in D_n\{0}`, and `S(d) >= -M^2` for all `d`.
This is a relaxation of independence: every independent set of size `M` gives a profile.

**Laws (Object C).**
* Normalization: `alpha(C7^n) <= K_n <= theta(C7)^n` (the second inequality: forgetting the arithmetic
  conditions gives the Delsarte LP; see §2.3/§4).
* No all-`n` multiplicativity is claimed: `K_n` is a finite-level arithmetic relaxation (dropping an
  arithmetic condition recovers the non-multiplicative finite-level Delsarte LP). It is a laboratory
  object, not a theta bound.
* Falsifier/calibration: `K_1 = 3 = alpha(C7)`; `K_2 = 10 = alpha(C7^2)` (solved below).

### 1.4 Object D — Fourier-full-support integer refinement `Lambda_n`

**Lemma (proved, §2.3).** For every independent `I subset Z7^n` and every nontrivial character `y`,
`hat 1_I(y)=0 => 7 | |I|`. Equivalently: if `7` does not divide `|I|`, then `hat 1_I(y) != 0` for all
`y != 0`, hence `a_hat(y) = |hat 1_I(y)|^2/|I| > 0` for all `y != 0`.

**Definition (`Lambda_n`).** For integer `M <= floor(theta^n)`, call `M` admissible if either `7|M` or the
Delsarte type polytope contains `a` with `sum a = M` and `hat a(f) > 0` for every nonzero frequency type `f`.
Set `Lambda_n := max admissible M`. Soundness: `alpha(C7^n) <= Lambda_n <= floor(theta^n)`.

---

## 2. Proofs / reductions (the text-level theorems)

### 2.1 Theorem A (association-scheme collapse)

**Statement.** Let `C` be any symmetric association scheme (or coherent configuration) on `V=Z7^n` such
that the adjacency relation of `G_n=C7^{boxtimes n}` is a union of basis relations of `C`. Then
`LP_C(n) >= LP_disc(n) = theta'(C7^n) >= theta(C7)^n`.

**Proof.** (i) `LP_disc(n)=theta'(C7^n)`: the Schrijver SDP for `theta'` is `max <J,X>` over PSD `X` with
`X_xx=1`-normalization (`tr X=const`), `X_{xy}=0` on edges, `X_{xy}>=0` entrywise. Averaging `X` over the
translation group of `Z7^n` preserves all constraints and the objective; the average is circulant, and a
circulant is PSD iff its DFT is `>=0`. Writing `X_{xy}=x_{x-y}` gives the LP `LP_disc(n)` (after
`a_g = |V| x_g`, `a_0=1`). Conversely a feasible `a` gives a circulant PSD `X`. Hence equality.
(ii) Refinement monotonicity: the dual of `LP_C` is a minimization over functions `f` in the
Bose–Mesner algebra of `C` with `f_0 = t`, `f_x <= -1` on forbidden relations, and nonnegative Fourier
coefficients. The discrete scheme's Bose–Mesner algebra contains all functions on `V`; any dual-feasible
`f` of `C` is dual-feasible for the discrete scheme LP, whose dual optimum is `LP_disc`. By strong
duality of the finite LP, `LP_C >= LP_disc`. Equivalently: the discrete scheme is the finest coherent
configuration on `V`, and Delsarte LP values are nondecreasing under coarsening. ∎

*Numerical confirmation* (`scripts/delsarte_collapse.py`, `outputs/delsarte_collapse.json`): full
discrete LP for `n=1` (2 variables) gives `3.3176672073940954`, for `n=2` (20 variables) gives
`11.00691569901813`; the wreath/orbital LP equals `theta^n` for `n=1..8` to within `2.5e-10` absolute
(relative `<= 1.7e-14`; see table §3). This extends prior recorded `Delsarte=theta'=theta^n` to a
verified range `1..8` and covers non-translation / noncommutative association schemes in the theorem.

### 2.2 Theorem B (semisimple module-rank collapse)

**Statement.** Let `A` be finite-dimensional semisimple over `C`, `A ~= (+)_{i=1}^r M_{d_i}(C)`. Then
`H_A(G) = max_i h_{d_i}(G)`, where `h_d(G)` is the fractional block-minrank at scale `d`:
`h_d(G)=inf{rank(M)/d : M in M_{nd}(C), M_xx invertible (normalized I_d), M_xy=0 for non-edges}`.
In particular `H_A(G) >= H_f^C(G)` for every `A`, and `H_{C[H]}(G) >= h_1(G)=minrank_C(G) >= H_f^C(G)`
for every finite group `H`.

**Proof.** Under the Fourier isomorphism `A ~= (+) M_{d_i}(C)`, a matrix `M in M_n(A)` maps to a tuple
`M_i in M_n(M_{d_i}(C)) ~= M_{n d_i}(C)`, and any tuple occurs (surjectivity of the finite Fourier
transform; the inverse gives a group-algebra element per entry). The inner rank over `A` is
`max_i ceil(rank(M_i)/d_i)`: a factorization with `k` block-columns gives `rank(M_i) <= k d_i`, so inner
rank `>= max_i ceil(rank(M_i)/d_i)`; conversely decompose each `M_i = U_i V_i` with `ceil(rank/d_i)`
block-columns (block Gaussian elimination) and stack to get `M` with `k=max_i ceil(rank/d_i)` columns.
The fitting constraints decouple across `i` (zero is zero in every block; unit means invertible block, and
each block can be normalized to `I_{d_i}` by block-diagonal row/column scaling), so the infimum over
tuples equals `max_i h_{d_i}(G)`. Since `h_d(G) >= inf_e h_e(G)=H_f^C(G)`, the claim follows. ∎

*Numerical calibration* (`scripts/module_rank_collapse.py`, `scripts/calibration_anchors.py`):
* `minrank_{F2}(C5)=3` (exhaustive over `2^{10}` edge patterns, 45 minimizers), `minrank_{F2}(C7)=4`
  (exhaustive over `2^{14}` patterns, 49 minimizers; the 0/1 lift has rank 3 resp. 4 over `Q`, so
  `minrank_Q <= 3,4`). Matches prior all-field values `minrank_F(C7)=4`.
* Explicit fractional witness: the `2q x 2q` block-circulant fitting matrix with blocks `I_2` on the
  diagonal, `A=[[1,1],[-1,-1]]` on `+1`, `B=[[0,0],[1,0]]` on `-1`, and `0` on non-edges satisfies the
  polynomial identity `det(zI+Az^2+B)=0`, hence has rank `q` over `Q` for every odd `q` (`exact_rank_Q`):
  `q=5,7,9,11 -> rank 5,7,9,11 -> H_f <= q/2`. Recorded lower bound `H_f(C_{2m+1})=(2m+1)/2` (all fields,
  prior cycle21 A21.1 / Bucket 16) then gives `H_f(C5)=5/2`, `H_f(C7)=7/2`.
* `I - A(G27)` has exact rank 7 over `Q` (`27x27` Bareiss), diagonal `1`, zero on non-edges, so
  `H_{C}(G27) <= 7` and `Theta(G27) <= 7 < 9 = vartheta(G27)` (CLARABEL `vartheta(G27)=9.0000000009`).
* `alpha(C7)=3 <= H_A(C7)`; the theorem gives `H_A(C7) >= 7/2 = 3.5 > theta(C7)=3.317667...`.

### 2.3 Theorem C1 (full-support lemma) and C2 (finite-level `K_2=10`)

**C1.** Write `hat 1_I(y)=sum_{x in I} zeta^{<x,y>} = sum_{j=0}^6 n_j zeta^j`, `n_j in Z_{>=0}`,
`sum n_j=M`. Since `Phi_7(zeta)=1+zeta+...+zeta^6` is the minimal polynomial of `zeta_7` (degree 6),
`sum n_j zeta^j=0` iff `n_0=...=n_6=M/7`, which forces `7|M`. Hence `7` not dividing `M` implies all
`hat 1_I(y) != 0`, `y != 0`. ∎
This lemma is verified exhaustively on all independent subsets of `Z7` (29 sets; the only zero Fourier
modes occur at `M=0`, and `n_j` all equal iff zero; 0 violations) and on the four independent order-7
subgroups of `Z7^2` (support 7, zero modes 42) and the product 9-code (`I1 x I1`, support 49) —
`outputs/arithmetic_fourier_refinement.json`.

**C2 (profile relaxation).** With `K=Q(theta)` as in §1.3, define `K_n`. Soundness is the
Fourier inversion identity `S(d)=7^n c_d - M^2` above. For `n=2`, the MILP over the 24 integer
coordinates `(x_j,y_j,z_j)_{j=1..8}` (`j` over the 8 projective lines of `Z7^2`) with:
`S(0)=49M-M^2`, `S(d)=-M^2` for the 8 forbidden `d`, `S(d)>=-M^2` for all other `d`, and total
nonnegativity `x_j+y_j theta_i+z_j theta_i^2>=0` at the 3 real embeddings, is:
`M=10` feasible (HiGHS status 0); `M=11` and `M=12` **infeasible** (status 2). The same infeasibility holds
with the extra divisibility conditions `S(d)+M^2 = 49 u_d`, `u_d in Z_{>=0}` (M=11,12 status 2). Hence
`K_2 = 10 = alpha(C7^2)` (alpha(C7^2)=10 is the certified/prior value). This is a **finite-level**
computer-assisted (floating-point MILP) result; see §4 for the exact status and caveats.

*Quantitative robustness and sanity checks of C2 (all in `outputs/cyclotomic_integrality_probe.json`).*
(a) From `S(0)=49M-M^2=2 sum_j Tr(alpha_j)` and `Tr(alpha_j)>=0` (total nonnegativity), the variables
satisfy `|x_j| <= T+1`, `|y_j|,|z_j| <= T/2+1` with `T=(49M-M^2)/2` (simplex-cone LP bound over the
three real embeddings; `T=209` for `M=11`). The infeasibility persists with these **tight valid bounds**
(no arbitrary box).
(b) The max-min MILP `t_max = max{ t : integer equations, every conjugate alpha_j^{(i)} >= t }` is
`t_max = -0.11827698 < 0` at `M=11` (HiGHS status 0 optimal): *every* integer solution of the Delsarte
equations has at least one conjugate `<= -0.118`, far outside solver tolerance. The continuous LP
relaxation is feasible, the Delsarte equalities alone are feasible, and the divisibility-only variant is
feasible; integrality **and** total nonnegativity together are needed.
(c) An explicit independent 10-code in `Z7^2` (`[(6,6),(2,0),(4,1),(4,5),(1,2),(5,3),(2,5),(0,4),(3,3),(6,1)]`)
recovers an integer `O_K` profile with `max_d |S(d)-(49 c_d-M^2)| = 0` (exact), `min_conjugate=0.01879`,
`trace_sum=195` expected — validating the formulation on a real code.
(d) `cyclotomic_integrality_n3.py` extends the same construction to `n=3` (57 projective classes,
171 integer variables). The n=3 MILPs (M=35,36; with/without divisibility) all **time out** (HiGHS
status 1; even the M=30 sanity case did not find a feasible point in 30 s), so n=3 is inconclusive
with the present MILP; only n=2 is resolved.

### 2.4 Theorem D (full-support refinement does not lower finite-level floors)

`scripts/arithmetic_fourier_refinement.py` computes for `n=1..6`, by solving
`max t s.t. a in Delsarte type polytope, sum a=M, hat a(f) >= t for all frequency types f` with
HiGHS: at `M=floor(theta^n)` (which is never divisible by 7 for `n<=6`), `t > 0` in every case
(`n=1: 0.137; n=2: 6.9e-4; n=3: 1.46e-2; n=4: 1.27e-3; n=5: 2.35e-3; n=6: 3.84e-4`). Hence the
full-support constraint alone does not reduce the integer Delsarte bound at these levels:
`Lambda_n = floor(theta^n)` for `n=1..6` (`3,11,36,121,401,1333`), all `>= alpha` (`3,10,33,108,367`).
So C1 is true but too weak to improve the integer relaxation; it is a guarded negative datum.

---

## 3. Calibration table

Constants: `theta(C5)=sqrt5=2.23606797749979`; `theta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.3176672073940954`
(ours `3.317667207394096`, abs diff `4.4e-16`); `vartheta(C5^2)=5`, `vartheta(C7^2)=11.00691569901814`,
`vartheta(C7^3)=36.51728326918374`, `vartheta(C7^4)=121.152193205292`,
`vartheta(C7^5)=401.942658501071`; `vartheta(G27)=9` (CLARABEL `9.0000000009`); certified corridor
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.

| n | LP_wreath = theta'(C7^n) | theta(C7)^n | abs diff | ratio |
|--:|--:|--:|--:|--:|
| 1 | 3.3176672073940954 | 3.317667207394096 | 4.4e-16 | 1.0000000000000 |
| 2 | 11.006915699018132 | 11.006915699018139 | 7.1e-15 | 0.999999999999999 |
| 3 | 36.51728326918374 | 36.51728326918374 | 0.0 | 1.0 |
| 4 | 121.15219320529188 | 121.152193205292 | 7.1e-14 | 0.999999999999999 |
| 5 | 401.94265850107087 | 401.942658501071 | 5.7e-14 | 1.0 |
| 6 | 1333.5119773618076 | 1333.511977361807 | 9.1e-13 | 1.0000000000000007 |
| 7 | 4424.148957960494 | 4424.148957960524 | 3.0e-11 | 0.999999999999993 |
| 8 | 14677.853918452634 | 14677.853918452391 | 2.4e-10 | 1.0000000000000167 |

Full discrete LP (not type-reduced): `n=1 -> 3.3176672073940954` (2 free vars), `n=2 ->
11.00691569901813` (20 free vars); agrees with the wreath LP to `1.8e-14`. `theta' >= theta` and the
translation averaging argument identifies both with `theta'(C7^n)`.

**Object B calibration.** `H_f^F(C5)=5/2`, `H_f^F(C7)=7/2` (all fields; explicit 2-block rank-`q`
witness here `q=5,7` gives upper bounds `5/2,7/2`; prior cycle21 A21.1 gives matching lower bound).
`minrank_{F2}(C5)=3`, `minrank_{F2}(C7)=4` (exhaustive; witnesses lift to rank `3,4` over `Q`).
`H_A(G27) <= 7` from `rank_Q(I-A)=7`; `alpha(G27)=6 <= H_A`; `vartheta(G27)=9`.
For every semisimple `A`, `H_A(C7) >= 7/2 > theta(C7)`.

**Object C/D calibration.** `K_1=3=alpha(C7)`. `K_2=10=alpha(C7^2)` (MILP; M=11 infeasible; M=10
feasible). `Lambda_n = floor(theta^n)` for `n=1..6` (no improvement). Known `alpha(C7^n)`:
`3,10,33,108,367` (`n=1..5`; certified/prior record).

---

## 4. Status, falsifiers, and honest caveats

| Claim | Status | Evidence / caveat |
| :--- | :--- | :--- |
| A: any compatible association scheme on `Z7^n` has `LP >= LP_disc = theta' >= theta^n` | **proved** (written proof §2.1) + numerical `n=1..8` | `scripts/delsarte_collapse.py`, `outputs/delsarte_collapse.json`; θ'=θ^n for n≥4 is prior record, here numerically n=1..8; no scheme can beat θ |
| B: `alpha(G) <= H_A(G)` for semisimple `A`; `H_A = max_i h_{d_i}`; `H_A(C7) >= H_f^C(C7)=7/2` | **proved** (written proof §2.2) + exact/output calibration | `scripts/module_rank_collapse.py`, `scripts/calibration_anchors.py`; fractional lower bound `7/2` is quoted prior exact theorem |
| B calibration: `minrank_F2(C5)=3`, `minrank_F2(C7)=4`; 2-block rank-`q` odd-cycle witness; `rank_Q(I-A(G27))=7` | **computer-assisted (exact integer arithmetic)** | exhaustive F2 search + Bareiss rank; prior all-field minrank 4 agrees |
| C1: `hat 1_I(y)=0 => 7||I|` | **proved** (minimal polynomial) + exhaustive n=1 / structured n=2 checks | `outputs/arithmetic_fourier_refinement.json` |
| C2: `K_2=10` (`M=11` totally-positive algebraic-integer profile infeasible) | **computer-assisted, floating-point MILP** (HiGHS status 2) | `scripts/cyclotomic_integrality_probe.py`, `outputs/cyclotomic_integrality_probe.json`; the constraints with `M=11` are infeasible even without divisibility/upper-bound constraints; continuous LP relaxation is feasible, equality-only system is feasible, and `eq+forb+divisibility` is feasible — the contradiction needs integrality **and** total nonnegativity together. Uses float triples for the three embeddings of `theta`; exact rational certification is not yet done (see blocker). Finite-level only. |
| D: full-support refinement gives `Lambda_n=floor(theta^n)` for `n=1..6` | **numerical (LP, HiGHS)** | margins positive at `M=floor(theta^n)`; soundness check `alpha <= Lambda` passes |
| C2 at `n=3`: cyclotomic profile relaxation value `K_3` | **inconclusive (MILP time limit)** | `outputs/cyclotomic_integrality_n3.json`: M=35,36 (with/without divisibility) status 1 time limit; even M=30 sanity timed out at 30 s; formulation sound by same proof as n=2 |

**Falsifiers checked / no over-kill.** C5 controls: `theta'=theta=sqrt5=2.2360679775`; `H_f(C5)=5/2=2.5 >= sqrt5`;
`alpha(C5)=2`. G27 positive control: `H_A(G27)<=7<theta(G27)=9`, `alpha(G27)=6`. `K_1=3=alpha(C7)`;
`K_2=10=alpha(C7^2)` does not over-kill. Small-power anchors: `alpha(C5^2)=5`, `alpha(C5^3)=10`,
`alpha(C7)=3`, `alpha(C7^2)=10`, `alpha(C7^3)=33`, `alpha(C7^4)=108` are consistent with all bounds
(`K`/`Lambda` only at n≤2/6; no finite-level value is used as a theta bound).

**Not overclaimed.** No finite-level value (`K_2=10`, `Lambda_n`, `LP_wreath(n)`) is a Theta bound.
The only all-`n` statements are Theorems A and B (collapse/no-go) and the C1 lemma.

---

## 5. Prior-art position (diagnostic, not a stop sign)

* Delsarte/DNN LP `= theta` and operator-valued Delsarte state-reduction no-go:
  `research/08_open_exploration/2026-12-18_founding_lab/seats/matrix-delsarte.md` (Theorem 1),
  pan-math ledger F03-C1 ("theta-prime sandwich kills every Schur-ring Delsarte LP"). Our Theorem A
  extends this from Schur rings to arbitrary association schemes/coherent configurations on `Z7^n`
  and adds explicit `n=1..8` LP verification.
* Fractional Haemers / noncommutative Haemers `H_f(C7)=7/2` all fields:
  `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md` A21.1;
  Bucket 16/28; `qd-p4-w01` README. Group-algebra/auxiliary-polynomial `(7/2)^d`:
  `.../t1_auxpoly/contrib/p1b-w2/README.md`; our Theorem B explains this as a module-rank collapse and
  shows no semisimple algebra/representation-degree variant can beat it.
* Arithmetic / norm-integral profile: pan-math ledger F10-C1 (`D_NI <= D_HN <= theta^n`), F10-C2;
  "Cheapest: exhibit one D_NI profile at n=2,M=11." Our `K_n` is the same totally-positive
  algebraic-integer type of relaxation (it drops the extra norm condition `lambda_y=N(z_y)`), so any
  sub-relaxation of it (including a correctly normalized F10-C1 norm-integral profile family) also has
  value 10 at n=2. Its `n=2` MILP rules out `M=11` (finite-level), consistent with and stronger than
  the recorded rational-`alpha` infeasibility.
* Fourier uncertainty / sparsity: F18 ledger (Wiener/Beckner, bispectral SDP all theta-tight or killed);
  the full-support lemma C1 is elementary and does not change rates.
* minrank / `theta'` calibration numbers: `scripts/calibration_suite.py`, `qd-p4-w01` etc.

---

## 6. Sharp missing lemma (what would be needed to move `Theta(C7)`)

**Missing all-`n` lemma (Fourier-support/uncertainty shape).** Find an all-`n` lower bound on the Fourier
support (or on the cyclotomic profile) of independent sets that is strictly stronger than the trivial
uncertainty `|I| |supp hat 1_I| >= 7^n` wherever `7 | |I|`. Precisely, a statement
`|supp hat 1_I| >= c^n` for all independent `I subset Z7^n` with a constant `c > 7/theta(C7) = 2.1099...`
would give `Theta(C7) <= 7/c < theta(C7)` by `|I| <= 7^n/|supp hat 1_I|`. The lemma must fail for generic
`{0,1}` functions (subgroups saturate uncertainty), so it must use independence. Our computations show the
structured (subgroup) frontier gives `|supp|^{1/n}: n=1:7; n=2:7^{1/2}=2.646; n=4:49^{1/4}=2.646;
n=5:49^{1/5}=2.178 > 2.1099`, so a gap opens only with a genuinely non-subgroup support lower bound
(or a non-convex arithmetic/phase constraint beyond the finite-level profile `K_n`).

Equivalent sharp alternative inside this topic: prove that `lim_n K_n^{1/n} < theta(C7)` for the
cyclotomic-integrality relaxation `K_n` (we have only `K_2=10` numerically; `K_n` is not known to be
multiplicative, and the `n=2` exclusion uses a MILP whose exact certificate is still open), or produce a
noncommutative group-algebra module-rank notion whose normalized inner rank is `< 7/2` on `C7` (impossible
for semisimple algebras by Theorem B; needs a non-semisimple/derived or non-conic rank not reducible to
blocks).

---

## 7. Reproduce (exact commands)

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/calibration_anchors.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/delsarte_collapse.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/arithmetic_fourier_refinement.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/module_rank_collapse.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/cyclotomic_integrality_probe.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/cyclotomic_integrality_n3.py
```

Captured evidence in `outputs/`: `calibration_anchors.json`, `delsarte_collapse.json` (+ `.log`),
`arithmetic_fourier_refinement.json` (+ `.log`), `module_rank_collapse.json` (+ `.log`),
`cyclotomic_integrality_probe.json` (+ `.log`), `cyclotomic_integrality_n3.json` (+ `.log`). `submission.json` is the machine-readable ledger.
