# W4 — Beyond closed families: noncommutative rank, matrix-norm fitting, and PSD box rank

**Worker:** `c7-pod-s/c7-s-w4` (Pod S spectral, Phase 0)
**Date:** 2026-12-21
**Write scope:** `runs/phase0/pod_s_spectral/w4_beyond_closed/` only.
**Mission:** look for genuinely new multiplicative graph parameters / spectral points
outside the closed conic and rank families, define them precisely, prove or falsify their
laws, and calibrate them on C5, C7, C7² and G27.

## 0. Bottom line

No new sub-`theta` submultiplicative graph parameter was found. The track produced three
clean structural theorems and one exact conditional lead.

1. **Free-skew-field (noncommutative) Haemers fitting collapses exactly.**
   For every field `F`, allowing arbitrary noncommutative-polynomial fitting matrices and
   taking their inner rank over the free skew field gives exactly the ordinary Haemers
   minrank: `H_nc^F(G) = H^F(G)`. The fractional/blow-up version is exactly the fractional
   Haemers bound, `H_f^F(C7) = 7/2` for every field. `H_nc^F(C7)=4`, so this is dead as a
   below-`theta` point. (Upgrades prior Cycle 28 linear-pencil analysis to arbitrary
   free-algebra entries and gives the exact equality, not just a bound.)
2. **Matrix-norm fitting is obstructed by trace/Frobenius identities.** Any *unitarity
   invariant* norm multiplicative under Kronecker products gives the graph-independent
   value `||I_n|| >= n` on every `n`-vertex graph (C5: >=5, C7: >=7, G27: >=27; nuclear-norm
   SDP confirms 5 and 7). Absolute norms and the `l_inf->l_2`, `l_2->l_1` norms also give
   exactly `n` (via `E_sign ||M x||_2^2 = ||M||_F^2 >= n`). The `l_inf->l_1`, `l_2->l_1`,
   `l_inf->l_2` norms have exact integer counterexamples to Kronecker multiplicativity.
3. **PSD sign-rank / box rank `Phi_Box(G)=1+r_+(G)` is nonconic, exact-calibrated, and
   exactly nonmultiplicative.** `Phi_Box(C5)=Phi_Box(C7)=3` (regular-polygon rank-2
   Grams). `Phi_Box(C7^2) in [10,11]`, certified by exact `alpha(C7^2)=10` and an exact
   integer rank-10 Gram matrix. Both `sqrt(10)` and `sqrt(11)` lie below `theta(C7)`, so the
   **finite-level** n=2 bound is below `theta^2`. But `Phi_Box(C7^2) >= 10 > 9 =
   Phi_Box(C7)^2`: multiplicativity already fails at C7 -> C7². Numerically
   `r_+(G27) >= 8`, so `Phi_Box(G27) ~ 9 > 7`, also failing the G27 calibration gate.
4. **One sharp conditional lead (CB).** If the all-`n` inequality
   `1 + r_+(C7^{boxtimes 2k}) <= 11^k` holds for every `k>=1`, then
   `Theta(C7) <= sqrt(11) = 3.3166247903554 < theta(C7) = 3.3176672073940954`.
   Only `k=1` is verified (by the exact rank-10 Gram certificate). No proof, no falsifier
   yet; this is the single missing lemma of the track.

## 1. Certified calibration base used throughout

All graphs are finite simple. `G boxtimes H` is the strong product. Values were recomputed
here by two independent methods where numerical/exact:
`alpha` by a bitset branch-and-bound maximum-clique search on the complement and by
`scipy.optimize.milp` (HiGHS); theta by CLARABEL and SCS SDP solves and the closed-form
values. Outputs: [calibration.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/calibration.json>),
[exact_witnesses.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/exact_witnesses.json>).

| graph | `alpha` | `theta` | plain Haemers `minrank` | fractional Haemers | `Phi_Box` |
|---|---:|---:|---:|---:|---:|
| C5 | 2 | `sqrt5 = 2.2360679775` | 3 | 5/2 | 3 |
| C7 | 3 | `7cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954` | 4 | 7/2 | 3 |
| C7² | 10 | `11.0069156990` | >=12 (prior) | `(7/2)^2 = 12.25` | in [10,11] |
| G27 = srg(27,10,1,5) | 6 | 9 | <=7 (explicit `I-A`, rank 7) | — | ~9 (numerical) |

Corridor: `3.2588407547461085 < Theta(C7) <= theta(C7)`.
Exact minrank over F2 by exhaustive search over all nonsymmetric fitting matrices:
C5 = 3 (45 rank-3 matrices), C7 = 4 (49 rank-4 matrices); symmetric exhaustions coincide.
C7's rank-4 witness is simply `I + E01 + E10 + E23 + E32 + E45 + E54` (three disjoint edge
blocks plus one singleton), rank 4 over Q and over every tested field. C5 uses
`I + E01 + E10 + E23 + E32`, rank 3. For G27, `I - A` has rank 7 over Q, F2, F7, F101.

## 2. Candidate (a): noncommutative rank / free-skew-field fitting

### 2.1 Definition and laws

Let `F` be a field, `G` a graph on `n` vertices, `R = F<x_1,...,x_m>` the free associative
algebra and `K` its universal skew field of fractions (the free skew field, Cohn). Define

```
H_nc^F(G) = min { rank_K(M) : M in M_n(R),
                 M_ii != 0 for all i,  M_ij = 0 whenever i!=j is a non-edge of G }.
```

Here `rank_K` is the inner rank over the free skew field, equivalently
`n - max_{U <= F^n} (dim U - dim A(U))` for a linear pencil (Fortin--Reutenauer), and
computable by operator scaling (Garg--Gurvits--Oliveira--Wigderson).

**Theorem 2.1 (collapse to ordinary Haemers minrank).** For every field `F` and graph `G`,

```
H_nc^F(G) = H^F(G) = min { rank_F(A) : A in M_n(F), A_ii != 0,
                                     A_ij = 0 for i!=j non-edges }.
```

*Proof.* `(<=)` Constant matrices are allowed in `M_n(R)` and have the same rank over `K`
and `F`. `(>=)` Let `M` be a feasible free-algebra matrix with `rank_K(M)=r`. Over the
free skew field `K`, `M = B C` with `B in M_{n x r}(K)`, `C in M_{r x n}(K)`. Choose a
generic scalar point `a in F^m` avoiding the finitely many poles of the rational entries
of `B,C` and the zero sets of the nonzero polynomials `M_ii`. Then `M(a)` is a fitting
matrix over `F` and `M(a) = B(a) C(a)` has `rank_F(M(a)) <= r`. Taking the infimum gives
`H^F(G) <= H_nc^F(G)`. QED.

**Corollary 2.2 (fractional / blow-up / weighted version).** With `G[Kbar_k]` the blow-up
replacing every vertex by an independent `k`-set,

```
H_nc,f^F(G) := inf_{k>=1} H_nc^F(G[Kbar_k]) / k = inf_k H^F(G[Kbar_k]) / k = H_f^F(G).
```

**Laws.** Validity `alpha(G) <= H_nc^F(G)` has a direct proof: for an independent set `I`,
`M[I,I]` is diagonal with nonzero entries, hence invertible over `K`, so `|I| <= rank_K(M)`.
Submultiplicativity follows from Theorem 2.1 and the classical Kronecker construction
`M fitting G, N fitting H => M tensor N fitting G boxtimes H`. Normalization is the
rank-type one: `H_nc(K_n)=1`, `H_nc(Kbar_n)=n`. Monotonicity is not needed for the
obstruction; it is inherited only as far as the classical Haemers bound has it.

### 2.2 Calibration and verdict

`H_nc^F(C5)=3`, `H_nc^F(C7)=4`, `H_nc^F(G27)<=7` (explicit `I-A`), and
`H_nc,f^F(C5)=5/2`, `H_nc,f^F(C7)=7/2` for every field. The fractional witnesses for
k=2 are explicit clique-cover incidence Gram matrices: for C5 a 10x10 matrix of rank 5,
for C7 a 14x14 matrix of rank 7, verified over Q, F7 and F101. (Lower bounds
`H_f^F(C7)=7/2` are the prior all-field theorem A21.1; the existence of these rank-5 /
rank-7 blow-up witnesses gives the matching upper bounds.)

Verdict: **KILLED**. It collapses exactly to the closed ordinary/fractional Haemers
family; on C7 it gives 4 (integer) or 7/2 (fractional), both above `theta(C7)`.

Prior diagnostic overlap: Cycle 28 `Thm A28.1` already tested random blown-up pencils and
linear pencils with invertible/rank-deficient diagonal blocks and found no escape. Our
Theorem 2.1 settles the arbitrary free-algebra version in one line via scalar
specialization.

## 3. Candidate (c): matrix-norm fitting bounds

For a norm `||.||` on square matrices define the fitting parameter

```
F_||.||(G) = inf { ||M|| : M_ii = 1 (all i),  M_ij = 0 for all i!=j non-edges }.
```

For an independent set `I`, `M[I,I]=I_|I|`. If the norm is monotone under principal
submatrices, multiplicative under Kronecker products, and `||I_k|| >= k` (or a fixed power
`beta` makes `||I_k||^beta >= k`), then `F` is a valid submultiplicative upper bound on
`Theta`. (The normalisation `M_ii=1` is forced: without it scaling makes the infimum 0.)

### 3.1 Unitarily invariant norms: exact obstruction

**Theorem 3.1.** Let `||.||` be a unitarily invariant norm with
`||M tensor N|| = ||M|| ||N||` (all Schatten p-norms, 1<=p<inf, are examples; the
p=inf spectral norm satisfies multiplicativity but has `c_n=1`, so it is invalid for
dominating `alpha`). Put
`c_n = ||I_n||`. Then for every `n x n` matrix `M` with `M_ii=1`:

```
||M|| >= (c_n/n) ||M||_* >= (c_n/n) |tr M| = c_n,
```

where `||.||_*` is the nuclear norm. Hence `F_||.||(G)=c_n` for **every** `n`-vertex graph
(the identity attains it). Validity on the edgeless graph `Kbar_n` (alpha=n) forces
`c_n >= n`. For normalized Schatten p, `c_n=n^{1/p}` and the valid power form is
`F_p(G)=min ||M||_{S_p}^p`, equal to `n` on every n-vertex graph.

*Proof of the inequality.* A unitarily invariant norm is `phi(sigma(M))` for a symmetric
gauge `phi` with `phi(1^n)=c_n`. Averaging the singular-value vector over permutations and
using convexity and symmetry gives `phi(sigma) >= phi((||sigma||_1/n) 1^n) =
(c_n/n)||sigma||_1`. Finally `||sigma(M)||_1 >= |tr M| = n`. QED.

All such bounds are dead: C5 >=5, C7 >=7, G27 >=27. Numerically the nuclear-norm SDP gives
`5.0` on C5 and `7.0` on C7 with CLARABEL and SCS (see
[matrix_norm_fitting.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/matrix_norm_fitting.json>)).

### 3.2 Absolute / Frobenius / classical `l_p -> l_q` norms

* Any absolute norm (depending only on `|M_ij|` and entrywise monotone) has
  `||M|| >= ||I_n|| >= n` for diag-1 `M`; same conclusion.
* For `||.||_{inf->2}` and `||.||_{2->1}`:
  `||M||_{inf->2}^2 = max_{x in {+-1}^n} ||M x||_2^2 >= E_x ||M x||_2^2 = ||M||_F^2 >= n`.
  The identity attains `n`. So `F(G)=n` on every n-vertex graph (C5=5, C7=7). The same
  holds for `||.||_{2->1}` since it is the transpose norm.
* Exact nonmultiplicativity witnesses (integer matrices, all norms here are squared norms):
  * `l_2 -> l_1` and `l_inf -> l_2`: with
    `A = [[-1,1,-1],[-1,1,1],[1,1,-1]]`,
    `B = [[-1,1,-1],[1,-1,-1],[1,1,-1]]`,
    `||A||^2=11`, `||B||^2=11`, `||A tensor B||^2=129 > 121`.
  * `l_inf -> l_1`: for `H2 = [[1,1],[1,-1]]`, `||H2||=2`, `||H2 tensor H2||=8 > 4`.
* Identity norms `||I_k||_{p->q}` for `p,q in {1,2,inf}`: only
  `(inf,1)` grows as `k`, `(2,1)` and `(inf,2)` grow as `sqrt(k)`; all other pairs give 1
  (so cannot bound alpha). See
  [norm_multiplicativity.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/norm_multiplicativity.json>)
  and [linfty2_fit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/linfty2_fit.json>).

Verdict: **KILLED** for the whole matrix-norm-fitting family tested (unitary/absolute/
Frobenius/classical operator norms): either the value is graph-independent `n`
(>=5 on C5, >=7 on C7) or the norm is exactly nonmultiplicative.

## 4. Candidate (c): PSD sign-rank / box parameter `Phi_Box`

### 4.1 Definition, validity, exact values

```
r_+(G) = min { rank X : X >= 0 PSD,  X_uv < 0 for every non-edge u != v },
Phi_Box(G) = 1 + r_+(G).
```

`alpha(G) <= Phi_Box(G)` (Stage-27 Thm 3.1; proof: a Gram matrix of an independent set is
a PSD matrix with all off-diagonals strictly negative, hence is an irreducible singular
M-matrix with nullity at most 1, so its rank is at least `|I|-1`).

Exact values:
* `Phi_Box(C5)=Phi_Box(C7)=3`. Upper: the regular pentagon / heptagon unit vectors in R²
  have inner products `cos(2 pi d/n)`, negative on non-edges (d=2 for C5; d=2,3 for C7);
  the Gram matrix has rank 2 and nonedge entries `cos(4pi/5)<0`, `cos(4pi/7)<0`,
  `cos(6pi/7)<0`. Lower: `Phi_Box >= alpha`; for C7 this already gives `r_+ >= 2`. For
  C5, rank 0 is impossible and rank 1 would write `X_uv = u_u u_v`, requiring a 2-coloring
  of the non-edge graph (a 5-cycle) with signs opposite on every edge, impossible since it
  is non-bipartite. Hence `r_+(C5)=2` too.
* `alpha(C7^2)=10`, so `Phi_Box(C7^2) >= 10`. The prior rank-10 real witness was
  re-verified and rounded to an **exact integer Gram certificate**:
  `V_int = round(10^6 V)` (49x10), `G_int = V_int V_int^T`; every non-edge entry is
  strictly negative (maximum `-16,348,207,668 < 0`, i.e. `-0.016348` in scaled units),
  every diagonal entry is positive, and `rank_{F_1000003}(V_int)=10`, so rank over Q is
  10. Hence `Phi_Box(C7^2) <= 11` and `Phi_Box(C7^2) in [10,11]`.
  Output: [signrank_r10_integer_certificate.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/signrank_r10_integer_certificate.json>).
* `sqrt(10)=3.1622776602` and `sqrt(11)=3.3166247904` are both strictly below
  `theta(C7)=3.3176672074`; the interval for `Phi_Box(C7^2)` is entirely below
  `theta(C7)^2=11.0069156990`.
* **G27 probe (numerical, not certified):** L-BFGS on unit-row Grams for the 216
  non-edges of `srg(27,10,1,5)` finds no strictly negative margin at rank 6
  (best max inner product +0.00424) or rank 7 (+0.00544), and finds a strictly negative
  rank-8 representation (best max non-edge inner product -0.1199). Thus
  `r_+(G27)=8` numerically, `Phi_Box(G27)~9 > 7`, failing the `<=7` G27 calibration gate.
  Output: [g27_box_probe.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/g27_box_probe.json>).

### 4.2 Exact nonmultiplicativity and the CB missing lemma

`Phi_Box(C7)=3` while `Phi_Box(C7^2) >= alpha(C7^2)=10 > 9 = Phi_Box(C7)^2`. Thus
`Phi_Box` fails the strong-product submultiplicativity axiom exactly (no numerics needed:
only the exact `alpha(C7^2)=10` and `Phi_Box(C7)=3`). Hence `Phi_Box(C7^n)^{1/n}` cannot
be promoted to a spectral point by submultiplicativity, and the finite-level `sqrt(11)`
is *not* an upper bound on `Theta(C7)` without an all-`n` closure.

**Conditional lead CB (the one live object).**
```
(CB)   1 + r_+(C7^{boxtimes 2k}) <= 11^k   for every integer k >= 1.
```
If (CB) holds, `alpha(C7^{2k}) <= 11^k` for all k, and since
`alpha(C7^{2k})^{1/(2k)} -> Theta(C7)` along the even subsequence,
```
Theta(C7) <= sqrt(11) = 3.3166247903554 < theta(C7) = 3.3176672073940954.
```
(CB) is verified only at k=1 by the exact rank-10 Gram certificate. It is *not* implied by
any known product law; its first nontrivial test is k=2 (`C7^4`, 2401 vertices;
`Phi_Box(C7^4)` would have to be <=121). The relative gap is tiny:
`theta(C7)^2 / 11 = 1.0006288`. Falsifier: any k>=2 with `1+r_+(C7^{2k}) > 11^k`.
This is the single most important missing lemma / falsifier of this track.

## 4bis. Candidate (b): operator-scaling capacity / quantum and free theta variants

These are not genuinely different from the closed quantum/tracial points.

* **Operator-scaling capacity.** Garg--Gurvits--Oliveira--Wigderson operator scaling decides
  and computes the noncommutative rank (inner rank) of a symbolic matrix via shrunk
  subspaces; the Kempf--Ness capacity potential has the same invariant. Applied to a graph
  fitting pencil it is exactly `H_nc^F`, which Theorem 2.1 identifies with ordinary
  Haemers minrank. On C7 this is 4 (or 7/2 after blow-up/fractionalization). No independent
  spectral point emerges.
* **Operator-valued orthonormal representations / completely positive theta.** The DSW
  quantum theta of the noncommutative graph `S_G = span{|i><j| : ij in E(G)}` is the
  classical Lovasz theta on classical graphs; the Gribling--Li Haemers bound for
  noncommutative graphs generalizes the complex Haemers bound; its fractional real/complex
  versions and the tracial Haemers bound are prior closed spectral points with C7 values
  `>=7/2` (tracial/fractional/tracial-Haemers) or `>=theta` (theta/quantum functionals/
  Petz--Renyi continuum). The prior repo records all of them as `>=theta` on C7, with the
  quantum/tracial/Tsallis family sealed in `STATE_SYNTHESIS.md` family 1--2.
* **Verdict.** KILLED by reduction to Theorem 2.1 and prior closed-family results; no
  calibration computation is needed beyond the exact values already listed.

## 5. Quick-kill ledger for remaining candidate directions

Machine-readable version: [ledger.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/ledger.json>).

| candidate | status | exact reason |
|---|---|---|
| Free-skew-field / nc-rank fitting `H_nc^F` | **KILLED** | Theorem 2.1: `H_nc^F = H^F`; C7 = 4, fractional = 7/2 > theta |
| Fractional/weighted/blow-up nc-rank | **KILLED** | equals fractional Haemers, 7/2 on C7 for all fields |
| Integer-valued rank-like parameters (Boolean, tropical, slice, partition, orthogonal rank, plain Haemers) | **KILLED** | integer dichotomy: `phi(C7)^2 >= alpha(C7^2)=10 => phi(C7)>=4 > theta`; no monotonicity needed |
| Half-integer rank-like parameters | **KILLED** | `phi(C7) >= 7/2 = 3.5 > theta` |
| Unitarily invariant norm fitting (Schatten p, nuclear, Frobenius, ...) | **KILLED** | Theorem 3.1: value = `||I_n|| >= n` on every n-vertex graph |
| Absolute / entrywise-monotone norms | **KILLED** | `||M|| >= ||I_n|| >= n` for diag-1 fitting M |
| `l_inf->l_2`, `l_2->l_1` fitting | **KILLED** | moment bound gives value n; independently nonmultiplicative (11,11 -> 129) |
| `l_inf->l_1` fitting | **KILLED** | nonmultiplicative: `||H2||=2`, `||H2 tensor H2||=8>4`; nonmultiplicativity alone kills |
| `l_p->l_q` with p=q or q>p | **KILLED** | `||I_k||=1`, so cannot dominate `alpha` for any power; no alpha growth |
| PSD sign-rank / `Phi_Box` | **DEAD as spectral point; live only via CB** | exact nonmultiplicativity `Phi_Box(C7^2)>=10>9`; C7² in [10,11]; G27 ~9 >7; needs all-`n` CB |
| Fractional independence / clique-cover LP (`alpha_f`, `chi_bar_f`) | **KILLED** | exact C7 value 7/2 (uniform LP solution and edge-sum dual) |
| Korner/chromatic graph entropy, guessing number, `alpha*` | **KILLED** (prior closed) | lock at `alpha*(C7)=7/2` or log(7/2) rates; no sub-theta point |
| Quantum/noncommutative-graph theta, nc-graph Haemers, fractional real/complex/tracial Haemers | **KILLED** (prior + literature) | classical C7 values are `>= theta` or `>=7/2`; operator scaling only computes nc-rank, which is covered by Theorem 2.1 |
| Inertia bound | **NOT A CANDIDATE** | only supermultiplicative under strong product; cannot upper-bound Theta |
| Hoffman ratio bound | **NOT NEW** | equals theta on vertex-transitive C7 |
| Chaitin/min-entropy/covering-entropy functionals | **NO CANDIDATE** | no submultiplicative product law identified; entropy-type functionals already closed in prior campaigns |

Prior-art anchors (read-only, diagnostic):
[spectral_synth README](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md>),
[STATE_SYNTHESIS.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/06_socratic_steps/socratic_step21_breakthrough/00_REVIEW/STATE_SYNTHESIS.md>),
[Cycle 28 algebra report](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra.md>),
[classical-spectral-point-vs-entanglement](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md>),
[PSD sign-rank campaign](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/README.md>),
[pod2-w20 rank-asymmetry audit](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w20/README.md>),
[WORKING_STATE.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/memory/WORKING_STATE.md>).

Literature used only for framing: Gribling–Li, *The Haemers bound of noncommutative
graphs* ([arXiv:2002.02743](https://arxiv.org/abs/2002.02743)); Bukh–Cox, *On a fractional
version of Haemers' bound* ([arXiv:1802.00476](https://arxiv.org/abs/1802.00476)); Vrana,
*Probabilistic refinement of the asymptotic spectrum* ([arXiv:1903.01857](https://arxiv.org/abs/1903.01857)).

## 6. What is new here / what the lead should take

* **New clean theorem:** `H_nc^F(G)=H^F(G)` for arbitrary free-algebra polynomial fitting
  matrices (not only linear pencils), plus the exact fractional collapse. This closes
  noncommutative-rank fitting as a route in one statement.
* **New clean theorem:** unitarily invariant Kronecker-multiplicative norm fitting is
  constant `||I_n||>=n` on all n-vertex graphs; absolute/Frobenius/`l_inf->2`/`l_2->l_1`
  norms give exactly `n`. Exact interior counterexamples kill the remaining `l_p->l_q`
  growth norms.
* **New exact certificate and exact obstruction for `Phi_Box`:** exact integer rank-10
  Gram for C7²; exact nonmultiplicativity at C7; numerical G27 domination. The remaining
  conditional object is CB, with a sharp missing all-`n` lemma/falsifier.
* **No candidate in this track passes all gates** (C5 not over-killed, G27 <=7, C7 < theta
  with submultiplicativity). Recommendation to the lead: do not spend more compute on
  noncommutative-rank fitting or matrix-norm-fitting; CB is a falsifiable but fragile
  finite-level lead if Pod S wants to keep one.

## 7. Reproduction

Run from this directory (all commands use the mandated CPU-only, no-bytecode rule):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exact_witnesses.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/certify_signrank_r10.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/psd_signrank_box.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/matrix_norm_fitting.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/norm_multiplicativity.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/linfty2_fit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/g27_box_probe.py
```

Scripts are in [scripts/](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/scripts>) and
all JSON outputs are in [outputs/](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w4_beyond_closed/outputs>).
No files were written outside this worker directory; all prior campaigns and protected
paths were read-only.
