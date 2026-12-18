# theta-stability — near-equality stability and arithmetic rounding (task-4)

**Tree:** tree-e66fae5b61591497 · **Seat:** theta-stability · **Date:** 2026-12-17
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.

## 0. Verdict

No new all-n obstruction survives from the theta-SDP optimal solutions, rank, integrality,
cubic irrationality, or complementary-slackness stability. Moreover two natural readings of
the stability programme are logically invalid: (i) a constant positive fraction gap
1 - |C|/θⁿ ≥ c does **not** imply Θ<θ (Cycle-7 Rule #1); (ii) Fekete's theorem does not
imply that Θ=θ supplies codes with 1 - |C|/θⁿ → 0 (the R0 premise). The SDP stability
identity is exact, but it is a reformulation of 1 - |C|/θⁿ, not an independent inequality.

What is new here:
* exact optimal-solution audit for C5, C7, C5², C7² (unique n=1 optima; unique n=2 dual;
  full primal face dimensions; the real translation-invariant C7² face has vertex rank 9);
* an explicit **rank-8 real theta-optimal matrix for C7²**, below the product-umbrella rank 9;
* the sharp spectral bracket and a scalar-feasible distribution showing the R0 constraints
  allow constant out-of-kernel mass with exponentially small gap;
* a precise statement of the missing lemma (it is the target exponential upper bound itself).

All scripts/results: research/08_open_exploration/2026-12-18_founding_lab/checks/theta-stability/
(theta_sdp_solutions.py|json, stability_checks.py|json, rank8_factor_c7sq.npy, README.md).

## 1. What the theta SDP optima actually are

Let b∈{5,7}, A=A(C_b), c=(2cos(π/b))^{-1},
F=I+cA, λ_k=1+cos(2πk/b)/cos(π/b), and θ=b cos(π/b)/(1+cos(π/b)).
For b=7: λ0=7/θ=2.1099162642, λ1=1.6920214716,
λ2=0.7530203963, λ_{±3}=0. For b=5: λ0=θ=√5,
λ1=1.3819660113, λ_{±2}=0.

We use the standard primal/dual pair (real symmetric matrices)
  max ⟨J,X⟩  s.t. X⪰0, tr X=1, X_{xy}=0 (xy∈E),
  min t      s.t. tI + Σ_{xy∈E} y_{xy}(E_{xy}+E_{yx}) - J ⪰0.
For G=C7^{⊠ n}, F^{⊗ n} has eigenvalues L(k)=∏_i λ_{k_i}, and
  M_n := θ^n F^{⊗ n} - J ⪰ 0
is an optimal dual matrix of value θ^n. Its kernel is
  K_n = ker M_n = span{χ_0} ⊕ ker F^{⊗ n},    dim K_n = 7^n - 5^n + 1,
and rank M_n = 5^n - 1. Here χ_k(x)=ω^{k·x}. The product primal X_1^{⊗ n} is feasible with
value θ^n, so ϑ(C7^{⊠ n})=θ^n exactly (classical multiplicativity; no finite-n gain).

Translation-averaging of any primal optimum gives a diagonal matrix in the character basis;
this is the Delsarte LP on the characters in K_n. In particular the n=2 optimum is
already a linear program over the 25 characters of K_2.

### 1.1 n = 1: C5 and C7 are completely rigid

*[PROVED for dual uniqueness; NUMERICAL rank certificate for primal uniqueness]*
For b=5,7, put k0=(b-1)/2 and P_k=(1/b) v_k v_k^*. The unique primal optimum is
  X* = (θ/b) P_0 + ((1-θ/b)/2) (P_{k0}+P_{-k0}),   rank X* = 3,
with eigenvalues (0.4472135955,0.2763932023,0.2763932023) for C5 and
(0.4739524582,0.2630237709,0.2630237709) for C7.
The dual optimum is unique: M 1=0 forces all edge weights equal, y_e=(b-t)/2,
and then M v_{k0}=0 gives t=θ. Its positive eigenvalues are θλ_k
for k≠0,±k0: rank 2 for C5, rank 4 for C7.
The 6-dimensional symmetric matrices on K_1 (dim 3) with trace 1 and edge zeros leave a
unique point (constraint rank 6/6; singular values 0.168–1.742), hence X* is unique.
Thus there is no hidden family of n=1 theta optima.

### 1.2 n = 2: dual uniqueness, big primal faces, and rank stratification

*[NUMERICAL with wide rank margins unless stated]* Computed in theta_sdp_solutions.py;
full SDP uses CLARABEL, LP uses HiGHS.

| graph | N | dim K₂ | dual rank / uniqueness | full primal optimal-face dim | docs/notes |
|---|---:|---:|---|---:|---|
| C5² | 25 | 17 | rank 8; linear system rank 101/101 (cond 5.24) | 52 | rank-1 optimum exists: exact 5-code |
| C7² | 49 | 25 | rank 24; linear system rank 197/197 (smin .5069, cond 9.95) | 132 | ranks 8,9,25 all occur |

For C7²:
* the dual system M|_K=0 has 197 unknowns and rank 197 with a large margin, so
  M_2 is the **unique** dual optimum (a rank-25 primal optimum forces every dual optimum
  to vanish on K_2);
* the primal face is the PSD part of a 132-dimensional affine slice of symmetric matrices on
  K_2 (197 trace/edge equations of rank 193 in 325 symmetric coordinates); CLARABEL
  returns an interior point of rank 25;
* the real symmetric **translation-invariant** face has dimension 8 (13 character orbits,
  5 constraints) and every sampled LP vertex has 5 character orbits, hence rank **9**;
* nevertheless there is a **real non-invariant rank-8 optimum**: the saved factor
  V∈R^{25×8} gives X=B V V^T B^T with trace 1.000000000000002,
  objective 11.0069156990181 (θ²=11.0069156990181), max edge entry 4.1e-14 and rank 8.
  This sharpens the prior "rank-9 umbrella" observation. A low-rank least-squares search
  reached residual 2.1e-13 at rank 8 and no residual below 2.9e-3 at ranks 4–7 (evidence only).
* C5² is the equality calibration: the exact 5-code has a rank-1 theta optimum and
  all its nonzero Fourier support lies in Z_2 (the R0 out-of-kernel mass is 0).

## 2. Complementary slackness: exact identity and its precise strength

Let C⊂Z_7^n be independent, M=|C|, and define
  \hat 1_C(k) = Σ_{x∈C} ω^{-k·x},   p_C(k) = |\hat 1_C(k)|² / (7^n M),
  ε(C) = Σ_{k∉Z_n} p_C(k),
where Z_n = {0} ∪ {k : ∃i, k_i∈{±3}} (the character set of K_n).
[PROVED] Using ⟨M_n, (1/M)1_C1_C^T⟩ = θ^n - M and 1_C^T F^{⊗ n}1_C = M for independent C
gives the exact R0 identity (prior art: fresh-eyes-generalist TOP2; rigidity-bound R0):
  Q_n(C) := 1 - M/θ^n
          = (1/(7^n M)) Σ_{k∉Z_n} L(k) |\hat 1_C(k)|²
          = Σ_{k∉Z_n} L(k) p_C(k).                                      (1)
Consequently, with Lmax=λ1 λ0^{n-1},
  λ2^n ε(C)  ≤  Q_n(C)  ≤  Lmax ε(C).                                   (2)
[NUMERICAL; identity to floating-point precision] Verified on the 980 exact C7² 10-codes:
Q_n=δ=0.0914802771777 to 7.6e-16, ε∈[0.0674556288,0.0895421187], and both sides
of (2) hold with margins 0.02405 and 0.14934.

[EXACT LP] **Sharp scalar relaxation.** For fixed Q=δ, the minimum of ε under
(1) and p≥0, Σp=1, p(0)=M/7^n is exactly δ/Lmax (put the
out-of-kernel mass on the largest-L characters). At n=2, M=10 HiGHS gives
0.0256245579457 = δ/Lmax. Conversely, for any c∈(0,1) there is a
scalar-feasible p with ε=c and Q=c λ2^n: take
δ=c λ2^n, M=θ^n(1-δ), p(0)=M/7^n, put mass c on the
lowest-L non-kernel characters and the rest on kernel characters.
At n=2 with c=.05: p(0)=.2182622, Q=.028351986, rest on kernel=.7317378.
Thus the R0 constraints alone permit constant out-of-kernel mass with exponentially tiny gap,
and the Delsarte LP optimum has ε=0 (support entirely in Z_n).
This is a sharper quantitative version of prior rigidity-bound §5 (R1/R2).

[PROVED] **Consequence for stability.** Any complementary-slackness argument using only the optimal
dual spectrum faces a spectral gap μ_n=(θ λ2)^n, i.e. relative gap λ2^n. Through (2),
forcing the unweighted out-of-kernel mass ε≥c gives only Q≥c λ2^n→0; it cannot contradict
Θ=θ. To force Q≥1-e^{-cn} (the strength actually needed, §3), (1) would require mass at
high-L characters, not merely large total out-of-kernel mass. No such Boolean fact follows
from the SDP and the identity.

## 3. The two logical traps: Θ=θ does not give δ→0, and a constant gap is not a rate

[PROVED elementary] Let M_n=α(C7^{⊠ n}), η_n=log θ - (1/n) log M_n ≥ 0.
Since the sequence M_n is supermultiplicative, Fekete gives
  Θ=θ  ⇔  lim_n η_n=0,     Q_n := 1 - M_n/θ^n = 1 - e^{-n η_n}.
Thus Θ=θ only says nη_n=o(n); it does **not** say nη_n→0. For example
M_n=θ^n/n^{100} has M_n^{1/n}→θ but Q_n→1 (Cycle-7 Rule #1).
The implication "Θ=θ ⇒ take a near-extremal code with M=θ^{n-o(n)}, so
1-M/θ^n→0" used in the R0 narrative is therefore **not valid**: it requires
the strictly stronger relative-gap hypothesis M=θ^n(1-o(1)), and that does not
follow from Fekete (a general supermultiplicative sequence θ^n e^{-√n} shows
the logical gap). A precise stabilisation/amplification lemma would be needed before the
R0 identity could be applied in the small-Q regime.

Conversely, to deduce Θ<θ one needs a **linear-in-n log gap**:
  ∃c>0, n0:  M_n ≤ e^{-cn} θ^n  (n≥n0)   ⇔   Q_n ≥ 1 - e^{-cn}.       (3)
A uniform positive fraction gap Q_n≥c (or M_n≤(1-c)θ^n) is compatible with
Θ=θ (Cycle-7 Rule #1). Therefore any stability theorem whose conclusion is only
"out-of-kernel mass is bounded below / relative gap is positive" cannot decide the problem.

## 4. Rank, integrality, cubic irrationality: exact arithmetic does not supply a linear gap

[PROVED/NUMERICAL] **Rank arithmetic.** All optimal primal matrices have range in K_n, but that is the only
universal conclusion from complementary slackness with M_n. Since
dim K_n=7^n-5^n+1 ≫ θ^n, and since every independent code always supplies the
rank-one feasible matrix X_C=(1/M)1_C1_C^T, there is no dimension count that excludes
codes of size θ^{n-o(n)}. At n=1 the optimal rank is 3; at n=2 ranks 8, 9 and 25
all occur, and C5² has a rank-1 optimum (the exact 5-code). Rank is neither fixed nor
monotone, and rank-1 optimality is exactly the equality case α=θ (not present for C7).
No rank-based upper bound below θ is known or follows from the SDP.

[PROVED; norm-bound numbers checked in stability_checks.py] **Integrality and the cubic.** The minimal polynomial of θ is
x³+7x²-49x+49, with conjugates θ≈3.317667,
θ2≈1.274127, θ3≈-11.591794. Hence θ^n∉Q
for every n≥1, so M_n≤⌊θ^n⌋, but
⌊θ^n⌋=θ^n-O(1) and its nth root tends to θ: this is not a rate.
For the algebraic integer θ^n-M (M≠θ^n), the norm lower bound gives
  |θ^n-M| ≥ 1/(4(θ|θ3|)^n),      (θ^n-M)/θ^n ≥ 1/(4(θ²|θ3|)^n)
for n≥1 (checked numerically to n=8; θ|θ3|=38.4577).
This relative lower bound decays exponentially to 0, so it cannot force the linear gap (3);
it is the prior K-04 / W9 no-go. Galois conjugation does not preserve PSD, so no conjugate
SDP yields an extra inequality. Rational rounding of dual weights has the same fate: any
additive error o(θ^n) gives nth-root θ.

**C5 calibration.** For C5² the exact code {(i,2i): i∈Z5} has size 5=θ²,
is independent, and its five nonzero Fourier characters are all in Z_2; hence
δ=ε=0. Any genuine stability statement must allow this exact equality
case; the failure of C7 is not a failure of the SDP equality condition itself.

## 5. What exact new lemma would be needed

The following is the literal missing statement; by (1) it is equivalent to the desired
exponential upper bound, not an independent relaxation:

[OPEN LEMMA] **(BL) Boolean weighted-Fourier gap.** There exist c>0,n0 such that for all n≥n0
and all independent C⊂Z7^n,
  (1/(7^n|C|)) Σ_{k∉Z_n} L(k) |\hat 1_C(k)|²  ≥  1 - e^{-c n}.
By (1) the left side equals 1-|C|/θ^n, so BL is equivalent to |C|≤e^{-cn}θ^n and implies
Θ≤e^{-c}θ<θ.

A weaker-looking but still unproved prerequisite for the R0/R-column route is an
**amplification lemma**: Θ=θ implies the existence of codes with relative gap
1-|C|/θ^n→0 (i.e. Q_n→0). Fekete does not give this. Even granting it, one
would still need to rule out every small-Q Boolean configuration, and the scalar/convex
relaxation (constant ε example above) allows them. Alternatively, one needs a genuinely
nonconvex integrality inequality (of IDel / phase-count type) strong enough to give the
linear log-gap (3); constant-factor rounding of the LP face can only give a fixed fraction
and is therefore silent by §3.

## 6. Prior art (diagnostic)

* R0 identity, its LP floor and 980-code numbers: research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/README.md §§1–5; research/07_mechanism_campaigns/operation_c7_crash/phase0/fresh-eyes-generalist/README.md TOP2.
* Constant-factor trap: research/01_spectral_and_upper_atlas/c7_new_math/cycle7/CYCLE7_PLAN.md §1 (Rule #1).
* Norm/height no-go: research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md K-04; research/07_mechanism_campaigns/operation_c7_crash/phase0/number-theory-deep/README.md W9.
* Rank-9 umbrella / rank-25 center: research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md §0.
* Theta-optimal face affine dimensions and bias: research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md; rigidity-bound §4.
* Orthogonal-rank/Colin-de-Verdière route independently dead: research/01_spectral_and_upper_atlas/c7_new_math/cycle26/packing/cycle26_packing.md §1.1.

## 7. Reproduction

cd research/08_open_exploration/2026-12-18_founding_lab/checks/theta-stability
PYTHONPATH=/tmp/theta_deps python3 theta_sdp_solutions.py
PYTHONPATH=/tmp/theta_deps python3 stability_checks.py
(needs numpy, scipy; optional cvxpy+clarabel for the full-SDP block; see README.md).
No other research files, memory, or seats were modified.
