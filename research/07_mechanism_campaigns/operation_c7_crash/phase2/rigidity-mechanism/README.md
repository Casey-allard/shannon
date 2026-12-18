# OPERATION C₇ CRASH — Phase 2 · seat `rigidity-mechanism` (task-50): THE EQUALITY CASE Θ=θ

**Seat:** rigidity-mechanism · **Date:** 2026-12-16 · **Anchor:** origin/main 01cd173 · wick CPU only · no commits.
**Corridor:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Files (this dir):** `probe_fourier.py|json`, `probe_affine_lp.py|json`. Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. One screen

1. **The equality-case ledger is exact but exponential-scale-vacuous.** For every independent C⊂Z₇ⁿ (M=|C|, δ:=1−M/θⁿ): (E1) δ=Σ_{k∉Z_n}L(k)p(k) [R0/complementary slackness], (E2) p(k)≤δ/L(k), (E3) exact affine-hull defect D:=Σ_{k∉W_n∪0}p(k)=ε+2Σ_jp(3e_j), (E4) one-letter bias price Σ_jb_j²≤500 ln(1/(1−δ)) (STABILITY.md), (E5) block-Marton local limits: ∀fixed k a.e. k-block marginal → P_k, (E6) 3-point sparsity, (E7) Galois-norm conjugate bound, (E8) information identity D+I=.05486n+O(logθ−R). **Each is absorbed by the e^{−o(n)} slack δ_n at rate→θ (r6 Thm A1.1): no single identity can contradict Θ=θ.**
2. **New numbers.** (i) Affine-hull LP bias capacity β^aff: n=2 types (1,3),(2,3),(3,3) = .69202,.80194,.55496; **n=3 reaches 1.0** at (3,2,1). Fourier support/affine hull cannot bound bias; the θ-face bound .50054 (on the θ²−1e−7 slice; .50000 at exact θ²) is PSD-specific. (ii) D=ε+2Σ_jp(3e_j) exactly (all 980 d2 optima + witnesses); **D/δ = 1.24 (d2 avg) → .77 (d3 chiral 33) → .63 (d4) → .67 (d5) → .28 (d6) → .13 (d7)**: θ-face attraction, D_n=o(δ_n) empirically (conjecture R-1). (iii) Neither top-orbit type nor bias magnitude is a separator beyond d=2: all 980 d2 optima (3,1); d3,d4 (1,1,3); d5 (1,1,1,3); d6 seed (3,0,…,0) [singleton]; d6wa (2,2,2,2,2,0); d7 (3,1,0,…,0); and d3 33-codes span bias [.546,.766] (bias-mechanism SA; proof-architect3 verified), the θ-face value .7435 sitting inside that range. Only the d=2 θ-face gap (.50054 vs .7115–.7741) is an exhaustive finite-n fact.
3. **Stability cannot prove a rate→θ Bias-Dichotomy.** P_n contains bias-0 optima (translation-average; X₁⊗X₁ at n=2 has uniform diag), β^aff₃=1.0, and the proven bias *price* (E4) pushes bias→0 at θ-rate — pricing is the opposite direction from BDC. BDC-θ must be a rank-one/integrality **character inverse theorem**. (Correction to Phase 1: M_all(C×D)=max(M_all(C),M_all(D)); product holds only for primitive characters; "powers become unbiased" is [Refuted].)
4. **Conditional contradiction chain (bias).** Θ=θ ⇒ ∀ε>0 some n,C independent with |C|≥(θ−ε)ⁿ ⇒ [H1: BDC-θ, M_all(C)≥δ] ⇒ [H2: uniform bias-cap BC_diag(ℓ,δ;n)≤(1−η)θⁿ on the realised orbits] ⇒ (θ−ε)≤(1−η)θ, contradiction for ε<ηθ. Data: H1 exhaustive at d=2 (δ=.7115); H2 all-orbit true at d=2 (10.6849<θ²), **false all-orbit at d=3** (β₃=.7435–.7534 > .7077); true at the observed orbit (36.2405<θ³). H2 needs an orbit conclusion the data do not support; H1 itself lacks d=3 support (33-code biases span [.546,.766], proof-architect3).
5. **Branch A** must satisfy A1–A8 in §4; no known existence engine does (r6_branchA). Sharpest new requirement: at θ-rate all typical k-block marginals lie in P_k, so a bias >β₂=.50054 cannot live on a typical coordinate pair — a θ-tight code must be *globally* biased.
6. **Bet:** see §8.

## 1. Notation and the exact equality-case ledger

ω=e^{2πi/7}; p_C(x)=1_C(x)/M; p̂(k)=Σ_xp_C(x)ω^{k·x}=Ŝ(k)/M.
c=1/(2cos(π/7)); λ_k=1+2c cos(2πk/7): λ₀=7/θ=2.109916, λ₁=1.692021, λ₂=.753020, λ_{±3}=0; L(k)=∏_iλ_{k_i}.
Z_n={0}∪{k: some k_i∈{±3}}; W_n={k: #supp(k)≥2 and some k_i∈{±3}} (Stage-26 θ-face support). p(k):=|Ŝ(k)|²/(7ⁿM): a probability, p(0)=M/7ⁿ.

**(E1) Complementary slackness = R0 [Proved].** ∀ independent C: δ=Σ_{k∉Z_n}L(k)p(k). (S_n:=θⁿF^{⊗n}−J≽0, F=I+cA; tr(S_nX)=θⁿδ.)
**(E2) [Proved].** k∉Z_n ⇒ p(k)≤δ/L(k); hence ε:=Σ_{k∉Z_n}p(k)≤δ/λ₂ⁿ.
**(E3) [Proved, elementary].** W_n^c∪{0}=Z_n^c∪{±3e_j} ⇒ D:=Σ_{k∉W_n∪{0}}p(k)=ε+2Σ_jp(3e_j). Verified ≤1e−9 on all 980 d2 optima + all witnesses.
**(E4) one-letter bias price [Proved, STABILITY.md].** log|C|≤nlogθ−(1/500)Σ_jb_j², b_j:=max_{1≤k≤3}|p̂(ke_j)|; hence Σ_jb_j²≤500 ln(1/(1−δ))→0 at θ-rate.
**(E5) block-Marton local limits [Proved, r6 A1.3].** Any partition [n]=⊔B: log|C|≤Σ_BΛ(q_B), Λ(q)=H(q)+max_{x∈TH}Σq log x; max_qΛ=logθ attained on P_k:=θ-optimal diagonals of C₇^{⊠k}. If R:=log|C|/n→logθ then (1/n)Σ_B[|B|logθ−Λ(q_B)]→0; for each fixed k almost all k-block marginals q_B→P_k.
**(E6) 3-point counts [Proved, r10].** Σ_{d,e}T(d,e)=M³; average per (d,e) is (θ³/49)ⁿ=.7453ⁿ→0 ⇒ at θ-rate T(d,e)∈{0,1} for a 1−o(1) fraction.
**(E7) Galois norm [Proved; new bookkeeping].** s≠0: ∏_{a=1}^6|p̂(as)|²≥M^{−12} (α=Ŝ(s)∈Z[ζ₇], |Nα|≥1). With (E2) on O(s):={a:as∉Z_n} and A(s):={a:as∈Z_n}≠∅:
max_{a∈A(s)}|p̂(as)|²≥[M^{−12}∏_{a∈O(s)}L(as)]^{1/|A(s)|}·δ^{−|O(s)|/|A(s)|}. (n=2,s=(3,3): |A|=2 ⇒ |p̂(3,3)|≥.0139; observed min .055 — consistent, weak.)
**(E8) Information identity [Proved, r6 A1.2].** For a∈(0,1), v=1+2a, noise prob a/v: log|C|=nlog7−n h₂(p)−D(P_Y‖U)−I(Y;Z), p=2a/v. At a=a*: D+I=n(logθ−R)+np*log(2a*), p*log(2a*)=.0548586442. θ-rate ⇒ D+I→.05486n.
**(E9) θ-face affine hull [Proved, Stage 26].** Every θ-optimal diagonal has Fourier support in W_n; affine dim 7ⁿ−5ⁿ−2n. θ-face bias max [Numerical, tolerance-dependent — quote it]: n=2 orbit (3,3) .50054 on the slice value≥θ²−1e−7 (exact θ²: CLARABEL .50000; at θ²−1e−5: .50544 — red-team3); ~.208 at (1,3) (.2075–.2079 across solvers); n=3: .7435–.7534 at (2,2,3) (bias-mechanism: SCS .74351, CLARABEL .75344; value 36.5172; optimal_inaccurate 1e−6), .7353 at (2,3,3), 36.2405 on observed orbit (1,1,3).
**Exponential-scale vacuity [Proved, r6 A1.1].** (E1) holds for every independent C; its only θ-rate content is p(0)=θ^{−n}e^{−o(n)}. Any "law" obtained by weighting (E1) is O(δ)→0. Hence equality-case arguments need a *uniformly positive* deficit (an inequality), not an identity.

## 2. New numbers from this seat

**2.1 Affine-hull LP bias capacity β^aff_n.** Max Re p̂(t) over {p≥0,Σp=1,p̂(k)=0 (k∉W_n∪0)} (HiGHS; ranks 29=49−20, 131=343−212; translation symmetry ⇒ max|p̂|=max Re p̂).

| n | type | β^aff |
|---|---|---|
| 2 | (1,3) / (2,3) / (3,3) | .69202 / .80194 / .55496 |
| 3 | (3,1,1),(3,1,0),(3,3,1) | .69202 |
| 3 | (3,2,2),(3,2,0),(3,3,2) | .80194 |
| 3 | (3,2,1) | **1.0** |
| 3 | (3,3,3),(3,3,0) | .55496 |

⇒ affine hull is blind: β^aff₂ max .80194>.7115, β^aff₃=1.0. β^aff takes only .69202,.80194,.55496 (plus 1.0) — a rigid low-point structure. The θ-face max .50054 is a PSD-face fact.

**2.2 Exact affine-hull defect D and θ-face attraction** (p-normalised; D=Σ_{k∉W_n∪0}p(k), ε=Σ_{k∉Z_n}p(k)):

| object | δ | bias | top type | ε | D | D/δ | Σ_jb_j² |
|---|---:|---:|---|---:|---:|---:|---:|
| d2: 980 optima (avg) | .0915 | .7115–.7741 | (3,1) all | .0723 | .1135 | 1.24 | .1010 |
| d3: chiral 33-code | .0963 | .7077 | (1,1,3) | .0677 | .0744 | .772 | .0351 |
| d3: ext. 33-witness | .0963 | .6492 | (1,1,3) | .0600 | .0691 | .717 | .0470 |
| d4: 108-witness | .1086 | .6827 | (1,1,3) | .0686 | .0688 | .634 | .0017 |
| d5: 367-witness | .0869 | .6649 | (1,1,1,3) | .0582 | .0582 | .670 | .0017 |
| d6: seed 1109 | .1684 | .6792 | (3,0,…,0) | .0383 | .0470 | .279 | .4626 |
| d6: wa 1109 | .1684 | .5274 | (2,2,2,2,2,0) | .0439 | .0478 | .284 | .2072 |
| d7: 3686 | .1668 | .6925 | (3,1,0⁵) | .0204 | .0212 | .127 | .0908 |

**Reading.** D/δ falls 1.24→.13 (d2→7) and D alone falls .1135→.0212 while δ does not fall (δ=.0915,.0963,.1086,.0869,.1684,.1668): the only n-signal for **Conjecture R-1 D_n=o(δ_n)**. Evidence is weak (hostile audit, proof-architect3): d3–d7 are single witnesses, δ is not constant across n, D/δ is non-monotone at d3–d5 (.77,.63,.67). Within d=3 (δ fixed .0963) three 33-codes with bias .546/.708/.766 have D=.071/.074/.079: D varies 11% while bias varies 40% ⇒ D is a value-gap, not a bias, statistic. Within d=2 (δ fixed) D∈[.109,.131]: no separation. δ−D is carried by ε plus singleton ±3 mass; D−ε=2Σ_jp(3e_j) exactly for all 980 d2 optima. b_j sums are far below the 500-bound. D=O(δ²) ratios 13.5→.76 are also monotone but inconclusive.

**2.3 Bias ladder** (affine LP > θ-face PSD > observed optimum): n=2: .80194 > .50054 > .7115–.7741; n=3: 1.0 > .7435 > .7077. (n=2 face: bias-sdp; n=3 face: bias-mechanism.)

## 3. Can a rate→θ Bias-Dichotomy be proved via stability? — No, and what would be needed

**BDC-θ (precise).** ∃δ>0 ∀ε>0 ∃n₀ ∀n≥n₀: every independent C⊂C₇ⁿ with |C|≥(θ−ε)ⁿ has M_all(C):=max_{ℓ≠0}|p̂(ℓ)|≥δ. (Magnitude only; orbit-free.)

**(N1) Stability-only cannot give it.** The θ-optimal face P_n contains bias-0 points (translation-average any optimum; rank-9 X₁⊗X₁ at n=2 is optimal with uniform diagonal). So "X feasible, gap→0 ⇒ bias≥c" is false. β^aff₃=1.0 shows affine hull/Fourier support does not help.
**(N2) Bias-pricing goes the other way.** The only proven bias-cost inequality is (E4) (one-letter). A global-character version (log|C|≤nlogθ−c·M_all²) would force M_all→0 at θ-rate — the negation of BDC. "Prove BDC via a stability/pricing inequality" is a category error: pricing bounds bias above; BDC bounds it below.
**(N3) Multiplicativity cannot carry it (correction).** Phase 1's M(C×D)=M(C)M(D) is [Refuted] for the all-character bias: M_all(C×D)=max(M_all(C),M_all(D)) (a character may be nonzero on one block only); M_prim multiplies. No "unbiased powers" family exists. (bias-mechanism; confirmed on 10-codes: M_all(10×10)=.7115, M_prim=.50626=.7115².)

**What BDC-θ needs:** a rank-one/integrality **character inverse theorem**: ∃δ>0 ∀ε>0 ∀n large: C independent, |C|≥(θ−ε)ⁿ ⇒ some ℓ≠0 has |p̂(ℓ)|≥δ (equivalently: all |p̂|≤δ ⇒ |C|≤(θ−c(δ))ⁿ). Shapes: density increment along a character; an uncertainty/positive-definiteness inequality using Ŝ(k)∈Z[ζ₇]; or a bootstrap from (E4). First test for any such theorem: survive the 980 d2 optima (.7115) and the d3 33-code (.7077), while all 3 one-letter biases of a d2 optimum are small.

**Conditional chain (the only all-n bias chain).**
H1 = BDC-θ. H2 = uniform bias-cap: ∃η>0 ∃n₀ ∀n≥n₀ ∀ℓ≠0 ∀phase: BC_diag(ℓ,δ;n):=max{⟨J,X⟩: X≽0,trX=1, edges 0, Re(e^{−ic}⟨φ_ℓ,diagX⟩)≥δ}≤(1−η)θⁿ.
Then Θ=θ ⇒ ∀ε ∃n large,C: |C|≥(θ−ε)ⁿ ⇒ H1 ⇒ M_all(C)≥δ ⇒ H2 ⇒ |C|≤(1−η)θⁿ ⇒ θ−ε≤(1−η)θ ⇒ ε≥ηθ. Contradiction. ∎
**Status.** d=2: H1 true exhaustively; H2 true all-orbit (max 10.6849<θ²; 10.535 at (1,3)). d=3: H2 all-orbit **false** (β₃=.7435>.7077; (2,2,3),(2,3,3) blind); H2 observed-orbit true only (36.2405<36.5173, ratio .9925). Top orbit not stable across d. ⇒ Valid template; missing load-bearing hypothesis is H2 at d≥3 (or an orbit-refined H1 the data do not support). The d=2 H1 is anyway too weak numerically: BC−α₂=.535. Red-team3 T6 (BC_diag at d=3, δ=.54596, all 19 orbits) is the cheapest test of H2 at the bias the data actually allow (H1 needs δ≤.546); I endorse it.

## 4. Branch A: what a construction proving Θ=θ would require

Every sequence C_n with log|C_n|/n→logθ must satisfy all of:
(A1) rate: δ_n=1−|C_n|/θⁿ→0.
(A2) R0/Fourier: Σ_{k∉Z_n}L(k)p_n(k)=δ_n→0; D_n→0 (conjecturally o(δ_n)); asymptotically L-weighted Fourier-supported in Z_n.
(A3) one-letter uniformity: Σ_jb_j²→0 [E4]; 1-block marginals→uniform.
(A4) local limits: ∀fixed k, a.e. k-block marginal→P_k [E5].
(A5) 3-point sparsity: T(d,e)∈{0,1} on 1−o(1) of pairs [E6], while pair counts N(d) average (θ²/7)ⁿ=1.572ⁿ→∞.
(A6) information: D(P_Y‖U)+I(Y;Z)=.05486n+o(n) at a* [E8]; quiet normal form exists (Stage 26) with D=o(n).
(A7) bias: BDC-θ (M_all≥δ) or M_all→0; data .66–.77 at d≤7. If BDC, no typical 2-block can carry it (A4 & β₂=.50054): a θ-tight code must be globally biased (support ≥3 or non-typical block).
(A8) SDP: X_n=1_C1_Cᵀ/M asymptotically optimal: tr(S_nX_n)=θⁿδ_n→0.
No known construction meets A1–A8 (r6_branchA: random linear ≤7/3; substitution/lift ρ≤5/4; Gram rounding ≤3ⁿ; entropy/type-class GV circular). Branch A ⇔ zero integrality gap of a-quiet packings for a∈(.554958,.574002) (Stage 26).
**Winning Branch-A profile (from this ledger):** non-product all-n family; asymptotically uniform 1-marginals and P_k block marginals; sparse 3-point counts; global Bragg character with constant bias (if BDC) or provably unbiased; rate exactly θ; D=o(δ). Easiest falsifier: explicit sequence with |C_n|≥(θ−ε)ⁿ where any of A2–A5 fails exponentially.

## 5. Mechanism cards

### R-1 — "θ-face attraction" (affine-hull defect stability) [Conjecture + Numerical; evidence weak]
**Claim.** ∃C<∞ (conjecturally D_n=o(δ_n)): ∀ independent C, D_n:=Σ_{k∉W_n∪0}p_C(k) ≤ Cδ_n. Equivalently at θ-rate p_n has Fourier support in W_n up to o(δ_n) L²-mass. **Hostile audit [accepted].** δ varies across rows and D/δ is non-monotone at d3–5; only the cross-n fall of D (while δ does not fall) supports it. Downgraded to weak conjecture.
**Old no-go broken.** Phase 1 retired only the out-of-Z ε column (identity-only LP blind; ε∼e^{−.24n}); it never tested the full affine-hull defect D=ε+singleton ±3. D/δ 1.24→.13 is new and decreasing.
**Why a mechanism.** If D=o(δ), any theorem "code with D<ε ⇒ |C|≤(θ−c)ⁿ" (an affine/Boolean obstruction to a W_n-supported spectrum) gives Θ<θ by contrapositive. Nearest prior: Stage-26 affine hull, R0, no D computation (archive: none).
**Path.** Prove D≤Cδ (2nd-order stability of the θ-SDP, e.g. from approximate X1=θⁿdiagX), then exhibit the obstruction.
**First test (executed, heuristic).** SA over independent 9-sets at d=2 (12 restarts, 6e4 steps, raw |p̂|²): min D_pnorm=(9/49)D_raw=.141 (δ=.182, D/δ=.77) vs all 980 10-codes D∈[.109,.131], D/δ∈[1.19,1.43]. D falls toward the optimum (10-code D < any 9-set found), but D/δ is not monotone in the gap at fixed n ⇒ D=o(δ) is an n-scale statement. (D vs δ across 980 optima: D∈[.109,.131], no separation; D=O(δ²) ratios 13.5→.76 monotone but inconclusive.)
**Kill.** Near-extremal sequence with D_n≥cδ_n; or an obstruction proved false (a large D≈0 code). Calibration: C₅² θ-tight code has D=0 (passes); G₂₇ no claim.

### R-2 — "Block-Marton local-limit bias cap" (local limits × bias) [Idea/Conjecture]
**Claim.** β_k:=sup_{p∈P_k}max_{ℓ≠0}|p̂(ℓ)|: β₁=0, β₂=.50054, β₃≤.7435, β^aff₃=1.0. For a θ-tight sequence, a.e. k-block marginal→P_k (E5). **Localization hypothesis:** if a bias δ is attained on a typical block of size k, then δ≤β_k. With BDC-θ: a θ-tight code's bias must live on a block of size k≥3 (β₂<.7115). **Hostile audit [accepted].** localization is unproved and likely false for spread characters: the d2 top (1,3) and d3 (1,1,3) are full-support, so no block carries them; β_k may →1 (no k≥4 number). It survives only as a conditional cap for block-supported characters; H2 relocates to the open β_k<1−η.
**Old no-go broken.** d2 bias separation looked finite-n (all-orbit d3 face .7435>.7077). Block-Marton promotes it to an all-n local-limit cap: bias is capped on typical blocks.
**Path.** Prove localization (large |p̂| ⇒ a typical O(1)-block marginal is biased, via Fourier inverse/level-set), compute β_k, show β_k<1−η for all k, plus BDC-θ ⇒ H2 ⇒ contradiction.
**First test.** Compute β₄ (symmetry-reduced SDP d=4) and β^aff₄; test localization at n=2,3: top characters of known optima vs their block marginals (d3: .7077≤.7435 ✓; d2: .7115>.50054 but d2 has one block, not "typical").
**Kill.** β_k→1 (likely!), or a θ-tight sequence with top bias spread over all coords (no localization), or a d≥4 optimum exceeding its block cap.
**Nearest prior.** r6 A1.3; bias-sdp; β^aff.

### R-3 — "Galois-conjugate bias floor" [Proved inequality; Idea]
**Claim (proved).** For s≠0: max_{a∈A(s)}|p̂(as)|² ≥ [M^{−12}∏_{a∈O(s)}L(as)]^{1/|A(s)|}δ^{−|O(s)|/|A(s)|}.
First inequality converting R0 bounds on forbidden conjugates into a lower bound on allowed (face) coefficients using integrality. n=2,s=(3,3): |p̂(3,3)|≥.0139 vs observed min .055 (4× loose).
**Old no-go broken.** R0 was only an upper bound on forbidden mass; Galois norm also yields a lower bound on allowed amplitudes (no archive hit for this use).
**Path.** Upgrade by multiplying over s / exact integer norms N(Ŝ(s)), or Cauchy–Schwarz across Galois orbits, to a constant bias floor (then BDC; join R-2).
**First test.** Tightness ratio for all s∈W₂, all 980 optima; product over orbits; can it beat β₂?
**Kill.** Bound stays θ^{−3n/2}→0 for all support types (current status). Calibration: C₅² θ-tight code satisfies it (z=0 allowed, |N|=1).

### R-4 — "Branch A necessity checklist" [Idea / requirements]
**Claim.** Any Θ=θ construction must satisfy A1–A8 (§4): a θ-tight sequence is a "local-limit θ-design" (all fixed k-block marginals in P_k; one-letter-uniform; 3-point-sparse at (θ³/49)ⁿ density; D=o(δ); information defect .05486n).
**Old no-go broken.** Earlier lists (r6) had uniform coordinates + pair-type window only. New: local limits P_k for all k, 3-point sparsity, D=o(δ), information defect, anti-2-local bias.
**First test.** Test candidate constructions against A4–A6; measure information defect; check whether the 367-code satisfies A4 at k=2 (pair-type window: yes).
**Kill.** A construction verifying A1–A8 (Branch A wins); or A1–A8 proved contradictory (→Θ<θ).

## 6. Synthesis matrix (method × equality-case content × closure needed × untried composition)

| method | at Θ=θ | missing closure | untried composition |
|---|---|---|---|
| bias | .50054 face vs .71–.77 optima; BC cuts d2 10.535, d3 obs-orbit 36.24 | rate→θ BDC (inverse thm) + all-n BC cap | block-Marton cap (R-2); Galois floor (R-3) |
| θ-SDP/SOS | E1 exact; stability vacuous; β^aff₃=1.0 | positive deficit, not δ | 2nd-order defect D=o(δ) (R-1) |
| DNN/copositive | none found | — | — |
| entropy-gap | E8: D+I=.05486n+o(n); Δ_n; Λ_n | interval IT-GAP / log-concavity | E8 as constraint on constructions |
| coupling constant | Λ_n block saturation n≤4 | P1/P2/P3 | fuse with local limits P_k |
| IDel/count-vector | 3-point sparsity E6; D_pc(7,2)=10; D_pc(7,3)∈{33..36} open (n=3 convex relaxations all θ-tight); D_int(7,3)∈{35,36} | D_pc all-n bound; no n=3 count-vector tooth | IL-θ: sparse integer 3-point vs θ-optimal level-2 ghost |
| θ-rank | τ=(2,3,≥3,≥3); L_T ceiling | L_T<θ or uniform τ | L₂<θ? |
| homology/Hodge | Lefschetz profile; no equal-case bound | — | — |
| representation theory | D₇≀S_n orbits; β^aff values | orbit structure of P_k | compute β_k via symmetry-reduced SDP |
| number theory | E7 Galois norm; norm/height | upgrade to constant floor | Galois × R0 × BC |
| physics analogs | Bragg order parameter; condensation | BDC-θ; localization | block-Marton cap |

## 7. Fusion / adversarial attack note (read: proof-architect3 README task-52; bias-mechanism README task-47)

**Cross-checks / agreements.** proof-architect3 independently reaches the same M_all-vs-M_prim correction (its A1 = my N3), confirms β^aff₃=1.0 and the θ-face d3 numbers .7435–.7534 (A2/A8) and d2 .50054, and agrees stability cannot force bias (A10–A11). It verified bias-mechanism SA witnesses: two 33-codes with M_all .54596 and .76573, top type (1,1,3), 0 bad pairs ⇒ d3 optimum-bias range [.546,.766] contains the θ-face value .7435: the bias separator is n=2-only. I computed D for both: .0708/.0792 (δ=.0963) vs chiral .0744 — D varies 11% within d=3 while bias varies 40% (D nearly bias-independent).

**Hostile audit of this memo [accepted].**
- R-1 confounded by δ: d3–d7 single witnesses; δ=.087–.109 (d3–5) vs .168/.167 (d6–7); D/δ non-monotone (.77,.63,.67). Across d3→d7 D alone falls .074→.021 while δ does not fall — the only real n-signal, but not equal-δ evidence. Downgraded to [Conjecture, weak]; d2 within-n D∈[.109,.131] with δ fixed: no separation.
- R-2: localization unproved, likely false for spread characters (d2 top (1,3), d3 (1,1,3) are full-support); β_k may →1. Survives only as a conditional cap for block-supported characters.
- R-3: 4× loose at n=2, θ^{−O(n)} asymptotically; no constant floor. R-4: A7 bites only if BDC, and the low-bias 33-code kills extremal BDC at d=3.

**My responses / fusion offers.**
- R-1's correct partner is not a stability bound (vacuous) but a *positive-deficit* obstruction for W_n-supported Boolean spectra (proof-architect3 §5 F3); within d=3 D is bias-independent, so D is an equality-case (value-gap) statistic, not a bias one.
- Bias-conditioned IT-GAP (their F1) is the most attractive composition: IT-GAP minimisers are biased (.555/.591/.639); at n=2 it is a 49-var problem and could supply the missing amplifier. Supported as top fusion.
- Their C1 (Θ_δ by max-multiplicativity ⇒ Fekete) is the formal version of my bias lane: H1=BD_δ (rate-relative BDC), H2=BU_δ; Θ=sup_δΘ_δ needs both. d=2 BU all-orbit 10.6849; d=3 only orbit-conditional 36.24.
- Untried: θ-rank × bias (their F4) is cheap (rank of the θ-face max-bias point); amplifier-sharing screen: local limits E5 and Galois norm E7 are proved all-n structures but not empty amplifiers.
- One-line verdict on this memo: E1–E9 and N1–N3 stand; R-2 and R-4 are conditional/checklist; R-1 is a weak conjecture; R-3 a true but weak inequality.

**Second peer read: bias-mechanism (task-47).** Agrees on the M_all correction, β^aff₃=1.0, all-orbit d3 blindness and top-orbit instability. Its B1 (BDC_θ + exponential bias-price) is the same two-hypothesis chain as my H1–H2; its B2 (Θ_δ via max-multiplicativity ⇒ Fekete limit; Θ=sup_δΘ_δ, no scalar multiplicative biased spectral point) is the clean formalisation of the bias lane: both BU_δ and BD_δ are needed. Key added numbers: (i) the d2 bias **price curve is smooth, no cliff** (max bias at value θ²=.50054; 10.9 .465; 10.8 .553; 10.6849 .630; 10.5354 .7115; 10 .827) — the .50054-vs-.7115 contrast is a point on a smooth trade-off, not an equality-rigidity threshold; (ii) the observed-orbit BC relative deficit shrinks .043 (d2) → .0075 (d3) ⇒ H2 would need an exponentially strong bias-price; (iii) B4 negative: integer level counts already give .74336≈face max .74351; kerℓ-averaging makes 1-marginals uniform automatically (bias × marginal-flatness coupling vacuous); (iv) bias ⇒ level concentration (max_a q_a≥.317 at m=.7115) — a hyperplane, not a block, so no R-2 localization; (v) their Galois check confirms E7 is exponentially weak (top ℓ=(1,3): |Ŝ|²=50.63, 4.24, .135). Fusion: their B2 Θ_δ is the right object for H1/H2; their B5 density increment is the missing H1 engine; their 9-code min bias .5264 reinforces "bias is not a function of size".

**Third peer read: red-team3 (task-53).** Confirms the E1 correction, β^aff blind and top-type instability; adds: (i) θ-face max is tolerance-dependent (exact θ² CLARABEL .50000; .50054 on the θ²−1e−7 slice; .50544 at θ²−1e−5) — E9 now quotes tolerances; (ii) the .50054-vs-.7115 contrast compares different objective levels (θ² vs |C|=10): replace "separator" by the BC(δ) price curve (accepted; I retract the word); (iii) H1 needs δ≤.54596 (d3), and H2 is untested at that δ; cheapest decisive test **T6** = BC_diag at d=3, δ=.54596, all 19 orbits; (iv) my R-1 D/δ table is champion-only (no sampled near-optimal ensembles — T9); (v) β_k likely→1. T6 does not rescue my H2 (all-orbit d3 already blind), but it is the right falsifier for the bias lane and I endorse it.

**Fourth peer read (headlines): arithmetic-mechanism (task-49).** D_pc is supermultiplicative (L_pc:=lim D_pc^{1/n} exists) but NOT submultiplicative; at n=3 every scalar/trace/positivity and 456-facet conv(T) relaxation is feasible at 36 ⇒ D_pc(7,3)∈{33,…,36} open (the n=2 phase-count tooth does not persist); D_int(7,3)∈{35,36}. Its R0×positivity fusion is negative. Consequence for my matrix row: the n=3 integer tooth is gone; IL-θ remains a hypothesis with no finite witness.

## 8. If I could make one bet; honest dead ends

**One bet.** I bet the first closure does **not** come from a rate→θ bias-conditioned inequality (I price a pure BDC proof <10%): the θ-face contains unbiased optima and pricing runs the wrong way. I would bet on a *structural* route: (i) entropy-gap/interval IT-GAP (30%; also proof-architect3's pick), (ii) IL-θ 3-point integrality (25%), (iii) θ-face attraction plus an obstruction to W_n-supported Boolean spectra (10%), (iv) a new spectral point outside this R-column (25%). On Θ=θ vs Θ<θ I follow the Step-23 conjecturer: **Θ<θ at .60**, Θ=θ .40 — the exact identity is satisfied by every code and the only θ-rate-specific constraints do not contradict yet. The single most valuable next computation in this seat's lane: β_4 and whether β_k<1 uniformly (R-2); globally I defer to IT-GAP LC₂ (proof-architect3 C2).

**Dead ends / corrections (this seat).**
- [Refuted] M_all(C×D)=M(C)M(D) (Phase 1); true only for primitive characters; "powers become unbiased" void.
- [Refuted as route] stability ⇒ rate→θ BDC: face has unbiased optima; β^aff₃=1; pricing pushes bias down.
- [Refuted] out-of-Z ε as sole rigidity statistic: full affine-hull defect is ε+2Σ_jp(3e_j); both decay; D/δ→.13, so positivity is not forced. D→0 is empirical, not a theorem.
- [Dead] Galois-norm floor is exponentially weak (θ^{−3n/2}); Galois alone not a closure.
- Corrections: bias-sdp's n=3 face numbers were preliminary; bias-mechanism re-verified .7435/.7534. External 33-witness (.6492) ≠ chiral 33-code (.7077) — same top type (1,1,3); use chiral for bias. "Quantitative stability of the θ LP" has no content beyond E1/E2 absent a positive-deficit inequality (standard error bounds O(√δ) cannot distinguish).
- [Accepted hostile audit, proof-architect3] R-1's D/δ evidence is confounded by δ (single witnesses; δ non-constant; D/δ non-monotone .77,.63,.67 at d3–5); within d=3 D is nearly bias-independent (.071–.079). Downgraded to [Conjecture, weak]. R-2 localization unproved and likely false for spread characters; β_k may →1.
- Bias magnitude is not a d=3 separator (33-codes span [.546,.766]); BDC has no d=3 support.
- [Accepted from bias-mechanism] the d2 bias price curve is smooth (max bias .465/.553/.712/.827 at value 10.9/10.8/10.535/10); the .50054/.7115 gap is not an equality-rigidity cliff, and the BC relative deficit shrinks .043→.0075 (d2→d3). Bias ⇒ hyperplane concentration (≥.317 at m=.7115), not block localization. Red-team3: quote the tolerance (E9); the word "separator" is retracted; d2 bias census does not extend to d3 (δ≤.54596).

## 9. Repro / files

- `probe_fourier.py` → `probe_fourier.json`: 980 d2 optima + d3–d7 witnesses: bias, top type, ε, D, Σb_j², D−ε check.
- `probe_affine_lp.py` → `probe_affine_lp.json`: β^aff for n=2,3 (HiGHS).
- Run in this dir: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B probe_fourier.py` (and probe_affine_lp.py).
- Read: PHASE0/1 syntheses; phase1 rigidity-bound, bias-sdp, itgap-proof, idel-higher; phase0 proof-architect2, fresh-eyes-generalist; Stage-26 cycle4_theta_face (README, STABILITY, ROBUST_CODES, SEPARATOR_COUNTS); r6_branchA; r10_integral_lasserre; AG-1 θ-rank.
- E1–E9 are restatements/proofs from the cited record + my E3/E7 bookkeeping; [Numerical] = my probes (`probe_*.json`).
