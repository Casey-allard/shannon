# SPC proof blackboard: proving, reducing or breaking the below-product C1 conjecture

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | Can the below-product C1 conjecture be proved, reduced to a smaller lemma, or broken? |
| Builds on | `../2026-12-18_subproduct-c1-conjecture/` (the conjecture, its pools and the s = 0.615 test); `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md` (the C1 < 0 witness S62) and `WAVE6/W6_B3.md` (p*, the DNN bound); `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_C1.md` §7.2 (the K0 null); `../../07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/` (Θ through pair covariances); `../../07_mechanism_campaigns/c7_discovery_lab/` (CSB, refuted in K-02/T-02; the n = 2 C1 certificate); `../2026-12-18_golden-convergents/` and `../2026-12-18_s-profiles/` (the 1/φ boundary; F₃ and the 33-code plateau) |
| Assumption it breaks | It tests whether the global hypothesis m ≤ m₁·m₂ can carry a proof of C1 > 0: through the product of p's own marginals, the spectrum of K_T, induction from n = 1 and 2, a split into a dispersion cap and a response floor, or known inequalities (Efron–Stein, negative association, real zeros, Delsarte). Earlier C1 attempts (W4–W6 pencil and SOS routes, the lc-proof Poincaré and Brascamp–Lieb routes, CSB) used no global condition. |

## Setup

**SPC (n = 3, s).** Every strict local KKT minimiser p of m₃(s) with m(p) ≤ T(s) = m₁(s)·m₂(s) has C1(p) > 0. At s = 3/5, m₁ = 31/101 is exact and global, and m₂ = m₂(S20) is the best known n = 2 value (its global optimality, G2, is open), so T = 4436224/154985611 = 0.0286234572.

Five seats worked on a shared blackboard and read each other's results: **marginals** (comparison with products of marginals), **spectral** (the spectral and variance structure of C1), **basecases** (exact small cases and structured n = 3 points), **hunter** (counterexample search across s) and **theory** (literature inequalities and a two-lemma split). Reports are in `seats/`, code in `checks/<seat>/`. A verifier then reran all 54 claims with its own code, sharing nothing with the seats (`verify/`; core library `verify/vlib.py`, with integer Bareiss elimination and exact fractions). Its report, `verify/VERDICTS.md`, confirms 43 claims, refutes 7 and leaves 4 unverified. The verifier split some seat claims, so the ids for marginals, basecases and theory differ from the tables in the seat files; this README uses the verifier's ids.

**Notation** (`seats/spectral.md`, `seats/theory.md`). C1 = Θ + 2Γ, with Θ = 2V_h(1 − y), 2Γ = 2V_h(1 − x) ≥ 0, x ∈ [0, 1] and y = D/(2V_h). Equivalently C1 = R − D_o, with R = 2⟨u,(2I − K)u⟩_p ≥ 2V_h and D_o = D = Var_q(a) − E = X − Σ_i E_i², where X = 2Σ_{i<j} Cov_q(a_i, a_j) is the marginals seat's CC. q(111) = q(a = 3) is the q-mass of pairs adjacent in all three coordinates.

**Named points at s = 3/5.** All are strict local KKT minimisers, checked exactly by the verifier (`verify/v_points_s35.log`, `verify/v_lattice3.log`).

| point | source | support | m − T | C1 | Θ | y | q(111) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| L, the plane z = 2x + 3y | basecases | 49 | +6.010e-4 | −0.99098 | −0.99098 | — | 0.3017 |
| S65 | W6_C1 | 65 | +1.420e-4 | +0.01993 | −0.0768 | 1.350 | 0.0760 |
| S62, the witness | W6_C1 | 62 | +1.128e-4 | −0.00205 | −0.0920 | 1.450 | 0.0699 |
| BLK = p₁⊗p₂ | product | 100 | 0 | +0.47144 | +0.3370 | −0.122 | 0.0122 |
| S63 | marginals | 63 | −5.905e-6 | +0.20624 | +0.0911 | 0.772 | 0.0529 |
| S59 | marginals | 59 | −2.953e-5 | +0.07738 | +0.00056 | 0.998 | 0.0511 |
| S57 | theory | 57 | −6.316e-5 | +0.06968 | −0.00644 | 1.019 | 0.0564 |
| B | W4_C1N3 | 85 | −1.848e-4 | +0.38443 | +0.2665 | 0.189 | 0.0105 |
| p* | W6_B3 | 87 | −1.855e-4 | +0.39592 | +0.2764 | 0.173 | 0.0101 |

L is a subgroup of Z₇³ with uniform weights, so h is constant: V_h = 0, Θ = C1 = −D_o, y is undefined, and q lives on a ∈ {0, 3} with q(111) = 2s³/(1 + 2s³).

## Results

Only claims the verifier confirmed are listed here, plus one search of the verifier's own. **Proved** means a written proof that the verifier re-derived; **exact** means computer-assisted in exact arithmetic (ℚ, or ℚ(√5)); **numerical** means floating point or search.

**SPC at s = 3/5 survives, with a much smaller margin**

- **theory-8** (exact). S57 is a strict local minimiser below the line, m/T = 0.9977933, with C1 = +0.0696808. The verifier adds Θ = −0.0064413 (exact sign), y = 1.019 and X = 0.4185. It is the lowest known below-line C1 at 3/5; the SPC campaign's constrained search had stopped at 0.180.
- **theory-9** (exact at four s; the continuation is numerical). S57 lies on a branch that stays below T(s) on about [0.585, 0.625] and crosses 1/φ by shedding states (57 → 54 → 51). Exact strict points on it have C1 = 0.035686 (s = 123/200), 0.015463 (31/50) and 0.011617 (249/400), all with Θ < 0. Beyond 1/φ, T uses the best-known 16-state m₂, which is not certified.
- **marginals-8** (numerical; endpoints exact). A C1-descent constrained only by q(111) ≤ 0.06 crosses the line from above and ends at S59 (C1 = 0.0773789). At s = 0.615 it ends at a 62-state point above the line (C1 = 0.026757).
- **spectral-10** (exact). At s = 123/200 a 61-state strict minimiser lies below T with Θ = +0.0088 and C1 = 0.1046.
- **hunter-4** (numerical; the listed minima are exact). At s = 0.57, 0.58, 0.62, 0.63, 0.65, 0.70, 0.705 and 0.90 the search found no below-line point with C1 ≤ 0. The lowest below-line C1 it found in the F6 window is 0.437 (s = 0.57) and 0.327 (0.58). These are search results: at 0.62 the S57 branch has 0.0155, against the search's 0.0907.
- The verifier's own kicked search around S57 and its 0.615 point (85 and 100 strict minima, `verify/v_local_search.py`) found no below-line point with lower C1, with C1 ≤ 0, or with q(111) ≥ 0.06 (numerical).

**Base cases and the plane L**

- **basecases-1** (proved). C1 = Θ + 2Γ with Θ = V_h + Σ_i(Var_p h_i + e_i²) − κ and κ = Σ_{i≠j} E_p[Cov_q(a_i, a_j | X)]. κ is the only term that can be negative, and it vanishes at products. At n = 1 every KKT support contains an edge (C₇ is odd and s < 1), so C1 = 2V_h + 2Γ + E² ≥ E² > 0 at every KKT point.
- **basecases-2** (exact). All of n = 1 on (0, 1): one strict orbit in each regime (uniform below u₁, P4+K1 on (u₁, 1/φ), P2+2K1 on (1/φ, 1)), with C1 in [0.199, 0.215] and [0.090, 0.139] on the last two.
- **basecases-3** (numerical; signs exact). At eight s from 0.58 to 0.97, n = 2 has no strict local minimiser with C1 ≤ 0. At 3/5 all 232 classes were re-solved exactly (minimum C1 = 0.1086); at 0.58 the minimum is 0.0291. At n = 2 the statement holds without the line.
- **basecases-10** (exact). At 3/5 six n = 2 classes have m = m₁² exactly; two of them are not products (C1 = 0.426852 and 0.428134, not 2C1(p₁)).
- **basecases-4** (proved; exact at seven s). The plane L = {z = 2x + 3y} (49 states, uniform weights) is a strict local minimiser on (u₁, u₁^{1/3} ≈ 0.822), with m(L) = (1 + 2s³)/49 and C1(L) = 3q(3q − 2) < 0, q = 2s³/(1 + 2s³). At 3/5, C1(L) = −31752/32041.
- **basecases-5** (exact). m(L) > m₁·m₂ at seven rational s from 0.555 to 0.7: by 2.94e-7 at 0.555, 6.0e-4 at 3/5 and 4.1e-3 at 0.7. L does not break SPC.
- **basecases-7** (numerical). Near u₁, m(L) − T ≈ 0.0070(s − u₁), because d log m/ds = E/s along KKT branches and E(L) = 0.764 exceeds E(p₁) + E(p₂) = 0.622.
- **basecases-6** (proved). At s = u₁, m(L) = ϑ⁻³ = m₃(u₁). The problem is convex there, so L is a global minimiser, and C1(L) = −0.9444. "C1 ≥ 0 at every global minimiser" fails at the endpoint u₁.
- **basecases-8** (numerical). L is isolated: every single move from it returns to L, so support-swap search cannot reach it.

**Where C1 < 0 comes from**

- **spectral-1, theory-3** (exact). At S62, R = 0.2946197 < D_o = 0.2966688, x = 0.5604, y = 1.4496 and (m − T)/T = +0.394%.
- **theory-1** (proved). At every KKT point C1 = R − D_o = S_self − X, with R ≥ 2V_h and S_self = R + ΣE_i² ≥ 0. So C1 < 0 needs X > 0: conflicts correlated across coordinates.
- **spectral-3** (proved). D = 2q(a = 2) + 6q(a = 3) − E² = V_h + E_p[d], hence C1 = E_p[u² + g − d]. At S62 the term 6q(a = 3) = 0.419 dominates D, and the deficit sits on four states (p-mass 0.104) whose q-partners are almost all either the state itself or a state differing from it in all three coordinates.
- **marginals-11** (exact). q(111) is 0.0699 at S62, against 0.0101 at p* and 0.0122 at BLK, while S62 and p* have nearly the same collision mass q(x = y) (0.701 and 0.706). The identity Θ = 2V_h + ΣE_i² − X holds exactly at all named points.
- **basecases-12** (numerical). In the 3,301-point pool at 3/5, κ/(positive part) ≤ 0.576 below the line, against 1.0057 at S62, and corr(κ, C1) = −0.838. Since κ/pos < 1 is equivalent to C1 > 0, this restates the sign of C1 rather than adding a separator.
- **theory-2** (proved). If z ↦ pᵀ(I + zA)^{⊗n}p has only real zeros, the conflict count is Poisson-binomial under q, so D_o = −Σπ_j² and C1 > 0. It does not cover p*, whose polynomial has complex zeros (D_o(p*) = +0.0579).
- **spectral-11** (exact). The pointwise inequality CSB, d ≤ u², fails at p* at one state, (5,4,5), by 0.0616. The discovery lab had already refuted CSB numerically (K-02/T-02); this repeats it exactly at the lowest known point.

**What does not separate, and what m ≤ T cannot reach**

- **marginals-1** (exact). S62 beats the product of its own marginals in every split (gains 1.818–1.852e-3) and lies below m₁·m(p_rest) and m(p_k)·m₂ in every split, yet C1 < 0. Lines built from p's own marginals do not imply C1 > 0.
- **marginals-10** (numerical). Every minimiser in both pools beats or ties its own marginal product (the gain is 0 only at the three permutations of BLK), so that condition excludes nothing.
- **marginals-2** (exact). BLK and p* (both strict, C1 > 0, on and below the line) bracket S62 strictly in six split-gain statistics, so a one-sided threshold lemma on any of them would have to exclude BLK or p*.
- **marginals-5** (exact). The marginal deficits d_k = m(p_k)·m(p_rest) − T are 1.93–1.96e-3 at S62 and 1.94e-3 at p*: the marginals are about 2% (one-site) and 4.5% (pair) worse than m₁ and the best-known m₂. That is 17 times S62's distance to the line.
- **marginals-6** (exact). X does not separate: S63 lies below the line with X = 0.3852, above S62's 0.3821, and has C1 = +0.206. S57 (X = 0.4185) is a stronger example.
- **marginals-4** (proved). Identities for the split gain (as a covariance and as a KKT-slack expansion), for the split C1 = C1_k + C1_rest + 2κ_k, and a mixed-difference formula for the log-gain; all exact at S62.
- **spectral-2** (numerical). At the C1 < 0 basin, x and the spectrum of K_T lie inside the below-line ranges; y does not. S57 (y = 1.019) and its 0.615 point (1.083) raise the known below-line maxima, so y separates with a narrower gap than reported: the basin has 1.35–1.45 at 3/5 and 1.58–1.61 at 0.615.
- **spectral-5** (numerical). The fibre bounds that m ≤ T implies are slack by factors of 1.4–2.8, S62 included, and do not separate.
- **spectral-4** (proved). m ≤ T is exactly tr K_T ≥ 1/T − 1; it constrains only the sum of the eigenvalues.
- **spectral-6** (proved; erratum below). C1 = −s²f″(0) for the test curve f(δ) = log m_{p(1 − δu/s)}(s + δ); the envelope in s gives only Φ ≥ C1.
- **spectral-7** (proved). SPC at (3, 3/5) is equivalent to m > T on the strict minimisers with C1 ≤ 0. S62 is above T by 0.39%, so a proof needs lower bounds on m that accurate on that class.
- **spectral-8** (numerical; HiGHS and GLOP agree to 10 digits). In the translation-invariant DNN (Delsarte) LP, adding q(a = 3) ≥ c raises the bound from ϑ⁻³ = 0.0273843 (c = 0) to 0.0277316 at c = 0.06, still 3.1% below T; it reaches T only at c ≈ 0.207. This relaxation cannot prove "m ≤ T ⟹ q(111) < 0.06".
- **theory-5** (numerical; LP). The Delsarte relaxation allows m = T together with X = 0.96 (0.98 on a finer grid), far above the largest value at any known KKT point (0.42, at S57).
- **theory-6** (proved). By weak duality, every p with m ≤ T has D_o ≤ (1 − μ/T)/λ + e₀², where μ = min pᵀ[W − λ(s²W″ − 2e₀sW′)]p > 0.
- **theory-7** (numerical; the conclusion is confirmed). Energy alone cannot cap D_o: an exact rational p with m ≤ T has D_o = 0.3706, above R at S59 (0.3142). The seat's values 0.397 and 0.403 were not reproduced.

**Thresholds in s**

- **hunter-6** (proved). At a KKT point, K_T ≻ 0 if and only if W_SS ≻ 0. A run of k consecutive states along one coordinate gives the block I + sA(P_k), with λ_min = 1 − 2s·cos(π/(k + 1)). So strict minimisers contain no 6-runs above u₁, no 5-runs from 1/√3, no 4-runs from 1/φ and no 3-runs from 1/√2. None of 35 recorded strict minimisers violates this.
- **basecases-11** (exact, ℚ(√5)). At 1/φ the n = 2 point S20 has exactly four zero weights, on {2,3}²; the 57-state continuation of S62 has a single zero outside slack, at (5,4,4); S65 ends with W_SS of rank 58 out of 59; p* has rank 81 out of 87.

**SPC for all s: false above 1/√2 against the best-known product line**

- **hunter-1** (exact; the line uses the best-known m₂). Take a 33-code and one outside state at distance 3 from exactly one code word. With w = s³ this is a strict local minimiser exactly on (1/√2, 1), with m = (1 + w)/(34 + 32w), and its C1 is negative exactly when 64w² + 33w − 34 < 0, that is for s < 0.8017199. At s = 71/100, 18/25, 3/4 and 4/5 it lies below m₁·m₂ by 5.6e-4 to 1.4e-3. At 3/4: m = 91/3040, C1 = −720576/74736025 and m₁·m₂ = (7/22)(49/505) = 343/11110.
- **hunter-3** (exact). A second counterexample at 3/4, found by generic search: 37 states, C1 = −0.012325, 2.44e-4 below m₁·m₂.
- **hunter-5** (proved). If the support splits into strong-product components C_j, then C1 = m·Σ_j c_j − E². A pair at distance d has c_d = 2dw[(1 + w) − d(1 − w)]/(1 + w)³ with w = s^d, which is negative iff s^d < (d − 1)/(d + 1). The global term −E² is what makes the 37-state point negative although Σ_j c_j > 0.
- **hunter-8** (exact on 20,000 codes; the bound is proved). No plateau 33-code is a KKT point for s < 1: each has an outside state with exactly one code neighbour, whose slack is (s^d − 1)/33 < 0. Hence m₃(s) < 1/33 for every s < 1, and the 33-code plateau of the s-profiles campaign (from s ≈ 0.81) is not the true F₃. At 3/4 the family gives F₃ ≥ (3040/91)^{1/3} = 3.2207, above the recorded 3.2188.

### Cross-seat connections

1. **Three seats found the same mechanism.** marginals (q(111)), spectral (q(a = 3)) and theory (the cross-coordinate covariance X) each traced C1 < 0 to q-mass on pairs adjacent in all three coordinates: 0.0699 at S62 against 0.0101 at p*. The plane L is the pure case: its q lives on a ∈ {0, 3}, h is constant, and C1 = −D_o. It is the exact strict-local version of the non-KKT K0 null of W5_C1 §7.2 (C1 = −3/4), and theory-2's real-zero test fails on it (Z(z) ∝ 1 + 2z³). The notations agree: spectral's (A, D) is theory's (R, D_o), marginals' CC is theory's X, and basecases' κ is the within-state part of X.
2. **S57 closes three reductions at once.** Its Θ < 0 refutes "Θ ≥ 0 below the line" (marginals-9) and makes the Θ-only route impossible (spectral-9); D_o(S57) = 0.3495 > R(S59) = 0.3142 empties the dispersion/response window (theory-10); X(S57) = 0.4185 removes X as a separator (theory-4). Below the line, S57's C1 > 0 rests on the spectral term 2Γ = 2V_h(1 − x). What is left is the coupled inequality D_o < R, i.e. x + y < 2, which is SPC restated, plus two numerical separators whose gaps are closing: y (1.02 at 3/5 and 1.08 at 0.615 on the S57 branch, against 1.35–1.45 and 1.58–1.61 in the C1 < 0 basins) and q(111) < 0.06 (largest known below-line value 0.0576).
3. **Crossing the line from above finds what constrained search misses.** S59 was reached only by a descent that started above the line and crossed it (marginals), and S57 came from minimisers of the modified problem W − λ(s²W″ − 2e₀sW′), moved to strict minimisers of the original one (theory). Descents confined below the line stopped much higher: 0.180 at 3/5 in the SPC campaign, and 0.0907 at 0.62 in the hunter's chains where the S57 branch has 0.0155. The SPC campaign's figures were limits of its search, not of the landscape.
4. **1/φ and u₁ are run thresholds.** The 4-run block I + sA(P₄) has λ_min = 1 − φs, which vanishes at 1/φ with eigenvector (1, −φ, φ, −1). That is the null vector the golden-convergents campaign found for p* at 1/φ, on six 4-path fibres (rank 81/87 here), and the same threshold where n = 1 switches from P4+K1 to P2+2K1. S62's continuation ends at 1/φ differently, through a zero outside slack. The 6-run threshold is u₁ itself, the edge of the convex regime, where L is a global minimiser.
5. **Induction, additivity and a uniform gap are out.** n = 1 (proved) and n = 2 (numerical, exact signs) have no strict minimiser with C1 ≤ 0, yet n = 3 has three exact families with C1 < 0: S62's basin, L and the hunter family. In the F6 window the first two sit just above the line (L by 2.9e-7 at 0.555), and L's gap closes linearly at u₁, so no lemma of the form "C1 ≤ 0 ⟹ m ≥ T + γ" with fixed γ > 0 exists there. The negative contribution is a global cross term in both decompositions that isolate it: −E² in the hunter's component formula, κ (zero at products) in basecases' identity.

## Not confirmed

Refuted:
- **marginals-3**: false as stated. At s = 0.615 one C1 < 0 point (C1 = −0.0415) lies above the below-line range of min MI_q(blocks) (1.9407 against 1.9243). The weaker statement, that no single statistic separates all C1 < 0 points, survives; the hull test was not rechecked.
- **marginals-9**: S59's data are exact, but "Θ ≥ 0 below the line, by 5.6e-4" is false: S57 has Θ = −0.00644 and also a lower C1, so S59 is not the record.
- **spectral-9**: the exact S59 replay is right, but the Θ-only route is not "nearly sharp"; it is impossible, since Θ < 0 below the line at S57 and along its branch.
- **basecases-9**: the n = 2 lattice {(x, 3x + j): j = 0, 1, 2} is not the only strict lattice orbit: {(x, 3x + j): j ∈ {0, 2, 4}} is exactly strict at s = 0.5551–0.575 with C1 = 0.067–0.090. The first lattice's minimum C1 (0.0291 at 0.58), κ/pos = 0.88 and strictness interval (u₁, ≈ 0.582) stand.
- **hunter-7**: the data hold (22 of 35 tracked branches end near 1/φ; the lowest below-line C1 on them is 0.108), but the explanation that the fall of the below-line minimum from 0.180 to 0.117 is only the approach to the 1/φ fold fails: the S57 branch continues through 1/φ with C1 falling to 0.0116.
- **theory-4**: X does not separate on the known points: S63 (0.3852) and S57 (0.4185) are below the line with X above S62's 0.3821.
- **theory-10**: the window 0.3495 ≤ d* < r* ≤ 0.3508 is empty, because R(S59) = 0.3142 < D_o(S57) = 0.3495; the two-lemma split is dead outright.

Unverified:
- **marginals-7** (conjecture, not refuted): m ≤ T ⟹ q(111) < 0.06. The largest known below-line values are exact and close, 0.0564 (S57) and 0.0576 (its 0.615 point), above the seat's quoted search maxima 0.0529 and 0.0539; spectral-8 shows the DNN relaxation cannot prove it.
- **spectral-12** (conjecture): CSB1, d ≤ u² + g pointwise, holds at global minimisers. It holds exactly at p* and B (margin 0.128) and at p₁^⊗3 (margin 0.2748), and fails on 28–46% of the mass at S63, S59, S57 and S62 (S57: 42%, outside the quoted 13–36%); the tensor-stability LP and the n = 4, 5 checks were not rerun.
- **hunter-2** (overclaimed): "SPC is false on (1/√2, 0.8017)" against the true line needs a certified lower bound m₂(s) ≥ m/m₁ on [0.71, 0.80], 1.75–4.45% below the best-known m₂. The verifier's 20,000-start search agrees with the hunter's m₂ values, but the DNN gives only 0.0909. Against the best-known product line, hunter-1's four rational points are exact counterexamples.
- **theory-11** (recommendation, not checkable): the threshold is not structural, a proof at n = 3 would need an exact classification of the aligned-conflict basins below T, and F6 should certify the Argmin and evaluate C1 there rather than route through SPC. It is consistent with everything found.

Errata in confirmed claims:
- **spectral-6**: the δ² coefficient of m_{p_δ}(s + δ) given with the claim is wrong. The correct one is m((D + E²)/2 − 2V_h + ⟨u, Ku⟩)/s²; the printed one would give −s²f″(0) = 0.2527 at S62 instead of C1 = −0.00205. The identity itself holds exactly (`verify/v_identities.py`).
- **hunter-8**: (3040/91)^{1/3} = 3.2207, not 3.2204 (`seats/hunter.md` R4). The comparison with 3.2188 is unaffected.
- **`seats/spectral.md`, prior art**: CSB was not "tested only at n = 2"; the discovery lab had refuted it at n = 5 and on the n = 3 33-code branch (K-02/T-02).

## Claims

Evidence cites the seat report (`seats/<seat>.md`, by section) and scripts in `checks/<seat>/`. Independent check gives the verdict in `verify/VERDICTS.md` and the verifier's script in `verify/`.

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| marginals-1: lines built from p's own marginals do not imply C1 > 0 (S62) | computer-assisted (exact) | R1; `exact_marginals.py` | confirmed; `v_points_s35.py` | n/a |
| marginals-2: BLK < S62 < p* in six split-gain statistics | computer-assisted (exact) | R2; `exact_marginals.py` | confirmed; `v_points_s35.py` | n/a |
| marginals-3: every C1 < 0 point lies inside the below-line range of all 19 marginal statistics | refuted | R3; `analyze.py`, `separation.py` | refuted (one point outside at 0.615); `v_pools.py` | n/a |
| marginals-4: split-gain, KKT-slack, split-C1 and mixed-difference identities | proved (written proof, reviewed) | R4; `mixed_difference.py` | confirmed (re-derived; exact at S62); `v_identities.py` | n/a |
| marginals-5: marginal deficits d_k ≈ 1.9e-3 at S62 and p* | computer-assisted (exact) | answer paragraph; `exact_marginals.py` | confirmed (m₂ is best known); `v_points_s35.py` | n/a |
| marginals-6: X (CC) does not separate (S63) | computer-assisted (exact) | R5; `exact_marginals.py`, `cc_ascent.py` | confirmed (S57 stronger); `v_points_s35.py` | n/a |
| marginals-7: m ≤ T ⟹ q(111) < 0.06 | conjecture | R5; `cc_ascent.py` | unverified (known max 0.0576); `v_s615.py`, `v_local_search.py` | n/a |
| marginals-8: q(111)-capped C1-descent ends at S59 (3/5) and above the line (0.615) | numerical (endpoints exact) | R5; `descend_from.py` | confirmed (endpoints); `v_points_s35.py`, `v_misc2.py` | n/a |
| marginals-9: S59 is exact; Θ ≥ 0 below the line, by 5.6e-4 | refuted | R6; `descend_from.py` | refuted (S57 has Θ < 0); `v_points_s35.py` | n/a |
| marginals-10: every pool minimiser beats or ties its own marginal product | numerical | R1; `pool.py`, `analyze.py` | confirmed; `v_pools.py` | n/a |
| marginals-11: q(111) = 0.0699 / 0.0101 / 0.0122 at S62 / p* / BLK; Θ identity | computer-assisted (exact) | R5; `exact_marginals.py` | confirmed; `v_points_s35.py` | n/a |
| spectral-1: A, D, x, y and (m − T)/T at S62 | computer-assisted (exact) | §1; `verify_exact.py` | confirmed; `v_points_s35.py` | n/a |
| spectral-2: x and the K_T profile of the basin lie inside the below-line ranges; y does not | numerical | §1; `spectral_profile.py`, `summary.py` | confirmed for the stated set (S57 narrows the y gap); `v_points_s35.py`, `v_s615.py` | n/a |
| spectral-3: D = 2q(a=2) + 6q(a=3) − E² = V_h + E_p[d]; C1 = E_p[u² + g − d] | proved (written proof, reviewed) | §2; `verify_exact.py` | confirmed (exact at 8 points); `vlib.py`, `v_misc.py` | n/a |
| spectral-4: m ≤ T ⟺ tr K_T ≥ 1/T − 1 | proved (written proof, reviewed) | §3(a) | confirmed; `vlib.py` | n/a |
| spectral-5: fibre and marginal channels are slack and do not separate | numerical | §3(b); `fiber_split.py` | confirmed; `v_misc.py`, `v_misc2.py` | n/a |
| spectral-6: C1 = −s²f″(0) for one test curve; the s-envelope gives only Φ ≥ C1 | proved (written proof, reviewed) | §3(c) | confirmed with an erratum (δ² coefficient); `v_identities.py` | n/a |
| spectral-7: SPC ⟺ m > T on strict minimisers with C1 ≤ 0; needs 0.39% precision | proved (written proof, reviewed) | §3(d) | confirmed; `v_points_s35.py` | n/a |
| spectral-8: DNN LP with q(a=3) ≥ c is 3.1% below T at c = 0.06 and reaches T at c ≈ 0.21 | numerical (two LP solvers) | §3(d); `dnn_diag_lp.py` | confirmed (HiGHS, GLOP); `v_lp.py`, `v_lp2.py` | n/a |
| spectral-9: S59 replay; the Θ-only route is nearly sharp | refuted | §4; `cross_check_S59.py` | refuted (Θ < 0 at S57); `v_points_s35.py` | n/a |
| spectral-10: 61-state strict minimiser below T at s = 123/200, Θ = 0.0088, C1 = 0.1046 | computer-assisted (exact) | §4; `exact_theta_min_615.py` | confirmed (strictness now exact); `v_s615.py` | n/a |
| spectral-11: CSB fails at n = 3, exactly at p* | computer-assisted (exact) | §5; `csb_exact_pstar.py` | confirmed (repeats K-02/T-02); `v_points_s35.py` | n/a |
| spectral-12: CSB1 holds at global minimisers | conjecture | §5; `csb1_products.py`, `csb1_tensor.py` | unverified (exact margins at p*, B reproduced); `v_points_s35.py`, `v_misc.py` | n/a |
| basecases-1: κ identity; at n = 1, C1 ≥ E² > 0 at every KKT point | proved (written proof, reviewed) | R1 | confirmed (exact at 8 points); `v_points_s35.py` | n/a |
| basecases-2: n = 1 classification on (0, 1) | computer-assisted (exact) | R2; `n1_symbolic.py`, `n1_rational.py` | confirmed; `v_n1.py` | n/a |
| basecases-3: no n = 2 strict minimiser with C1 ≤ 0 at eight s | numerical (signs exact) | R3; `n2_search.py`, `n2_exact.py` | confirmed (own 6,000-start search per s); `v_n2.py` | n/a |
| basecases-4: L strict on (u₁, u₁^{1/3}); C1(L) = 3q(3q − 2) < 0 | proved (written proof, reviewed; exact at 7 s) | R4; `lattice_L_exact.py` | confirmed; `v_lattice3.py` | n/a |
| basecases-5: m(L) > m₁·m₂ at seven rational s | computer-assisted (exact) | R4; `lattice_L_exact.py` | confirmed (own n = 2 points); `v_lattice3.py` | n/a |
| basecases-6: m(L) = ϑ⁻³ = m₃(u₁), C1(L) = −0.944 at u₁ | proved (written proof, reviewed) | R4; `lattice_L_exact.py` | confirmed; `v_lattice3.py` | n/a |
| basecases-7: m(L) − T ≈ 0.0070(s − u₁) near u₁ | numerical | R4 | confirmed; `v_lattice3.py` | n/a |
| basecases-8: L is isolated under single moves | numerical | R4; `lattice_L_neighbourhood.py` | confirmed (own probe); `v_local_search.py` | n/a |
| basecases-9: the n = 2 minimum lattice {(x, 3x + j): j = 0, 1, 2} is the only strict lattice orbit | refuted | R3; `n2_lattice.py` | refuted (second orbit, j ∈ {0, 2, 4}); `v_lattice2_orbits.py` | n/a |
| basecases-10: six n = 2 classes at m₁², two of them non-products | computer-assisted (exact) | R3; `n2_exact.py` | confirmed; `v_n2.py` | n/a |
| basecases-11: S20, S62's continuation, S65 and p* degenerate at 1/φ | computer-assisted (exact, ℚ(√5)) | R5; `golden_exact.py`, `golden_n3_exact.py` | confirmed; `v_golden.py` | n/a |
| basecases-12: κ/pos ≤ 0.58 below T, 1.006 at S62 | numerical | R6; `kappa_pool.py`, `budget.py` | confirmed (restates the sign of C1); `v_pools.py`, `v_misc2.py` | n/a |
| hunter-1: 33-code plus a distance-3 pair is strict with C1 < 0 on (1/√2, 0.8017), below m₁·m₂ at four rational s | computer-assisted (exact; best-known m₂) | R1; `family_exact.py`, `exact_verify.py` | confirmed; `v_hunter.py` | n/a |
| hunter-2: SPC(n = 3, s) is false on (1/√2, 0.8017) | numerical (needs a certified m₂ bound) | R1; `line.py` | unverified (overclaims); `v_m2_lines.py` | n/a |
| hunter-3: second counterexample at 3/4 (37 states) | computer-assisted (exact; best-known m₂) | R1; `hunt.py`, `exact_verify.py` | confirmed; `v_hunter.py` | n/a |
| hunter-4: no below-line C1 ≤ 0 at eight other s | numerical (listed minima exact) | results by s; `hunt.py` | confirmed (S57 branch lower at 0.62); `v_hunter.py`, `v_golden.py` | n/a |
| hunter-5: component formula C1 = mΣc_j − E² and c_d | proved (written proof, reviewed) | R2 | confirmed; `v_hunter.py` | n/a |
| hunter-6: K_T ≻ 0 ⟺ W_SS ≻ 0; run thresholds | proved (written proof, reviewed) | R3 | confirmed; `v_m2_lines.py` | n/a |
| hunter-7: the fall of the below-line minimum is only the approach to the 1/φ fold | refuted | continuation; `track.py`, `fine_track.py` | refuted (S57 branch); `v_s615.py` | n/a |
| hunter-8: no plateau 33-code is KKT for s < 1; m₃(s) < 1/33 | computer-assisted (20,000 codes); bound proved | R4; `codes.py` | confirmed (3.2207, not 3.2204); `v_hunter.py` | n/a |
| theory-1: C1 = R − D_o with R ≥ 2V_h | proved (written proof, reviewed) | §1; `exact_identity_check.py` | confirmed (exact at 8 points); `v_points_s35.py` | n/a |
| theory-2: real zeros ⟹ C1 > 0; p* not covered | proved (written proof, reviewed) | §2 | confirmed; `v_identities.py` | n/a |
| theory-3: D_o = 0.29667 > R = 0.29462 at S62 | computer-assisted (exact) | §1; `exact_identity_check.py` | confirmed; `v_points_s35.py` | n/a |
| theory-4: X separates the C1 < 0 points | refuted | §1; `c1_decomp.py` | refuted (S63, S57); `v_points_s35.py` | n/a |
| theory-5: the Delsarte relaxation is blind (m = T with X = 0.96) | numerical (LP) | §2; `lp_two_point_test.py` | confirmed (HiGHS, GLOP); `v_lp.py`, `v_lp2.py` | n/a |
| theory-6: Lagrangian cap D_o ≤ (1 − μ/T)/λ + e₀² | proved (written proof, reviewed) | §3; `lagrangian_test.py` | confirmed; `v_identities.py` | n/a |
| theory-7: energy alone cannot cap D_o below the R floor | numerical | §3; `max_overdispersion_test.py` | conclusion confirmed (exact p with D_o = 0.3706); `v_theory7.py` | n/a |
| theory-8: S57 is strict, below T, with C1 = +0.0697 | computer-assisted (exact) | §4; `exact_point_verify.py` | confirmed (Θ = −0.00644); `v_points_s35.py` | n/a |
| theory-9: S57's branch stays below T on [0.585, 0.625], C1 down to 0.0116 | computer-assisted at four s; branch numerical | §4; `track_branch.py` | confirmed at four s; `v_s615.py` | n/a |
| theory-10: the two-lemma split survives only for 0.3495 ≤ d* < r* ≤ 0.3508 | refuted | §3; `lemma_split_test.py` | refuted (window empty); `v_points_s35.py` | n/a |
| theory-11: SPC's threshold is not structural; certify the Argmin instead | conjecture (recommendation) | §5 | unverified (not checkable) | n/a |

Calibration quartet: n/a for every row. These are statements about KKT points of m₃(s), not bounds on Θ; the quartet entry for the C1 statement itself is W1-IT-01 in `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_IT.md`.

## Closing summary

The corridor is unchanged, and SPC at s = 3/5 is not refuted. What changed for the C1 route:

- **The evidence for SPC at 3/5 is much weaker.** The exact below-line record is now C1 = 0.0697 (S57), not 0.180, and on S57's branch C1 falls to 0.0116 at s = 0.6225, just above 1/φ, with Θ < 0 at every exact point.
- **SPC is not uniform in s.** Exact strict minimisers with C1 < 0 lie below the best-known product line for s ∈ (1/√2, 0.8017). Unless the true m₂ is 1.75–4.45% below the best-known value there (not excluded by any certificate), SPC fails above 1/√2, so a proof on the window has to use the value of s.
- **The C1 statement must exclude u₁.** W1-IT-01 quantifies over s ∈ [u₁, 3/5] and every p ∈ Argmin m_n(s). At s = u₁ and n = 3, L is in the Argmin with C1 = −0.944 (basecases-6), which meets that card's own kill test (one certified global KKT point with C1 < 0) at the endpoint. F6 should be stated on (u₁, 0.6], or for the minimisers chosen by the branch that leaves the u₁ face; whether the log-concavity argument needs the endpoint was not checked here.
- **No proof strategy for SPC is left.** Exact points rule out lines from p's own marginals, marginal statistics, X, the Θ-only route, the dispersion/response split, energy-only and Delsarte/DNN caps, CSB, real zeros, induction on n and a uniform gap. What survives is the coupled inequality D_o < R (x + y < 2) below the line, which is SPC restated, with two numerical separators (y and q(111) < 0.06) whose gaps are closing.

Best next steps:
1. **Settle SPC inside the window.** Continue the S57 branch exactly past 0.6225 (the seat's float track has C1 = 0.0141 at 0.625, where it stops) and look for similar below-line branches in (u₁, 0.6] with descents that cross the line from above and with the Lagrangian seeds that found S57. Test the structured families near u₁ as well: perturbations of L, mixed-J planes, and repaired codes with distance-2 pairs (c₂ < 0 for s < 1/√3).
2. **Aim at global minimisers instead of the line.** Certify Argmin m₃(3/5) (W7-03 needs a certified lower bound that reaches 0.0284380), and test CSB1 (spectral-12) at global-minimiser candidates across the window and at n = 4. Averaging CSB1 gives C1 ≥ 0; it holds exactly at p* and B and fails at every adversarial below-line minimiser, so it targets global minimisers rather than the line.
3. **Certify the n = 2 values the line uses.** T depends on the best-known m₂: close G2 on the window, and prove m₂(s) ≥ m/m₁ on [0.71, 0.80] (for example with a face tree, as was done for G2) to make hunter-2 a theorem.
