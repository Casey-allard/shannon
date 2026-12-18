# Seat: marginals (product and marginal comparison)

**Question.** Can the gain of a KKT point over the product of its own marginals, gain_k = m(p_k)·m(p_rest) − m(p) for the split k | rest, or the mutual information between blocks, give a lemma "gain ≥ γ ⟹ C1 ≥ f > 0" below the line m ≤ T = m₁m₂? If not, why not? (n = 3, s = 3/5 and 0.615.)

**Answer.** No statistic of p's marginals separates the witness S62 from the below-line points. All low points have marginals about 2% (one-site) and 4.5% (pair) worse than optimal, so the deficit d_k = m(p_k)m(p_rest) − T is about 1.9e-3 (within 2% at the witness and p*; spread over [0, 2.2e-3] below the line). The witness sits only 1.1e-4 above the line, which gain_k = d_k + (T − m) cannot resolve. The C1 < 0 mechanism is visible only in the pair law q: excess mass on the all-adjacent pattern 111. By-product for SPC: a certified below-line strict local minimiser S59 with C1 = 0.0774 (previous record 0.180).

## Prior art (archive_search: "marginal product comparison C1", "mutual information marginal KKT", "Bernoulli adjacency covariance", "pattern 111")
- W6_SP §3: marginal collision bound for global minimisers; its transform screen found the product of one-site marginals never lowers the energy. W5_SP §5.4: product-of-marginals bounds on q_x fail. W6_C1 §4.4: "product/marginal comparison … no sign proof", no details.
- `operation_c7_crash/phase5/lc-proof` §3(c) already has **Θ = 2V_h + Σμ_i² − 2Σ_{i<j}Cov_q(a_i,a_j)** (reused, not claimed). W5_C1 §7.2 (K0 null): diagonal plus (±1,±1,±1) shifts gives C1 = −3/4.
- No prior hit compares split gains with C1, or uses q(111) as a separator.

## Results
**R1 (exact).** At the witness every split gain is positive: 1.8180, 1.8378 and 1.8519 ×10⁻³ (relative 5.95–6.05%). It also satisfies m < m₁·m(p_rest) and m < m(p_k)·m₂ in every split. So every self-referenced product line holds at a strict local minimiser with C1 < 0. Every one of the 6,549 pool minimisers beats or ties its own marginal product (gain exactly 0 only at the permutations of BLK), so that condition is vacuous anyway.

**R2 (exact threshold obstruction).** BLK = p₁⊗p₂ (m = T) and p* (m = T − 1.85e-4) are both certified strict local minimisers with C1 > 0, and they bracket the witness:

| statistic | BLK | witness | p* |
|---|---:|---:|---:|
| min / max / sum of split gains (×10⁻³) | 0 / 1.622 / 3.244 | 1.818 / 1.852 / 5.508 | 2.126 / 2.126 / 6.378 |
| min / max relative gain | 0 / 0.0536 | 0.0595 / 0.0605 | 0.0696 / 0.0696 |
| m(p₁)m(p₂)m(p₃) − m (×10⁻³) | 1.622 | 2.142 | 2.361 |

So no lemma "Ψ ≥ γ ⟹ C1 > 0" or "Ψ ≤ γ ⟹ C1 > 0", with Ψ any of these, can be true and also cover {m ≤ T}.

**R3 (numerical).** 19 marginal statistics (gains, relative gains, MI_p, block MI under q, total correlation, triple-product gain, m(p_k), m(p_rest), d_k; min/max/sum over splits) on pools of 3,301 strict local minimisers at s = 0.6 (141 below the line) and 3,248 at s = 0.615 (143 below): every C1 < 0 point lies strictly inside the below-line range of every statistic. In a convex-hull LP test (3–17 permutation-invariant features), each C1 < 0 point's nearest below-line neighbour is 1–3 times the median below-line neighbour distance away and has C1 = 0.15–0.39; 9–77% of below-line points are themselves outside the hull of the others, so being outside the hull carries no signal.

**R4 (proved, elementary).**
- For any p, with X, Y iid ~ p: gain_k = −Cov(W₁(X_k,Y_k), W₂(X_rest,Y_rest)).
- For KKT p, with π = p_k⊗p_rest and δ = p − π: gain_k = 2Σ_x π_x((Wp)_x − m) + δᵀWδ (expand (π+δ)ᵀW(π+δ); πᵀWp = m + Σπ_x·slack_x).
- C1 = C1_k + C1_rest + 2κ_k with κ_k = 4Cov_p(h_k,h_rest) − 2⟨u_k,Ku_rest⟩_p − Cov_q(a_k,a_rest); κ = 0 on tensor products (the known additivity). Checked to 1e-10 at all pool points.
- Mixed difference: tilting block k and the rest separately (adjacency weights e^{t₁}, e^{t₂}) gives log-gain = G(0,s) + G(s,0) − G(0,0) − ∫∫Cov_{q_t}(a_k,a_rest)dt₁dt₂ (residual ≤ 1e-15). Non-separating: the witness's integrated association (0.10–0.12) is matched below the line (up to 0.14), offset by collision boundary terms.

**R5 (the pair law).** By the lc-proof identity, C1 = 2V_h + D + ΣE_i² − CC with CC = 2Σ_{i<j}Cov_q(a_i,a_j); at the witness, 0.2047 + 0.0900 + 0.0854 − 0.3821 = −0.0020. Its q-pattern law puts 0.0699 on 111 (p*: 0.0101, BLK: 0.0122) with the same diagonal mass (0.70): a strict-local KKT realisation of the K0 null. Under adversarial search:
- **CC does not separate (exact).** S63 (m − T = −5.9e-6) has CC = 0.3852 > 0.3821, yet C1 = +0.206, because it is less homogeneous (2V_h = 0.399 vs 0.205). At s = 0.615 below-line CC reaches 0.398 > 0.385–0.390.
- **q(111) does separate (numerical).** Below-line q(111)- and CC-ascents top out at 0.0529 (s = 0.6) and 0.0539 (s = 0.615); C1 < 0 points have 0.0699–0.0775. Block MI under q and the total correlation of (a₁,a₂,a₃) do not separate: the sign of the dependence matters.
- C1-descent with only q(111) ≤ 0.06 (m free) bottoms out at C1 = 0.0774 (s = 0.6) and 0.0268 (s = 0.615, above the line).

**R6 (by-product for SPC, exact).** That capped descent started above the line and crossed it into S59 (support 59): m − T = −2.953e-5, C1 = +0.07738, Θ = +0.00056 (exact sign). Its tangent form is PD (58 positive pivots) and its minimum slack is 1.25e-4. Constrained C1- and Θ-descents from S59 (12 seeds with kicks) do not move. **The below-line C1 record at s = 0.6 drops from 0.180 to 0.077**, and Θ ≥ 0 below the line holds only by 5.6e-4.

## Claims
| id | claim | status |
|---|---|---|
| marginals-1 | "self-referenced product line ⟹ C1 > 0" (witness: all gains > 0, C1 < 0) | refuted (exact) |
| marginals-2 | BLK < witness < p* in six gain statistics | computer-assisted (exact) |
| marginals-3 | 19 marginal statistics do not separate (s = 0.6, 0.615) | numerical |
| marginals-4 | gain, KKT-slack, split, mixed-difference identities | proved |
| marginals-5 | "CC separates" (S63) | refuted (exact) |
| marginals-6 | m ≤ T ⟹ q(111) < 0.06 | conjecture |
| marginals-7 | S59: below line, C1 = 0.0774, Θ = 5.6e-4 | computer-assisted (exact) |

## Connections and next steps
- A proof must use m ≤ T through the optimal factor values m₁, m₂; comparing p with the product of its own marginals (SPC README suggestion) cannot work (R1–R3).
- Candidate reduction: (a) m ≤ T ⟹ q(111) ≤ c; (b) strict local + q(111) ≤ c ⟹ C1 > 0. Both only numerical; (b) has margin 0.027 at s = 0.615.
- Adversarial seat: descents that cross the line from above reach lower below-line C1 than descents confined below it; rerun SPC tests that way (from S59, and at s = 0.615).
- A Θ-route proof of SPC would be nearly sharp (Θ = 5.6e-4 at S59).

Files: `checks/marginals/` (run `analyze.py pool_s0600.json.gz stats_s0600.json` first; `exact_marginals.py` checks every exact claim in ~3 s).
