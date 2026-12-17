# C7 DISCOVERY LAB — FI-4 PROOF ARCHITECT

**Seat:** fi4-prover · 2026-12-17 · no ledger edits
**Corridor unchanged:** $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.
**Read:** SEAT_BRIEF; TEST_LOG T-03; seats/field-information.md FI-4; r6_branchA.md Thm A1.3 (134–155); ASSUMPTION_LEDGER A11; seats/field-probability.md; seats/field-combinatorics.md; checks/fi4_test.py; checks/red_team_2_fi4_recompute.py.

## 0. Verdict

| item | status |
|---|---|
| FI-4 itself | **open**; still no counterexample. Corrected n=3 test passes with margin +0.034898 |
| weighted-$\theta$ + Hölder proof route | **dead**: its sufficient lemma FSθ is false at n=2 and n=3 (numeric, SCS optimal) |
| exact missing step | a **code-aware** Λ-Shearer defect inequality (M, §5); no weight-only inequality can prove FI-4 |
| T-03 | **number corrected**: it used the KKT law p (support 66), not the uniform 33-code law; the PASS survives |

## 1. The claim and its objects

Let $G=C_7$, $C\subseteq G^{\boxtimes n}$ independent, $U$ uniform on C, $q_B$ the law of $U_B$;
$\theta_B(w)=\max_{x\in TH(G^B)}\sum_v w_vx_v$ (weighted theta) and
$$\Lambda_B(q)=H(q)+\max_{x\in TH(G^B)}\sum_v q_v\log x_v=\inf_{w>0}\big[\log\theta_B(w)-\langle q,\log w\rangle\big].$$
**FI-4.** For every fractional coordinate cover $(B_j,\alpha_j)$: $B_j\subseteq[n]$, $\alpha_j>0$, $\sum_{j:i\in B_j}\alpha_j=1\ \forall i$,
$$\log|C|\le\sum_j\alpha_j\Lambda_{B_j}(q_j).\qquad\text{(FI-4)}$$
For a partition ($\alpha=1$, disjoint blocks) this is E5 (r6_branchA:142–149).

## 2. The weighted-theta architecture, and the exact lemma that would suffice

The E5 proof is: for weights $w_B$, $\sum_{x\in C}\prod_B w_B(x_B)\le\theta_{G^n}(\otimes w_B)\le\prod_B\theta_B(w_B)$ (weighted-theta $\boxtimes$-multiplicativity), then Jensen and $\inf_{w_B}$.
For a fractional cover put $w(x)=\prod_j w_j(x_{B_j})^{\alpha_j}$. Jensen gives
$$|C|\exp\Big(\sum_j\alpha_j\langle q_j,\log w_j\rangle\Big)\le\sum_{x\in C}w(x)\le\theta_{G^n}(w)\le\prod_j\theta_{B_j}(w_j)^{\alpha_j},$$
where the last inequality is the sufficient lemma:

**FSθ (fractional weighted-theta Shearer).** For every fractional cover and all $w_j>0$,
$$\log\theta_{G^n}\!\Big(\prod_j w_j\circ\pi_{B_j}^{\alpha_j}\Big)\le\sum_j\alpha_j\log\theta_{B_j}(w_j).\qquad\text{(FSθ)}$$

FSθ ⇒ FI-4: taking logs and inf over $w_j$ gives $\log|C|\le\sum_j\alpha_j[\log\theta_{B_j}(w_j)-\langle q_j,\log w_j\rangle]\to\sum_j\alpha_j\Lambda_{B_j}(q_j)$.
FSθ is exactly what the E5 proof uses for a partition. **FSθ is false** (§3), so this route is closed.

## 3. FSθ is false: SCS counterexample at n=2 and n=3

$\theta$ is solvable by the standard theta-body SDP ($Y\succeq0$, $Y_{00}=1$, $Y_{0v}=Y_{vv}=x_v$, $Y_{uv}=0$ on strong-product edges), SCS eps=1e-6 (all solves optimal).
Calibration: SCS gives $\theta(C_7)=3.31766685$ (CLARABEL 3.31766720), $\theta(C_7^2)=11.00691650$, $\theta(C_7^3)=36.5172832692=\theta^3$.

Random Gaussian $s\sim N(0,I)$, $w=e^s$; seed 424242.
* n=2, cover $B_1=\{0\},B_2=\{1\},B_{12}=\{01\}$, $\alpha_1=\alpha_2=1-t$, $\alpha_{12}=t$: 5 of 12 trials violate FSθ (trials 1,5,7,9,10).
* n=3, pair cover $\alpha_{ij}=1/2$: both completed trials violate (the run hit its 1800 s timeout after trial 1).

| n | trial | t | LHS logθ | RHS Σα logθ | LHS/RHS |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | .5 | 15.797640 | 15.580741 | 1.0139 |
| 2 | 5 | .25 | 54.871012 | 25.256044 | 2.173 |
| 2 | 7 | .1 | 24.053490 | 12.248989 | 1.964 |
| 2 | 9 | .1 | 137.271184 | 28.612331 | 4.798 |
| 2 | 10 | .25 | 17.451600 | 15.082676 | 1.157 |
| 3 | 0 | — | 109.138524 | 50.329389 | 2.168 |
| 3 | 1 | — | 110.037481 | 54.130454 | 2.033 |

The violations are factors 1.01–4.80, far above SCS accuracy. Calibration values agree with CLARABEL to <4e-7.
**Caveat:** no CLARABEL re-solve was run before the lead's stop order; the counterexample is [Numerical], not yet dual-solver-confirmed.

## 4. Proved piece; what does not imply FI-4

**Conditional Marton lemma [Proved].** For any block B and $R=[n]\setminus B$, $H(U_B\mid U_R)\le\Lambda_B(q_B)$.
Proof: condition on $U_R=u$; the fiber $C_u$ is independent in $G^B$; E5 on one block gives $H(U_B\mid U_R=u)\le\log|C_u|\le\Lambda_B(q^u)$; average and use concavity of $\Lambda_B$ (inf of affine in q).
Chaining this over a partition re-derives E5. Shearer's proof instead conditions on $B_j\cap[0,i-1]$, not on the whole complement, so this lemma does not extend to fractional covers.

**Not implied by partition block-Marton via convex mixtures.** The three-pair cover $\alpha_{01}=\alpha_{02}=\alpha_{12}=1/2$ is a vertex of the fractional-cover polytope (the three tight equations force $\alpha=1/2$), and cannot be a convex combination of partition vectors: $\alpha_{01}+\alpha_{02}+\alpha_{12}=1.5$ would need total partition weight ≥1.5.
**Not implied by Shannon–Shearer.** Shearer gives $H(U)\le\sum_j\alpha_jH(q_j)$ only. $\Lambda_B(q)$ can be strictly below $H(q)$: for q uniform on $C_7$, $\Lambda_1=\log\theta<\log7=H$. The missing amount is exactly the θ-saving. No known linear/non-Shannon entropy inequality contains a $\theta$ term (Stage 36: those LPs are θ-tight).

## 5. Exact missing lemma

**M (Λ-Shearer defect).** For all n, independent $C\subseteq C_7^n$, fractional covers:
$$\sum_j\alpha_j\big(H(q_j)-\Lambda_{B_j}(q_j)\big)\ \le\ \sum_j\alpha_jH(q_j)-H(U).\qquad\text{(M)}$$
This is exactly FI-4 (Shearer is the inequality $H(U)\le\sum_j\alpha_jH(q_j)$). Equivalently: the Shearer defect must dominate the total θ-savings.

One can also put the missing step purely in weighted-$\theta$ language: with
$$F(q)=\inf_{w_j>0}\Big[\log\theta_{G^n}\!\Big(\prod_jw_j^{\alpha_j}\Big)-\sum_j\alpha_j\langle q_j,\log w_j\rangle\Big],\quad G(q)=\sum_j\alpha_j\Lambda_{B_j}(q_j),$$
Jensen gives $\log|C|\le F(q)$ always. FSθ would give $F(q)\le G(q)$; FSθ is false, so a proof of FI-4 must show $F(q)\le G(q)$ **for realizable code marginals** (or prove FI-4 some other way).

## 6. First decisive tests (not run: lead stop order)

1. n=4 108-code, six pairs α=1/2 (and the four triples α=1/3): compute all $\Lambda_2$ (49-state SDP) / $\Lambda_3$ (343-state SDP, SCS ≈4 s). Counterexample iff $\frac12\sum_6\Lambda_2<\log108$. This is the next requested falsifier.
2. Random independent sets (n=3,4) against the pair/triple fractional covers (same computation, no code search).
3. Compute $F(q)$ for the 33-code's actual pair marginals: does the weighted-theta envelope already exceed $G(q)$?
4. CLARABEL cross-check of one FSθ violation (dual-solver gate).

## 7. Fusion notes (read: field-probability, field-combinatorics)

* **field-probability (FP-1, lines 43–66).** The lesson of FP-1/CSB is that pointwise strengthenings die at the actual KKT law. FSθ is the same pattern: a weight-pointwise strengthening that is false. A proof of FI-4 must use the actual code-marginal law (realizability of the overlapping q_j), not an inequality valid for all weights. There is no overlap with LC/FP-2: FI-4 is entropy-only and does not touch the equilibrium.
* **field-combinatorics (FC-1, lines 32–55).** FI-4 at equality forces simultaneously $q_{B_j}\in S(C_7^{B_j})$ for all blocks of an overlapping cover; FC-1's K-flat Fourier equality condition is the natural further constraint. FI-1 however says $u^{\otimes k}\in S(C_7^{\boxtimes k})$ for all k, so block faces alone are consistent — only the non-block-local FC-1 design condition can cut. FC-1 and FI-4 are complementary: one is a Fourier equality condition, the other an entropy inequality.
* **field-information (FI-4, FI-1).** FI-1 kills MH-1 by the iid θ-design; FI-4 is the only uncollapsed all-n shape of that memo. Its own first test (T-03) passed, but its number was computed from the KKT p-marginal, not the uniform code law.

## 8. Corrected T-03 (red-team 2, checks/red_team_2_fi4_out.json)

The T-03 pair marginals were those of the KKT vector p (support 66, code mass .769), not of the uniform 33-code law. Reconstructed orbit-0 33-code (independence re-checked, 0 conflicts):
$H(q_{01})=H(q_{02})=H(q_{12})=3.202445121$ and $\Lambda=$ 2.356045825, 2.350969380, 2.355795615 (CLARABEL; SCS same to <3e-7).
$\frac12\sum\Lambda=3.531405410>\log33=3.496507561$, margin **+0.034897849** (the p-law margin was +0.044770128). The PASS survives.

## 9. Files / reproduction

* checks/fi4p_fshearer_test.py — the FSθ test (SCS).
* checks/fi4p_fshearer_out.txt — stdout transcript (timeout after n3 trial 1, before JSON dump).
* checks/fi4p_fshearer_out.json — the same numbers transcribed.
* checks/red_team_2_fi4_out.json · checks/red_team_2_fi4_recompute.py — corrected uniform-code T-03.
* checks/fi4_test.py, checks/fi4_test_out.json — original T-03 (KKT p-law).
* checks/fi4p_theta_holder.py — obsolete timing probe with a wrap-around adjacency bug; superseded by fi4p_fshearer_test.py, do not cite.

**Tags:** FSθ [Numerical, refuted]; conditional Marton [Proved]; FI-4 [Numerical, open]; M [missing lemma].
**Calibration.** No new bound is claimed; nothing here over-kills C5 or claims a G27 result.
