# C7 DISCOVERY LAB — TEST LOG

All tests on wick CPU unless noted. Corridor unchanged: $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.

## T-01 — MH-1 exchangeable consistency is vacuous  [KILL; Proved theorem + numerical feasibility]

**Date:** 2026-12-17. **Seat:** lead, independently confirmed by field-probability and field-algebraic-geometry.

**Test.** Recover E5's Λ and P_k from `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchA.md:151–155`:
`Λ(G,q)=H(q)+max_{x∈TH(G)} Σ q_v log x_v`, maximizers `S(G)={x/θ: x∈TH(G), Σx=θ}`.
The block-Marton law makes S(C7^⊠k) the only necessary local limit. MH-1 claimed an inconsistent finite-k family would prove Θ<θ.

**Result.** For every vertex-transitive G, uniform∈S(G) (r6_branchA:155); and for x∈S(G), x^{⊗k}∈S(G^⊠k) (r6_branchA:256; tensor product of theta-body points is theta-body for ⊠).
Therefore q_k=uniform on [7]^k is exchangeable and deletion-consistent and lies in S(C7^⊠k) for all k. The consistency system is always feasible; MH-1/CAR-4 can never fire. Λ normalisation is irrelevant to this obstruction.

**Independent numerics (lead).** `checks/mh1_triviality_check.py`: CLARABEL and SCS feasibility SDPs with diag(Y)=θ_k/7^k find Y≽0, edge zeros, border diagonal at k=1 and k=2 (min eig ~−7e−10 CLARABEL, −3e−12 SCS at k=1; −1.4e−10, −2.3e−11 at k=2, status optimal). Negative control diag=1.01θ/7 is infeasible. Files: `checks/mh1_triviality_check.json`. This is corroborating numerics only; the uniform tensor argument is [Proved].

**Verdict.** [Refuted] MH-1 is a finite-k falsifier of Θ=θ. This was also predicted by the G27 ghost theorem (r6_branchA:256): any purely block-Marton/theta-face argument would prove Θ(G27)=9. A genuine local-limit obstruction needs a constraint not attained by uniform^k.

**Red-team correction (RT1).** A proof-architect draft sentence 'uniform∈S(H) for every H via X=(θ(H)/|V|)I' is FALSE (P3 is a counterexample; that diagonal block is not PSD unless θ≤1). T-01 uses only vertex-transitivity: average a maximizer over Aut(G), giving x=(θ/|V|)1∈TH. C7^k is vertex-transitive. T-01 stands.

## T-02 — FP-1 CSB conditional self-bounding inequality: refuted at n=5 and at the n=3 33-code branch  [KILL]

**Date:** 2026-12-17. **Prompted by:** field-probability memo §FP-1 (conjecture from n=2 data; asked for this exact first test).

**Object.** For a KKT minimizer p of m_n(s), q(x,y)=p_x p_y W_xy/m, a(x,y)=# coordinates adjacent, h(x)=E_q[a|X=x], E=E_q[a]:
 `Θ_n=E+Var_q(h)−E_q[Var_q(a|X)]`, and the proposed pointwise sufficient inequality
 `CSB: Var_q(a|X=x) ≤ h(x) + (h(x)−E)²` for every x in supp p.
Averaging CSB gives Θ_n≥0; it is a new sufficient lemma (not known at n>2).

**Test.** Evaluated the exact conditional distributions on saved minimizer vectors: phase-3 n=5 `dir1` and `sparse500` (`phase3/m1-sp5/sp5_locmin_*.npy`), and the n=3 33-code branch at s=.60 and .62 (`/tmp/p1proof_code33_0.600.npy`, `.620.npy`; stored support 66/56). Script: `checks/csb_test.py`; output `checks/csb_test_out.json`.

| point | E | Vh | E Var(a\|X) | Θ_n = 2Vh−(Var−E) | CSB min slack | CSB violations / support |
|---|---:|---:|---:|---:|---:|---:|
| n=5 dir1, s=.60 | 1.020514869 | .261082198 | .890835738 | .390761329 | −1.37038 | 136 / 1438 |
| n=5 sparse500, s=.60 | .975397007 | .304580408 | 1.107387331 | .172590084 | −1.85947 | 293 / 1168 |
| n=3 33-code, s=.60 | .433376298 | .149796581 | .485975258 | .097197620 | −.45736 | 19 / 66 |
| n=3 33-code, s=.62 | .364637491 | .141933459 | .433817120 | .072753831 | −.45384 | 17 / 56 |

All rows satisfy the identity `Var=E_q[Var(a|X)]+Vh` to ≤3e−10 and reproduce the Phase-5 E,Vh,Θ to quoted digits. The CSB slack is large and negative. **VERDICT: CSB [Refuted].** The averaged identity Θ_n≥0 is unaffected (it is an identity; CSB was only a sufficient pointwise strengthening). This does not refute LC/Θ_n≥0. It kills the probability seat's first new sufficient conjecture and says any proof of Θ_n≥0 needs real covariance structure beyond a pointwise variance≤mean-plus-bias² bound.

**Caution:** a first version of the lead script miscomputed E_q[a²] (double counted h²), giving negative Θ and false diagnosis; fixed and rerun. The corrected numbers exactly match the Phase-5 lc-proof/m1-lc table. We record the error transparently.

## T-03 — FI-4 fractional-cover block-Marton inequality: first decisive test PASSES (not refuted)  [Numerical]

**Date:** 2026-12-17. **Prompted by:** field-information memo FI-4; first test specified there.

**Inequality (candidate, unproved).** For every independent $C\subset C_7^n$, every fractional cover $\{B_j\}$ with weights $\alpha_j>0$ and $\sum_{j:i\in B_j}\alpha_j=1$, with $q_j$ the $B_j$-marginal of the uniform codeword:
`log|C| <= sum_j alpha_j Lambda_{B_j}(q_j)`, where `Lambda_B(q)=H(q)+max_{x in TH(C7^B)} sum_v q_v log x_v`.  Partitions are E5 (proved); overlapping covers are the new S-shape candidate.

**Test (object corrected by RT2; see below).** n=3, KKT vector `p1proof_code33_0.600.npy` (66 nonzero entries), three-pair fractional cover {01},{02},{12} with alpha=1/2. This first run used the KKT p marginals, NOT the uniform 33-code law required by the statement; RT2 recomputed the actual uniform 33-code test. Computed the three 49-state pair marginals, H(q), and the theta-body SDP max_q log x by CLARABEL and SCS independently (`checks/fi4_test.py`, `checks/fi4_test_out.json`).

| pair | H(q) | Lambda_2(q) CLARABEL | SCS |
|---|---:|---:|---:|
| 0,1 | 3.447035283 | 2.364627510 | 2.364627509 |
| 0,2 | 3.468077788 | 2.364036771 | 2.364036770 |
| 1,2 | 3.339980113 | 2.353891099 | 2.353891098 |

`.5 sum Lambda = 3.541277690` versus `log 33 = 3.496507561`, margin `+0.044770128`. **PASSES** (both solvers agree to <1e-6). This does not prove the inequality; it removes the cheapest falsifier. No claim on Theta; see FI-4 path.

**RED-TEAM-2 OBJECT CORRECTION (important).** The q's above are marginals of the 66-support KKT p, not of the uniform law on a 33-code. RT2 rebuilt the actual 33-code (orbit 0, 33 words, 0 conflicts): its uniform pair marginals have H=3.2024451212 and Λ₂ (CLARABEL) =2.3560458252, 2.3509693795, 2.3557956152 (SCS agrees to <3e−7); 1/2ΣΛ₂ =3.53140540997, margin +0.0348978485 over log33=3.4965075615. Still PASSES. Two more extreme 33-code orbits: min-H margin +0.04072, max-H margin +0.04842. n=4, the 108-code (108 words, 0 conflicts) with the **correct** symmetric all-six-pair cover α=1/(n−1)=1/3 (α=1/2 is not a cover) gives (1/3)ΣΛ₂=4.7908942183 vs log108=4.6821312270, margin +0.108763. So FI-4 survives the corrected small tests. Do not quote +.04477 as the uniform-code test; it is the (non-uniform) KKT-p variant. RT2 also notes FI-4 is not implied by Shearer; the weighted-theta form (★) is a sufficient strengthening, not equivalent; and Λ₃ at the 33-code was not computed (memory/time OOM).

**Note.** In the SDP objective the 13-15 zero-probability states are omitted from sum q log x; theta body has all 49 variables and edge constraints. If the inequality were false it would have died here; it did not. RT2 has now run the corrected n=4 108-code all-pairs cover with α=1/(n−1)=1/3 (passes, see above). Next: Λ₃ at the 33-code (343-state theta-body SDP; not finished) for the submodularity test, or a proof of the sufficient weighted-theta Hölder inequality (★).

## T-04 — Corrected FP-2 (g_n''≤0 ⇔ Φ_n≥E_q[a]) passes at n=3 33-code branch  [Numerical]

The conjecturer found a factor-n slip in field-probability's FP-2: g_n(β)=log m_n(e^{-β}) has g_n'(β)=−E_q[a], so g_n''=E_q[a]−Φ_n (not nΛ_n−Φ_n with the wrong threshold). The corrected inequality Φ_n≥E_q[a] is stronger than LC and holds at all 10 Phase-5 rows (their published values). Lead independently rebuilt K and its p-symmetrisation at the n=3 33-code .60 point: spectrum 0.00014793…1.0 (including six λ=1 components), ⟨u,K^{-1}u⟩=1.691097595, Φ=3.179799649, E=.433376298, Θ=.097197620 (all equal to the Phase-5/conjecturer values). Code `checks/fp2_phi_check.py`, result `.json`. Since only a finite set of points is checked, this is evidence, not proof. (Reminder: when computing Φ, include all λ=1 eigencomponents; zeroing just one gave 3.1708 — fixed.)

The pre-registered .62 falsifier also passes: the n=3 33-code branch .62 has E=.364637491, Φ=1.709597949, Θ=.072753831 (λmin(K)=.00173985). No counterexample to corrected FP-2 at the tested points.


## T-05 — NT-1 Hasse-norm n=2 test: partial, no decisive answer  [Numerical]

Experimenter rebuilt the n=2 Delsarte LP: HiGHS optimum θ²=11.00691569901816. **The previously quoted 28-dimensional optimal face did not reproduce**: 60 random optimal points span affine rank 8; the 40 zero Fourier rows give 48−40=8. The Galois-covariant Hasse-norm linear relaxation at M=11 is feasible (24 real coefficients, equality rank 5; 100 optima span rank 18), but the restriction to Galois-invariant (rational) α is infeasible at M=11. No Hasse-admissible point was produced: the first local-norm parity checker omitted split primes and rejected 199/200 planted norms; the corrected filter was not revalidated (timed out) and 200 boundary vertices gave no admissible point. No conclusion. Next: validate the local test on planted norms z z̄ at all places, then test rational interior points of the 19-dim polytope; a hit at M=11 kills NT-1, an emptiness proof gives D_HN(7,2)≤10. Files `checks/nt1_hasse_result.json`, `checks/nt1_hasse_test.py`, `seats/experimenter.md`.

## T-06 — FS-1 recovered Probe CS-4 Part C cohomomorphisms: first test negative  [Numerical/exact]

Recovered from stage37: three induced-C7 scalar relations of degree 2: x²≥x+6 (axis, wave; root 3.0) and x²≥x+4 (diag; root 2.56155). Independent rebuild verified all three and α(rem); exhaustive all 5712 induced C7's of C7² gives α(rem) histogram {4:14,5:196,6:5502}, max root 3.0. Both positive sets [3,∞) and [2.56155,∞) contain the whole corridor, so these do not isolate θ. A k=3 lift (H=C7²×{0}, rem α=20) gives root 3.09198, still below the corridor. Exact filter for any degree≤6 isolator: mθ(x)=x³+7x²−49x+49 must divide q−p; the degree-3 candidate mθ≥0 is precisely Θ=θ. No degree 3–6 record exists. Files `checks/fs1_probe_cs4_verify.py/.json`, `seats/fs1-tester.md`.


## T-07 — FSθ weighted-theta Shearer lemma numerically refuted (FI-4 proof route)  [Numerical, SCS]

FI-4 prover tested the natural sufficient lemma FSθ: $\log\theta_{C_7^n}(\prod_j w_j^{\circ\pi_{B_j}^{\alpha_j}})\le\sum_j\alpha_j\log\theta_{C_7^{B_j}}(w_j)$. With SCS eps=1e-6 (all solves optimal) and random Gaussian $s\sim N(0,I), w=e^s$ (seed 424242): n=2 mixed cover (α1=α2=1−t, α12=t) has 5/12 trials violating, ratios 1.014–4.798; n=3 pair cover (αij=1/2) both completed trials violate (ratios 2.168, 2.033). Calibration SCS θ(C7)=3.31766685, θ(C7²)=11.00691650, θ(C7³)=36.5172832692. There was no CLARABEL re-solve before stopping: **[Numerical, dual-solver pending]**. FSθ being false does not refute FI-4; it kills the natural weight-only proof. The exact missing lemma is code-aware: the Λ-Shearer defect inequality Σα_j(H(q_j)−Λ(q_j)) ≤ Σα_jH(q_j)−H(U); equivalently $F(q)\le G(q)$ for realizable code marginals. Files `checks/fi4p_fshearer_test.py`, `checks/fi4p_fshearer_out.txt/.json`, `seats/fi4-prover.md`.

## T-08 — C₁ exact n=2 certificate: exact target fixed, no certificate completed  [Partial]

c1-certifier reduced the next best-bet test to one exact rational inequality. On the recorded S21/S20 branch ($s^*=.5635461759667169$), with $p_x=(W_S^{-1}1)_x/D_S$, $m=1/D_S$, $A_2=\sum p_xh_x^2$, $B_2=m^{-1}\sum p_xp_yW_{xy}a_{xy}^2$, $H_{xy}=m^{-1}\sum p_xp_yW_{xy}h_xh_y$, exactly $C_1(s)=4A_2-E^2+E-B_2-2H_{xy}\in Q(s)$. Missing: show numerator has no root and is positive on both phase intervals (Sturm/SOS). The SymPy exact solve was stopped before a sign result (null, not a refutation). Also conditional on n=2 global optimality (G2). File `seats/c1-certifier.md`, `checks/c1_exact_sturm_attempt.py`, status JSON. No corridor change.


## T-09 — Exact n=2 C1 Sturm certificate CLOSED (conditional on G2)  [Proved, computer-assisted; conditional]

Follow-up to T-08. On the recorded rational two-phase candidate branch, exact rational reconstruction gives $C_1(s)=P(s)/Q(s)$: S21 degrees 54/54 on $[5549/10000,5636/10000]$, S20 degrees 38/38 on $[5635/10000,3/5]$. Exact Sturm root counts are 0 for P and Q on both intervals; after sign normalisation the endpoint signs are positive; hence $C_1(2,s)>0$ throughout the branch window. Sturm variation counts: S21 P 26→26, Q 10→10; S20 P 18→18, Q 7→7. The rationals were reconstructed by CRT (60 primes S21, 20 S20) from exact modular evaluations and validated against exact Sympy values at s=56/100 (C1=.287418078837) and s=3/5 (C1=.260627141366); final P/Q matches c1_mod at 1469 additional points. This closes the pre-registered n=2 test for the best-bet $C_1$ but **is conditional on G2 and is not an all-n proof**. Detail and files: `C1_N2_CERTIFICATE.md`, `checks/c1_n2_certificate.json`.


**Independent verification (2026-12-17):** `seats/c1-verifier.md` returns PASS on the conditional T-09 claim (independent exact checks at 12 rational points, Sturm values, degree bound), with only a fixed helper bug (c1_modular.solve_frac now uses Fraction(A[i][j]) not int(Fraction); c1_frac now matches 0.287418078837/.260627141366). G2/branch validity remain conditional.
