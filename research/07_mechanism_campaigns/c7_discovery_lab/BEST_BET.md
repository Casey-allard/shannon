# C7 DISCOVERY LAB — BEST BET (final, one page)

**Question.** If you could make one bet on the mechanism that solves Θ(C₇), what is it and what is the next test?

**Answer.** The mechanism is the **all-n response–Dirichlet (LC) budget** — a KKT-specific inequality for the minimiser of `m_n(s)`, not a new relaxation and not a new spectral point. In its first truncation:

> **C₁(n,s) := 2Var_p(h) + E_q[a] − Var_q(r) ≥ 0** for every n≥1, every s∈[u₁,.60], every KKT minimiser p of m_n(s),
> with q(x,y)=p_xp_yW_xy/m, a=# adjacent coordinates, h(x)=E_q[a|X=x], E=E_q[a], r=a−h(X)−h(Y)+E.

Together with the uniform entropy floor **SP**: ∃s₀∈(u₁,3/5), c>0, ∀n: Δ_n(s₀):=min_{p∈argmin m_n(s₀)}(H(p)+ln m_n(s₀))/n ≥ c, the proved (P3) yields **Θ<θ**. The stronger intact form is `Φ_n≥E_q[a]` (the corrected FP-2; equivalently (log m_n(e^{−β}))″≤0).

**Why this is the bet (root quantitative reason).** The exact identity Φ_n=Θ_n+2Σ_j c_j²(1/λ_j−1)≥Θ_n makes C₁ its m=1 truncation: C₁=Θ_n+2(Vh−Kuu)=Θ_n+E_q[(h(X)−h(Y))²]≥Θ_n. Its margin over Θ is the largest in the record: **C₁/Θ = 2.37 at the n=3 33-code branch** (C₁=.230685611, Θ=.097197620 — recomputed today from `checks/rt2_code33_0.600.npy`), 2.48 at n=5 sparse500, 1.59 at n=5 dir1, 1.52 at n=2 .60, 1.24–1.27 at n=1, 1.29 at the product row; over all ten Phase-5 rows C₁/Θ∈[1.24,2.48] and C₁≥.20. The corrected FP-2 also passes every measured point: Φ₃=3.179799653 vs E₃=.433376298; n=5 2.71512 vs 1.02051 and 3.62268 vs .97540. T-02 killed the *pointwise* strengthening (CSB), not this averaged Dirichlet-form target; P1 was already false, but C₁ does not need a product minimiser. There is no uniform spectral gap (λmax<1 = .9886); the Dirichlet form is the one route that does not ask for one. The missing lemma is exactly isolated at `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md` §5 (L1′).

**The next test (cheap, decisive, pre-registered).** An **exact n=2 Sturm/SOS certificate that C₁≥0 on the recorded rational branches**. At n=2 the minimiser is rational; lc-proof §4.6 reduces K to the 5-state (.60) / 6-state (.56) lumped chain. Clear denominators, and run Sturm/SOS for C₁≥0 on both phases. Success gives the first exact finite-n certificate of the target and names its SOS structure for n=3. The n=3 check is already positive (C₁=.230685611, Φ=3.179799653), so the immediate unknown is whether the n=2 branch certificate closes. During this lab the exact rational target was fixed (C₁=4A₂−E²+E−B₂−2Hxy ∈ Q(s) on S21/S20) but the SymPy branch solve was stopped before a sign result (T-08); no certificate is claimed.

**Pre-registered kill.** Any KKT point (any n, any s∈[u₁,.60]) with C₁<0 kills the target; any negative value in the n=2 Sturm/SOS branch kills it; a proof that C₁≥0 is equivalent to Θ≥0 (no weaker) kills the "cheap sufficient" reading; corrected FP-2 dies at any point with Φ_n<E_q[a].

**What I am not betting on.** No fixed-level Lasserre or θ-ceiling escape (Conj L∞, I price .70 that it holds), no new spectral point, no weighted-type gap. My other four cards — level-3 type-limit SDP (.14), K-flat design obstruction (.14), Vrana cohomomorphism (.10), Chvátal–Gomory closure (.08) — are in `seats/conjecturer.md` §2. Branch odds unchanged: Θ<θ .65 / Θ=θ .35. One mechanism, 30% of my stake, and an exact next computation.

— conjecturer

**Tournament context after audit.** Proof-architect's raw score put FI-4 first (25→24 after Q correction) and NT-1 second (24→22 after the factor-M correction); red-team-2's qualitative order put corrected FP-2′ first and FI-4 fifth because FI-4 is θ-strength only and cannot prove strictness. The Director's bet follows the conjecturer and red-team-2: the response–Dirichlet LC budget is the one surviving mechanism coupled to an exact all-n implication with SP and (P3). FI-4, NT-1, FS-1 and AG-1 remain the runner-ups in TOURNAMENT.md.

**Update 2026-12-17 (T-09):** the exact n=2 Sturm test for C1 is now CLOSED on the recorded branch: C1(s)>0 throughout [u1,.60], conditional on G2. Rational functions degree 54/54 (S21) and 38/38 (S20); exact root counts zero. See C1_N2_CERTIFICATE.md. The next unresolved tests are G2 and the all-n C1/SP proof.
