# OPERATION C₇ CRASH — PHASE 5 SYNTHESIS: P1 IS FALSE; LC STANDS; THE FINITE REDUCTION IS LOST

**Date:** 2026-12-17 ~00:12 ET · **Anchor:** origin/main 4ab9c35 · **Seats:** lc-proof, m1-lc, p1-proof, lc-adversary, theta-rank, mechanism-hunter, proof-architect5, red-team5.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Headlines

1. **P1 block saturation is FALSE inside [u1,.60].** p1-proof found a strict KKT point at s=.60, n=3: support 66 (deformation of a 33-code), λmin(W³_S)=.0460, on-support gap 4.1e−11, off-support slack ≥5.71e−5, value **.02860463949458 < m₁(.60)m₂(.60)=.02862345718016** (relative gain 6.57e−4). True P1 boundary: **s_c=.5956882059** (bisection). P1 holds below s_c, fails above. Caveat: comparison uses m₂ candidate .093257070; P1 is unconditionally false at .60 iff true m₂*(.60)≥.09319576 (K2 dual lower bound is .09312228).
   - Consequences: **Δ₃(.60)=.13209** (not .23120), so the old IT-GAP floor c=.1815 / min .181535 at .60 is void; the P1⇒LC finite reduction (Theorem F) covers only [u1,s_c].
   - **ERRATUM (red-team5 addendum):** the old “P1 fails at .62” reasoning was a stale-n1 artefact, but P1 is STILL FALSE at .62 via the n=3 33-code branch: .028978109 < block .029098808 (KKT verified: eigmin .03118, slack 8.29e-5). The n=1 branch switch at φ⁻¹=.6180339887 is real and the true m₁(.62)=.309160305, but the earlier “P1 value holds at .62 / LC may extend to 1/φ” comparison used only the block branch and is WITHDRAWN. P1 fails on (.595688,1]. At .60 the code-branch has Φ₃=3.18, Θ₃=.097, CS=2.67 (LC survives there). With c=Δ₃(.60)=.132092, P3 gives Θ≤3.31075 / interval 3.31040 (s0=.60).
2. **LC survives; no counterexample.** Spectral hierarchy: Φ_n = Θ_n + 2Σ_j c_j²(1/λ_j−1) ≥ C_m := Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩ ⇒ Φ_n; C_1 = Θ_n+Dirichlet(h) ≡ δ≤2Var_p(h) (the surviving sufficient condition). Θ_n=2Var_p(h)−(Var−E)≥0 is the simplest target; CS form 2Var_p(h)²≥(Var−E)⟨u,Ku⟩. No violation at n=5 .62 (26 starts; all endpoints above product; non-product candidates are saddles); n=7 product trivial. LC is not C7-specific in available tests (all small graphs). Still [Conjecture].
3. **Red-team corrections:** Phase-5 "ANOVA decomposition" was false (E_q[r|X]=E−Kh≠0; Cov(h(X),r)=−⟨u,Ku⟩; corrected Var_q(a)=2Var_p(h)−2⟨u,Ku⟩+Var_q(r)). The surviving sufficient chain is δ≤2Var_p(h) ⇒ CS ⇒ LC. The (I)+(II) chain is withdrawn; δ≤0 fails sparse500. Also corrected: ⟨u,Ku⟩ at product .60 is .131822 not .17127 (.100933 at u1); CS margins unaffected.
4. **θ-rank:** exact representation reduction of level-3 C7³: 20 χ-orbits, 65 isotypic blocks, largest single block 15,444²; Σd=308,880; Σd²=2.107e9 complex (33.7 GB dense); Σd³=1.757e13. Symmetry alone does not avoid the block; τ(3) remains open. Alternatives (χ=0-only or B₃-trivial 423-block relaxation; column generation) noted.
5. **New mechanism candidates (mechanism-hunter):** MH-1 exchangeable local-limit consistency (a consistent family q_k∈P_k; needs the exact E5 Λ definition first; the one potentially new finite test), MH-2 Λ-defect stability, MH-3 profile-DP, MH-4 witness-entropy (dead). None outranks LC/P1; no new mechanism claimed.
6. **Proof architecture after P1 death:** the one quantified obligation remains (O): ∃s0,c ∀n∀s∈[u1,s0] LC–Φ and ∀n Δ_n(s0)≥c ⇒ Θ≤θe^{−c(1−u1/s0)} (P3). With P1 false, the finite reduction is lost: G2 (n=2 global optimality; K2 gap 1.35e−4) plus LC for all n plus SP all-n are open. No induction found (candidate curvature subadditivity fails at n=5 dir1: −7.542 vs −8.140).
7. **Status of the M1 bet:** the all-n LC inequality is still empirically intact, but the clean P1 route is dead; minimisers at .60 n=3 are non-product (33-code branch). The 49-variable n=2 molecule is no longer the whole story.

## 1. Corrected numbers / evidence

- n=2 (correct T, from proof-architect5): Φ₂=2.45536/3.04173/1.07366/1.31266 at u1/.56/.58/.60; Θ₂=.17548/.17122/.16899/.17100; CS margins 33.9/38.1/31.2/22.0. Block additivity at .60: Φ₃=1.61770=Φ₁+Φ₂, Φ₄=2.62533=2Φ₂.
- n=5: product Φ₅=5.17807 (u1)/2.93037 (.60), Θ₅=.51204/.50796; dir1 Φ₅=2.71512, Θ₅=.39076, CS=7.09; sparse500 Φ₅=3.62268, Θ₅=.17259, CS=2.41.
- n=3 .60 counterexample: value .02860463949458, H=3.95046, Δ₃=.13209 vs P1 .23120.
- .62 correction (red-team5 addendum): n=1 true branch at .62 is m₁=.309160305, Δ₁=.184132; the block-branch numbers Δ₃=.166232, Φ₁=.090473, Φ₂=.719376, Φ₃=.809848, Θ₃=.259480 are for the block branch only and are NOT the global minimiser; the n=3 code branch is lower (.028978109).
- K2 status unchanged: at .60 dual bound .09312228, candidate .093257070, gap ≥1.35e−4.

## 2. What is actually left (after Phase 5)

1. **LC** (no proof, no counterexample; P1 route dead). Direct proof of Φ_n≥0 or a weaker sufficient inequality (C1, Θ, CS) for all n would restore the all-n arrow, but it must handle non-product minimisers.
2. **G2** — n=2 global optimality: K2 dual .09312228 < candidate .09325707 (gap 1.35e−4); K3 or a new certificate; also would settle whether P1 is unconditionally false at .60 (threshold .09319576).
3. **SP all-n** — recompute the floor with the new Δ₃=.13209; no proof of any all-n lower bound.
4. **θ-rank** — τ(3) blocked by 15,444² block; L₂≥3.272085 unconditional; no L₂<θ evidence.
5. **New mechanism** — MH-1 (exchangeable local-limit consistency) is the only fresh candidate, and its Λ definition must be recovered.
6. Dead: bias, arithmetic tooth, Face-I O(C7), P1 finite reduction, SOS degree ladder ≤K2.
