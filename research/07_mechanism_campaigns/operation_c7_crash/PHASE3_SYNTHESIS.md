# OPERATION C₇ CRASH — PHASE 3 SYNTHESIS: THE M1 GRADE

**Date:** 2026-12-16 ~23:00 ET · **Anchor:** origin/main 9bdadb2 · **Seats:** m1-global-cert, m1-lc, m1-sp5, t6-bias, theta-rank, phase3-redteam, wild-fallback.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Headline

**M1 (IT-GAP via log-concavity) is neither certified nor killed.** The exact n=2 global-optimality gate remains open for s>u1; DNN/K1/KKT-diagonal shifts all fail structurally; the degree-8 K2 SOS SDP was built but its corrected solve was still running at handoff. Log-concavity has an exact reduced inequality, is proved for n=1 (all graphs) and exactly for n=2 on the (conditional) rational branch, with no counterexample; P1 holds numerically at n=3–6 but remains global-only. T6 is negative, so the bias branch is dead. τ(2)=3 is restored numerically.

## 1. M1 gate-by-gate status

### (A) n=2 global optimality — OPEN for s>u1; proved at s=u1
- **[Proved] s=u1:** W_{u1}≽0 and (W_{u1}p*)_i=m₁ on all 49 coordinates ⇒ f_{u1}(p)−m₁=(p−p*)ᵀW_{u1}(p−p*)≥0. This is a complete proof at the endpoint.
- **[Proved] face-uniqueness:** W_S≻0 (λmin .1281 at u1, .0963 at .60) ⇒ candidate is the unique global minimiser on its support face.
- **[Numerical] obstructions for s>u1:**
  - W_s has 20 negative eigenvalues (λmin −.0193/−.0975/−.1786 at .56/.58/.60).
  - DNN is **frozen at θ⁻²=m(u1)=.090851972** for all s∈[u1,.60]; gaps .56 3.110e−4, .58 1.413e−3, .60 2.405e−3. DNN is blind to s>u1 (100% of the gain).
  - K1 fails with growing gap: m_K1 .09108036/.09195463/.09276517 vs candidate .09116300/.09226539/.09325707.
  - KKT-Lagrangian diagonal shift fails sharply (max_{μ≥0 on Sᶜ} λmin(W−diagμ)=λmin(W)); KKT-MILP not closed (17.4% gap at .60); near-optimal 18-support KKT competitor at .093735 (.000478 above candidate).
  - Independent SPDG multistart: candidate is best at .56/.58/.60 (7/80, 19/80, 25/120 hits; next best .0912176/.0927417/.0940619).
  - **K2 (Parrilo level-2, degree-8 sign-flip-symmetric SOS):** fully constructed (44,726 params; 5525 orbit constraints; 49 PSD blocks), coefficient map verified to 3.5e−11; first SCS run gave m=.098775>candidate, exposing a realification sign/index bug (fixed, eigenvalue-checked); corrected SCS still running at handoff. If K2 closes, global optimality follows; if not, its dual pseudo-moment is the exact obstruction.

### (B) Log-concavity / P1 — exact reduction, partial proofs
- **Exact envelope–response identity [Proved]** (factor 2 corrected):
  (log m_n)″ = [Var_q(a)−E_q(a)−2⟨u,(K|_T)^{-1}u⟩_p]/s² = (Var−E)/s² − 2gᵀM_T g/m,
  with q=p_xp_yW_xy/m, a=d_H, K_xy=p_yW_xy/m, g=(m/s)u, M_T=(W_S|_T)^{-1}.
- **Singleton sufficient condition [Proved]:** SONC gives K|_T⪰0, K|_T⪯I ⇒ ⟨u,K^{-1}u⟩≥Var_p(h) ⇒ LC follows from Θ_n(s):=2Var_p(h)−(Var_q(a)−E_q(a))≥0 (matrix-free).
  n=1 LC proved for every graph. n=2 on the rational phases: Θ∈[.165,.175] (margin 11–17×); dense grid min .16508; (log m₂)″ min margin, max −1.7907.
  **No LC counterexample:** all 11 iso classes of 4-vertex graphs (all supports), 34 5-vertex classes, etc. 0 violations.
- **[Numerical] P1 beyond KKT:** second-order can NEVER refute P1 (product support W tensor of PD blocks ⇒ strict local min on its face for all n). Random searches n=3–6 find nothing below product; P1 is C7-specific and fails at s=.62. n=5: Δ₅ = (Δ₁+4Δ₂)/5 exactly; strict local min (smallest positive tangent eig 2.704e−4 at .60); KKT ≤2.2e−15; u1 PSD split m_n(u1)=θ^{−n} [Proved]. P1 at n=5 remains [Numerical].
- **Still missing:** proof of Φ_n≥0 / Θ_n≥0 for all KKT minimisers; P1; n=2 global optimality.

### (C) SP (single-point Δ lower bounds)
- n=5 SP computed: Δ₅ = .24487937/.23830285/.22388519/.21133430 at u1/.56/.58/.60; H₂ floor .165577 at .60 (beats n≤4 .14164). No global lower bound.

## 2. T6 / support / bias — all bias routes dead at d=3
- **T6 NEGATIVE:** d=3 BC_diag at δ=.5459598 over all 19 orbits, phase 0 → max = θ³=36.5172833; 5 blind orbits at θ³: (1,2,3),(1,3,3),(2,2,3),(2,3,3),(3,3,3). Observed orbit (1,1,3)=36.510487. So bias-conditioned θ does not cut at d=3.
- **Support-conditional θ verified:** d2 10.441032600 (|A|=3, C21 = θ(C21) 10.441032529) and 10.441032807 (|A|=4, 28v/49e); d3 36.0807471968 (196v, CLARABEL). Support condensation refuted (d3 support 5, d5 support 6).
- **Support-conditional level-2 Lasserre n=2 = 10 = α₂** in both classes (C21 SCS 9.9999999982; 28v CLARABEL 9.999992908 + SCS pending); unrestricted Las₂ was 10.0127610. Positive finite-n fact; all-n amplifier (support condensation) is refuted.
- **Bias-conditional Lasserre-2 at n=2:** built (5437 Gℓ-orbit vars), UNRESOLVED (CLARABEL ~36 GB killed; SCS still running).
- **Verdict:** no bias/support mechanism survives as a route to Θ<θ.

## 3. θ-rank / fallback
- **AG-1 re-derived [Proved]**: it is a Fekete sandwich (τ(n_k)≤T on an infinite subsequence + supermultiplicativity ⇒ Θ≤L_T≤θ; any L_T<θ ⇒ Θ<θ; uniform τ bound ⇔ finite-level asymptotic exactness). No θ-ceiling used in AG-1 itself; under unproved θ-ceiling τ(n)≤T i.o. ⇒ Θ=θ.
- **τ(2)=3 restored numerically:** new level-3 C7² SDP (K=233, 10 complex-Hermitian blocks, 2164 vars): 5000 ADMM iters → obj 10.000018, dual 10.000025, primal 9.994137; with α₂=10 ⇒ Las₃⁺(C7²)∈[10,10.000025]. τ data = (2,3,≥3,≥3). (Old 10.005/10.010 values were unconverged.)
- **A41-1 first measurements:** C7⁴ Wedderburn defects ~1e−14; random-y leak 1.3e−15; budget δ≤4.62e−12 ⇒ L₂≥3.272088; δ≤6.3e−12 ⇒ still >C23; the required margin is ~6×. y_strict was not saved ⇒ not closed.
- **No uniform τ bound, no L_T<θ.**
- **Wild fallback:** θ-rank ladder roots 3.1636 (n2), 3.2386–3.2405 (n3), 3.2721–3.2845 (n4); n²gap ~.62/.71/.73 ⇒ extrapolates to θ (no plateau); L2<θ remains open. O(C7bar)≤3 via 3-dim orthonormal rep; Las₂(C7bar)=2=α; W32.3 is a level-1 phenomenon only. 7-adic Newton polygon (v7(θ)=2/3) no signal. O(C7) ≤4 and O(C7bar) ≤3; if O(C7bar)≤7/θ the O route dies.

## 4. Red-team corrections to Phase 2
- **Conditional closure constants corrected** (Phase-1 P3 uses I≥Λ(s0)(1−u1/s0), not ln(1/s0)): c=.14164 ⇒ Θ≤3.31011 (not 3.30981); c=.181535 ⇒ Θ≤3.30725; P1 interval 3.30972/3.30671. Exact ∫Λ₂ ds/s=.01306419, ∫Δ₂ ds/s=.01558354 (P2→3.30540; observed ∫Λ→3.27461). The .013203/.011143 window numbers were unreproducible.
- **DNN gap structural:** DNN bound=θ⁻² for all s≥u1.
- **u1 degeneracy:** W_u1 rank 5, W^⊗2 rank 25, optimal face 24-dim; H∈[2.916,3.100] among 300 LP vertices vs stored 2.8465; worst-case Δ₂(u1) is not settled by sampling. (Value/LC unaffected.)
- P1 Hessian true (shifted ARPACK), but prior random-direction margin overstated; exact LC re-run with rational endpoints (valid, conditional).
- **Homology:** H₃=0; β6=125, β7=392 (F2; χ=−266); the 3/5/6 decomposition is the equivariant Euler characteristic, not homology. (See phase0/topologist/BETTI_FINAL.md.)
- fresh-eyes2 support-conditional θ verified; the profile-conditional LP used weak X_ii≤n_a/10 (level-sum equalities untested).
- theta-rank heavy Las₃/A41-1 numbers not independently re-run.

## 5. Next (Phase 4 candidates)
1. **Finish the K2 SOS solve** (corrected); if global n=2 optimality is certified, the M1 remaining obligations are P1/LC and SP.
2. **Attack Φ_n≥0/Θ_n≥0** directly (T-LC-5: evaluate Ψ₅,Θ₅ on KKT points); or prove P1.
3. **θ-rank fallback:** NT-1 close A41-1 (C7⁴ full 1161×1161 Fourier Cholesky), NT-2 representation-reduced level-3 C7³ (τ(3)).
4. If a gate fails: switch to θ-rank ladder or a new mechanism; bias is dead; count-vector arithmetic tooth ≤1.
5. Keep adversarial audit: several Phase-2 constants were wrong; all corrections recorded.
