# Step 22 — ROUND 4 SYNTHESIS: controls, θ-ceiling, char-7, alpha(U_lowe)

**Date:** 2026-12-16 (~17:45 ET) · **Anchor:** origin/main `4d372b2` (clean before this round).
**Follow-ups done:** spectral_architect, coding_hierarchy, char7-probe, wildcard-translator, multiframe-alpha (5 seats). **Still running on wick:** tracial n=4 CLARABEL solve (PID 1034847, started 17:12; ~32 min elapsed, ~4 h CPU, 15.8 GB RSS; no result yet).

## 0. Headlines

1. **H22-015 mixed Lovász–Motzkin — controls PASS and the affineness gap is isolated.** G27 positive control passes (Ψ₁₀=9=ϑ; Ψ₁₁=6=α≤7; Ψ₂₁=54→root 7.3485; Ψ₂₂=36→root 6). A sufficient pair for affineness: (L) k↦log Ψ_{d,k} convex at fixed d, and (E) lim Ψ_{d,d}^{1/d}=Θ. d=4,5 tables are convex in k; **d=6 is not** (Ψ₆₄²>Ψ₆₃Ψ₆₅ and Ψ₆₅²>Ψ₆₄Ψ₆₆) — either L fails or (6,5)/(6,6) are suboptimal (would need Ψ₆₅≥1215 / Ψ₆₆≥1183). Max b_obs −0.018190 ((5,5)) vs floor −0.017890: still consistent. **New falsifiable consequence (wildcard):** affine ⇒ Θ=Θ_mix(1/2)²/θ; Aitken on (2,1),(4,2),(6,3) gives 3.298128 → implied Θ≈3.278704. **If any future Θ_lo exceeds 3.2787, affineness is dead.** Affineness still open.
2. **θ-ceiling at d=2 is now certified (numerical).** d=2 type-LP has exactly **138 vertices**; (∗) ∀q≥0: max_{a∈V} qᵀ(G diag(a)Gᵀ)q ≥ θ² qᵀdiag(1/D)q is certified by a DNN decomposition M=Σλ(A_a−θ²Dinv)=P+N (P⪰0, N≥0; 4 LP-optimal vertices; residual 2.7e−7). (∗) is FALSE for signed q (QCQP min 1.41421) — q≥0 essential. Consequence: LP-sharpened scalar family ≥θ² for all q≥0, equality at 3 profiles. **Also:** a q-independent single-LP-witness certificate is SDP-infeasible (max_a λmin=−3.283), so any proof needs a q-dependent LP optimum (the LP-vertex route is right shape). d≥3 and E=std frame m≥2 remain open.
3. **char-7 7-integrality: UNRESOLVED, certificate irrecoverable.** 35966/979 exists only in state docs; git shows no original scripts. Partially recovered from the Step-3 diff: the exact inverse-box identity W_y=I−Σ_{Δ∈{0,−1}ⁿ}P_{y+Δ}, 2ⁿP_x=I−Σ_y σ(x−y)W_y (valid mod 7, denominators 2ⁿ), verified n=1,2,3; **char-free floor H_f^F(C̄7³) ≥ 28/3 via O_idem(G⊠H)≤O_idem(G)·H_f(H) and O_idem(C7³)≤3·(7/2)²=36.75**; after two tensor steps blocks are 2×2 box sums with det 4. The missing cut is 147D→4·(35966/979)D=146.949944D (0.034% cut). So D1 remains open; char-free floor 28/3.
4. **α(U_lowe_K6): still unresolved.** CP-SAT result FEASIBLE 367..377 stands (t=1 file is junk — UNKNOWN solve's solver.Value has 19,141 bad edges; ignore). All 304 single-vertex removals LP-invisible (1+LP ∈ [368.20,371.31]); pair-removal LP prunes 13/23 pairs; 6-solver SAT portfolio 230 s → no SAT/UNSAT; no 368.
5. **Tracial n=4 solve still running** (32 min). n=2,3 validated in Round 3; no result file yet.

## 1. Status by card after Round 4

| card | state after R4 | one-line next |
|---|---|---|
| **H22-012 tracial n=4** | **RUNNING** (PID 1034847; svec 20,072) | read r3_n4_result.json when it lands; full-matrix check |
| **H22-015 mixed LM** | controls PASS; affineness open; d=6 convexity fail; new Θ≈3.2787 falsifier | prove L+E, or investigate d=6 suboptimality / find deviation |
| **H22-CH-2 θ-ceiling** | d=2 numerically certified; q≥0 essential; LP-witness route infeasible | d=3 instantiation; rational certification; E=std m≥2 |
| **H22-026 char-7 integrality** | unresolved; char-free floor 28/3 recovered; missing 0.034% cut | re-derive 147D→146.94994D in T-block language |
| **H22-027 α(U_lowe_K6)** | unresolved; 367..377; all single-removal LPs fail | stronger exact method or stop |
| **H22-001 weighted pentagon** | parked | — |
| **H22-023 holonomy** | measured, no violation, parked | — |
| **H22-011 SDPI** | not executed | low |
| **H22-024 growing-degree** | no cheap test | — |
| **H22-006** | withdrawn | — |

## 2. Open items after this round

- **The only direct corridor lever left on the table is the running tracial n=4 solve.**
- The mixed-LM affineness question now has both a proof template (L+E) and an empirical warning (d=6 convexity fail).
- The θ-ceiling computation at d=2 was done; extending to d=3 is the next finite check; an exact rational certificate would be needed to call it proved.
- char-7 now has a concrete missing 0.034% cut to re-derive.
- α(U_lowe_K6) remains a hard exact gap (367..377), no clear route.

**Corridor unchanged** (3.2588407547461085 < Θ ≤ 3.3176672073940954; Lean floor 3.258840066218353).
