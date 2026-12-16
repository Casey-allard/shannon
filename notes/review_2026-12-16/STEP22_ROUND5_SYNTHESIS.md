# Step 22 — ROUND 5 SYNTHESIS: cross-pollination after Round 4

**Date:** 2026-12-16 (~18:55 ET) · **Anchor:** `a88fca1` (+ any Round-5 commits) · Seats: spectral_architect, coding_hierarchy, type_lp_beyond, geometry_fourier, char7_probe, wildcard_translator, rep_tracial_quantum (SCS verification).
**Corridor unchanged:** `3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954`.

## 0. Headlines

1. **θ-ceiling now certified (numerical) at d=2 AND d=3.** d=3: 20 orbital types (commutative, Gelfand), D₃ values (Σ343), LP=θ³=36.517283269; cutting-plane over 16 LP-optimal vertices hits a DNN SDP feasible at iteration 0 with support on just 2 vertices (λ=.58764/.41236; P eigmin −2.2e−8, N min 0, residual 3.5e−8); 20k Dirichlet q min ratio 37.90>θ³; q=e_triv gives θ³. d=4 breaks (35 types, 2401² matrices). Rational λ exists (d2 (1/4,1/5,7/20,1/5); d3 (3/5,2/5)) but exact rational P,N is still open. OA(1)-sharpened θ-ceiling at d=2: P1 has 13 vertices / unique optimum; min B_sharp^OA1 = θ² (numerical; the P0 DNN certificate is infeasible on P1 → no certificate yet). Vertex-enumeration no-go is a per-family finite quadratic check for bounds linear in a; it cannot see nonlinear constraints.
2. **Mixed-LM d=6 convexity failure mostly fixed.** Ψ₆₅=1217.583865 via (5,5)⊗(1,0)=367·θ (old 1202.26 local-opt gap). d=6 slopes now convex on k=0..5 (Ψ₆,ₖ=θ·Ψ₅,ₖ for k=2..5). Only endpoint k=5→6 fails (needs Ψ₆₆≥1213.590; Ψ₆₆=1109 from the 1109-code, robust). Restated sufficient gap: (L_int) convexity for 0≤k≤d−1 plus (E′) lim Ψ_{d,d−1}^{1/d}=Θ (3.2347, 3.2600, 3.2678 for d=4,5,6). Wildcard falsifier cross-check consistent: all 25 cells below affine chord; max implied Θ lower bound 3.257866<Θ_lo=3.258841; any Θ_lo>3.278704 kills affineness.
3. **Tracial n=4: the SCS eps=1e-4 point is infeasible (invalid) — confirmed by rerun.** 22/38 blocks negative (min eig −3.2845e−4), min ρ₂=−2.48e−5, eq resid 6.56e−8, objective 121.5245>θ⁴=121.1522. Diagnosis: SCS tolerance artifact (svec validated at n=3); "solved" is not a feasibility certificate. **Tight SCS eps=1e-5 warm-start (PID 1343045) and CLARABEL (PID 1034847, ~1h40, 13h CPU, 15.8GB) are both still running. No valid Tracial_NC(C7⁴) value yet.**
4. **char-7: new structural inference.** The Step-1 cut is most plausibly `H_f^F(C_q²) ≤ (q/2)²(1−1/N_q)` (q=5: 6.229097; q=7: 12.245829) — an n=2 statement; for C7 equivalent to `O_idem(C7²)≤10276/979`. Missing lemma **M2**: FracHaemersRep C7² with d/s≤35966/2937 (or dual rank inequality). New char-free consequence: Σ_x rk P_x ≤ ((7ⁿ−1)/2ⁿ)D (n=1 gives 3D = one-line O_idem(C7)≤3; n=2 12D, n=3 42.75D — weaker than tube). H22-026 unresolved.
5. **Twisted C14 structural SDP is closed (negative):** naive τ-invariant theta on C14 gives 7=θ(C14); quotient block B=C gives 2θ; anti-periodic h sums to 0 on τ-invariant sets. No nonlinear defect observable named. HA imports exhausted.
6. **Other cross-pollination:** mixed-LM × θ-ceiling has no shared LP-sharpening template (LM is quadratic in p and beats LP 10.3177<θ² — θ-ceiling does not apply); Fourier×(∗) is a copositivity inequality (signed q fails), not PSD; OA strength doesn't break θ-ceiling.

## 1. Status by card after Round 5

| card | state | next |
|---|---|---|
| H22-012 tracial n=4 | solve running (CLARABEL 1h40; tight SCS warm) | read result / verify feasibility first |
| H22-CH-2 θ-ceiling | numerically certified d=2,3; OA(1)-sharpened d=2 also θ² | d=4; exact rational P,N; DNN for P1 |
| H22-015 mixed LM | d=6 fixed (Ψ65=1217.58); (L_int)+(E′) gap; falsifier 3.2787 | prove L_int / E′; endpoint Ψ66 |
| H22-026 char-7 | missing lemma M2 (n=2 FracHaemersRep / rank inequality) | derive M2; 7-integrality |
| H22-027 α(U_lowe_K6) | unresolved 367..377 | — |
| H22-009 twisted C14 | CLOSED (negative) | — |
| H22-001 weighted pentagon | parked | — |
| H22-023 holonomy | parked | — |

## 2. The open programme (unchanged shape)

- **Tracial n=4 is the only direct corridor lever in flight.** If a valid value arrives (<θ⁴), examine; if it matches ~118.8–119.1 it extends the tracial sequence; if it lands near 121.15 (θ⁴) the tracial route is dead for proving Θ<ϑ.
- **θ-ceiling** (numerically d=2,3 certified) supports the reading that scalar profile/moving-subspace bounds cannot beat θ; the d=4 step and exact certificate remain.
- **Mixed LM affineness** now has a clean conditional proof template (L_int)+(E′); the endpoint (Ψ66) is the only data hole.
- **char-7** is reduced to an explicit missing lemma (M2) at n=2.
- Everything else is parked/closed.

**Bottom line:** no new theorem, corridor unchanged. Round 5 removed three false trails (SCS value, twisted C14, OA/θ-ceiling fusion) and advanced the θ-ceiling to d=3 numerically.
