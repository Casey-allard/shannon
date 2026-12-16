# Step 22 — ROUND 3 SYNTHESIS: promoted deep dives + CP-SAT closure

**Date:** 2026-12-16 (~17:16 ET) · **Anchor:** origin/main `110162c` + Round 2 `cd75253` · Deep dives: H22-012 (rep_tracial_quantum), H22-015 (spectral_architect), H22-023 (stat_mech), H22-CH-2 (coding_hierarchy); plus H22-027 CP-SAT final.
**Corridor unchanged.**

## 0. Headlines

1. **Tracial n=4: the B4 isotypic-basis reduction now works end to end.** Validated n=2: **10.30137002** (prev 10.30136962, diff 4e−7); n=3: **35.24365523** vs Stage-29 35.24365683 (diff 1.6e−6), and the n=3 solution passed an independent **full-matrix check** (M 317² eigmin −4.8e−10; L 344² eigmin −5.2e−10). n=4 reduced SDP is **running** (started 17:12 ET, PID 1034847; 3,192 vars; 38 blocks; svec 20,072; max block 60; ~15.6 GB; log `r3_n4_run.log`; will write `r3_n4_result.json`). **No n=4 value yet.** A false θ³=36.51728358 from a B2-only basis was caught by the full-matrix check and retracted; adding swap(1,2) fixed the basis.
2. **Mixed Lovász–Motzkin affineness stays open.** New d=4/5/6 local-KKT values (multistart, not global certs): d4 116.162210, 111.708451, 109.483018; d5 381.788780, 372.949180, 370.101339, 368.207751; d6 1266.663651, 1237.321265, 1227.873077, 1221.590781, 1202.260124. Best possible refutation point (6,3)=1227.873077, root 3.272344 vs chord 3.288122 (needs Ψ>1263.8277; ratio .97155); all roots still below chord (max ratio .98594 at (6,5)). Allowed b floor −0.017890 vs max b_obs −0.020723: consistent. **G27 control not run** (script exists). Affineness needs the all-d limit, not finite-d lower bounds.
3. **7-loop holonomy: reconstructed and measured; no violation.** Γ₁=1/3=d₁ exact (d=2), Γ₂=0.4=d₂ exact (d=3), Γ₃∈[0.34005,0.36467], Γ₄∈[0.14125,0.18492]. Q_N=(1/N)ΣΓ_n+(2ϑ/98)Var_N(d) for N=1..5 = 1.000, 0.674, 0.584, 0.523, 0.448 (>0.3646656, but P2.1 is a limsup statement so finite-N is unconstrained; sequence decreasing, no evidence of violation). The proved finite-N inequality re-verified to margins ≈−1.5e−4; α₄≈119 would violate N=4 (α₄≤114 is safe). (Reconstruction choice non-canonical: the inclusion-maximal extension Y_r; flagged.) H22-011 SDPI not executed.
4. **θ-ceiling: not proven, not refuted — but numerical evidence for LP-heaped scalar family.** For the C7² scalar E=triv family the LP-sharpened bound B_sharp(q)=D_eff(q)·max_{a∈LP}⟨K(q),a⟩ has min over q **= θ² = 11.006915699 exactly** (attained at e_(triv,V1), e_(triv,triv)+, e_(V3,V3)+); the certificate kernel inequality is LP-implied (max=1.2228<c=1.6920) so it adds no LP cut. Candidate proof: (∗) ∀q: max_{a∈LP}⟨K(q),a⟩ ≥ θ²Δ(q) — an SDP feasibility check over LP vertices. E=std structured m≥2 frame not tried.
5. **H22-027 α(U_lowe_K6) CP-SAT finished: FEASIBLE (not proved optimal).** After 7200 s, 7 workers: **α_lb=367, α_ub=377**; best 367; no proof of α=367. (t=1 subproblem earlier UNKNOWN after 900 s.) α(U_lowe_K6) remains unresolved, record 367..377. With α(U_lowe_K5)=367 and no 368 found: no corridor move.

## 1. What changed vs Round 2

- H22-012: from "reduction built" to "reduction validated at n=2,3; n=4 solve running". (Still the top live datum.)
- H22-015: from anchor to a d=4..6 value table; affineness still open.
- H22-023: from deferred to measured; no violation; physics door not promising.
- H22-CH-2: from m=1 failure to a sharper "θ-ceiling" reduction (LP-sharpened scalar family min = θ² numerically; exact proof open).
- H22-027: CP-SAT closed with 367..377, no proof.

## 2. State after Round 3 — the live board

| item | status | next action |
|---|---|---|
| **Tracial n=4** | **n=4 SDP running** (PID 1034847; r3_n4_result.json pending) | read r3_n4_result.json + fullcheck; root_4; if <3.3126/ϑ then live |
| **Mixed LM affineness** | open; d=4–6 values; G27 missing | solve G27 control; seek an all-d argument; (6,3) no refutation |
| **θ-ceiling / frame-profile** | open; partial numerical theorem | prove (∗) via LP vertices/SDP, or structured m≥2 E=std |
| **Weighted pentagon** | parked | needs n≥23 or a new idea |
| **Holonomy** | measured, no violation | park (physics door weak) |
| **H22-011 SDPI** | not executed | low priority |
| **H22-026 char-7 7-integrality** | unattempted | cheap closure candidate |
| **H22-024 growing-degree** | sizing shows no cheap test | park |
| **α(U_lowe_K6)** | 367..377, CP-SAT FEASIBLE | could try stronger exact method; no 368 |
| **H22-006** | withdrawn | — |

**Bottom line after Round 3:** no new theorem, corridor unchanged. The one result that can still change the corridor by direct computation is the running **tracial n=4** SDP. Everything else is an open proof programme (mixed-LM affineness, θ-ceiling, weighted pentagon) or cleanly parked.
