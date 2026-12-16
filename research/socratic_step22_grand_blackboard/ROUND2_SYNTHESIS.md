# Step 22 — ROUND 2 SYNTHESIS: the Cross-Pollination Court

**Date:** 2026-12-16 (~16:50 ET) · **Anchor:** origin/main `110162c` · All 8 chairs delivered `wave1/<seat>/ROUND2_CROSS.md`; every chair read all 8 Round-1 reports.
**Corridor (unchanged):** `3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited] < Θ(C₇) ≤ ϑ = 3.3176672073940954`.

## 0. Headlines

1. **H22-006 is RETRACTED — the pass-band inequality collapses to the Delsarte LP.** Six seats independently derived it: for any Delsarte-feasible inner distribution, `Σ_ξ ĥ(ξ) (φa)(ξ) = 7^d a(0) = 7^d` ⇒ `P_pass(a) ≥ (θ/7)^d`; the LP optimum attains **equality** `P_pass(a*) = (θ/7)^d` (the earlier claim `P_pass(a*)=0` dropped ξ=0). OA strength does not raise the floor (min P_pass = threshold at all 25 Q-ψ cells d≤8). Signed BCK with the LP-provable P_null bound gives `min_ε V = θ^d` exactly. Only the finite-d **excess δ_d = P_pass(code) − (θ/7)^d** (pure integrality information: .045,.069,.050,.063,.056,.019,.022 at d=1,2,3,4,5,7,10) survives, and it shrinks. No Fourier inequality route.
2. **H22-CH-2 (E=std frame-profile, honeycomb Thm 6.4) is built and WEAKENED.** E=std multiplicity operators built (Ω=16 irreps, Σm=19, 56 directed edges, row-contraction err 8.9e−16). **m=1 frame optimum = 39.817305** (λ=.631, Δ=.03168) — worse than LP; random m=2/3/4 frames never λ>s (best λ=.156). The scalar-profile number was also wrong: the correct optimum is **18.048229** (not 21.975837; witness y=½e_(V2,V3)+½e_(V3,V3)+, λ=.75, Δ=3/32), still far above LP 11.0069. Branch weakened, not formally dead: only a structured m≥2 frame or a different W could compete. **New θ-ceiling conjecture:** can any moving-subspace/frame-profile bound beat θ? (if yes, H22-CH-2 dies.)
3. **Tracial n=4 got much cheaper.** After the B4/Wedderburn reduction: **3,192 vars; 38 PSD blocks; svec 20,072 dedup (9,545+10,527); max block 60** (from 103,297 / 5.58M raw). Only the explicit isotypic basis remains. Extrapolated root_4 3.301–3.304 (TN₄ ≈ 118.8–119.1; bracket 108 ≤ TN₄ ≤ 121.1522); L_NC ∈ [3.278639, 3.317667].
4. **H22-015 mixed Lovász–Motzkin**: anchor confirmed (Ψ_{2,1}(C7;1)=7+θ=10.31766720739; C5 5.0). The "min" is a nonconvex QP (λ_min(M)=−1.692); uniform-start PGD lands at 7.741, random restarts recover 10.31767. Affineness of θ↦log Θ_mix(θ) remains open; "finite roots below chord" is automatic (Θ_mix≥chord), not evidence.
5. **New boundary lemma (type_lp_beyond):** OA(T) ⇒ 7^T | |S| (exact-size). At Q-ψ boundary this gives integer bounds below the record at d=2,4,5,6,7 (no conflict at d=3,8); not a rate lever ((7^{0.6}/θ)^d→0).
6. **Other attacks/corrections:** scalar profile number 21.975837→18.048229; `h1[0]` normalisation bug (fixes a spurious "non-LP" reading); `P_pass(a*)` = threshold not 0; extremal_additive per-class |S·S|/E× were not Aut-class invariants (main claims stand); Aitken from tracial n=1..3 is not a bound; type_lp §A1 X₀ normalisation slip (ratio unaffected); one-shot H(C7)=4; etc.

---

## 1. What the attacks changed

| attack | target | outcome |
|---|---|---|
| (6 seats) pass-band = Delsarte-LP consequence | H22-006 | **accepted; H22-006 withdrawn** |
| correct scalar profile 18.048229, not 21.975837 | coding_hierarchy | **accepted; 21.9758 retracted** |
| h1[0] = 1−2/λmin = 2.109916 (not 1.554958) | type_lp_beyond r2_passband_attack | accepted; fixed; identity=1 everywhere; same collapse |
| P_pass over Delsarte/Q-ψ feasible set = (θ/7)^d at optimum (not 0) | geometry_fourier Round 1 | accepted; retraction issued |
| per-class |S·S|/E× not translation-invariant | extremal_additive §3 | accepted; main additive claims stand |
| Aitken 3.3126 is not a bound; n=3 not re-verified | tracial sequence | accepted |
| "finite-d roots below chord" is automatic (Θ_mix≥chord) | H22-015 | accepted |
| E=std frame m=1 fails; m≥2 random fails | H22-CH-2 | accepted; branch weakened |
| θ-dual energy R(p) has a jump at s_c | stat-mech fusion | cross-question only |
| E=std frame m=1 built; max λ=.250661<s | wildcard attack | agreed with coding_hierarchy |
| V_d with champion P is not a valid bound; product code A^d gives P_max≥1−a^d | geometry_fourier BCK | accepted; gain ceiling ≤5.3%→0.04% |

## 2. Round-2 fusion results

- **Pass-band × Q-ψ/OA strength** (geometry, type-lp, ext, wildcard, spectral): min P_pass = (θ/7)^d exactly on all feasible Q-ψ cells d≤8; OA strength forces NO gap. **Negative.**
- **Pass-band × exact-size type-LP**: fixed-size (Σa=α_d) Delsarte LP gives Pmin_d=(1.024,1.023,1.024,1.027,1.021)×threshold; inserting into BCK gives V/θ^d = .992655,.997141,.999401,.999684,.999881 (d=1..5); valid, collapses. **Negative.**
- **Pass-band × weighted pentagon**: C5 type-LP pass-band floor = threshold exactly (d≤3); type-adaptive pass-band gives no weighted gap. **Negative.**
- **Tracial × pass-band**: identity Σ_ξ ĥ(ξ)ρ̂₂(ξ)=7^d ρ₁ extends verbatim to tracial moments [Proved]; at the n=2 tracial optimum P_pass^tr=0.267369=1.190× threshold (classical optimum .293624=1.307×). Cross-question only.
- **Additive-decomposable 588 codes → construction**: exhaustive no S=A+B at d≥3 (33,108,367); no lift. **Negative.**
- **OA(T) ⇒ 7^T||S|** (type-lp): boundary qualifier; not a rate lever.
- **θ-dual energy ratio / P_pass as order parameters** (stat mech): d=1 exact jumps at s_c=.618034; no inequality found.
- **Type-restricted mixed LM (H22-015×H22-001)**: fails its θ=0 endpoint (max |θ0−λ(P)|=.3466 over 50 n=2,3 types) ⇒ quadratic type-adaptive kernel is not Marton λ. **Negative.**

## 3. Card state after Round 2 (lead's ranking)

| rank | card | state | next |
|---|---|---|---|
| 1 | **H22-012 Tracial n=4** (rep_tracial_quantum) | **promote to deep dive** | build the explicit B4 isotypic basis for the 3,192-var / 38-block / svec-20,072 SDP; solve; root_4 predicted 3.301–3.304; if <ϑ ⇒ Θ<ϑ |
| 2 | **H22-015 Mixed Lovász–Motzkin affineness** (spectral_architect) | open | d=4..6 values; (6,3) is the cheapest possible refutation (needs root>3.288122); affineness proof |
| 3 | **H22-001 Weighted-pentagon gap** (spectral_architect) | parked (p* needs n≥23; n≤64 no full-support type) | needs a non-H_f idea; not a next computation |
| 4 | **H22-CH-2 frame-profile** (coding_hierarchy) | weakened (m=1 39.8; random m≥2 fail) | θ-ceiling conjecture; structured m≥2 only |
| 5 | H22-011 SDPI (stat_mech) | deprioritized (pass-band motivation gone) | — |
| 6 | H22-023 7-loop holonomy | **only physics door left** | cheap profile on d=4,5 champions |
| 7 | H22-024 growing-degree PosSOS | sizing: no cheap test (d≥4 deg≥8 ~1.4e12 monomials) | — |
| 8 | H22-026 char-7 7-integrality | unattempted | recover Step-1 O_idem certificate |
| — | H22-027 α(U_lowe_K6) | CP-SAT running (7200 s from 15:11 ET → ~17:11 ET) | read alpha_K6_cut.json |
| — | H22-006 | **withdrawn** | — |

**Withdrawn after Round 2:** H22-006 (pass-band), the scalar-profile 21.9758 number, the "OA strength leaves pass-band gap" reading.
**Killed in Round 2:** any pass-band route; scalar moving-subspace; E=std m=1; type-restricted mixed LM; additive-588 lift; LP-conditioned BCK; pass-band×OA.

## 4. What this means

After two rounds: **no new theorem decides Θ; corridor unchanged; no new spectral point; no new n-uniform bound.** What was gained is a substantially cleansed frontier:
- one attractive Fourier lead was shown to be Delsarte-LP in disguise;
- one external-import lead is now a concrete finite calculation that fails at m=1 and is only weakly open at m≥2;
- the tracial n=4 datum is now computationally within reach (svec 20,072);
- the mixed Lovász–Motzkin family is the clearest remaining analytically-open target;
- the classical weighted-pentagon door is parked because its type is non-approximable at small n.

**Round 3 (promote)** should (i) complete tracial n=4, (ii) push H22-015 affineness, and (iii) run H22-023 holonomy + H22-026 7-integrality as cheap closures. Everything else rests on those.

---
*All claims from the 8 `ROUND2_CROSS.md` files; details/scripts in `wave1/<seat>/`; Round-1 synthesis: `ROUND1_SYNTHESIS.md`.*
