# Pod S — POD_REPORT (Phase 6)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-80` |
| Phase | 6 — exact rho2(Q) certificate and H3; Paley13 audit |
| Write scope | `runs/phase6/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-6 complete |

## Verdict
Two independent exact rational/interval dual certificates prove
`ρ₂(Q)≤U<4.0987803` (w1 `U₁=4.0628815876...`; w4 `U₂=4.0122175913...`), audited
by Pod V `c7-v-w1` and w5 (pass=True). With the exact Q² 21-set,
`21≤α(Q²)≤ρ₂(Q²)≤(5/4)ρ₂(Q)²≤(5/4)U²<21` if H3 C≤5/4 ⇒ **H3 with C≤5/4 is
rigorously FALSE**. Stronger (w4 U₂): `C≥21/U₂²=1.30451879097>θ(Q)/4=
1.30418868819`, and `Cρ₂(Q)≥4C≥5.21807516>θ(Q)`, so **no H3 constant can give
F₂(Q)≤Cρ₂(Q)<θ(Q) via n=1** — Phase-4 conditional route rigorously dead.
Paley13 audit: exact rational LDL cert `ρ₂(P13)≤3000053/1000000=3.000053`,
`α(P13²)=13` exact, so rigorously `R(P13,P13)≥13/(3.000053)²=1.44439340876`
(certified `C≥1.4443934`). w3 Paley theorem `Θ(P_q)=θ(P_q)=√q` and numeric
SCS R(P37,P37)=2.290852 (conservative ≥2.289547 with ρ₂≤4.02), pending rational
certification. Universal finite H3 remains **OPEN**; no unbounded-ratio family.

## Key results
- **w1:** U₁ exact rational as above; all 25 blocks strictly PD over Q via exact
  Fraction LDL; cos(2πk/7) rational intervals (width 7.5e-39); exact Fraction
  residual bounds; verify ALL_PASS; C≥21/U₁²=1.2721870331>5/4.
- **w4:** independent U₂ exact rational; exact LDL all 589 pivots positive;
  exact objective 4.00002; residual 0.0121975913; w5/Pod V reproduced; C≥
  1.30451879097>θ(Q)/4; n=1 F₂ route dead.
- **w2 Paley13 audit:** α=3 exact; θ=√13 exact (VT self-complementary Lovasz);
  α(P13²)=13 exact (13-set 156 pairs 0 conflicts + theta² sandwich + HiGHS
  optimal); rational LDL dual `ρ₂(P13)≤3000053/1000000`; R≥1.44439340876
  exact rational (caveat: w2 rational matrices not persisted; w5 verified
  α/θ/witness, not re-run 53×53 LDL; flagged).
- **w3:** Paley theorem Θ(P_q)=θ=√q via line codes+theta sandwich;
  ρ₂(P17)=3.000000000008, P29=4.003817240, P37=4.018854971 (SCS numeric);
  R numeric 1.888889/1.809046/2.290852; α=2/Mycielski obstruction: α(M_k²)=5,
  ρ₂=2 ⇒ R=5/4 at n=2; universal finite H3 open (Paley conditional falsifier
  ρ₂(P_q)=o(√q), numeric ratios .832,.728,.743,.661 not proof).
- **w5:** verify_phase6_audit pass=True, discrepancies=[]; both certs
  reproduced; Paley13 witness/alpha; Pod V audit recorded; anchors verified.
- **Lead:** exact arithmetic corollaries (see lead/outputs/phase6_corollaries.json);
  synthesis/reports.

## Remaining blockers
Universal finite H3 constant (B1); certify Paley17/29/37 ρ₂ upper bounds
(B2) to promote numeric C≥2.290852; F₂(Q)<θ(Q) needs n≥2 control (H3 n=1 dead)
(B3); corridor/Θ bounds unchanged (B4). No finite-level value claimed as Θ
bound. Files: PHASE6_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_rho2_interval_cert/,
w2_paley13_audit/, w3_h3_general/, w4_independent_cert/, w5_phase6_audit/.
