# Pod S — POD_REPORT (Phase 13)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-110` |
| Phase | 13 — screening higher θ-tight quotient families (m=5 lines, 2D) |
| Write scope | `runs/phase13/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-13 complete |

## Verdict
m=5 independent-line quotients: 2801 projective lines, 2680 admissible
H∩D5={0}, **14 signed-permutation orbits**; Q_H=Cay(F7^5/H,S) on 2401
vertices, degrees188–242. **12 of 14 are θ-tight** with
θ=θ(C7)^5/7=57.42037978586719; non-tight R00 (0,0,0,1,2) θ=36.517283269 (=θ³)
and R05 (0,0,1,1,3) θ=54.996518237. Explicit verified independent sets give
**α≥28–38**; upper floorθ gives36/54/57; certified α/θ lower ratios
**.627–.767**, best R00 .7668, none close to1; exact α open. 2D structured
m=6 quotient H3⊕H3 alone hits θ target27.214530150 with exact α=21, ratio
.7716; K49⊠C7² has α/θ=.9085 close to1 but θ=11.0069 far below target; not
promising. General coset-lift equality implication proved: α^H(C7^{mn})=
|H|^nα(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then
Θ(C7)=θ. **No θ-tightness proof; no promising high-α/θ target candidate;
screening negative.** w1/w5 incomplete at wrap (w1 script only; w5 partial
audit log matching w2 for R00,R04,R05,R01).

## Key results
- w2: θ LP all14 (target57.4203797859; gaps≤7.92e-10); 12 tight, R00=36.517283,
  R05=54.996518; θ′ m5 not obtained; θ(Q²)=θ²; numerical caveat.
- w3: ILS alpha lower28,37,37,36,38,36,37,36,38,36,36,37,37,37; upper floorθ
  36/54/57; α/θ lower .627–.767; graph degrees/edges/inertia/spectra.
- w4: general lift equality; 2D structured H3⊕H3 θ target α=21 exact .7716;
  H2⊕H4 θ17.307<target; H4dim2⊕0² K49⊠C7² α/θ=.9085 θ11.0069<target; only
  H3⊕H3 target.
- Lead: line/orbit enumeration 2801/2680/14; synthesis.
- w1: no final outputs (script only); w5: partial audit log only, no final JSON.

## Blockers
Theta-tightness open for 12 m5 + H3⊕H3; exact α m5 open; θ′ m5 open; no lift
α(C7^5)/7 upper applied; exhaustive 2D non-product plane orbits not done;
w1/w5 incomplete; corridor unchanged; no finite-only claim.

Files: PHASE13_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_m5_graphs/, w2_m5_theta/,
w3_m5_alpha/, w4_lift_2d/, w5_phase13_audit/.
