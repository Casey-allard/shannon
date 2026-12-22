# Pod S — POD_REPORT (Phase 27)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-150` |
| Phase | 27 — hitting-plane crystals and further bound failures |
| Write scope | `runs/phase27/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-27 complete |

## Verdict
Lead hitting-plane crystal verified: K basis (1,1,2,4,6,4),(5,3,2,1,5,6); 48 nonzero all hit{3,4}; K∩B6={0},K∩D6={0},K⊂A6; |K⊥|2401; uniform p exact P6 residual6.51e−19. Values: E[a]=2.012287188989,C_full=.326405868418,target1.184960677649,**R_full=−.065347000818 (negative)**, R_J=.105648766900,R2=.190253473026,R_phi=.328820050559 positive; **H−L=.588069270741 positive** (lead brief 4.47989 typo). Hierarchy Rfull<RJ<R2<Rphi<H−L; only R_full fails at lead K. n6 enumeration: 25 row types,593,775 multisets,**4,228 hitting multisets,7 GL2 orbits** sizes[28,1008,336,1008,336,1008,504]; only orbit6 (lead K) R_full-negative −.065347; others .048171/.162502. **Order scan (all5040 orders per orbit) finds further failure: R_J=−.020398119960 (orbit5)**; R2 min+.021955432225, R_phi min+.296847404346; R2/R_phi positive all5040; no R2/Rphi≤0. Explicit ordered crystal rows[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]] basis v1=(0,2,3,1,1,0),v2=(1,5,3,2,0,2): R_J=−.02039812,R2=.0307471,Rphi=.3281946,Rfull=.0481711; w1/w5 independently confirmed. Lead orbit6 min over orders R_J+.0221318,R2+.0597251,Rphi+.3273272 positive. n9: K6⊕K3 Rfull+.0159042,RJ+.18690,R2+.27150,Rphi+.48131 positive; three-lines positive; 69 random K6+K3 positive (min Rfull.015904,RJ.060853,R2.103207,Rphi.449338); no n9 failure; incomplete classification. n12 K6⊕K6 Rfull−.130694 persists, RJ/R2/Rphi positive. w5 final audit pass true,audit_complete true; discrepancies lead H−L typo and new R_J failure. No finite-only Θ claim.

## Key results
- w1: lead K values verified; H−L typo; independently confirmed orbit5 R_J negative with values/P6.
- w2: orbit enumeration counts; R_full values; full5040 order scan global minima R_J−.02039812,R2+.02195543,Rphi+.29684740; explicit R_J-failing crystal.
- w3: hitting/Fourier/P6 proof; R_full loss mechanism; order-dependent R_J failure; rate≤1/3; n12 product Rfull negative.
- w4: n9 K6⊕K3/three-lines/random positive only; no n9 negative; incomplete.
- w5: final audit pass; lead K and new R_J failure independently confirmed; H−L typo flagged.
- Lead: flagged order-dependence leading to full scan; synthesis.

## Blockers
R_full positivity false at lead K/n12; R_J positivity false at orbit5 ordered P6 crystal; R2/Rphi positive all tested/no failure yet; n9 incomplete; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE27_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_lead_K_verify/, w2_scan_n6_planes/,
w3_plane_theory/, w4_n9_planes/, w5_phase27_audit/.
