# Pod S — POD_REPORT (Phase 35)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-174` |
| Phase | 35 — conditional supports/collisions, support-type envelopes, n12/n15 comparison, finite-state/KKT |
| Write scope | `runs/phase35/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-35 complete; w5 final audit pass:true,audit_complete:true |

## Verdict
At n9 R2 shear K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], D39: **185 conditional trie nodes**, per-level counts [1,3,7,11,23,23,39,39,39], masses sum1, supports size≤3 subsets of {0,1,6}. Under translation/negation **only four support types**: singleton {0} (156 nodes total mass4.200412080), adjacent pair {0,1}~{−1,0} (12, .616243729), gap-2 pair {−1,1}~{0,2} (8,.371690065), contiguous triple {−1,0,1} (9,3.811654127). Full node table in w1 outputs.

**C is constant within every one of 20 (level,type) groups (w5 zero violations), conditional variance0, sorted probability pattern identical; exact unmerged subsets also pure.** Per-level/type mass→C/meanY table in PHASE35_RESULTS.md §1 (e.g. i1 s3 .792958894→C .847369104, s2_d2 .207041106→.714205544; i2 s3 .728515975→.576242440,s1 .100206040→1,s2_d1 .171277985→.530629349; i3 s3 .536005838→.847321711,s2_d1 .299345204→.780326806,s2_d2 .164648958→.795573430; i5 s3 .754173420→.719231803,s1 .100206040→1,s2_d1 .145620540→.639961283). Moments match: Σμ1.6558385738039127,Σ−lnEC1.6287252449370775,Σgaps.0271133288668353,RJ−.020822570099730,R2.006290758767103.

**Sharp support-type envelope (w2):** size envelope ΣbarG_size=.027110716433221993,RJ+Σ=.006288146333489786>0; residual2.612433614e−6 entirely level i3 size2 mixing types s2_d1 (mass.299345,C.780326806) and s2_d2 (mass.164649,C.795573430); size2 μ.241175972,v8.5720219e−5,G2=3.7072999e−5. Type envelope barG_T_i=μ_i+lnΣ_T a_T exp(G2(μ_T,v_T;ln|T|)−μ_T): since each type v_T=0,C constant,G2=0, exact mixture law; **ΣbarG_type=.027113328866836095 vs actual .027113328866836428 residual3.3e−16; RJ+Σ=.006290758767103888 vs R2=.006290758767103055 diff8.3e−16; c_type=.000698973196344876≈c0=.000698973196344784.** Thus type conditioning recovers baseline R2/c0 numerically. w5 discrepancy: w2 "certifies" wording — this is a tautological identity E[e^{−Y}]=e^{−μ} within each pure conditional class at finite n9, not a new inequality or rigorous/interval certificate.

**Products/new types (w4,w5):** conditional symbols subset {x_i−1,x_i,x_i+1}; only four normalized shapes possible; **no new type in six tested crystals** (n9, n18 n9bestR2², n12 K*⊕K*, n12 K*⊕K* order-min, n15 n6bestR2⊕n9bestR2, n15+line); distance3 size2 impossible. Type envelope equals actual gap numerically ≤1e−12 all; RJ+barG_type=R2>0. Size residual n9 2.612e−6,n18 5.225e−6,n15 2.612e−6,K* zero. Values: n9 gap.027113328867/R2.006290758767/RJ−.020823; n18 gap.054226657734/R2.012581517534/RJ−.041645; n12 K*⊕K* gap.102290455869/R2.061494215950/RJ−.040796; K* order-min gap.038556100538/R2.043910864451/RJ+.005355; n15 gap.060637676436/R2.028246190993/RJ−.032391; n15+line width18 gap same/R2.109497402081/RJ+.048860. Type masses shift with order but same four types.

**Finite-state/KKT assessment (w3):** state requires support type + normalized probability vector/sibling weight ratios, not support shape alone; same pattern can have different C/prob across levels/crystals. Weight states integer polynomials in u1 degree≤suffix; finite per fixed n but unbounded across n; products multiply states;15+3 shears have7^10 φ-dependent states; known supports5–7^12. KKT faces active zero coordinates up to2^{7^n}, observed supports5..7^12; KKT active sets do not fix conditional probabilities/C (same support type can be deterministic C=1,gap0 or uniform3 C=1/3,gap ln3; baseline distinct C); local KKT per face cannot globally bound masses/moments/target/RJ. **Finite-state/KKT support-stratification alone is a barrier, not an all-n proof.** Fixed-n canonicalized state DP only one n (huge; n6 already4228 hitting signed multisets); universal route needs small state inequalities valid all reachable weight polynomials; none known. G3/barG/higher-moment envelopes crystal-specific; deterministic size1 zero gap; products/shears/coupled states; no all-n certificate.

**Audit:** w5 final pass:true,audit_complete:true (early false superseded). Independently verified185 nodes/counts/masses/EC/gaps; C constant within20 groups zero violations; type totals match w1; w1 moments, w2 envelope values/residual, w4 six crystals/no new types/consistent values, w3 qualitative. Only discrepancy w2 "certifies" wording. Lead/root may audit w2/w4 tables. Double precision; no rational/interval certificate for type envelope (Phase33 G3 interval cert separate); no all-n proof; no R2/Rphi≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE35_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n9_support_states/,
w2_type_envelope/, w3_finite_state_theory/, w4_products_types/,
w5_phase35_audit/.
