# Pod S — PHASE 59 RESULTS (task-237, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase59/pod_s_spectral/`. **Status:** Phase-59 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independently complete all117649 n21 shears or substantial cross-check;
verify minima; seek lower/counterexample.

# HEADLINE: FULL117649 n21 Rphi SCAN NOT COMPLETED; substantial partial/
# structural cross-check only. NO lower/counterexample found; NO Rphi≤0.
# Covered sample best remains s0 baseline Rphi 1.011856245252067,D5043,
# no shear improved; global n21 best known remains additive D141⊕n9bestRphi
# .9989360993582488,D5781 (not beaten). n18 best .859365582278 and n12
# .5692533082091198 remain lower. Completeness/minimum unproven; honest gaps.

---

## 1. w1 n21 all117649 scan — partial3063/117649 at wrap (checkpointed)
Scripts fast_stats_m3.py (phi m≤3 exact[1/3,1] validated vs Phase36 phi7) +
01_full_scan.py; D21=1681+2c(sA)c(sB), low-D-first ordering,8-fork, per-row
checkpoint. **Saved partial unique coverage3063/117649; complete=false** (first
2000 rows~30.9s under shared CPU; job stopped at wrap). Checkpoint
`rows.jsonl`,`checkpoint.json`; aggregate`02_partial_scan.json`,`summary.json`,
`full_scan.log`; README/submission present.
- **Best covered s=[0,0,0,0,0,0]: D5043,Rphi1.011856245252067,R2
  .604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea
  6.566823679618614,target3.866956903557718,Cfull.02119649948424904.**
- Best R2 covered .5397811456913502 at s[0,0,0,1,4,5],D5945,Rphi
  1.0980035482351953 higher. Top Rphi next s[1,1,6,0,0,0] 1.059784213047859.
- No covered shear below s0 or below known n21 best .9989360993582488/n18
  .859365582278/n12 .5692533082091198; no Rphi≤0. **Coverage only low-D-first prefix D range4723–6193 (3063 unique rows,no bad/
  duplicate lines); no global/family minimum claim; other114586 s untested by
  w1. Union with prior Phase53 broad scan3354 rows = 6038 unique shears
  (overlap379), still only 5.1% of117649; uncomputed high-D shears open.**

## 2. w2 other n18 bases / partial171 D141 family evals
Only primary D141⊕K6min n21 shears: K21 rows(K18_i|s_i e1)i1..6+(0^18|L3),
s∈F7⁶. **171 total evals (s0+170 nonzero support≤2 candidates of577) in47.0s;
partial subset.** **s0 baseline reproduced: D4653,Rphi1.0185913755017753,R2
.5947952367195848,RJ.4954854610518762,Rfull.08212047282792811,Ea
6.346920952313383,target3.7374644105426595,Cfull.021936905378639963**; equals
additive .866100712543+.152490662954. **Best Rphi remains s0; no sampled shear
improved.** Best sampled R2 .5441249472285095 at s=[0,0,0,0,4,6,0] (Rphi at
that point not logged, ≥best; lower R2 but not Rphi target). No Rphi below
family s0/global n21 best .998936099358/n18 .859366/n12 .569253/no≤0.
Secondary families (b)D141⊕H3²,(c)K6star/K6bestR2/D141×n9bestRphi,(d)random
thousands/low-syndrome/local orders NOT run. Docs/outputs present.

## 3. w3 complete structural D/syndrome theory + probes (complete)
D21(s)=1681+2c(sA)c(sB),s=(sA,sB)∈F7³×F7³,117649 shears; c(a)=preimage count
of D9 syndrome under K1 rows. c distribution over343 values: {39:2,41:3,42:4,
43:6,44:10,45:4,46:8,47:4,48:8,51:2,52:4,53:10,54:4,55:14,56:22,57:22,58:26,
59:28,60:54,61:20,62:24,63:20,64:44},sum343,min39,max64. **Complete D
distribution over all117649 pairs:268 distinct D,minD4723(39·39,count4),
maxD9873(64·64,count1936),s0 D5043(41²,count9),sum counts117649.** Full
distribution JSON.
**Exact Z2×Z2 symmetry** independent negation all difference coords block A
and/or B preserves D9base/weights, maps fA→−fA/fB→−fB, leaves conditional
C/Pnonzero/order unchanged; Burnside orbits **(117649+343+343+1)/4=29584**;
global sign alone58825 orbits. Block swap preserves D/target/Rfull but Rphi/R2
order-dependent not general symmetry. Other automorphisms not classified.
Metric probes (all Z=7.832192218161): **s0 D5043,Rphi1.011856245252,R2
.604154186392,Rfull−.013037673952**; minD sA[4,1,0],sB[3,6,0] D4723,Rphi
1.188393036420,R2.746643468636,Rfull−.165757772660 (higher); sA[4,1,0],sB0
D4879,Rphi1.159846585729,R2.706812367712,Rfull−.081619436290 (higher); negA
minD identical. **Smaller D does not lower Rphi in probes; minD Rphi higher
than s0; D alone insufficient; full Rphi scan not done; other8 D5043 untested.**
Rphi≥R2; all probes positive; no lower/counterexample. Docs present.

## 4. w4 independent cross-check (COMPLETED; docs present)
DEPENDENT CROSS-CHECK COMPLETED: built independent evaluator D21=1681+2c(sA)c(sB),c39–64; validated s0 D5043,Rphi1.011856245252067,R2.604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea6.566823679618614,target3.866956903557718,Cfull.02119649948424904. Sampled2138 independent shears (~124s,8-way): block-diagonal sA=0/sB=0/sA=sB=1029,low-c15 pairs225,random1000,local sweeps72. **Overlap with Phase53 w1=1071 s; max abs difference Rphi0.0,R2 0.0.** No shear beat s0/n18 .859365582278/n21 additive best .998936099358; no Rphi≤0/R2≤0. Best R2 sampled s[0,0,0,1,4,5],D5945,R2.5397811456913502,Rphi1.0980035482351953; minD sampled s[3,6,0,3,6,0],D4723,Rphi1.188393036421,R2.746643468636. Other n18 bases not scanned. Docs present.

## 5. Audit/status/open
w5 semi-audit **pass:true,audit_complete:true** updated with w3 summary and
earlier current status; coverage **INCOMPLETE** flagged: w1 partial checkpoint
only, w2 fixing missing-key at time then partial171, w4 independent2138 audited from summary; no complete
unique-s count/holes audit/completeness proof certified; no lower candidate
beyond previous additive; no Rphi≤0; semi-audit only no full independent
recomputation. w1/w2/w3/w4 docs present. **Open:** full117649 n21
Rphi scan NOT completed (w1 3063 low-D-first; w2 171 D141 family; w3 probes+
full D cardinality counts only); s0 global/family minimum unproven; other114586
w1-range and other8 D5043 untested; w4 independently sampled2138 with overlap1071 Phase53 maxdiff0.0; global n21 best remains
additive D141×n9bestRphi .9989360993582488,D5781 (no shears on it run here);
no Rphi below n18best .859365582278/n12 .5692533082091198; no lower/no≤0;
float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim;
corridor unchanged.

## 6. Files
`PHASE59_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_complete_n21/`,
`w2_n21_other_bases/`, `w3_minima_theory/`, `w4_independent_n21_check/`
(INCOMPLETE), `w5_phase59_audit/`.
