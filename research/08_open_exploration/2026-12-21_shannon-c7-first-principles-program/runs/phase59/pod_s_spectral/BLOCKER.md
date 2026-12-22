# Pod S — Phase 59 BLOCKER/HEADLINE (task-237, tree-6be26c8968d658d3)

**FULL117649 n21 Rphi scan NOT completed. Substantial partial/structural cross-
check only: union of w1 Phase59 low-D-first3063 and Phase53 broad3354 = 6038
unique shears (overlap379),5.1% of117649; plus w2 D141-family171 evals and w3
complete D-cardinality/probes. NO lower/counterexample found; NO Rphi≤0. Best
covered remains s0 baseline Rphi1.011856245252067,D5043; no shear improved s0.
Global n21 best known remains additive D141⊕n9bestRphi .9989360993582488,D5781
(not beaten). n18 best .8593655822778619 and n12 .5692533082091198 remain
lower. Completeness/minimum unproven.**

w1 n21 all117649 scan partial3063 at wrap: scripts fast_stats_m3.py(phi m≤3
exact[1/3,1] validated vs Phase36 phi7)+01_full_scan.py; D21=1681+2c(sA)c(sB),
sorted D ascending,8-fork,per-row JSONL checkpoint; rows D range4723–6193,no
bad/dup. complete=false. **Best covered s0 D5043,Rphi1.011856245252067,R2
.604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea
6.566823679618614,target3.866956903557718,Cfull.02119649948424904.** Best R2
covered .5397811456913502 at s[0,0,0,1,4,5],D5945,Rphi1.0980035482351953
higher; next top Rphi s[1,1,6,0,0,0]1.059784213047859. No covered below s0 or
known .998936099358/.859365582278/.569253308209; no≤0. Union with Phase53
3354 broad=6038 unique(overlap379); still only5.1%; high-D shears open. Docs/
submission/checkpoint present.

w2 other bases partial: only primary D141⊕K6min n21 shears K21=(K18_i|s_i e1)
i1..6+(0^18|L3),s∈F7⁶. **171 evals(s0+170 nonzero support≤2 of577 candidates)
47.0s; partial subset.** s0 reproduced D4653,Rphi1.0185913755017753,R2
.5947952367195848,RJ.4954854610518762,Rfull.08212047282792811,Ea
6.346920952313383,target3.7374644105426595,Cfull.021936905378639963; additive
.866100712543+.152490662954. Best Rphi remains s0; no sampled shear improved.
Best sampled R2 .5441249472285095 at s[0,0,0,0,4,6,0] (Rphi not logged,≥best;
lower R2 not Rphi target). Other families (b)D141⊕H3²,(c)K6star/K6bestR2/
D141×n9bestRphi,(d)random/low-syndrome/local orders NOT run. No below/no≤0.
docs present.

w3 complete D/syndrome theory+probes: D21(s)=1681+2c(sA)c(sB),s=(sA,sB)∈F7³×
F7³,117649; c distribution over343 values {39:2,41:3,42:4,43:6,44:10,45:4,46:8,
47:4,48:8,51:2,52:4,53:10,54:4,55:14,56:22,57:22,58:26,59:28,60:54,61:20,
62:24,63:20,64:44},sum343,min39,max64. **Complete D distribution all117649
pairs:268 distinct D,minD4723(39·39,count4),maxD9873(64·64,count1936),s0
D5043(41²,count9),sum counts117649.** Exact Z2×Z2 independent sign negation
blocks A/B preserves D/weights/conditionals/order; Burnside orbits
(117649+343+343+1)/4=29584; global sign58825; block swap preserves D/target/
Rfull but Rphi order-dependent not symmetry. Probes all Z7.832192218161: s0
D5043 Rphi1.011856245252,R2.604154186392,Rfull−.013037673952; minD sA[4,1,0],
sB[3,6,0] D4723,Rphi1.188393036420,R2.746643468636,Rfull−.165757772660 (higher);
sA[4,1,0],sB0 D4879,Rphi1.159846585729,R2.706812367712,Rfull−.081619436290
(higher); negA minD same. Smaller D does not lower Rphi in probes; D alone
insufficient; other8 D5043 untested; full Rphi scan not done. Rphi≥R2; all
positive. docs present.

w4 INDEPENDENT CROSS-CHECK COMPLETED: built independent evaluator D21=1681+2c(sA)c(sB),c39–64; validated s0 D5043,Rphi1.011856245252067,R2.604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea6.566823679618614,target3.866956903557718,Cfull.02119649948424904. Sampled2138 independent shears (~124s,8-way): block-diagonal sA=0/sB=0/sA=sB=1029,low-c15 pairs225,random1000,local sweeps72. **Overlap with Phase53 w1=1071 s; max abs difference Rphi0.0,R2 0.0.** No shear beat s0/n18 .859365582278/n21 additive best .998936099358; no Rphi≤0/R2≤0. Best R2 sampled s[0,0,0,1,4,5],D5945,R2.5397811456913502,Rphi1.0980035482351953; minD sampled s[3,6,0,3,6,0],D4723,Rphi1.188393036421,R2.746643468636. Other n18 bases not scanned. Docs present.

w5 semi-audit **pass:true,audit_complete:true** updated w3 summary/current
status: coverage INCOMPLETE flagged; w1 partial checkpoint,w2 partial171,w4
pending; no complete unique-s/holes audit/completeness proof certified; no
lower beyond prior additive; no Rphi≤0; semi-audit only no full independent
recomputation. w1/w2/w3/w4 docs present.

**Open:** full117649 NOT completed (w1 3063 low-D-first+Phase533354 union6038
unique; w2 171 D141 family; w3 D counts/probes only); s0 global/family minimum
unproven; other114586 w1-range and other8 D5043 untested; w4 independent2138 sampled overlap1071 Phase53 maxdiff0.0;
D141×n9bestRphi .998936099358,D5781 best known n21 additive not sheared here;
no Rphi below n18best .859365582278/n12 .5692533082091198; no lower/no≤0;
float64 only;no exact/interval cert;no all-n proof;no finite-only Θ;corridor
unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
