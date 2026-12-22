# Pod S — PHASE 39 RESULTS (task-186, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase39/pod_s_spectral/`. **Status:** Phase-39 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** optimize general 7D hitting subspaces at n21 (random/greedy covers,
shears, local moves); evaluate R2/Rphi; seek drop/counterexample.

**VERDICT: NO R2/Rphi drop below known n21 minima and NO counterexample.**
Main new result: **w1 constructed a NEW general systematic 7D hitting subspace
K21=rowspan G (G=[I7|C14] 7×21; `w1_general_covers/outputs/01_explore_greedy.json`,
exact G saved `lead/outputs/w1_new_G.json`; lead independently enumerated all
823,542 nonzero vectors: 0 hitting bad, rank7).** It is non-block (14 dense
columns C found by randomized greedy set cover of the 78,124 systematic bad
vectors; pool12,000; 69.37s; residual counts 46,874→…→0). Metrics: D21=
K⊥∩{0,±1}^21 size **9,533**, Z=7.832192218161074, max_GDt=0, E_a=
8.334282935660704, target=4.907747566648263, C_full=.018688330382716525,
R2=**1.082317860029**, R_phi=**1.594580738673**, R_J=.786685063193,
R_full=−.927891573025 (w1 MITM/prefix evaluation). This is a valid general
hitting crystal but much WORSE than best known n21 values (direct R2
.050201623218/Rphi1.171275675179; shear R2 .121268174000908/Rphi1.157844119309;
best Rphi1.053952245671). No drop. w2 broader shears: new K18 keys
n12bestR2⊕n6bestR2⊕line and n6bestR2^3⊕line baseline R2 .147117507765/Rphi
1.134756813509,D3993; best shear R2 **.077637068596** (s[0,0,0,0,6,2] /
s[0,0,1,5,0,0],D4719,Rphi1.143765981936,RJ−.014846196659/−.043338791258,
Rfull+.079237544359) — above direct .050201623218, below its own baseline;
best Rphi remains baseline1.134756813509. Direct n12bestR2⊕n9bestR2 column-perm
211 evals: best R2 .050201623218 unchanged; best Rphi seen1.123714700256
(perm...) vs baseline1.171275675179, still above1.053952246. w4 systematic
greedy (2 trials,250 random+80 sparse/step,280 local moves) stuck at residual
**222**/78,124 (no hitting); confirms w1's structured pool success is special.
w3: random21 expected bad703.067469; direct-sum systematic [I7|2I7,3I7] hits;
set-cover formulation/local moves. w5 semi-audit final: pass:true,audit_complete:true (early false superseded; semi-audit: independently recomputed w1 D stats matching~1e−12,rank7/maxGDt0/D⊂K⊥; did not rerun823542 enumeration—done by lead—or fully re-evaluate w2/w4).

---

## 1. General cover formulation and theory (w3)
G 7×21 columns c_j∈F7^7; a∈F7^7 nonzero coefficient; bad B(K)={a≠0:a·c_j∉
{3,4}∀j}; hitting⇔B=∅; |nonzero|=823542. Alon–Füredi dim≤n/3=7 tight.
Nonzero column covers S_c={a:a·c∈{3,4}} size2·7^6=235298 (2/7). Random21
columns E|B|=823542(5/7)^21=**703.067469**; after k random columns expected
N0(5/7)^k (k14:7411.28;k21:703.07;k28:66.70). Systematic [I7|C14] leaves
D7\{0}={0,±1,±2}^7\{0} size**78124** (fraction.0948634);14 columns must
cover it. Direct-sum sanity [I7|2I7,3I7]=seven lines (1,2,3) dual: exhaustive
78124 check uncovered0 (tight systematic hitting exists). Greedy set cover
over candidate columns is concrete route; counting no obstruction since14
block cols cover. Local moves: GL7 row ops leave K/metrics invariant; column
permutation hitting invariant,R2/Rphi/RJ order-dependent,target/Rfull/W
invariant; column sign flip c→−c swaps3↔4,C7 reflection,W/metrics invariant;
general scaling λ≠±1 need not preserve hitting; column replacement changes K
(check cover). Shears: any φ:K18→F7³; metrics depend only effective s=v·φ∈F7^6,
v=(1,1,6),7^6=117649 (7^12 distinct shears); block triangular preserves
hitting. Low-R2 n9 arises from sheared K6 base+line (prefix concentration);
random unstructured K likely larger D/entropy; search structure-guided.
Alon–Füredi equality classification unknown; no all-n proof.

## 2. w1 NEW general hitting subspace (systematic greedy cover)
Scripts `01_explore_greedy.py`, `02_verify_hitting_eval.py`; outputs
`01_explore_greedy.json`, `02_verify_hitting_eval.json` (currently invalid JSON
only due an extra trailing comma near `"max_GDt": 0,`; w1 asked to fix;
numerical fields read directly), `n21_greedy_D.npz` D(9533,21) int8.
Greedy: universe A=78124 systematic bad vectors; pool12,000 random/sparse
candidate columns; 14 steps choose max coverage; residual_counts
[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]; **residual0**;
pool_size12000; seconds69.37. Chosen C14 columns (transpose; full G in
lead/outputs/w1_new_G.json and w1 outputs):
c1=[0,2,0,0,0,0,0]; c2=[0,3,0,0,0,0,0]; c3=[0,5,2,0,0,0,0]; c4=[0,0,3,0,0,0,0];
c5=[0,6,6,0,0,0,2]; c6=[0,5,1,0,0,0,4]; c7=[0,3,6,0,0,3,3]; c8=[0,3,3,0,0,5,0];
c9=[0,1,0,5,0,6,6]; c10=[0,6,3,4,0,2,1]; c11=[5,6,5,4,0,0,5];
c12=[4,5,0,1,0,2,3]; c13=[3,5,2,6,2,0,0]; c14=[6,3,5,3,4,1,3].
G=[I7|C14] rank7. **Lead independent exhaustive check all7^7=823543 coeffs:
823542 nonzero, bad0** (also w1 `max_GDt:0`). Non-block/non-triangular likely
first explicit new general n21 hitting crystal.
D21 via MITM size**9533**; weight histogram w:0:1,3:2,4:4,5:8,6:12,7:26,8:66,
9:132,10:242,11:494,12:860,13:1350,14:1708,15:1686,16:1402,17:880,18:450,
19:170,20:38,21:2; Z=7.832192218161074,max_GDt0,seconds4.49. Prefix stats:
E_a=8.334282935660704,target=4.907747566648263,C_full=.018688330382716525,
R2=**1.0823178600285024**,R_phi=**1.5945807386725068**,R_J=.7866850631931532,
R_full=−.9278915730253501. EC=[.556706434,.397633461,.412805265,.448925681,
.627192266,.498710767,.480456701,.740419920,.864511320,.941977029,.905144059,
1×10]; EH (entropy contributions)=[.788295789,1.008511426,.987606214,.937140525,
.667666152,.860781079,.881959027,.403649338,.206114725,.087406086,.136859653,
0×10]. D=9533 much larger than direct D4719, R2/Rphi far worse; new general
hitting but no drop. w1 README/submission/summary now present; verify JSON fixed valid.

## 3. w2 broader shears/permutations (outputs 01_perm_direct.json,02_newkeys.json,run.log)
Validated n12best K*⊕K* order-min D121,R2 .043910864451,Rphi .654844100371,
RJ .005354763912. Direct n21 n12bestR2⊕n9bestR2 D4719 baseline R2
.050201623218155,Rphi1.171275675163,RJ−.015467806187,Rfull.099518007026,
Ea6.342027070757,C_full.021620775589,target3.734582586697; **211 column
permutation evals** (best R2 baseline unchanged; best Rphi seen
1.123714700256 at perm[0,1,2,3,17,5,6,7,8,9,10,11,12,13,14,15,16,4,18,19,20];
final baseline;15.6s).
New K18 keys (n18 basis = n12bestR2⊕n6bestR2 and n6bestR2^3; dim6[? n12 4+n6 2=6; n6^3=6]) + L3→n21 shear:
- **n12bestR2⊕n6bestR2 (+line)** baseline D3993,R2=.1471175077650706,Rphi=
  1.1347568135092052,RJ=.07503705965767082,Rfull=.22576454432429394,Ea6.075422635929,
  C_full.022295871575,target3.577589204497. 131 evals. Best R2 **.07763706859602282**
  s=[0,0,0,0,6,2],D4719,Rphi1.143765981935573,RJ−.014846196658872657,
  Rfull+.07923754435935271,Ea6.386550796092,C_full.021492774116,target3.760800943616.
  Best Rphi baseline1.1347568135092052 s=0,D3993. Best Rfull−.46421909462100386
  s=[2,1,2,4,4,0],D9523,R2.526492852618,Rphi1.297014470830,RJ.277704579905.
- **n6bestR2^3 (+line)** baseline same D3993,R2.1471175077650706,Rphi
  1.1347568135092052,RJ.04654446505857379,Rfull.22576454432429394. 131 evals.
  Best R2 **.07763706859602504** s=[0,0,1,5,0,0],D4719,Rphi1.1437659819355739,
  RJ−.04333879125797235,Rfull+.0792375443593536. Best Rphi baseline
  1.1347568135092052 s=0,D3993. Best Rfull−.4967373275626219 s=[2,4,4,1,4,0],D10035,
  R2.545001278490,Rphi1.309854125957,RJ.253676055304.
No new best: direct R2 .050201623218 remains lowest; shear/newkeys .077637069
> .050201623; Rphi1.134756814 > best1.053952246; no R2/Rphi≤0. w2 README/submission/witnesses now present; log shows both newkeys done131 evals each; witnesses rank7/hitting verified w2.

## 4. w4 independent systematic greedy search (stuck residual222)
`01_greedy_cover.json`, `02_summary.json`: reduced hitting to [I7|C14],
bad A size78124; two randomized greedy trials (250 random+80 sparse candidates/
step,14 steps) reached residual **226** and **228**; local single-entry changes
and random column replacements (280 moves) reduced best to **222**/78124
(.284%); no residual0/no new hitting matrix. Non-systematic random21 columns
not separately searched. w4 README/submission present. Reference known values
recorded; no new candidate R2/Rphi evaluated. Obstruction: greedy/local single
changes stuck residual~222; hitting tight needs structured pool (w1 pool12000
found0) or backtracking.

## 5. Audit/status
w5 semi-audit final: **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit). Independently verified w1 G rank7, saved D(9533,21) with max(GDᵀ mod7)=0,Z=7.832192218161073; independent D-trie recompute **Ea8.334282935661,target4.907747566648,Cfull.018688330382717,RJ.786685063193153,R2=1.08231786002850,Rphi1.59458073867251,Rfull−.92789157302535** matching w1 to~1e−12; w1/lead report all823542 nonzero bad0 (w5 verified rank/D orthogonality, did not rerun enumeration—lead did). R2/Rphi huge positive, no drop/≤0; Rfull negative allowed. w2 direct perm best R2 unchanged .050201623218; new keys best R2 .077637068596/Rphi1.143765982 above direct; w4 best residual222 no new hitting; w3 qualitative. Semi-audit caveats: w2/w4 candidate values audited from JSON/formulas not fully independently re-evaluated. w1 JSON fixed/valid,README/submission/summary present; w2/w3/w4 docs complete.
All numeric float64; no exact/interval cert; no all-n proof; no R2/Rphi≤0;
no drop below n9 .006290758767.

## 6. Files
`PHASE39_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (outputs/w1_new_G.json exact G),
`w1_general_covers/`, `w2_shears_local/`, `w3_general_theory/`,
`w4_random_greedy/`, `w5_phase39_audit/` (early audit).
