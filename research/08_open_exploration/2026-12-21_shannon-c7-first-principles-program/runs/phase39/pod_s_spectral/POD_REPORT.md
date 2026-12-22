# Pod S — POD_REPORT (Phase 39)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-186` |
| Phase | 39 — general 7D hitting subspaces at n21; greedy covers/shears/local moves |
| Write scope | `runs/phase39/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-39 complete; w5 semi-audit final pass:true,audit_complete:true (early false superseded) |

## Verdict
**NO R2/Rphi drop below known n21 minima and NO counterexample.** Main new result: **w1 constructed a NEW general systematic 7D hitting subspace G=[I7|C14] (7×21)** by randomized greedy set cover of the 78,124 systematic bad vectors; residual counts 46,874→…→0; pool12,000; 69.37s. **Lead independently enumerated all 823,542 nonzero coefficient vectors: 0 hitting bad, rank7.** Exact G in `w1_general_covers/outputs/01_explore_greedy.json`, fixed valid `02_verify_hitting_eval.json`, and `lead/outputs/w1_new_G.json`. It is genuine general non-block hitting but its metrics are far WORSE than best known n21: **D=9,533, E_a=8.334282936, target=4.907747567, C_full=.018688330, R2=1.082317860029, R_phi=1.594580738673, R_J=.786685063193, R_full=−.927891573025** (Z=7.832192218161,max_GDt0). Best known remain direct n12bestR2⊕n9bestR2 R2=.050201623218/Rphi1.171275675179 and shear R2=.121268174001/Rphi best1.053952245671. No drop; no R2/Rphi≤0. w2 broader shears/newkeys and local permutations: best new-key shear R2=.077637068596 (F n12bestR2⊕n6bestR2⊕line s[0,0,0,0,6,2]D4719,Rphi1.143765981936; G n6bestR2³⊕line s[0,0,1,5,0,0]D4719 same Rphi,RJ differ), above direct .050201623; best perm Rphi1.123714700256 (tradeoff R2.267160045654) above1.053952. w4 independent greedy stuck residual222/78,124; no new hitting. w3 cover theory/local moves/shears. All float64; no exact cert; no all-n proof.

## w1 new general hitting crystal (exact G)
G rows saved in lead/outputs/w1_new_G.json; w1 files valid. Chosen C14 columns (transpose) c1=[0,2,0,0,0,0,0],c2=[0,3,0,0,0,0,0],c3=[0,5,2,0,0,0,0],c4=[0,0,3,0,0,0,0],c5=[0,6,6,0,0,0,2],c6=[0,5,1,0,0,0,4],c7=[0,3,6,0,0,3,3],c8=[0,3,3,0,0,5,0],c9=[0,1,0,5,0,6,6],c10=[0,6,3,4,0,2,1],c11=[5,6,5,4,0,0,5],c12=[4,5,0,1,0,2,3],c13=[3,5,2,6,2,0,0],c14=[6,3,5,3,4,1,3]. D weight histogram 0:1,3:2,4:4,5:8,6:12,7:26,8:66,9:132,10:242,11:494,12:860,13:1350,14:1708,15:1686,16:1402,17:880,18:450,19:170,20:38,21:2. EC=[.556706434,.397633461,.412805265,.448925681,.627192266,.498710767,.480456701,.740419920,.864511320,.941977029,.905144059,1×10]; EH=[.788295789,1.008511426,.987606214,.937140525,.667666152,.860781079,.881959027,.403649338,.206114725,.087406086,.136859653,0×10]. w1 outputs README/submission/summary present; verify JSON fixed valid (earlier trailing comma issue resolved).

## w2 broader shears/local moves (docs/witnesses complete)
473 new evals total:211 direct column swaps +131 F +131 G. Validated n12bestR2 D121,R2.043910864451,Rphi.654844100371. Direct n21 D4719,R2=.050201623218155,Rphi1.171275675163,RJ−.015467806187,Rfull.099518007026. 211 single swaps: no R2 lowering; best R2 baseline; best Rphi seen1.123714700256 at coords4↔17 with R2.267160045654 (tradeoff), still above1.053952. New keys F=n12bestR2⊕n6bestR2(+line),G=n6bestR2³(+line): baseline D3993,R2.147117507765,Rphi1.134756813509,Rfull.225764544324,Ea6.075422636,target3.577589204. F best R2=.07763706859602282 s[0,0,0,0,6,2],D4719,Rphi1.143765981935573,RJ−.014846196658872657,Rfull.07923754435935271,Ea6.386550796092,Cfull.021492774116,target3.760800943616. G best R2=.07763706859602504 s[0,0,1,5,0,0],D4719,Rphi1.1437659819355739,RJ−.04333879125797235,Rfull.0792375443593536. Best Rphi per key baseline1.134756813509; best Rfull F−.464219094621 s[2,1,2,4,4,0],G−.496737327563 s[2,4,4,1,4,0]. Witnesses 03 rank7/hitting verified w2. Not exhaustive: single swaps only, two new K18 keys, sparse support≤1+35 random+short hillclimb; no all117649 s/support≤2.

## w4 independent greedy (negative)
Two randomized greedy trials (250 random+80 sparse candidates/step,14 steps) residual226,228;280 local single-entry/random replacements best222/78124 (~.284%); no residual0/no new hitting. Confirms tight; w1 larger pool succeeded. No new candidate metrics. Known reference values copied. Non-systematic random21 not searched.

## w3 theory
Bad set B={a≠0:a·c_j∉{3,4}∀j}; hitting⇔B=∅; nonzero column covers2·7^6=235298 (2/7); random21 E|B|=823542(5/7)^21=703.067469; systematic [I7|C14] leaves D7\{0} size78124; direct-sum [I7|2I7,3I7] seven lines dual exhaustive78124 uncovered0; set-cover route. Local moves: GL7 invariant; column permutation hitting invariant,R2/Rphi/RJ order-dependent,target/Rfull/W invariant; column sign flip C7 reflection invariant; general scaling not; column replacement changes K. Shears any φ:K18→F7³, effective s=v·φ∈F7^6=117649,v=(1,1,6),7^12 distinct; block triangular preserves. Alon–Füredi dim≤n/3=7 tight; equality classification unknown; low-R2 structured; no all-n proof.

## Audit/status/open
w5 early audit pass:false predates outputs; re-audit draft recomputed w1 D stats matching w1 to~1e−12 (D9533,R2=1.0823178600285033,Rphi1.5945807386725068,RJ.7866850631931532,Rfull−.9278915730253501), verified rank7/maxGDt0/D⊂K⊥ via npz; w2/w4 values accepted numeric; did not rerun823542 enumeration (lead did) or w2 independent eval. w5 verify JSON fixed and validated; **semi-audit final pass:true,audit_complete:true** (explicitly semi-audit). w1/w2/w3/w4 docs complete; w1 verify fixed valid. Open: only one general nonblock hitting K; no general optimization/local moves from it; w4 stuck222; shears not exhaustive; w5 semi-audit final pass true; numeric float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below n9 .006290758767; no finite-only Θ claim; corridor unchanged.

Files: PHASE39_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/ (outputs/w1_new_G.json exact G),
w1_general_covers/, w2_shears_local/, w3_general_theory/,
w4_random_greedy/, w5_phase39_audit/.
