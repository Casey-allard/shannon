# Pod S — POD_REPORT (Phase 40)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-189` |
| Phase | 40 — more general n21 hitting covers + R2/Rphi optimization |
| Write scope | `runs/phase40/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-40 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**NO drop below best known n21 values (.050201623218 R2 / 1.053952245671 Rphi) and NO counterexample, but MORE general covers and LOWER general-cover metrics found.** Phase39 G D9533,R2 1.082317860029,Rphi1.594580738673. **w4 second systematic general hitting cover:** seed20261240,pool16000,residual0,35.7s,D=**8609**,R2=**1.0352919622439192**,Rphi=**1.5555065450925474**,RJ=.7942995074086605,Rfull=−.8292007465719813,Ea=8.181779370661225,target=4.817943919974724,Cfull=.01852297966988521; w4 exhaustive hitting823542 bad0,rank7; maxGDt0,Z7.832192218161. **w2 order-optimized Phase39 G:** best R2=** .8406751346764949** at perm [0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20] (Rphi1.4130640373335641,RJ.5954721217304897,Rfull−.9278915730253501); best Rphi=**1.3957174116133215** at perm [0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20] (R2 .8582780995533978,RJ.611601165629609). **w1 fourth cover** trialA pool20000 seed20261240 residual0,hit true,14 cols,130.89s; D/R2 evaluation still running at wrap (metrics unclaimed). **w4 fifth cover** seed20261242 pool14000 residual0 in24.8s saved unevaluated `01_alt_greedy_extra.json`. All evaluated general covers far above direct R2 .050201623218/Rphi min1.053952245671 and n9 .006290758767; no R2/Rphi≤0. w3 strategy: structured sparse/block pool≥12k; increments pairs31250,6250,1250,250,50,10,2; generic covers high D/R2; low R2 .05 implausible generic, structured/shear route. All float64; no exact/interval cert; no all-n proof.

## w4 second cover D8609 (scoreboard)
Weight hist 0:1,3:2,4:2,5:8,6:16,7:42,8:68,9:122,10:298,11:510,12:778,13:1104,14:1308,15:1430,16:1306,17:906,18:496,19:172,20:38,21:2. EC=[.445352876,.524301968,.396439570,.611790592,.402381373,.579060088,.506266283,.653425143,.854560171,.981111821,.998092072,1×10]; EH=[.942918426,.831683627,1.010205767,.698174984,1.001594277,.741557911,.840732995,.551879974,.225899646,.028624999,.002913763,0×10]. Exact G/extra_columns `w4_alt_greedy/outputs/02_verify_eval.json`; trial details `01_alt_greedy.json`; extra cover `01_alt_greedy_extra.json`; docs present. Improves Phase39 G R2 by .047026,Rphi .039074; still far above direct/n9.

## w2 optimization/witnesses
Baseline saved D9533: R2 1.0823178600289118,Rphi1.5945807386885908,RJ.7866850631950673,Rfull−.9278915730253501,Ea8.334282935660704. Sign flip col0 diff~9e−16 invariant. 210 single swaps+baseline (211 evals,32.3s recovered run; first timed-out extra30 random/extra step not saved/included). Best R2 perm swaps coords2↔15 → .8406751346764949 (improvement−.24164272535); at it Rphi1.4130640373335641,RJ.5954721217304897,Rfull−.9278915730253501,Ea8.334282935660704. Best Rphi perm swaps1↔15 →1.3957174116133215 (improvement−.19886332708); at it R2 .8582780995533978,RJ.611601165629609. Witnesses `03_witnesses.json`: full7×21 original/best-R2/best-Rphi, rank7,hitting true,bad0 all823542 verified w2. README/submission/04_summary present. w4 D8609 cover not mutated by w2; multi-swap/GL7/column replacements/cover optimization pending.

## w1 fourth cover (pending metrics)
`01_multi_greedy.json`: trialA_pool20000_max seed20261240,pool_size20000,topk1,residual counts [46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0],residual_final0,hit true,14 chosen_columns,seconds130.89. D/MITM evaluation process still running at wrap; no metrics claimed. README/submission fallback docs.

## w3/w5/open
w3: first7 e_i leave78124; coordinate/scalar column first covers31250; w1 pool12k increments paired; residual shrinks×1/5 per pair; large structured pool≥12k, sign dedup, tie-break/restarts/beam/local/backtracking; order optimization after cover; column permutations order effects; low-R2 structured/shear not generic; Alon–Füredi tight; no all-n.
w5 semi-audit final **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit). Verified baseline/w2 recovered perms/w4 D8609 metrics from JSON; w1 fourth cover metrics pending unaudited; w4 hitting823542 reported not independently enumerated by w5; w4 extra unevaluated; w2 extra unsaved; semi-audit only.
Open: best general-cover R2 .8406751346764949/Rphi1.3957174116133215 (optimized Phase39 G) or raw w4 D8609 1.035292/1.555507; all >>direct .050201623/Rphi1.053952/n9 .006290759; w1 metrics/w4 extra/w4 order opt/w2 multi-swap pending; no global general optimization; float64 only; no exact cert; no all-n proof; no finite-only Θ; corridor unchanged.

Files: PHASE40_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_more_covers/, w2_optimize_general/,
w3_cover_strategy/, w4_alt_greedy/, w5_phase40_audit/.
