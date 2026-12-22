# LEDGER (Phase 60) - Pod E, task-239

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| R1 | D141 record | rank4,bad0/2400,D141,Z3.241831803465,Ea3.812281431596,target2.244909977707,R2 .341589235681169,Rphi .569253308209123,RJ .268343230513133,Rfull−.047301849339272; w5 independent exact. | verified baseline |
| S1 | w4 complete evolution | pop28 elites6,80 gens,proposed5202,rankfail255,hitfail3010,evaluated1559,cache_hits381,30.45s; best D141 baseline grid .569258290646327 +4.98e−6 phi artifact; independent exact .569253308209124,R2 .341589235681170,D141; all-swap/all-single-edit greedy hillclimb 0 improving neighbors; seeds D171 .631184,R2−.091654;D149 .658238,R2−.012315. docs present. | complete; no improvement |
| S2 | w1 evolution running partial | latest log gen71 exact1108 cache1108 attempts4970 repairs1792 repair_succ91 elapsed81.75s; best unchanged D141 .5692533082091185; w5 snapshot gen46 eval736 verified RREF D141 exact match; top15 all baseline; final docs missing. | partial running |
| T1 | w3 theory | 495 RREF pivot charts; free range0–32 mean16; sum7^r1.3197383365348436e27; adjacency degree32 edges7920; hitting B={0,±1,±2}^12 size5^12; expected random bad42.33; GL4 invariance; coordinate perms preserve hitting/D relabeled but alter R2/Rphi/RJ; single-entry edits usually break hitting. docs present. | theory complete |
| A1 | audit | w5 PASS3/3 available outputs; independent evaluator rank4/RREF,brute hitting2400,D=Kperp∩{0,±1}^12,exact phi; verified record/w4best/w1snapshot; w2 appeared after audit; best D141 seed verified. docs present. | PASS available; w2 complete2206 subspaces |

Verdict: no candidate below .569253308209 or Rphi≤0 in available finite stochastic searches (w4 1559 evals complete; w1 1108 evals partial running; w2 complete2206 subspaces); baseline remains D141. Stochastic incomplete, not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
