# Pod S — PHASE 40 RESULTS (task-189, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase40/pod_s_spectral/`. **Status:** Phase-40 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** generate additional general 7D n21 hitting covers (larger pools/
different greedy) and optimize R2/Rphi; seek lower values.

**VERDICT: NO drop below best known n21 values (.050201623218 R2 / 1.053952245671
Rphi) and NO counterexample, but MORE general hitting covers and LOWER general-
cover metrics were found.** Phase39 w1 G (D9533,R2 1.082317860029,Rphi
1.594580738673). New: **w4 generated a SECOND systematic general hitting
G=[I7|C14], seed20261240, pool16000, residual0, D=8609, R2=1.035291962244,
Rphi=1.555506545093,RJ=.794299507409,Rfull=−.829200746572,Ea=8.181779370661,
target=4.817943919975,Cfull=.018522979670** (w4 exhaustive all823542 bad0,rank7;
maxGDt0; Z7.832192218161). w4 also generated a THIRD hitting cover (seed20261242,
pool14000, residual0 in24.8s) saved unevaluated `01_alt_greedy_extra.json`.
**w1 generated a FOURTH hitting cover** trialA_pool20000_max seed20261240,
pool20000, residual counts ending0, hit true,14 chosen columns,130.89s;
metrics/D evaluation still running at report time (`01_multi_greedy.json`
only; no metrics claimed). **w2 optimized Phase39 G column order: best R2
.8406751346764949 (perm [0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],
Rphi1.4130640373335641,RJ.5954721217304897,Rfull−.9278915730253501); best Rphi
1.3957174116133215 (perm [0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20],
R2 .8582780995533978,RJ.611601165629609); sign flip invariant.** These improve
the general covers substantially (R2 1.0823→.8407; Rphi1.5946→1.3957) but all
remain far ABOVE n21 direct best R2 .050201623218/Rphi min1.053952245671
(and n9 .006290758767). No R2/Rphi≤0. w3 strategy: structured sparse/block
columns, large pool≥12k, seed pools; low-R2 target .05 implausible from
generic random systematic covers; direct sum D2187/.5688. w5 semi-audit final pass:true,audit_complete:true (early false superseded). All float64; no exact/interval cert; no all-n proof.

---

## 1. w4 new alternative large-pool greedy (second/third general covers)
Scripts `01_alt_greedy.py`,`02_verify_eval.py`; outputs `01_alt_greedy.json`,
`01_alt_greedy_extra.json`,`02_verify_eval.json`; docs present.
- Trial1 seed20261240 pool16000 =10000 random F7^7 +1500 each random support1–4
  nonzero columns; residual history `[46874,15624,9374,3124,1874,624,374,124,
  74,24,14,4,2,0]` → **residual0 at14**,35.7s. Chosen C14 in JSON; G=[I7|C14].
  Verified rank7, all823543 words checked, nonzero823542,**hitting_bad0**;
  MITM D21 size**8609**, max_GDt0,Z7.832192218161074. Exact G and extra_columns
  in `02_verify_eval.json` candidate `new_alt_greedy_seed20261240`.
  Metrics: **E_a=8.181779370661225,target=4.817943919974724,C_full=
  .01852297966988521,R2=1.0352919622439192,Rphi=1.5555065450925474,RJ=
  .7942995074086605,Rfull=−.8292007465719813.** Weight hist 0:1,3:2,4:2,5:8,6:16,
  7:42,8:68,9:122,10:298,11:510,12:778,13:1104,14:1308,15:1430,16:1306,17:906,
  18:496,19:172,20:38,21:2. EC=[.445352876,.524301968,.396439570,.611790592,
  .402381373,.579060088,.506266283,.653425143,.854560171,.981111821,.998092072,
  1×10]; EH=[.942918426,.831683627,1.010205767,.698174984,1.001594277,.741557911,
  .840732995,.551879974,.225899646,.028624999,.002913763,0×10].
  Improves Phase39 G R2 by .047026,Rphi by .039074; still far above direct
  .050201623/Rphi1.053952.
- Trial2 seed20261242 pool14000 reached residual0 in24.8s; exact G saved
  `01_alt_greedy_extra.json` **unevaluated** (stopped per lead wrap). No metrics.

## 2. w1 larger-pool multi-greedy (fourth general cover, metrics pending)
`01_multi_greedy.json`: trialA_pool20000_max seed20261240,pool_size20000,
topk1, residual counts `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`
→ residual_final0, **hit true**,14 chosen_columns listed, seconds130.89.
Chosen columns include sparse coordinate/short early columns then denser late.
Process for D/MITM evaluation still running at report time; no D/R2 metrics
claimed for this fourth cover. README/submission pending→fallback docs.

## 3. w2 order/sign optimization of Phase39 general G (docs/witnesses)
Saved D(9533,21),weights u1^wt; evaluator validated baseline D9533,R2
1.0823178600289118,Rphi1.5945807386885908,RJ.7866850631950673,Rfull
−.9278915730253501,Ea8.334282935660704. **Sign flip col0: diffR2−8.88e−16,
diffRphi+8.88e−16 (invariant).** All210 single swaps + baseline (211 evals,
32.3s recovered run; first run timed out before saving but values recovered):
- **Best R2=.8406751346764949**,perm `[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20]`
  (swap coords2↔15), Rphi=1.4130640373335641,RJ=.5954721217304897,
  Rfull=−.9278915730253501,Ea8.334282935660704.
- **Best Rphi=1.3957174116133215**,perm `[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20]`
  (swap coords1↔15), R2=.8582780995533978,RJ=.611601165629609,
  Rfull−.9278915730253501.
Witnesses `03_witnesses.json`: original G, perm new[j]=old[perm[j]], rows_7x21,
rank7,hitting true,bad0; all823542 verified w2. Earlier random/extra evals
from timed-out first run not saved/included. Improvements still far above
direct/shear/n9; no new global best; no R2/Rphi≤0. README/submission pending→
fallback docs.

## 4. w3 cover strategy/theory
`01_strategy.json`: first7 e_i leave A=D7\{0} size78124; coordinate/scalar
column covers31250 first step (2/5), w1 pool12000 increments
[31250,31250,6250,6250,1250,1250,250,250,50,50,10,10,2,2] =2×{31250,6250,1250,
250,50,10,2}; residual after each pair shrinks×1/5:78124→15624→3124→624→124→
24→4→0. w4 earlier pool~330 first step25000 (lost6250) led residual222.
Strategy: large diverse structured pool≥12k (support1–4 sparse+random+block/
shear seeds), sign dedup, exact max coverage greedy with sparse tie-break, beam/
restarts, local/backtracking on residual; column order optimization after cover.
Column choice/order↔D/R2/Rphi: order affects R2/Rphi/RJ,target/Rfull/D size
invariant; low-R2 n9 from shear alignment small D; generic random systematic
covers D~9k,R21.08–1.59 high; direct-sum D2187/.5688; low R2 .05 implausible
generic but structured/shear covers route. Alon–Füredi tight; classification
open; no all-n proof.

## 5. Audit/status/open
w5 semi-audit final: **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit). Verified baseline Phase39 G values,cached D/reordered-D computations,w2 recovered perms/witnesses (best R2 .8406751346784949, best Rphi1.3957174116133215, rank7/hitting verified w2), w4 second cover D8609 metrics from JSON (hitting823542 reported by w4, not independently enumerated by w5), w1 fourth cover existence residual0/hit true14 columns but **metrics/D pending process still running at wrap** so no R2/Rphi/D values to audit for that G; w4 extra second trial unevaluated; w3 qualitative. w2/w4/w3 docs present; w1 README/submission pending→fallback docs; w1 01_multi_greedy valid. Open: only three evaluated general
covers (Phase39 D9533; w4 D8609; plus w2 optimized orders), fourth w1 cover
metrics pending, fifth w4 extra unevaluated; no global general optimization;
best general-cover R2=.8406751346764949 (w2 perm Phase39 G) or raw new cover
R2=1.035291962244/Rphi1.555506545093 (w4 D8609); all far above direct .050201623
/Rphi1.053952; w5 final pending; float64 only; no exact/interval cert; no all-n
proof; no R2/Rphi≤0; no drop below n9 .006290758767; no finite-only Θ claim;
corridor unchanged.

## 6. Files
`PHASE40_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_more_covers/`,
`w2_optimize_general/`, `w3_cover_strategy/`, `w4_alt_greedy/`,
`w5_phase40_audit/`.
