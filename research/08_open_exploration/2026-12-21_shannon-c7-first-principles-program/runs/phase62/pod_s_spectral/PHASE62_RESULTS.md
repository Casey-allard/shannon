# Pod S — PHASE 62 RESULTS (task-246, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase62/pod_s_spectral/`. **Status:** Phase-62 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** continue deep anneal/evolution/order/edits from n12 D153 .559088 record;
seek lower/counterexample.

# HEADLINE: NO genuine Rphi below new D153 record .5590882802896164 and NO
# Rphi≤0 found in Phase62. Record holds against independent deep evolution,
# independent exact order DP, 66 swaps/1200 random perms/2500 anneal orders,
# 288 single edits/123 hitting/row replacements/greedy multi-edits. Best values
# remain baseline identity K12 D153 Rphi.5590882802896164,R2.3340663669789663.
# Still above n9 .429682791149129; no Rphi≤0.

**Baseline/new record identity-order K12 rows:**
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
**rank4; hitting all2400 nonzero bad0; D=153**,Z3.2418318034649185. **Rphi
.5590882802896164,R2 .3340663669789663,RJ .25179456745262874,Rfull
−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull
.10772813676838937.** EC=[.5418187041866394,.5568211828526175,.5921258261958288,
.5506063177165665,.7801609648632553,.9749345865338888,1,.9688964649833951,
1,1,1,1]. Above n9 .429682791149129 by .129405489140; Rphi positive,no≤0.
No Phase62 candidate beat it.

---

## 1. w2 independent exact order DP + local edits (complete)
Independent exact order DP over all12! on new D: **min_sumEphi dp_value
2.9316374381860992 at order[0,1,2,3,4,7,5,6,8,9,10,11],Rphi.5590882802865407;
vs identity dp2.9316374381884285,Rphi.5590882802896164 — difference ~2.3e−12
rounding; no improvement, effectively tied identity optimal.** Phase61 w1 DP
had identity min; both confirm same Rphi within numeric precision. min_sumEneg
dp2.43628507946749 at order[0,9,3,4,1,11,2,5,6,7,8,10],R2.0637359215686839,
Rphi.6807799100733032; min_sumEJ same order dp2.393235431503663.
- sign flip col0 invariant diff0/−4.4e−16.
- exhaustive66 single swaps best Rphi identity .5590882802865407 unchanged;
  best R2 .13442345045715998 at perm[0,1,9,3,4,5,6,7,8,2,10,11],Rphi
  .6248792615059315; best RJ order[0,9,2,3,4,5,6,7,8,1,10,11],Rphi
  .6500220815977924.
- 1200 random perms best Rphi identity; annealing2500 perms best identity; no
  lower.
- **288 single-entry edits checked rank4,123 hitting tested,0.4s: best edit
  [1,11,3] gives Rphi.5590882802865402 vs base .5590882802865407 (floating
  rounding difference only),D153,R2.3340663669789752,RJ.25179456745264917,
  Rfull−.14440468029020437; no genuine improvement.** Edits[0,0,6],[0,4,5],
  [0,5,5] also tie base to rounding. Greedy multi-edit trajectory empty; row
  replacements hitting11 evaluated bestRphi.6169583029102976,R2.38460842034930076,
  D149 (worse). Top5 edit+order DP no beat.
w2 docs/output `01_dp_edits.json` present.

## 2. w4 independent deep evolution from new D153 (complete; no lower)
8 seeds(NEW_D153,OLD_D153,D141,D149,D171,K6r²,Kstar²,identity)×2 restarts×80
mutation steps=**573 evals,573 valid hitting,552 unique subspace/order states,
wall30.1s.** Mutations single-entry52%,two-entry16%,column swaps16%,sign flips5%,
row replacement5%,crossover6%;RREF canonical;rank4+hitting only. **No genuine
Rphi below new record .5590882802896164:** best `.5590882802896151` same
NEW_D153 record −1.33e−15 floating roundoff; D153,rank4,hitting2400 bad0,R2
.33406636697896586,RJ.2517945674526274,Rfull−.14440468029020392,E
4.029036883450889,target2.372549157898807,Cfull.10772813676838937; no Rphi≤0.
Best R2 in this w4 run D171 .013283064285295687,Rphi.6382588223950361; no new
negative R2 here (Phase61 w4 deep-negative −.091859 remains elsewhere). Docs/
output present.

## 3. w3 structure of new D153 (complete; docs present)
D153v2: D153,Z3.2418318034649185,hist{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,
10:32,11:14,12:2};Ea4.029036883450887,target2.372549157898806,Cfull
.107728136768389,Rfull−.144404680290203. Rphi.559088280289616,R2
.334066366978966,RJ.251794567452630,gap.225021913311; rank4,first9=4,last3=3,
MI=(4+3−4)ln7=3ln7;zero columns0;column nonzero counts[1,1,1,1,1,2,3,2,3,1,1,1].
EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,
.968896465,1,1,1,1];levels1–6,8 nondegenerate;levels7,9–12 deterministic; **two
near-deterministic levels6 .9749346 and8 .9688965.** Elog sum2.706615524878;
Ephi sum2.931637438188; gap per level sum.225021913311. h=[.477686246,
.469826130,.446872748,.482059988,.046571195,−.188853132,−.150012349,−.183226634,
−.150012349,−.224778999,−.267277956,−.199766608]; levels6–12 negative h offset
positive1–5. **Mechanism vs old D153:** Ephi sum−.009267817, target−.003339554
→Rphi−.005928263; Elog sum−.012570336 > target→R2−.009230782; new two near-det
levels6/8 small φ (.036573,.044152) +5 exact deterministic; gap +.003303.
vs D141perm: Rphi−.010165028. Identity exact DP optimal (w1/w2); 300 random
perms bestRphi .589432069,minrandomR2 .193736287 at Rphi.628604731; not lower.
Lineage K6r²→oldD153→newD153v2. Bounds Rphi≥R2 strict gap.225021913; Phase54 b*
margin .458254768>0; no universal lower/all-n; Rphi≤0 needs avg h≤0 positive
levels dominate; no Rphi≤0. n12 below n9 .429682791149 needs cut
.129405489140 (23.15%) from .559088; per-symbol below .035806899 vs new
.046590690; no theorem forbids; no n12 below n9. Guidance: continue anneal from
D153v2/K6r² lineage,near-deterministic levels productive,local column entries/
swaps,order DP; no all-n proof. Docs/output present.

## 4. w1 deep anneal (running at wrap; fallback docs)
`outputs/01_deep_state.json`: proposals?,valid_evaluated2061,unique_valid2039,
seconds46.03,complete=false,best same NEW D153 K Rphi.5590882802896218,R2
.3340663669789743,RJ.2517945674526487,Rfull−.14440468029020392,Ea
4.029036883450888,target2.3725491578988067,Cfull.10772813676838938,hit_bad0;
archive_len?; deep_anneal.log. No final README/submission/complete state at
wrap; no beat baseline; fallback docs; not used for headline.

## 5. Audit/status/open
w5 semi-audit **pass:true,audit_complete:true** updated w2/w3/w4 outputs (w1
pending flagged): baseline validated; w2 order DP tie rounding/no genuine lower,
edits best [1,11,3] ties base rounding,no beat; w4 no genuine lower same record
rounding; w3 structure qualitative; no Rphi<.5590882802896164/no Rphi≤0;
semi-audit only no full independent search recompute. w2/w3/w4 docs present; w1
partial fallback. **Open:** new D153 Rphi record .5590882802896164 holds; no
genuine lower/no Rphi≤0; still above n9 .429682791149129; global minimum not
proven; w1 deep anneal incomplete/running no final archive; exact order DP
identity/alternate order tie within2.3e−12; edits only ties rounding; no new
negative R2; Rphi positivity/all-n proof absent; float64 only; no exact/
interval cert; no finite-only Θ claim; corridor unchanged.

## 6. Files
`PHASE62_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_deep_anneal/` (partial
fallback), `w2_order_edits/`, `w3_D153v2_structure/`, `w4_independent_deep/`,
`w5_phase62_audit/`.
