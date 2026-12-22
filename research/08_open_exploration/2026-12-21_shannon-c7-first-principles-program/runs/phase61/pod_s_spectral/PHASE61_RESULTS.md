# Pod S — PHASE 61 RESULTS (task-243, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase61/pod_s_spectral/`. **Status:** Phase-61 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** continue global anneal/evolution/random hitting n12 search from D153
record and other seeds; optimize orders; seek lower/counterexample.

# HEADLINE: NEW n12 R_phi RECORD .5642481330958686 by ORDER OPTIMIZATION of D153
# (w2 multi-start greedy swaps; w5 and lead independently verified). Beats D153
# identity .5650165430592486 by .000768409963; beats old D141 .5692533 overall
# by .005005175. Still above n9 .429682791149129; Rphi positive, no Rphi≤0.
# BONUS NEW n12 R2 MINIMUM −.09185907847529462 (w4; w5 verified) at D173, Rphi
# positive .6263511276327378; deeper than Phase46 −.09165432488815961 by
# .00020475. No Rphi≤0.

**New Rphi record witness (ordered rows 4×12 over F7):**
```
[[1,0,0,4,0,0,0,3,1,3,2,0],
 [0,1,0,2,0,2,0,6,4,3,1,0],
 [0,0,1,0,2,0,0,0,0,0,2,3],
 [0,0,0,0,0,0,1,3,0,5,0,0]]
```
= D153 base RREF K with columns permuted by perm [0,1,2,4,5,9,3,8,11,6,7,10]
(K_ordered[i,j]=K_base[i,perm[j]]). **rank4; hitting2400 nonzero bad0; D=153**,
Z3.241831803464918. **Rphi .5642481330958686 (w2); lead fast_stats
.564248133089249; w5 independent .5642481330892419 (diff~6.6e−12 rounding).**
**R2 .33927419078882615 (w2) / w5 .33927419078881726; RJ .25570378195425425;
Rfull−.14757344989641386; Ea4.034708077850381; target2.3758887122106733; Cfull
.10770974002124675.** EC ordered=[.5567064338431019,.5918465348337796,
.5416174782452956,.5464215952332351,.7819225977834675,.9438310515172803,
1,1,1,1,1,1]. Beats D153 identity .5650165430592486 by .000768409963 (0.136%);
above n9 best by .13456534194. w2 files outputs/01_search.json,
02_witness_verified.json,03_summary.json; docs present.

---

## 1. w2 order optimization/local edits of D153 (new record)
D153 base K RREF Phase60 rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,
6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],D153,Rphi
.5650165430592486,R2.34329714899082653,RJ.25736918678562315,Rfull−.1475734498964143.
- Exhaustive66 single swaps: best Rphi identity .5650165430592486 unchanged;
  best R2 .2194956745284884 at perm[0,1,2,10,4,5,6,7,8,9,3,11],Rphi
  .5947637262065144. Sign flip col0 diff−4.4e−16 invariant.
- **Multi-start greedy swap search: 16337 unique perms evaluated,29.9s
  (30.6s total): best Rphi .5642481330958686 at perm
  [0,1,2,4,5,9,3,8,11,6,7,10],R2 .33927419078882615,RJ .25570378195425425.**
  Multistart Rphi bests include .5642481330958686,.5642634657075956,
  .5650441179896522. Annealing6000 swaps no further; greedy single steps0
  (66-swap identity local).
- Best R2 order .06668604284844148 at perm[2,10,4,7,0,9,5,3,6,11,1,8],Rphi
  .6818876320814118 (Rphi/R2 tradeoff; positive not Phase46 negative min).
- Local edits:288 single-entry checked rank4,105 hitting evaluated; best Rphi
  tied D153 base .5650165430592482 (edits [0,0,6],[1,1,6],[2,2,6]), no beat;
  top3 edit+one-pass order swaps no beat of new order. Sign flips invariant.
w2 docs/output present; lead independently verified ordered K via D[:,perm] and
w5 independently verified witness.

## 2. w4 independent continued evolution (bonus new deep-negative R2)
5 seeds(D153,D141,D149,D171,n12 bestRphi identity)×2 restarts×130 mutations:
**562 evals,562 valid hitting,549 unique subspace/orders,28.3s.** Mutations
single-entry,column swaps,column sign flips,row replacement; RREF canonical;
rank4+hitting only.
- **No genuine Rphi below D153 .5650165430592486:** best Rphi .5650165430524434
  same D153 K −6.8e−12 numeric diff; D153,R2.3432971489908172,RJ
  .2573691867855956,Rfull−.14757344989641386; no Rphi≤0. w4 did not find w2's
  order record.
- **Bonus new n12 R2 MINIMUM −.09185907847529462 at D173 (w5 verifies
  −.09185907847529506, diff4.4e−16; deeper than Phase46 −.09165432488815961 by
  .00020475).** Rphi **.6263511276327378 (still positive)**,RJ
  −.1561353405548016,Rfull−.2079607924803506,E4.140854551041586,target
  2.438394401006458,Cfull.1074818149987799. Full RREF K rows
  `[[1,0,4,1,5,6,0,0,1,6,0,6],[0,1,2,2,4,2,0,0,1,6,0,2],[0,0,0,0,0,0,1,0,0,3,3,5],[0,0,0,0,0,0,0,1,5,3,0,1]]`;
  rank4,hitting2400 bad0,D173. Genuine deep-negative R2 counterexample need not
  affect Rphi; Rphi positive, no Rphi≤0. w4 docs/output present.

## 3. w3 structure of D153 (complete; docs present)
D153 reproduced direct enumeration D153,Z3.241831803464918,weight hist{0:1,3:2,
4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}; rank4,rank first9=4,last3=3,
MI=3ln7 same D141; no zero columns; column nonzero counts[1,1,1,1,2,1,3,3,3,1,1,2].
EC=[.556706434,.591846535,.541617478,.924832076,.547904652,.794501522,1×6];
levels7–12 deterministic,first6 nondegenerate,level4 near-det .9248. Elog sum
2.719185861201;Ephi sum2.940905255263;R2.343297148991,Rphi.565016543052443,
RJ.257369186785598,Rfull−.147573449896;gap.221719394062. h identity
[.469981475,.369915891,.477425260,−.043299129,.483911589,.021136903,
−.150012349,−.228943355,−.150012349,−.199766608,−.225945477,−.259375308] sum
Rphi; negative deterministic forced-nonzero tail levels7–12 offset by positive
1,2,3,5,6. **Mechanism vs D141perm:** target +.130978734, Ephi sum +.126741969
→Rphi−.004236765; Elog sum+.132686648 (slightly>target)→R2+.001707913; gap
falls .005944679; both have6 deterministic levels; D size/hist not monotone
driver. Identity order vs300 random perms: best random Rphi .580359823,min
random R2 .219402578 at Rphi.630713379; identity best random sample (not
exhaustive). Lineage K6r²→anneal D153; R2 stays ~.3433. **Bounds:** Rphi≥R2
strict gap .221719; Phase54 b* margin on D153 .462336563>0 (below D141
.526230,above global .416841); no universal lower/all-n proof; Rphi≤0 needs avg
h≤0 but positive levels dominate; no Rphi≤0. n12 below n9 .429682791149 needs
.13533375191 (23.95%) cut from .565016543; per-symbol below .035806899 vs D153
.047084712; no theorem forbids; no n12 below n9 found. Guidance: continue
anneal from D153/K6r²; order swaps/hillclimb can lower; target/Rfull invariant;
keep high-MI; mutate last8 cols/hitting repair; track gap/EC. Docs present.

## 4. w1 continued anneal (running at wrap; fallback docs)
State01: iters10053,valid_evaluated4685,seconds33.85,best K D153-like Rphi
.5650165430524496 (same D153 baseline within noise,not genuine),archive_top50.
State02:668 evals,9.96s,best original D153 identity .565016543052451;
anneal_diverse.log chain1 bestchain.583280716,globalbest.565016543 D153,props
26812,valid1302,sec15.97. No final README/submission/archive at wrap; no beat
of w2 ordered record .5642481330958686; fallback docs; not used for headline.

## 5. Audit/status/open
w5 urgent audit final **pass:true,audit_complete:true**: independently verified
w2 ordered record via direct enumeration/p36 stats: Rphi .5642481330892419 vs
w2 .5642481330958686 diff~6.6e−12; R2 .33927419078881726 vs w2
.33927419078882615 diff~1e−14; RJ/Rfull match; new record genuine (rounding
distinguishes values); still above n9 .429682791149129,positive/no≤0. w4
deep-negative R2 verified −.09185907847529506 vs w4 −.09185907847529462 diff
4.4e−16; beats Phase46 R2 min−.09165432488815961 by .00020475; Rphi positive
.626351,not Rphi≤0. w1 running/pending no candidate/order outputs audited;
semi-audit caveat w2/w4 witness values independently verified; search path not
independently reproduced; no full independent recomputation. w2/w3/w4 docs
present; w1 fallback. **Open:** new n12 Rphi record .5642481330958686,D153;
new n12 R2 min−.09185907847529462,D173,Rphi.626351 positive; no Rphi≤0; Rphi
above n9 .429682791149129; global minimum not proven; order search16337 perms
not exhaustive12!; w2 local edits105 hitting no order-beating; w1 running/no
archive; evolutionary path not independently reproduced; Rphi positivity/all-n
proof absent; float64 only;no exact/interval cert;no finite-only Θ claim;
corridor unchanged.

## 6. Files
`PHASE61_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_anneal_D153/` (partial
fallback), `w2_order_opt/`, `w3_D153_structure/`,
`w4_independent_search_D153/`, `w5_phase61_audit/`.
