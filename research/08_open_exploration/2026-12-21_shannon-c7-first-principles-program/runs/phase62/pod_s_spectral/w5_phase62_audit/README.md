# w5_phase62_audit — Phase 62 D153 candidate/order/edit audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-246** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase62/pod_s_spectral/w5_phase62_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known D153 baseline recorded; no Phase62 worker outputs at audit time.

## Known D153 identity baseline (w5 independently verified Phase61)
K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]:
- **D153, rank4, nonzero2400, hitting bad0, Z3.2418318034649185.**
- **Rφ=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull=−.1444046802902026**; Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937; EC list in phase62_baselines.json.
- Identity order exact12! DP optimal min Rφ .5590882802896164. Prior Phase61 w4 negative R2 witness −.09185907847529506,D173,Rφ=.626351 positive.

Targets: genuine Rφ<.5590882802896164 or ≤0; distinguish rounding noise; n9 .429682791149129 remains lower.

## Pending
No Phase62 w1/w2/w4 candidates/orders/edits (rank4/hitting2400/D/R2/Rφ/RJ/Rfull/ordered witnesses/order DP) or w3 structure outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3/w4 present; w1 deep anneal partial/running)
- **w2 01_dp_edits:** exact DP min_sumEphi order[0,1,2,3,4,7,5,6,8,9,10,11] value2.9316374381860992 vs identity2.9316374381884285 diff2.3e−12 rounding; Rφ both .5590882802865, no improvement. 66 swaps best identity;1200 random perms none;anneal2500 none;288 edits tested rankok123—best edit[1,11,3] Rφ .5590882802865402 vs base .5590882802865407 (~5e−16 rounding),same D153,R2 .334066366979; greedy multi-edit trajectory empty; row replacements worse.
- **w4:**573 evals,573 valid,552 unique,30.1s; best .5590882802896151 vs baseline .5590882802896164 diff−1.33e−15 = rounding; no new negative R2 in w4 run (D171 .013283 positive); no Rφ≤0.
- **w3 structure complete D153v2:** D153,Z3.2418318034649185,hist,EC/Elog/Ephi/h; mechanism vs oldD153; identity exact DP optimal via w1;300 random perms worse; b* margin .458255; no Rφ≤0.
- **w1 deep anneal still running partial:** evals2061,unique2039,46.03s,complete=false,best same .5590882802896218 (rounding); no final docs/archive audited.
- **No genuine Rφ below .5590882802896164 and no Rφ≤0.** Semi-audit caveat; no finite-only Θ claim.

## w1 deep anneal COMPLETE — no new lower; Phase61 record remains best
- 3 independent deep runs (main84×1800+36 random trials;b,c44×1400+14): **total351,405 proposals,97,698 valid evaluations, sum per-run unique valid RREFs95,411** (not cross-run deduped); times464.56s+180.44s+179.16s.
- Best across all runs remains Phase61 record **.5590882802896164** (same K12 RREF/identity,D153,R2 .3340663669789663,RJ .25179456745262874,Rfull−.1444046802902026); rank4,hitting2400 bad0,D153, exact12! DP identity optimal. No Rφ<.5590882802896164/no Rφ≤0.
- Top50 archives mostly D153 but other D sizes present: main {153:48,155:2}, b{153:44,143:3,133:3}, c{153:31,143:7,133:3,151:6,141:3}. Variant d failed NumPy seed>2³²−1 unused. Stochastic not exhaustive; semi-audit; no finite-only Θ claim.
