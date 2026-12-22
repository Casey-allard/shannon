# Phase 28 submission — n9 shear extensions K6+<(u,L)>, 19,208 shears evaluated

**Worker:** c7-s-w2 (task-153, tree-6be26c8968d658d3).

## Construction
For each 7 n6 hitting-plane orbit reps (Phase27) plus lead-original K6, construct
K=span{(k6,0):k6∈K6}+span{(u,L)}<=F7^9 with L=(1,2,3) hitting line, u∈F7^6 mod K6:
**2401 cosets per K6**; total **19,208 shears**.  All are hitting: t=0 k6 hits; t≠0
third block tL hits {3,4}.  (First6-hit-for-all-t stronger condition is not required
for true hitting; all shears qualify.)

## Evaluator
Uniform K⊥ (|K⊥|=7^6) has translation-invariant row D=K⊥∩{0,±1}^9, weight W_d/Z;
D built from D6K6=K6⊥∩D6 (size9..13) and d3 solving L·d3=-u·d6 in D3.  Exact prefix
DP over 9 coordinates gives R_J,R2,R_phi.  Validated direct sums: orbit0/2 u=0
R2=.243753633266,Rphi=.457471988858 (matches brief three-line product); lead-original
u=0 R2=.271504684115,Rphi=.481310713521,RJ=.186899977988 (matches brief).

## Minima over all 2401 shears per key (fixed L=(1,2,3), fixed coordinate order)

| key | min R_J | min R2 | min R_phi |
|---|---:|---:|---:|
|orbit0|.222794137|**.243753633**|**.457471989**|
|orbit1|.267216539|.344357431|.617084410|
|orbit2|.222794137|.243753633|.457471989|
|orbit3|.267216539|.344357431|.617084410|
|orbit4|.197805908|.260193065|.480000375|
|orbit5|**.160265520**|.296514519|.540143931|
|orbit6|.220446871|.363435901|.615591579|
|lead_original|.163739810|.271504684|.481310714|

- **Global minima: R_J=.160265520280 (orbit5)>0; R2=.243753633266 (orbit0)>0;
  R_phi=.457471988858 (orbit0)>0.**
- **No R2<=0 or R_phi<=0 at any shear; no R_J<=0 either.**
- For every key min R2/R_phi over u occur at u=0 direct sum; shears can lower R_J
  slightly below direct (orbit5 .18512→.16027; lead orig .18690→.16374) but remain >0.
- Both n9 minima are **larger** than n6 minima (.021955432225 R2, .296847404346 Rphi):
  no lowering; direct sum adds positive n3 line contribution.

## Caveats
Scanned only L=(1,2,3) and fixed K6 row order/L last3 for all shears; L choices/signs
and coordinate order permutations not exhaustively scanned (R2/Rphi order depends);
table is minima for these choices only, no global order-minimality claim.  K* canonical
orbit5 direct R2=.2965145/Rphi=.5401439 differs from Phase27 min-order K* R2=.030747.
All floats; no exact certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_shear_scan.py`
- `outputs/01_shear_scan.json`, `02_summary.json`
