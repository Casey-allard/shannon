# Phase 28 / Pod S / c7-s-w2 — n9 rank-1 shear extensions K6+<(u,L)>, all 2401 shears each

**Write scope:** this directory only (`runs/phase28/pod_s_spectral/w2_n9_extensions/`).
No git/installs/pycache/other-pod writes.

## Construction and hitting

For each of the 7 n6 hitting-plane orbit reps (Phase27) plus the lead-original K6
ordering, write `K = span{(k6,0): k6 in K6} + span{(u,L)} <= F7^9`, with
`L=(1,2,3)` (hitting line in F7^3) and `u in F7^6` modulo K6: **7^4=2401 cosets per
K6**, reps with pivot coords zero.  `K` is 3-dimensional.

**Hitting:** every nonzero `(k6+t u, t L)` has a coordinate in {3,4}:
- t=0: nonzero k6 in K6 hits by K6 hitting;
- t!=0: third block tL is nonzero multiple of hitting line L, so tL itself has some
  coordinate in {3,4}.  Hence **all 2401/2401 shears are hitting** (hitting fraction
  1) for every K6; the stronger condition that `k6+t u` hits in the first six for all
  t is not needed for the true hitting property (imposing it would exclude valid
  hitting subspaces).  This also implies K⊂A9 and K∩D9={0}.
**Evaluated 8 keys (7 orbit reps + lead original) x 2401 = 19,208 shears.**

## Exact evaluator (translation-invariant D-trie)

Uniform p on K⊥ (|K⊥|=7^6=117649) has row conditional `Y=x+D`, D∈D=K⊥∩{0,±1}^9
with weight W_d=u1^{wt(d)}/Z, independent of x.  D is built from
`D6K6=K6⊥∩D6` (sizes 9..13) and solutions d3∈D3 of `L·d3=-u·d6` (3 or 4 each);
|D|=27..39.  Exact prefix DP over the 9 coordinates gives E C_i, E[−ln C_i],
E[phi(C_i)], target=`E_q[a] ln(1/u1)` and R_J,R2,R_phi.

Validated direct sums:
- orbit0/2 u=0: R2=.243753633266, Rphi=.457471988858 (three-line product values in
  brief .24375363/.45747199) — matches.
- lead original K6 + L=(1,2,3), u=0: R2=**.271504684115**, Rphi=**.481310713521**,
  R_J=.186899977988 — matches brief lead direct-sum values.
- K* note: orbit5 canonical ordering gives direct u=0 R2=.296514519127,
  Rphi=.540143931015, R_J=.185122556587; different coordinate orderings of K* give
  other values (R2/Rphi order-dependent; Phase27 min-order R2=.030747 was not the
  canonical rep ordering used here).

## Minima over all shears (fixed L and fixed coordinate order per K6)

| K6 key | |D| at u0 | min R_J | min R2 | min R_phi |
|---|---:|---:|---:|---:|
|orbit0|27|.222794137|**.243753633**|**.457471989**|
|orbit1|33|.267216539|.344357431|.617084410|
|orbit2|27|.222794137|.243753633|.457471989|
|orbit3|33|.267216539|.344357431|.617084410|
|orbit4|33|.197805908|.260193065|.480000375|
|orbit5|33|**.160265520**|.296514519|.540143931|
|orbit6|39|.220446871|.363435901|.615591579|
|lead_original|39|.163739810|.271504684|.481310714|

- Global minima over all 19,208 shears: **R_J=.160265520280 (orbit5) >0**;
  **R2=.243753633266 (orbit0) >0**; **R_phi=.457471988858 (orbit0) >0**.
- **No R2<=0 or R_phi<=0** at any shear; no R_J<=0 either in this n9 scan.
- For every K6 key the minimum R2 and R_phi over u occur at **u=0 (direct sum)**;
  shears sometimes lower R_J slightly below direct (e.g. orbit5 .18512→.16027,
  lead original .18690→.16374) but never below zero.
- **No value lower than the n6 minima**: n6 R2 min .021955432225, R_phi min
  .296847404346; n9 minima .243753633266 and .457471988858 are both larger (direct sum
  adds the positive n3 line contribution).

## Caveats
- Only L=(1,2,3) and the fixed coordinate order (K6 rep rows in the order stored,
  L in last three positions) were scanned for all2401 shears.  L choices/signs and
  coordinate-order permutations were NOT exhaustively scanned: R2/R_phi are order/prefix
  dependent, so the table gives minima for these choices only; no claim of global
  order-minimality.  Signs of coordinates do not affect collisions; permutations do.
- All floats; no exact rational certificate; no finite-only Theta(C7) claim; no all-n
  proof.

## Files
- `scripts/01_shear_scan.py`
- `outputs/01_shear_scan.json` (all per-u records per key), `02_summary.json`
