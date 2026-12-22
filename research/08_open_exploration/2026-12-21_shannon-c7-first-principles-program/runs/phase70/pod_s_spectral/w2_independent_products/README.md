# Phase 70 / Pod S / c7-s-w2 — independent n21/n24 products: NEW records .97263937 / 1.11699611

**Write scope:** this directory only (`runs/phase70/pod_s_spectral/w2_independent_products/`).
No git/installs/pycache/other-pod writes.

## Final n18new factor — own MITM
K18 rows as assigned; independently built D via split9+9 MITM: **rank6,
hitting True all117648/0bad, D=2069, Z=5.83694656835274,
Rphi=.8201487036631887, R2=.5210083565050319, R_J=.37155022607157306,
Rfull=−.3661345472349442, Ea=6.3598434241945165,
target=3.745073971007466, Cfull=.03408358381113028.**
(assignment .8201487036600299 etc; ~3.2e−12 float/phi rounding).

## n21 = n18new⊕L3 — NEW RECORD
Full K21 rows first6 K18 padded3 zeros, row7 `[0_18|1,2,3]`.
**rank7, hitting True all823542/0bad (full enumeration), D=6207,
Rphi=.9726393666160051, R2=.6022595675939515, R_J=.4528014371602831,
Rfull=−.2848833361462919, Ea=7.124091387305717,
target=4.195111018013184, Cfull=.020035938722389516.**
Additivity diffs: Rphi8.66e−14, R2 2.67e−13, Rfull2.78e−16.
**Beats previous n21 record .9843323603923446 by .011692993776.**

## n24 = n18new⊕K6min — NEW RECORD (additive)
Full K24 rows first6 K18 padded6 zeros, last2 `0_18|K6min rows`.
**rank8, D=22759, Z=10.509473441956603.**
Hitting: direct sum of hitting K18 first18 and hitting K6min last6 ⇒ every
nonzero codeword hits, expected **all5764800/0bad** (factor hit checks bad0;
full5.76M enumeration not run).
- **Additive Rphi=1.1169961080096842, R2=.6929631464545953,
  R_J=.5174412455216371, Rfull=−.31796343615639744,
  Ea=8.130234981800395, target=4.787591356837742,
  Cfull=.011451575952486567**; EC=EC18+EC6.
- Direct n24 D-trie eval omitted: n24 prefix codes overflow int64; additive
  theorem/factor evals used.
- **Beats previous n24 record 1.1171677472001178 by .000171639190.**

## All 8 hitting lines in F7³ equal
[1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4]:
all D3, **Rphi=.1524906629527299, R2=.08125121108865302,
RJ=.08125121108865235,Rfull=.08125121108865258**; line choice no effect.

## Additive factor lattice DP (n15..30)
Factors H3(3), n6min(6), n9C1(9), n12new(12), n15final(15), n18new(18).

| n | additive min Rphi | combo | note/reference |
|---:|---:|---|---|
|15|.6874849560509868|n15final|current n15|
|18|.8201487036631887|n18new|**current new n18 record**|
|21|.9726393666168391|n18new+H3|**new n21 record**|
|24|1.1169961080045465|n18new+n6min|**new n24 record**|
|27|1.2465732363406032|n15final+n12new|current n27 reference; n18+n9C1=1.24983149 worse|
|30|1.3749699121019736|n15final²|current n30 reference; n18+n12new=1.37923698 worse|

No additive combination beyond the new n21/n24 records improves lattice minima.
n27/n30 candidates with n18new+n9C1 (~1.249831495) and n18new+n12new
(~1.379236984) and n18new+2K6min (~1.413843512) are worse than current.

## Timings/caveats
Script total3.6s. n24 direct eval omitted due int64 overflow; values additive
only. Full n24 hitting count via direct-sum theorem. Lattice uses available
factors only. No global-min/all-n proof; all numeric double; no exact rational
certificate; no finite-only Theta(C7) claim.

## Files
- `scripts/01_products_lattice.py`
- `outputs/01_products_lattice.json`, `02_summary.json`, `run.log`
