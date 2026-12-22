# Phase 68 CORRECTED / Pod S / c7-s-w2 — final n15 D563 products: NEW n21/n24 records

**Write scope:** `runs/phase68/pod_s_spectral/w2_independent_products/` only.
**CORRECTION:** earlier Phase68 run used stale intermediate n15 D451 (D4961/
D18491 products).  Final Phase67 n15 is **D563**, canonical ordered RREF K15
rows; all outputs/docs now use D563.  Stale D451/D4961/D18491 are NOT current.

## Final n15 factor (independently built MITM)
K15 rows canonical ordered identity:
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
**rank5, hitting16806/0bad, D=563, Rphi=.687484956042697,
R2=.4250354480634222, R_J=.3079638415748?, Rfull=−.27497497505775,
Ea=5.228641366336081, target=3.078951379573974, Cfull=.0605687373390242**
(assignment Rphi .6874849560509868/R2 .425035448063415; ~8e−12 float/phi
rounding).  Factors: n6min D11 Rphi .2968474043464955; n9C1 D41 Rphi
.42968279113892316; H3 D3 Rphi .1524906629527299.

## n21 = n15final⊕K6min — NEW RECORD
Full K21 rows: first5 K15 padded6 zeros, last2 `0_15|K6min`.
**rank7, hitting True all823542/0bad (full enumeration), D=6193,
Rphi=.9843323603892946, R2=.5969902380132792, R_J=.4538548610249018,
Rfull=−.22680386397920316, Ea=6.999032923941959,
target=4.1214687654042494, Cfull=.020350192627265378.**
Additivity diff Rphi ~factor float.
**Beats previous n21 record .9887710714387765 by .004438711049.**

## n24 = n15final⊕n9C1 — NEW RECORD (additive)
Full K24 rows: first5 K15 padded9 zeros, last3 `0_15|K9C1`.
**rank8, D=23083, Z=10.509473441956604.**  Hitting: direct sum of hitting
K15 first15 and hitting K9 last9 ⇒ every nonzero codeword hits; expected
**all5764800/0bad** (factor hit checks bad0; full 5.76M enumeration not run).
- **Additive Rphi=1.1171677471816202, R2=.6864869357149026,
  R_J=.5105934147124651, Rfull=−.32211941757830753,
  Ea=8.129929224589787, target=4.787411307849974,
  Cfull=.01150133814127166**; EC=EC15+EC9.
- Direct n24 D-trie eval omitted: n24 prefix codes overflow int64; additive
  theorem/factor evals used.
- **Beats previous n24 record 1.1181765605792329 by .001008813398.**

## Final factor lattice DP (n15..30)
| n | additive min Rphi | combo | note |
|---:|---:|---|---|
|15|.687484956042697|n15final|new n15 record|
|18|.8399756189954268|n15final+H3|additive; order may lower slightly (not rerun)|
|21|.9843323603891925|n15final+n6min|**new n21 record**|
|24|1.1171677471816202|n15final+n9C1|**new n24 record**|
|27|1.2465732363323134|n15final+n12new|additive lattice min|
|30|1.374969912085394|n15final²|additive lattice min|

No additive combination beyond the already-new n21/n24 records beats the
reference minima; only lengths multiples of3 occur with these factors.

## Timings/caveats
Corrected script total0.9s. n24 direct D-trie omitted due int64 overflow;
values additive only. Full n24 hitting count derived from direct-sum theorem.
Factor lattice uses available factors only. No global-min/all-n proof; all
numeric double; no exact rational certificate; no finite-only Theta(C7) claim.

## Files
- `scripts/02_final_correction.py` (corrected final run; old `01_products_lattice.py` was stale D451)
- `outputs/01_products_lattice_FINAL.json`, `outputs/01_products_lattice.json`
  (both now final D563), `02_summary.json`, `run_final.log`, old `run.log` stale
