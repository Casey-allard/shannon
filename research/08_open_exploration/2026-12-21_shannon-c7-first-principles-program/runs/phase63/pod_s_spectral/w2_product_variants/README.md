# Phase 63 / Pod S / c7-s-w2 — products/orders/shears/twists from new n12 D153

**Write scope:** this directory only (`runs/phase63/pod_s_spectral/w2_product_variants/`). No git/installs/pycache/other-pod writes.

## Headline: new additive records n15 .711579, n18 .855936, n21 .988771

From new n12new D153 K rows (Phase61 w1/Phase62), independently constructed:

| product | D | Rphi | R2 | R_J | Rfull | Ea | target |
|---|---:|---:|---:|---:|---:|---:|---:|
|n15 = n12new⊕L3|459|**.7115789432392696**|.4153175780676253|.3330457785413011|−.0631534692015503|4.793284846562089|—|
|n18 = n12new⊕K6min|1683|**.8559356846330468**|.506021156928564|.39768558690271094|−.09623356921165671|5.799428441056768|in JSON|
|n21 = n12new⊕n9bestRphi|6273|**.9887710714255613**|.595517854630744|in JSON|in JSON|in JSON|in JSON|

Prior records: n15 .7217439711627707 → new **−.0101650279235**;
n18 .8593655822778619 → new **−.0034298976448**;
n21 old additive .9989360993582488 → new **−.0101650279327**.
All three witnesses rank5/6/7 and hitting all16806/117648/823542 nonzero/0bad
(see `02_witnesses_verified.json`, full K rows/EC/values).  Additivity matches
factor sums within 5e−12.

## (a) Factors/alternatives
- n6 choices at n18: K6min .8559356846 (best), K6star .88728285875,
  K6bestR2 .88651033047, two_lines .86406960619 — K6min best.
- n9 choices at n21: n9bestRphi .98877107143 (best), n9bestR2 1.07551985508.
- Line alternatives/signs: L3 [1,2,3] and [1,3,2] give identical Rphi
  .7115789432393, R2 .4153175780676; sign flips invariance.
- n12new order is exact-DP optimal (Phase62); n6min/n9bestRphi are known
  Rphi-min factors.

## (b) Orders/interleavings
- Random product-preserving interleavings (5 each): max ΔRphi n15 1.33e−15,
  n18 0.0, n21 5.33e−15; R2 max Δ≈2.7e−15 — additive/invariant.
- Exhaustive single swaps:
  * n15 (105): best Rphi stays identity .7115789432392696; best R2
    .2156746615458096 at perm [0,1,9,3,4,5,6,7,8,2,10,11,12,13,14]
    (Rphi .7773699244586605) — tradeoff.
  * n18 (153): best Rphi stays identity .8559356846330468; best R2
    .30637824040674744 at same 12-block swap [0,1,9,3,4,5,6,7,8,2,10,11,12..17]
    (Rphi .9217266658524377).
  * n21:80 random single swaps sampled; best Rphi identity .9887710714255613;
    min sampled same base.
- No order lowers product Rphi.

## (c) Shears/twists
- **n15 append L3 with shears s∈F7^4: ALL2401 scanned (12.1s).**
  - **Best Rphi stays split s=0 .7115789432392696** (D459,R2 .4153175780676,
    RJ .3330457785413011,Rfull−.0631534692015503,Ea4.793284846562089).
  - Best R2=.35210001510824895 at s=[0,3,2,3], D569, Rphi=.8001088616806262
    (R2 lower but Rphi higher).
  - No shear Rphi below split; no Rphi<.559088 or≤0.
- **n18 append K6min random twists Φ∈F7^{4×6}:**80 evals (45 general+35 rank1
  s wᵀ), K18 rows=(K12_i|Φ_i)+(0|K6min); **best Rphi stays direct Φ=0
  .8559356846330468**, D1683,R2 .506021156928564,RJ .39768558690271094,
  Rfull−.09623356921165671,Ea5.799428441056768; no twist improvement.
- No n21 twists/block-triangular beyond direct products tested; no n15→n18
  shear.

## Timings/counts
Script total18.5s: n15 shear scan12.1s; products/order/interleave/swaps ~5s;
n18 twists80 evals1.2s.  n15 swaps105,n18 swaps153,n21 sample80; n15 shears
2401; n18 twists80.

## Caveats
Products additive/factors fixed; no exhaustive n21 order/twists; n18 twists
sample80; no local entry mutations of new products; no counterexample/global-min
claim; all numeric double; no exact rational certificate; no finite-only
Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_products_twists.py`
- `outputs/01_products.json`, **`02_witnesses_verified.json`**, `03_summary.json`,
  `run.log`
