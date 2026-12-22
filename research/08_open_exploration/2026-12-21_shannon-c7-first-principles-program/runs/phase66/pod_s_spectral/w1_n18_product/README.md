# Phase 66 / Pod S / worker `c7-s-w1` — new n18 = n15new ⊕ L3 record `.854436835857`

**Write scope:** only `runs/phase66/pod_s_spectral/w1_n18_product/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line — new n18 record

Independently built and validated block-diagonal product of the Phase65 n15 new record with line L3:
**R_phi = 0.8544368358573391**, **D=1617**, **rank6**, hitting all117648 nonzero coefficients **bad0**, Z=5.83694656835274.
This improves the previous n18 records:
- Phase63 n18 n12new⊕n6min `.8559356846309791` → improvement **.00149884877364**;
- Phase53 n18 n9bestRphi² `.8593655822778619` → improvement .00492874642052;
- D141⊕n6min `.8661007125431222` → improvement .01166387668578.
Full values (direct product D stats):
- **R_phi=.8544368358573391**; **R2=.5104226738473852**; **R_J=.3994639053409452**; **R_full=−.1064286761477891**; **E[a]=5.790955907966490**; **target=3.4100773858161406**; **C_full=.036748836647732874**.
- Additivity target sums: Rphi .7019461729036869+.1524906629536505=.8544368358573374 (direct diff 1.78e−15); R2 .5104226738473854 (diff −2.2e−16); R_J .399463905340986 (diff −4.1e−14); R_full −.1064286761477883 (diff −7.2e−16); Ea5.79095590796649 diff0; target3.4100773858161403 diff4.4e−16; Cfull product .03674883664773287 diff−1e−17; Z product4.349988393135243×1.3418303776543588=5.836946568352741; D product539×3=1617 exact.

## 1. Full witness K18 rows (RREF, identity order)

```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5, 0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0, 0,0,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0, 0,0,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0, 0,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0, 0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 1,2,3]]
```
Equivalent block-diagonal K18 = [K15new | 0_3] (5 rows) + [0_15 | 1,2,3] (row6). rank mod7=**6**; all7^6−1=117648 nonzero coefficients checked **bad0**; D direct Cartesian D15(539)×D3(3)=**1617**; Z product direct **5.83694656835274**. Direct product D p36.stats values above; EC in `01_n18_products.json`.

## 2. Factor checks

- **n15new**: D539, rank5, hitting16806/0bad, Z4.349988393135243, Rphi=.7019461729036869, R2=.4291714627587324, RJ=.3182126942523338, Rfull=−.1876798872364409, Ea5.026707944855289, target2.9600403388104226, Cfull.06251426854509566.
- **L3** K=[1,2,3]: D3, rank1, Z1.3418303776543588, Rphi=.1524906629536505, R2=.08125121108865302, RJ=.08125121108865235, Rfull=.08125121108865258, Ea.7642479631112007, target.4500370470057176, Cfull.5878471827791364.
- Other factors used for additive comparison: n6min D11 Rphi .2968474043413578; n9bestRphi D41 Rphi .429682791149131; n12new D153 Rphi .5590882802896164 (values in JSON).

## 3. Other additive products from n15new / comparison table

Using additivity (direct product validation only for n18 new; other combos are sums of validated factor metrics, D/Z products):

| product | n | D | R_phi | R2 | R_J | R_full | E[a] | target | C_full | vs current record |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **n18 n15new⊕L3** |18|**1617**|**.854436835857**|.510422673847|.399463905341|−.106428676148|5.790955907966|3.410077385816|.036748836648| **new n18 record** (beats .855935684631) |
| n21 n15new⊕n6min |21|5929|.998793577245|.601126252708|.464103713702|−.139508776158|6.797099502461|4.002557724641|.021003862103| > n21 best .988771071439 |
| n21 n15new⊕2L3 |21|4851|1.006927498811|.591673884936|.480715116430|−.025177465059|6.555203871078|3.860114432822|.021602700094| > n21 best |
| n24 n15new⊕n9bestRphi |24|22099|1.131628964053|.690622950410|.520842267390|−.234824329757|7.927995803109|4.668500267086|.011870773154| > n24 best 1.118176560579 |
| n27 n15new⊕n12new |27|82467|1.261034453193|.763237829738|.570007261705|−.332084567527|9.055744828306|5.332589496709|.006734545672| reported additive candidate |
| n30 n15new² |30|290521|1.403892345807|.858342925517|.636425388505|−.375359774473|10.053415889711|5.920080677621|.003908033772| reported; lower than n30 n12new²+n6min 1.415024 |
| n30 n12new²⊕n6min |30|257499|1.415023964921|.840087523907|.649480154355|−.240638249502|9.828465324508|5.787615701628|.003899225045| > n15new² |
| n21 old n12new⊕n9best (current) |21|6273|.988771071439|.595517854630|.454424140590|−.191549122811|6.930324741705|4.081009086175|.020456390256| current best n21 |
| n24 old n12new² (current) |24|23409|1.118176560579|.668132733958|.503589134905|−.288809360580|8.058073766902|4.745098315798|.011605351452| current best n24 |

**Any better additive?** n18new is the new best n18; all other n15new additive products are higher than current n21/n24 records. n27/n30 values are reported additive references; no prior lower n27/n30 record checked here. No lower additive found beyond n18new; no non-product search attempted.

## 4. Caveats

- Numeric double; all ranks/hitting exact mod7; additivity differences are floating rounding. No R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py` (copied read-only helpers), `01_n18_products.py` (0.40 s): factor validation, K18 construction, hitting117648/rank6, direct D product stats, additivity, additive comparison table.
- `outputs/01_n18_products.json` (full K18 rows, EC, metrics, diffs, candidates), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
