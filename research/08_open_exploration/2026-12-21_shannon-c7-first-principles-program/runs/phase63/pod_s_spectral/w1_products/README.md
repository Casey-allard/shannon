# Phase 63 / Pod S / worker `c7-s-w1` — additive products from NEW n12 D153 record `.559088280290`

**Write scope:** only `runs/phase63/pod_s_spectral/w1_products/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line — new additive n15/n18/n21 records

Block-diagonal products of the Phase61 n12 new record with best factors, independently constructed and validated (direct Cartesian product D stats + rank/hitting all coefficients):

| product | factors | D | rank / hitting | R_phi | R2 | R_J | R_full | E[a] | target | C_full | previous | improvement |
| :--- | :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **n15** | n12new ⊕ L3 | **459** | rank5, bad0/16806 | **.7115789432432664** | .4153175780676177 | .3330457785412730 | −.0631534692015503 | 4.793284846562089 | 2.8225862049045243 | .06332768170534316 | .7217439711627707 | **.010165027919504** |
| **n18** | n12new ⊕ n6_Rphi_min | **1683** | rank6, bad0/117648 | **.8559356846309791** | .5060211569285320 | .3976855869026297 | −.0962335692116567 | 5.799428441056768 | 3.4150665437290835 | .03619504765869751 | .8593655822778619 | **.003429897646883** |
| **n21** | n12new ⊕ n9bestRphi | **6273** | rank7, bad0/823542 | **.9887710714387667** | .5955178546304545 | .4544241405896292 | −.1915491228107609 | 6.930324741704595 | 4.081009086174807 | .0204563902557056 | .9989360993582488 | **.010165027919482** |

All three are **new additive records**; n18 improves more modestly because n6min `.296847` is lower than n9bestRphi `.429683` but the prior n18 record was already n9bestRphi² `.85936558`.

## 1. Factored witnesses / validations (`outputs/01_products.json`)

Factors independently recomputed:
- n12new K rows given: D153, Rphi=.5590882802896164, R2=.3340663669789663, RJ=.25179456745262874, Rfull=−.1444046802902026, Ea4.029036883450887, target2.372549157898806, Cfull.10772813676838937.
- n6 Rphi-min [[0,0,0,1,2,3],[3,1,2,0,0,1]]: D11, Rphi=.2968474043413578, R2=.17195478994956304, RJ=.14589101945006377, Rfull=.04817111107854677, Ea1.7703915576058786,target1.0425173858302763,Cfull.33598508935985066.
- n9bestRphi rows: D41, Rphi=.429682791149131, R2=.2614514876514813,RJ=.2026295731376715,Rfull−.047144442520557606,Ea2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208.
- L3=(1,2,3): D3,Rphi=.1524906629536505,R2=.08125121108865302,RJ=.08125121108865235,Rfull=.08125121108865258,Ea.7642479631112007,target.4500370470057176,Cfull.5878471827791364.

Product K rows (block diagonal, full lists in `01_products.json`):
```
n15: [K12new | 000] (4 rows), [0_12 | 1,2,3]
n18: [K12new | 0_6] (4 rows), [0_12 | K6 rows (2)]
n21: [K12new | 0_9] (4 rows), [0_12 | K9bestRphi rows (3)]
```
Each product verified: rank = factor rank sum (5/6/7), hitting all nonzero coefficients counted (16806/117648/823542) **bad0**; D direct Cartesian product of factor D sets equals product sizes 459/1683/6273 and stats on the product D rows.
**Additivity evidence:** direct product stats minus sums of factor metrics: Rphi max |diff| 1.93e−14; R2 6.88e−15; R_J 6.71e−13; Rfull 8.9e−16; Ea/target 1.8e−15; Cfull diff0; i.e. Rphi,R2,RJ,Rfull,Ea,target additive and Cfull multiplicative to double rounding. Block-order/interleaving perms preserving within-block coordinate order leave n15 Rphi invariant maxdiff8.9e−16; arbitrary within-block reorders change Rphi as expected.

## 2. Alternative factors/L/order search (`sections in 01_products.json`)

- **All 8 hitting lines L in F7³** (normalized rank1 rows (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)) have identical D=3 and factor Rphi **.1524906629536505**; no better hitting L3 line exists.
- **n6 factors:** n6_Rphi_min .2968474 is best known n6 (Kstar .32819, K6r² .59369/2 etc); **n9 factors:** n9bestRphi .4296828 is best known n9 vs n9_C0 .5164316, n9_C4bestgap .4837978. Thus new n12new + best factors minimizes additive Rphi among available factors.
- **Combination comparisons:** n15 n12new+L3 .711579 vs n9bestRphi+n6min .726530 vs n12new+2L3 .86407; n18 n12new+n6min .855936 vs n9bestRphi² .859366 vs n12new+2L3 .86407; n21 n12new+n9bestRphi .988771 vs n12new+n6min+L3 1.008426 vs n21_n9bestRphi_sq+L3 1.011856 vs n12new+3L3 1.016560. All tested alternative additive combos are higher; no additive product improvement found beyond these new n12-derived records.
- Non-product local shears/twists on the new products were not run in this short additive phase; no assertion beyond product family.

## 3. Caveats

- Numeric double; all ranks/hitting exact mod7; additivity differences are floating rounding. No R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_products.py` (1.89 s): factor stats, all lines, product D direct stats, rank/hitting, additivity/order/combo checks.
- `outputs/01_products.json` (full K rows, EC, metrics, diffs, order tests, alternatives), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
