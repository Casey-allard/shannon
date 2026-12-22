# Phase 47 / Pod S / c7-s-w2 — R_phi over n15/n18 products, orders, negative-R2 shears

**Write scope:** this directory only (`runs/phase47/pod_s_spectral/w2_n15_n18_Rphi/`).
No git/installs/pycache/other-pod writes.

## Bottom line: no R_phi below n9 .429682791149 and no R_phi<=0 found

Products/additivity validated; order single swaps do not lower; all2401 shears of
the negative-R2 n12 crystal to n15 scanned; best Rphi there .770931; no target.

## Validated singles/additivity (`01_products.json`)

- n6 Rphi-min orbit1 basis `[[0,0,0,1,2,3],[3,1,2,0,0,1]]`: D11,
  **R2=.17195478994956348, Rphi=.2968474043464955**, RJ/Rfull saved.
- n9 best-Rphi rows: D41, R2=.2614514876514804, **Rphi=.42968279113892316**.
- n12 negative-R2 crystal (Phase46): D171, R2=−.0916543248881494,
  Rphi=.6311841667657796.
- **n15 product n6min⊗n9phi:** D451, **R2=.43340627760105077,
  Rphi=.7265301954854206**; equals additive
  .17195478995+.26145148765=.43340627760 and
  .29684740434+.42968279114=.72653019549.
- **n18 products:**
  * n6min³: D1331, R2=.5158643698487166, Rphi=.8905422130394967
    (=3×.2968474043464 sum).
  * **n9phi²: D1681, R2=.5229029753030008, Rphi=.8593655822778619**
    (=2×.4296827911389 sum; lower than earlier n9bestR2² n18 Rphi1.03286).
  * negative n12⊗n6min: D1881, R2=.08030046506145094,
    Rphi=.928031571112292 (=.63118416677+.29684740435).

## Order searches

Single-swap greedy coordinate-order scan:
- n15 product D451: 105 evals,0.3s; best Rphi unchanged .7265301954854206
  (R2 .43340627760105).
- n18 n9phi² D1681: 153 evals,1.74s; best Rphi unchanged
  .8593655822778619 (R2 .52290297530300).
Interleaving across direct-product blocks preserves conditional factorization;
no order lower found.  Base identity perms optimal in scan.

## Negative-R2 n12 → n15 rank-1 shears: ALL2401 s scanned

K15 rows `(K12neg_i|φ_i)i1..4` + `(0_12|L)`, s_i=φ_i·v, s∈F7^4; all2401 s
(9.5s), D523–? (base s0 D? R2=−.0104031137995,Rphi=.7836748297185):
- **Best Rphi=.7709314767377458 at s=[5,2,0,3]**, D609, R2=.12950665812836526,
  R_J=.007169092948081435, R_full=−.3607250401643731.
- **Best R2 (most negative) =−.014817757157220779 at s=[0,0,0,2]**, D523,
  Rphi=.841804708941229, R_J=−.08303055841054974,
  R_full=−.20702489368318222.  (Baseline s=0 R2 −.010403; n15 also has R2<0
  due negative n12 factor, but Rphi positive.)
- Top-10 Rphi rows in JSON; no Rphi below .4296828/.573899 and no Rphi≤0.

## Witnesses (`02_witnesses.json`)

Full rows verified rank/hitting all nonzero/0 bad:
- n15 product n6min⊗n9phi: 5×15,rank5,hitting16806/0bad, D451, values above.
- n18 n9phi²: 6×18,rank6,hitting117648/0bad, D1681, values above.
- n15 negative-n12 best-Rphi shear s[5,2,0,3]: 5×15,rank5,hitting16806/0bad,
  D609, values.
- n15 negative-n12 best-R2 shear s[0,0,0,2]: 5×15,rank5,hitting16806/0bad,
  D523, values negative R2.

## Coverage gaps/caveats
- No n15→n18 shear scan; no n18 local entry mutations (only order single swaps on
  n9phi²); no other n15/n18 crystal inventory/GL/local moves; no mixtures.
- Negative n12→n15 scan exhaustive over2401 s, but only that K12 basis.
- **No Rphi below n9 min .429682791149, no Rphi<.573899143626, no Rphi≤0.**
  Best n18 Rphi .8593656 is a valid product lower than prior n18 direct entries
  but still far above target; best n15 Rphi .726530.  No global minimum/counterexample
  claim for Rphi; all numeric double; no exact certificate; no finite-only Theta(C7)
  claim; no all-n proof.

## Files
- `scripts/01_products_negative_shear.py`, `02_witnesses.py`
- `outputs/01_products.json`, `02_witnesses.json`, `03_summary.json`, `run.log`,
  `witnesses.log`
