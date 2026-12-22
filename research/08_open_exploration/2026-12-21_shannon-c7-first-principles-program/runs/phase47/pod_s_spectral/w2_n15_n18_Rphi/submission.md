# Phase 47 submission — R_phi products/orders + negative-R2 n12→n15 shear scan; no Rphi target

**Worker:** c7-s-w2 (task-210, tree-6be26c8968d658d3).

## Validated/additive products
n6 Rphi-min D11 R2=.1719547899495635,Rphi=.2968474043464955; n9 bestRphi D41
R2=.2614514876514804,Rphi=.42968279113892316; n12 negative-R2 D171
R2=−.0916543248881494,Rphi=.6311841667657796.
- n15 n6min⊗n9phi: D451, **R2=.43340627760105077,Rphi=.7265301954854206**
  (additive sums match).
- n18 n6min³: D1331,R2=.5158643698487166,Rphi=.8905422130394967.
- **n18 n9phi²: D1681,R2=.5229029753030008,Rphi=.8593655822778619** (new lower
  n18 Rphi than prior n9bestR2² 1.03286, still >target).
- n18 negative n12⊗n6min: D1881,R2=.080300465061451,Rphi=.928031571112292.

## Order searches
n15 product D451 105 swaps: best Rphi .726530195485 unchanged.
n18 n9phi² D1681 153 swaps: best Rphi .859365582278 unchanged.
Interleaving factorized product blocks cannot lower; no improvement found.

## Negative-R2 n12→n15 shears: ALL2401 s scanned (9.5s)
- **Best Rphi=.7709314767377458 at s=[5,2,0,3]**,D609,R2=.12950665812836526,
  RJ=.007169092948081435,Rfull−.3607250401643731.
- **Best R2=−.014817757157220779 at s=[0,0,0,2]**,D523,Rphi=.841804708941229,
  RJ−.08303055841054974,Rfull−.20702489368318222 (baseline s0 R2−.010403).
- No Rphi below .4296828/.573899; no Rphi≤0.

## Witnesses
`02_witnesses.json` full rows: n15 product (rank5,hitting16806/0bad,D451), n18
n9phi² (rank6,hitting117648/0bad,D1681), n15 negative-n12 bestRphi/bestR2 shears
(rank5,hitting16806/0bad,D609/523), all values above.

## Coverage/caveats
No n15→n18 shear scan; no n18 entry mutations beyond order swaps on n9phi²; no
broader inventory/mixtures. Negative n12→n15 scan exhaustive over2401 s for that
K12 only. **No R_phi below n9 .429682791149 or ≤0; no Rphi<.573899.** Best n18
Rphi .859366 (product n9phi²) far above target; best n15 .726530. No global
claim; all numeric double; no exact certificate; no finite-only Theta(C7) claim;
no all-n proof.

## Files
- `scripts/01_products_negative_shear.py`, `02_witnesses.py`
- `outputs/01_products.json`, `02_witnesses.json`, `03_summary.json`, logs
