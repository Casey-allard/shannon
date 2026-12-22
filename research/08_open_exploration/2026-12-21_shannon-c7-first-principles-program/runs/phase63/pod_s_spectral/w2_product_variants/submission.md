# Phase 63 submission — products/orders/shears/twists from n12new D153: new n15/n18/n21 additive records

**Worker:** c7-s-w2 (task-249, tree-6be26c8968d658d3).

## New verified products
| product | D | Rphi | R2 | rank/hitting |
|---|---:|---:|---:|---|
|n15=n12new⊕L3|459|**.7115789432392696**|.4153175780676253|rank5,hitting16806/0bad|
|n18=n12new⊕K6min|1683|**.8559356846330468**|.506021156928564|rank6,hitting117648/0bad|
|n21=n12new⊕n9bestRphi|6273|**.9887710714255613**|.595517854630744|rank7,hitting823542/0bad|

n15 RJ .3330457785413011,Rfull−.0631534692015503,Ea4.793284846562089;
n18 RJ .39768558690271094,Rfull−.09623356921165671,Ea5.799428441056768;
n15 old .7217439711627707 (Δ−.0101650), n18 old .8593655822778619
(Δ−.0034299), n21 old additive .9989360993582488 (Δ−.0101650).
Full rows/rank/hitting/EC/values in `02_witnesses_verified.json`.

## Factors/orders
K6min best vs K6star .8872829,K6best .8865103,two_lines .8640696; n9bestRphi best
vs n9bestR2 1.0755199; line alt/sign same. Interleavings invariant~1e−15.
n15 all105 single swaps: Rphi identity best; best R2 .21567466154581 at
[0,1,9,3,4,5,6,7,8,2,10,11,12,13,14] (Rphi .7773699). n18 all153 swaps:
Rphi identity best; bestR2 .30637824040675 at same12-block swap (Rphi .9217267).
n21 sample80 swaps: best identity.

## Shears/twists
**n15 all2401 shears (12.1s): best Rphi stays split s=0 .7115789432392696**;
bestR2 .35210001510824895 at s=[0,3,2,3],D569,Rphi .8001088616806262.
**n18 twists80 (Φ∈F7^{4×6}): best Rphi stays direct Φ=0 .8559356846330468**;
no lower. No Rphi<.559088 or≤0. Script total18.5s.

## Coverage/caveats
No n21 twists/full order search (only80 sample swaps); no n15→n18 shear; no local
entry edits of products; no global-min/counterexample claim; all numeric double;
no exact rational certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_products_twists.py`
- `outputs/01_products.json`, `02_witnesses_verified.json`, `03_summary.json`,
  `run.log`
