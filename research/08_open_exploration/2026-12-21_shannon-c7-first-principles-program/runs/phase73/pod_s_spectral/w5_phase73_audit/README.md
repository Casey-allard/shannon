# w5_phase73_audit — Phase 73 n21 D7317 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-276** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase73/pod_s_spectral/w5_phase73_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n21 D7317 baseline independently full-kernel verified; no Phase73 worker outputs at audit time.

## CURRENT n21 D7317 baseline — w5 independently full-kernel verified
K21 RREF rows in `phase73_baselines.json`; pivots[0,1,2,3,4,8,12].
- **w5 full-kernel MITM split10/11:** **rank7; all823542 nonzero hitting bad0; D7317, Z7.8321922181610715**; **Rφ=.969450504132582 (lead .9694505041325705), R2=.6109684990837616 (lead .6109684990837678), RJ=.4487924565637531, Rfull=−.41908259929045055**, Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934. Matches lead~1e−13. EC in verification JSON.

Targets: genuine n21 Rφ<.9694505041325705 or ≤0; distinguish rounding noise; old n21 .9726393666136804, n24 1.1169961080013877. Use **full-kernel MITM/brute always** (Phase72 lesson).

## Pending
No Phase73 w1/w2/w4 n21 D7317 deep/order/edit candidate outputs or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT — NEW n21 ordered swap[4,5] record independently verified
- Perm [0,1,2,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20] on baseline K21 (K[:,perm]); ordered K rows in verification JSON. w1 reports identity_local_optimum false.
- **w5 full-kernel MITM:** **rank7, D7317, Z7.8321922181610715**; column perm preserves all823542 nonzero hitting bad0 by baseline full enumeration. **Rφ=.9689125033620156 (w1 .3622359, w2 .3626755; diff~1e−12 rounding), R2=.6110452716245955, RJ=.4487823898011385, Rfull=−.41908259929045055**, Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934.
- **Beats baseline .9694505041325705 by .000538000770555 — genuine new ordered n21 record.** Still positive and still > n9 Rφ .429682791149129; **no Rφ≤0**.
- w4 partial no lower yet; w3 probe pending at update. Semi-audit caveat; no finite-only Θ claim.

## URGENT BETTER w1 best_order record independently verified
- order [0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]; K=Kbase[:,order] verified equal; ordered rows in verification JSON.
- **w5 full-kernel MITM:** rank7,D7317,Z7.8321922181610715; **Rφ=.9677050396321647 (w1 .967705039632162 diff2.7e−15),R2=.6110491316828455,RJ=.4487898937186836,Rfull=−.41908259929045055**,Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934. Column perm preserves all823542 hitting bad0.
- **Beats baseline .9694505041325705 by .001745464500406 and beats swap[4,5] .9689125033620156** — new n21 record. Still positive, still >n9 .429682791149129; no Rφ≤0. w4 partial/w3 pending; w1 docs to save. Semi-audit; no finite-only Θ claim.

## w1 best_order docs SAVED/validated — final
w1 README/submission/scripts/outputs/summary present; order swaps(4,5),(1,2),(2,3); **w1 full check K_ordered all823542 nonzero bad0**; full-kernel MITM split10+11 and independent split11+10 both D7317, **no factor slicing**; order hillclimb3 iterations/34.27s; no SA chains launched/no partial SA states. w5 independent full-kernel matches Rφ=.9677050396321647(w1 .967705039632162),D7317,Z7.8321922181610715. No Rφ≤0; still>n9 .429682791149129; no finite-only Θ claim.
