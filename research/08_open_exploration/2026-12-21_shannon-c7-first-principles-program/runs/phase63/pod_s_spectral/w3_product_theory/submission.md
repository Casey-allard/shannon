# W3 Phase-63 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-249, tree-6be26c8968d658d3). **Scope:** only `runs/phase63/pod_s_spectral/w3_product_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Additivity/order-invariance proof

For p=pA⊗pB conditionals factor and are independent of other block's prefix. Thus Rphi, R2, RJ, Rfull, target, E[a] additive; Cfull multiplicative; gap Rphi−R2 additive. Any coordinate order/interleaving gives the union of factor conditional laws ⇒ Rphi,R2,RJ,Rfull **order-invariant for products** (not for nonproducts). Tensor product cannot lower additive sum: equality always; only non-product shears/twists/couplings may beat sum.

## 2. Additive products (n12new D153v2 .5590882802896164,D153)

| product | n | D | Rphi | R2 | gap | Rfull | per-symbol |
|---|---:|---:|---:|---:|---:|---:|---:|
| new⊕H3 |15|459|**.7115789432432665**|.415317578068|.296261365176|−.063153469202|**.047438596216**|
| new⊕n6min |18|1683|**.8559356846356164**|.506021156929|.349914527707|—|**.047551982480**|
| new⊕n9bestRphi |21|6273|**.9887710714387454**|.595517854627|.393253216812|−.191549122811|**.047084336735**|

Match predicted .711578943244/.855935684636/.988771071439.
Per-symbol: n9 .047742532350; n12new **.046590690024** best; n15 .047438596; n18 .047551982; n21 .047084337. **All new products beat n9 per-symbol**; n21 best extended (extra factor per-symbol n9 .0477425 < n6 .0494746 < H3 .0508302; factor order n12<n9<n6<H3). n21 per-symbol best additive extended.

## 3. Improvements vs old

- n15 new .711578943243 vs old .721743971163: **−.010165027919 (1.408%)**.
- n18 new .855935684636 vs old n9phi² .859365582278: **−.003429897642 (0.399%)**; vs old D141K6min .866100712543: −.010165027908.
- n21 new .988771071439 vs old D141×n9bestRphi .998936099358: **−.010165027920 (1.017%)**; vs old n9phi²+H3 1.011856245232: −.023085173793 (2.281%).

New n12 improvement propagates additively to all these lengths; n21 improves both previous n21 candidates.

## 4. Equality/gaps/b* margins

Rphi≥R2; gaps new n12 .225021913; H3 .071239451865; n6 .124892614396; n9 .168231303501; products gap additive n15 .296261365176,n18 .349914527707,n21 .393253216812; strict. Equality Rphi=R2 iff every conditional law uniform on support C=1/m a.s. Phase54 b* linear margin additive under products: new n12 .458254768046; H3 .152485126292; n9 ~.4168408796; n15 new+H3 .610739894337; n21 new+n9 .875095647646; positive. No universal/all-n proof. Rphi≤0 no candidate; all positive.

## 5. Guidance

1. Best lever: improve **n12new factor**; product gains=k×factor gain. Continue D153v2/K6r² lineage mutation/anneal (single-entry/column-swap hitting-rejection; near-det levels6/8 or exact1; RREF; seeds old D153,D141,K6r²,Kstar²,D149,D171).
2. Better additive factors: n6 .296847 (per-symbol .04947), H3 .152491 (.05083) weakest; n9 .429683 (.04774) best extra; n21 new⊕n9 best extended per-symbol .047084.
3. **Non-product shears/twists only route below additive sum**: 12+3 shears new⊗H3 (n15), twisted new⊕n6 (n18), new⊕n9 (n21); order optimization matters for nonproducts, not products. D153v2 itself nonproduct beats product n6min² .593695 by .034607.
4. Tensor powers: new² n24 Rphi1.118176561,D153², per-symbol same .046590690; products cover n24/n27/n30 etc. No product beats sum; need new factors/coupling.
5. n12 below n9 .429682791149 needs −.12940548914 (23.15%) from .559088; per-symbol <.035806899 vs .046590690; no theorem; no evidence. Rphi≤0 open; no all-n proof.

## Files

- `scripts/01_product_theory.py` → `outputs/01_product_theory.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Proved/computed:** tensor additivity + product order invariance; n15 .711578943243/D459,n18 .855935684636/D1683,n21 .988771071439/D6273; improvements; per-symbol all < n9; n21 best extended per-symbol; gaps/b* additive positive. **Limits:** numeric; products cannot lower sum; non-product shears/twists untested for new records; n12 below n9 needs23.15%; no universal/Rphi≤0/all-n proof. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
