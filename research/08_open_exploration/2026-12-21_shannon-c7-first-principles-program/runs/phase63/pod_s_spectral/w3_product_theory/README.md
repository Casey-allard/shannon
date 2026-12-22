# Pod S / W3 Phase 63 — n12new D153 (.559088) tensor-product records n15/n18/n21: additivity, order invariance, per-symbol gains, guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-249, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase63/pod_s_spectral/w3_product_theory/` only |
| status | phase-63 complete; n15 .711578943243/D459,n18 .855935684636/D1683,n21 .988771071439/D6273 additive reproduced; per-symbol all below n9; tensor product order-invariant; no product can lower factor sum; no Rphi≤0; no all-n proof |

## 0. Factor/product additivity

n12new D153v2: Rphi=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull=−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937,D153; gap Rphi−R2=.2250219133106497.

Factors: H3/L3 Rphi=.1524906629536501,R2=.08125121108865319,Rfull=.08125121108865319,D3; n6 Rphi-min Rphi=.296847404346,R2=.17195478995,D11; n9bestRphi Rphi=.429682791149129,R2=.261451487647? (given .261451487651),D41,Rfull≈−.047144442521.

For p=pA⊗pB, conditional distributions factor and are independent of the other block's prefix:
\[
R_\phi(p_A⊗p_B)=R_\phi(p_A)+R_\phi(p_B),\quad R_2\text{ additive},\quad
R_J,R_{full}\text{ additive},\quad target,E[a]\text{ additive},\quad C_{full}\text{ multiplicative},\quad gap\ R_\phi-R_2\text{ additive}.
\]
**Order sensitivity of product:** any coordinate order/interleaving gives the same multiset of per-level conditional laws (each coordinate's conditional law equals its factor conditional), so Rphi,R2,RJ,Rfull are **invariant under arbitrary product coordinate order** (unlike non-product planes where order is a real variable). **No tensor product can lower the additive sum**: equality always holds; only non-product shears/twists/couplings can go below sum (e.g. D153 non-product vs n6min²).

## 1. Additive products

| product | n | D | Rphi | R2 | gap | Rfull | per-symbol Rphi |
|---|---:|---:|---:|---:|---:|---:|---:|
| **new⊕H3** |15|**459**|**.7115789432432665**|.415317578068|.296261365176|−.063153469202|**.047438596216**|
| **new⊕n6min** |18|**1683**|**.8559356846356164**|.506021156929|.349914527707|—|**.047551982480**|
| **new⊕n9bestRphi** |21|**6273**|**.9887710714387454**|.595517854627|.393253216812|−.191549122811|**.047084336735**|

Matches predicted .711578943244/.855935684636/.988771071439.

Per-symbol comparison: n9 .429682791149/9=**.047742532350**; n12new .559088280290/12=**.046590690024** (best); n15 product .047438596; n18 product .047551982; n21 product .047084337. **All three new additive products beat n9 per-symbol**; n21 new⊕n9 is best extended per-symbol (n9 factor per-symbol .0477425 < H3 .0508302 < n6 .0494746). Factor per-symbol ordering: n12 .0465907 < n9 .0477425 < n6 .0494746 < H3 .0508302; mixing higher-per-symbol factors raises per-symbol relative to n12 but n21 uses the lowest extra factor n9, so n21 per-symbol < n15/n18.

## 2. Improvements vs old records

* n15 new .711578943243 vs old D141⊗H3 .721743971163: **−.010165027919 (1.408%)**.
* n18 new .855935684636 vs old n9phi² .859365582278: **−.003429897642 (0.399%)**; vs old D141⊗K6min .866100712543: −.010165027908.
* n21 new .988771071439 vs old D141⊗n9bestRphi .998936099358: **−.010165027920 (1.017%)**; vs old n9phi²⊕H3 1.011856245232: −.023085173793 (2.281%).

New n12 factor improvement propagates additively to all these lengths; n21 additive .988771 improves n21 previous best (both old candidates).

## 3. Equality / gaps / b* relaxed margins

* Rphi≥R2 rigorous; gaps: new n12 .225021913; H3 .071239451865; n6 .124892614396; n9 .168231303501. Product gaps additive: n15 .296261365176,n18 .349914527707,n21 .393253216812; all strict. Equality Rphi=R2 iff every conditional law uniform on support C_i∈{1/m} a.s.; none of these factors/crystals achieves it.
* Phase54 b*(C) linear lower-bound margin is additive under products (n,ΣElnC,ΣEC,ΣEC²,target additive). Margins: new n12 **.458254768046**; H3 .152485126292; n9bestRphi ~.4168408796; n15=new+H3 **.610739894337**; n21=new+n9 **.875095647646**; all positive. No universal/all-n proof.
* Product order invariance proven above; non-product order search remains relevant. Rphi≤0 would require some factor/coupled crystal ≤0; all factors/crystals positive; new min .559088>0; no Rphi≤0 candidate.

## 4. Guidance for further additive/local improvements

1. **Best lever is improving the n12new factor**: tensor product gain = k×Rphi improvement for k copies; D153v2 already per-symbol .0465907 best. Continue mutation/anneal from D153v2/K6r² lineage (Phase62): single-entry/column-swap hitting-rejection; target near-deterministic levels6/8 or make exact1; RREF canonicalization; seeds old D153,D141,K6r²,Kstar²,D149,D171.
2. **Better additive factors:** n6 Rphi-min .296847 (per-symbol .04947) and H3 .152491 (.05083) are weakest per-symbol; any improved n6/n9 factor lowers n15/n18/n21 products. n9bestRphi .429683 (.04774) best available extra factor; n21 new⊕n9 per-symbol .047084 is best extended.
3. **Non-product shears/twists** are the only way to go below additive sums (product exact equality). Try 12+3 shears on new n12⊗H3 (n15), direct-sum/twisted n18 new⊕n6, n21 new⊕n9; earlier shears of D141/H3 raised Rphi but non-product D153 itself beats product n6², so search coupled rank4/6/7 hitting spaces could lower .855936/.988771 further. Order optimization helps non-products, not products.
4. Tensor powers: new⊗new (n24) Rphi2×.559088=1.118176561,D153², per-symbol same .046590690; new^k gives additive records; products of new with n6/n9/H3 cover n15/n18/n21/n24/n27/n30 etc. No product can beat sum; need new factors/coupling.
5. **Can n12 beat n9 absolute .429682791149?** Need −.12940548914 (23.15%) from .559088; per-symbol <.035806899 vs .046590690; no theorem forbids, but no evidence; products absolute Rphi larger than n9 (longer n), per-symbol partly lower. Rphi≤0 also open; no all-n proof.

## 5. Files

* `scripts/01_product_theory.py` → `outputs/01_product_theory.json` — additive products n15/n18/n21, per-symbol, improvements, gaps, b* additive margins, additivity/order/equality facts.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Computed/proved:** tensor additivity Rphi/R2/RJ/Rfull/target/Ea/gap/b* margin; product order invariance under arbitrary interleaving; n15 new .711578943243/D459,n18 new .855935684636/D1683,n21 new .988771071439/D6273; improvements vs old records; per-symbol all < n9; n21 best extended per-symbol. **Limits:** numeric factor values; products cannot lower sum; non-product shears/twists untested for these new records; n12 below n9 needs23.15% cut; no universal lower bound/ Rphi≤0/all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
