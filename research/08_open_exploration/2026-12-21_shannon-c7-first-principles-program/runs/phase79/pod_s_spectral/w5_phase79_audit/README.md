# w5_phase79_audit — Phase 79 additive lifts audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-297** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase79/pod_s_spectral/w5_phase79_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Verified factor baselines and expected additive lifts computed; no Phase79 product witnesses/full K rows present at audit time (only w1 scripts).

## Verified factors (from prior full-kernel w5 audits)
- n21 current D7721: D7721,rank7,Rφ=.9468978101681396,R2=.6035790071966858,RJ=.4161688672903434,Rfull=−.4681753191386657,Ea7.495250506851113,target4.413672744300896,Cfull.01934159298139173.
- n6min: D11,rank2,Rφ=.2968474043464966,R2=.17195478994956304; n12 D153 .5590882802896164; n15 D563 .6874849560509868; n18 D2069 .8201487036600299; n24=n21⊕line D23163,rank8,Rφ1.0993884731217901. Full factor values in JSON.

## Expected additive lifts (computed from verified factors; not yet witness-verified)
- n27=n21⊕n6: **Rφ≈1.2437452145146362**,D84931,rank9; improves old1.2465732363406032 by .002828021825967.
- n33=n21⊕n12: **Rφ≈1.505986090457756**,D1,181,313,rank11; improves old min1.5076336597110167 by .001647569253261.
- n36=n21⊕n15: **Rφ≈1.6343827662191264**,D4,346,923,rank12; improves old1.6402974073200598 by .005914641100933.
- n39=n21⊕n18: **Rφ≈1.7670465138281695**,D15,974,749,rank13; improves old1.7808284354017636 by .013781921573594.
- n42=n21²: **Rφ≈1.8937956203362791**,D59,613,841,rank14; improves old1.9213594634834674 by .027563843147188.
- n45=n24⊕n21: **Rφ≈2.0462862832899296**,D178,841,523,rank15.
- n48=n21⊕n27: **Rφ≈2.1906430246827755**,D655,752,251,rank16.
All Rφ positive; no Rφ≤0 expected.

## Pending
No Phase79 w1/w2/w4 product witnesses/full K rows/rank/hitting/D/additivity/EC concat or w3 outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT — all Phase79 outputs present
Worker additive lifts match w5 expected within~5e−11 rounding (all additive, no genuine lower candidate):
- **n27** rank9,D84931,Z14.101930717569086;Rφ=1.2437452145094783,R2=.7755337971460774,RJ=.5620598867441311,Rfull−.42000420806011984,Ea9.265642064456992,target5.456190130131173,Cfull.006498486846214761; improves old1.2465732363406032 by .002828021831125.
- **n33** rank11,D1181313,Z25.390649823685003;Rφ=1.5059860904577516,R2=.9376453741756547,RJ=.6679634347425316,Rfull−.6125799994288692,Ea11.524287390302002,target6.786221902199703,Cfull.002083633774017888; improves old1.5076336597110167 by .001647569253265.
- **n36** rank12,D4346923,Z34.069945241804845;Rφ=1.6343827662109316,R2=1.0286144552604606,RJ=.7241327088667449,Rfull−.7431502941964157,Ea12.723891873187194,target7.492624123874869,Cfull.0011714958650082296; improves old1.6402974073200598 by .005914641109.
- **n39** rank13,D15974749,Z45.716087490474315;Rφ=1.7670465138314233,R2=1.1245873637020702,RJ=.7877190933635214,Rfull−.8343098663736099,Ea13.85509393104563,target8.15874671530836,Cfull.0006592308054220342; improves old1.7808284354017636 by .013781921570.
- **n42** rank14,D59613841,Z61.34323494222;Rφ=1.8937956203362383,R2=1.2071580143933858,RJ=.8323377345837653,Rfull−.9363506382773323,Ea14.990501013702227,target8.827345488601793,Cfull.0003740972190578217; improves old1.9213594634834674 by .027563843147.
- **n45** rank15,D178841523;Rφ=2.0462862832898883,R2=1.2884092254820383,RJ=.9135889456724173,Rfull−.8550994271886798,Ea15.754748976813428,target9.277382535607511,Cfull.0002199119963086499; improves prior min2.0624548681529604 by .016168584863.
- **n48** rank16,D655752251;Rφ=2.1906430246775965,R2=1.3791128043429493,RJ=.9782287540338295,Rfull−.8881795271987856,Ea16.760892571308105,target9.86986287443207,Cfull.00012569108757441385; improves prior min2.1951186157620035 by .004475591084.
All Rφ positive,no Rφ≤0; D products exact; hitting by direct-sum theorem factors bad0; n33 direct stats omitted but D/Z exact/factor additivity. w1/w2/w3/w4 docs/outputs present; semi-audit; no finite-only Θ claim.

## w1 docs complete — final confirmation
w1 README/submission/scripts/outputs/summary now present; factor verification n21 D7721 full hitting823542 bad0 both MITM, n6 D11 hitting48 bad0, n12 D153 hitting2400 bad0; full K rows/EC in JSON. n27 direct p36 stats vs additive diffs Rφ−1.47e−14,R2−1.74e−13,RJ4.16e−12; n33 D/Z direct Cartesian exact, metrics additive from direct factor stats (direct n33 omitted). All seven lifts remain positive Rφ/no Rφ≤0; final pass true; no finite-only Θ claim.
