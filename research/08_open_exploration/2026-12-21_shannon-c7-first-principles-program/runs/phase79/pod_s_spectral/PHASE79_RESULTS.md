# Pod S — PHASE 79 RESULTS (timeline solve-phase79, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Status:** Phase-79
complete. **No corridor movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954;
no finite-only Θ claim.

**Task:** independently verify additive lifts n27=n21(D7721)⊕audited n6,
n33=n21⊕n12, n36=n21⊕n15, n39=n21⊕n18, n42=n21²; check n45=n24⊕n21,
n48=n21⊕n27 if n27 verifies; compare current records/additive minima. **Full
kernel checks:** factor K full hitting/rank/D/stats verified; product K constructed
explicitly block-diagonal, rank additive, D/Z exact product, hitting by direct-sum
factor theorem (every nonzero coefficient tuple has a nonzero factor component
hitting; all-zero only bad); metric/EC additivity verified including direct product
stats for n27 and factor-direct product for n24. Huge lifted K not brute-enumerated
(7^42 etc. infeasible); disclosed below.

# HEADLINE: ALL SEVEN ADDITIVE LIFTS VERIFY; ALL ARE NEW ADDITIVE MINIMA/IMPROVED
# RECORDS, with Rphi positive and no Rphi≤0. n27 1.2437452145094783 (D84931,rank9),
# n33 1.5059860904577516 (D1181313,rank11), n36 1.6343827662109316 (D4346923,rank12),
# n39 1.7670465138314233 (D15974749,rank13), n42 1.8937956203362383 (D59613841,
# rank14), n45 2.0462862832898883 (D178841523,rank15), n48 2.1906430246775965
# (D655752251,rank16). All remain far above n9 .429682791149; none Rphi≤0.

## 1. Factors independently verified (w1,w2,w4,w5)
| factor | K | rank | D | hitting bad | Rphi | R2 | RJ | Rfull | Ea | target | Cfull |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n21 current D7721 (pivots[0,1,2,3,4,7,11]) | Phase77 validation_final |7|7721|0/823542|.9468978101681191 (w4 .1422;w5 .1396;w2 .2346)|.6035790071966929|.4161688672918826|−.46817531913866617|7.4952505068511135|4.4136727443008965|.019341592981391726|
| audited n6 K6min | [[0,0,0,1,2,3],[3,1,2,0,0,1]] |2|11|0/48|.2968474043413578|.17195478994956304|.14589101945006377|.04817111107854677|1.7703915576058786|1.0425173858302763|.33598508935985066|
| current n12 | witness D153 (Phase68/78; w1 direct) |4|153|0/2400|.5590882802896164|.3340663669789663|.25179456745262874|−.1444046802902026|4.029036883450887|2.372549157898806|.10772813676838937|
| current n15final | Phase69 w5 K15_rows |5|563|0/16806|.6874849560509868|.425035448063415|.30796384157477|−.27497497505775|5.228641366336081|3.078951379573974|.0605687373390242|
| current n18new | D2069 K18 rows |6|2069|0/117648|.8201487036600299|.5210083565049737|.3715502260715797|−.3661345472349429|6.359843424194515|3.7450739710074648|.03408358381113028|
| current n24 | n21⊕line(1,2,3),D23163 K24 |8|23163|0/5764800|1.0993884731218095 (w3 direct .7713;w5 .7901)|.6848302182853825|.49742007837927815|−.38692410805001476|8.259498469962315|4.863709791306615|.011369900944571841|

n21 K21 rows used (identity order, D7721 validation_final): [[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]. w4 independently verified factors n3,n6,n9,n12,n15,n18,n21,n24 full D/hitting/stats; w1/w2 verified n21,n6,n12/n15/n18; w5 recorded factors/expected. Factor witness matrices/full rows in worker outputs.

## 2. Seven additive lifts — all verified, new additive minima/records
K blocks contiguous: first factor K rows padded zeros after their block + next factor rows zeros before/after; identity order. **D=product, rank=sum ranks, Z=product Z; Rphi/R2/RJ/Rfull/Ea/target additive; Cfull=product Cfull; EC concatenated.** All hitting bad0 by direct-sum theorem (only all-zero coefficient tuple misses), factor full hitting verified. Comparisons old additive minima from w4 DP and w3 prior_minima; improvements new−old negative.

| n | decomposition | rank | D | Z | Rphi (worker) | R2 | RJ | Rfull | Ea | target | Cfull | old additive min/record | improvement |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **27** | n21(D7721)⊕n6(K6min) |9|84931|14.101930717569086|**1.2437452145094783**|.7755337971460774|.5620598867441311|−.42000420806011984|9.265642064456992|5.456190130131173|.006498486846214761|1.2465732363406032|**−.002828021831125**|
| **33** | n21⊕n12(D153) |11|1181313|25.390649823685003|**1.5059860904577516**|.9376453741756547|.6679634347425316|−.6125799994288692|11.524287390302002|6.786221902199703|.002083633774017888|1.5076336597110167|**−.001647569253265**|
| **36** | n21⊕n15(final D563) |12|4346923|34.069945241804845|**1.6343827662109316**|1.0286144552604606|.7241327088667449|−.7431502941964157|12.723891873187194|7.492624123874869|.0011714958650082296|1.6402974073200598|**−.005914641109128**|
| **39** | n21⊕n18(new D2069) |13|15974749|45.716087490474315|**1.7670465138314233**|1.1245873637020702|.7877190933635214|−.8343098663736099|13.85509393104563|8.15874671530836|.0006592308054220342|1.7808284354017636|**−.013781921570340**|
| **42** | n21² |14|59613841|61.34323494222287|**1.8937956203362383**|1.2071580143933858|.8323377345837653|−.9363506382773323|14.990501013702227|8.827345488601793|.0003740972190578217|1.9213594634834674|**−.027563843147188**|
| **45** | n24(current D23163)⊕n21 (=n21²⊕line) |15|178841523|82.31221610906297|**2.0462862832898883**|1.2884092254820383|.9135889456724173|−.8550994271886798|15.754748976813428|9.277382535607511|.0002199119963086499|2.0624548681529604 (B15³)|**−.016168584863072**|
| **48** | n21⊕n27(=n21²⊕n6) |16|655752251|110.44903202719118|**2.1906430246775965**|1.3791128043429493|.9782287540338295|−.8881795271987856|16.760892571308105|9.86986287443207|.00012569108757441385|2.1951186157620035 (N18+B15²)|**−.004475591084947**|

w4 DP independent values match within rounding: n27 1.2437452145095,n33 1.5059860904577587,n36 1.6343827662191321,n39 1.767046513828174,n42 1.8937956203362845,n45 2.046286283289935,n48 2.1906430246776423. w5 expected match within ~5e−11: n27 1.2437452145146362,n33 1.505986090457756,n36 1.6343827662191264,n39 1.7670465138281695,n42 1.8937956203362791,n45 2.0462862832899296,n48 2.1906430246827755. All positive; no Rphi≤0.

## 3. Verification details / caveats
- **w1 n27,n33:** n27 D direct Cartesian=expected=84931, Z14.101930717569086 (expected .569084); direct p36 stats performed8.62s; additive diffs Rphi−1.47e−14,R2−1.74e−13,RJ4.16e−12,Rfull/Ea/target/Cfull exact; hitting theorem total7^9, nonzero40,353,606 all hit bad0; previous n27 1.2465732363406032 improvement .002828021831125. n33 D direct Cartesian=expected=1,181,313,Z25.390649823685003; total7^11, nonzero1,977,326,742 hit bad0; metrics additive from direct factor stats (direct n33 p36 stats not performed; 39M Python entries infeasible window); diff vs expected negligible; previous additive n33 min1.5076336597110167 improvement.001647569253265. Full K27/K33 rows/EC in w1 outputs/01_n27_n33_build.json.
- **w2 n36,n39:** own full MITM/hitting factors n21(D7721),n15(D563),n18(D2069) bad0; n36 rank12,D4,346,923,Z34.069945241804845; n39 rank13,D15,974,749,Z45.716087490474315; metrics additive; hitting theorem all7^12−1/all7^13−1 nonzero bad0; script0.6s; full K36/K39 rows/EC in w2 outputs/01_lifts.json. w2 factor Rphi rounding vs assignment ~1–8e−12; additive values reflect witness factors (e.g n36 R2 1.0286144552604606 vs w4 DP1.0286144552600995 diff3.6e−13).
- **w3 n42,n45,n48:** n42 rank14,D59,613,841,Z61.34322, gap.6866376059428525,per.04509037191276758; n45 rank15,D178,841,523,Z82.31222,gap.75787705780785,per.045473028517553075; n48 rank16,D655,752,251,Z110.44903,gap.8115302203346473,per.04563839634744993; prior minima without new M: n42 1.9213594634836113,n45 2.0624548681529604(B15³),n48 2.1951186157620035(N18+B15²); new values improve all; n45=n21²⊕line via n24=current M⊕line; n48=n21⊕n21⊕n6 associative. Full products/EC in w3 outputs/01_products79.json.
- **w4 factor/lattice audit:** independently reconstructed/verified factors n3 line D3,r1; n6min D11,r2; n9C1 D41,r3; n12current D153,r4; n15final D563,r5; n18new D2069,r6; n21current D7721,r7; n24current D23163,r8; all hitting bad0, stats direct full MITM; n24 additivity matches n21+line ~1e−14; DP additive minima matches new lifts; wall7.57s; docs complete.
- **w5 semi-audit final pass:true,audit_complete:true:** all seven worker Rphi values match expected within ~5e−11 rounding; D products exact; hitting by direct-sum factor theorem; no full huge lifted-K enumeration (7^27..7^48 infeasible); factor full checks direct; w1/w2/w3/w4 docs/outputs present; no genuine lower-than-expected candidate from rounding (all worker values positive and additive within rounding). w5 expected values from factors; no Rphi≤0.

## 4. Comparison and interpretation
All seven lifts are additive minima substantially above n9 `.429682791149`; none is Rphi≤0. n21 factor per-symbol `.045090372865` is best known; new additive minima per-symbol range .04509–.04607. New n27,n33,n36,n39,n42,n45,n48 improve prior additive records/minima by .00165–.02756; **n27 verifies and becomes basis for n48=n21⊕n27=n21²⊕n6**. n24 current D23163 verified; n45=n24⊕n21 equals n21²⊕line; Rphi=2*n21+line. n48=2*n21+n6. **No finite-only Θ claim; no all-n proof; no Rphi≤0; corridor unchanged.** Full kernel proof is structural/additive: explicit product K rank additive, D/Z exact products, factor hitting full, direct-sum hitting theorem. Huge lifted K D arrays not enumerated; direct product stats executed n27 and n24/factors; other huge lifts rely on additivity theorem validated by n27 direct stats (and w3/w4 independent additive calculations).

## 5. Files
`PHASE79_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n27_n33/`, `w2_n36_n39/`,
`w3_n42_n45_n48/`, `w4_factor_audit_lattice/`, `w5_phase79_audit/`.
