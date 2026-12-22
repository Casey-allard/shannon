# Pod S — POD_REPORT Phase 79

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase79 |
| Phase | 79 — independently verify additive lifts n27,n33,n36,n39,n42; check n45,n48; compare current records/additive minima |
| Write scope | `runs/phase79/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-79 complete; **w5 semi-audit pass:true,audit_complete:true** |

## Headline: all seven additive lifts verify as new additive minima/records; all Rphi positive/no Rphi≤0
| n | decomposition | rank | D | Z | Rphi (worker) | R2 | RJ | Rfull | Ea | target | Cfull | old min | improvement |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **27** | n21(D7721)⊕n6(K6min) |9|84931|14.101930717569086|**1.2437452145094783**|.7755337971460774|.5620598867441311|−.42000420806011984|9.265642064456992|5.456190130131173|.006498486846214761|1.2465732363406032|−.002828021831125|
| **33** | n21⊕n12(D153) |11|1181313|25.390649823685003|**1.5059860904577516**|.9376453741756547|.6679634347425316|−.6125799994288692|11.524287390302002|6.786221902199703|.002083633774017888|1.5076336597110167|−.001647569253265|
| **36** | n21⊕n15(final D563) |12|4346923|34.069945241804845|**1.6343827662109316**|1.0286144552604606|.7241327088667449|−.7431502941964157|12.723891873187194|7.492624123874869|.0011714958650082296|1.6402974073200598|−.005914641109128|
| **39** | n21⊕n18(new D2069) |13|15974749|45.716087490474315|**1.7670465138314233**|1.1245873637020702|.7877190933635214|−.8343098663736099|13.85509393104563|8.15874671530836|.0006592308054220342|1.7808284354017636|−.013781921570340|
| **42** | n21² |14|59613841|61.34323494222287|**1.8937956203362383**|1.2071580143933858|.8323377345837653|−.9363506382773323|14.990501013702227|8.827345488601793|.0003740972190578217|1.9213594634834674|−.027563843147188|
| **45** | n24(current D23163)⊕n21 (=n21²⊕line) |15|178841523|82.31221610906297|**2.0462862832898883**|1.2884092254820383|.9135889456724173|−.8550994271886798|15.754748976813428|9.277382535607511|.0002199119963086499|2.0624548681529604 (B15³)|−.016168584863072|
| **48** | n21⊕n27(=n21²⊕n6) |16|655752251|110.44903202719118|**2.1906430246775965**|1.3791128043429493|.9782287540338295|−.8881795271987856|16.760892571308105|9.86986287443207|.00012569108757441385|2.1951186157620035 (N18+B15²)|−.004475591084947|

**All Rphi positive; far above n9 `.429682791149`; no Rphi≤0; no finite-only Θ; corridor unchanged.** w4 additive DP matches: n27 1.2437452145095,n33 1.5059860904577587,n36 1.6343827662191321,n39 1.767046513828174,n42 1.8937956203362845,n45 2.046286283289935,n48 2.1906430246776423. w5 expected values match worker values within ~5e−11 rounding (n27 1.2437452145146362,n33 1.505986090457756,n36 1.6343827662191264,n39 1.7670465138281695,n42 1.8937956203362791,n45 2.0462862832899296,n48 2.1906430246827755). All are additive/rounding differences, no lower candidate.

## Factors verified (w1,w2,w4,w5; all full hitting bad0)
n21 current D7721 rank7 Rphi `.9468978101681191`,R2 `.6035790071966929`,RJ `.4161688672918826`,Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,hitting823542bad0,pivots[0,1,2,3,4,7,11]. audited n6 K6min [[0,0,0,1,2,3],[3,1,2,0,0,1]] rank2,D11,hitting48bad0,Rphi.2968474043413578,R2.17195478994956304,RJ.14589101945006377,Rfull.04817111107854677,Ea1.7703915576058786,target1.0425173858302763,Cfull.33598508935985066. current n12 D153 rank4 hitting2400bad0,Rphi.5590882802896164,R2.3340663669789663,RJ.25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937. n15final D563 rank5 hitting16806bad0,Rphi.6874849560509868,R2.425035448063415,RJ.30796384157477,Rfull−.27497497505775,Ea5.228641366336081,target3.078951379573974,Cfull.0605687373390242. n18new D2069 rank6 hitting117648bad0,Rphi.8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028. n24 current=n21⊕line D23163 rank8 hitting5764800bad0,Rphi1.0993884731218095 (w3 .7713;w5 .7901),R2.6848302182853825,RJ.49742007837927815,Rfull−.38692410805001476,Ea8.259498469962315,target4.863709791306615,Cfull.011369900944571841. Full rows/EC in worker outputs (w1,w2,w4).

## Method/full kernel checks
Product K blocks contiguous: first factor K rows padded zeros after block+next rows padded before/after; identity order. rank=sum ranks; D=product D; Z=product Z; Rphi/R2/RJ/Rfull/Ea/target additive;Cfull product;EC concat. **Hitting direct-sum theorem:** any nonzero coefficient tuple has a nonzero factor block; factor hitting bad0 ⇒ product nonzero hitting bad0 (all-zero tuple only bad). Factor full hitting checked direct. D/Z exact products direct. n27 direct p36 stats executed8.62s validates additivity (Rphi diff−1.47e−14,R2−1.74e−13,RJ4.16e−12,Rfull/Ea/target/Cfull exact). n33 D/Z direct Cartesian exact; direct stats omitted (39M Python entries) but additive metrics from direct factors. n42/n45/n48 D59.6M/178.8M/655.8M too large to enumerate D arrays; verified by explicit product theorem and direct factor checks (n24,n27 direct D products+additivity~1e−15). w3 n42/n45/n48 b* margins positive:1.789562813187807,1.9420479394876722,2.086128330705108; pivots/free degrees in w3; natural partitions MI0. n27 direct D Cartesian=expected84931,Z14.101930717569086; n33 D direct Cartesian=expected1,181,313,Z25.390649823685003. **No full huge lifted-K brute enumeration; no all-n proof; no finite-only Θ.** Semi-audit only.

## Audit/open
w5 final **pass:true,audit_complete:true**: all seven worker Rphi match expected within~5e−11 rounding;D products exact;hitting direct-sum factor theorem;factor full checks direct;w1/w2/w3/w4 docs/outputs present;all positive/no Rphi≤0; no full huge enumeration. **Open:** new additive minima/records n27..n48 as table; all above n9; no Rphi≤0; n33 direct p36 stats omitted; n42/n45/n48 rely product theorem/factor direct checks; no exchange/non-additive search in this constructive Phase79; global min not proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

Files: PHASE79_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n27_n33/, w2_n36_n39/,
w3_n42_n45_n48/, w4_factor_audit_lattice/, w5_phase79_audit/.
