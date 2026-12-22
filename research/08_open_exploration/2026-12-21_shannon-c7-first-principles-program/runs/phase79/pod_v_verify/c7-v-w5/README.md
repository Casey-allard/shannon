# c7-v-w5 (Phase 79) — **FINITE ADDITIVE LATTICE REFRESH from CURRENT n21 D7721 `.9468978101681209–.9468978101683643`, fully independently audited.** NEW additive Rφ records: **n27 `1.243745214509489` D84931; n33 `1.5059860904577462` D1,181,313; n36 `1.6343827662191206` D4,346,923; n39 `1.7670465138281628` D15,974,749; n42 `1.8937956203362614` D59,613,841; n45 `2.0462862832899127` D178,841,523; n48best `2.1906430246776196` D655,752,251.** All beat held old minima; full rank/D/hist/convolution/additivity verified. **n24 current verified:** direct blockdiag(K21,line), rank8,piv `[0,1,2,3,4,7,11,21]`, brute all5764800 bad0, full-kernel MITM D23163, unchanged. **n48a = n24+n24 (`D=23163²=536,524,569`, Rφ`2.1987769462435764`) is valid product but WORSE than old n48 `2.1951186157620035` and worse than n48best by `.008133921566` — NOT a record.** Lead arithmetic slips corrected (n45≈`2.04628628329`, not1.8937956203367286; n48a≈`2.198776946244`, not3.7875912406734572; four n21 blocks would be n84). Workers w3/w4/w5 expected n48best=n21²+n6. Mixed tradeoffs; finite lattice not global/all-n proof; no Rφ≤0/no negative R₂/no Θ. **Entry count 9.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p79_lattice.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase79_lattice.json`,
`outputs/verify_p79_lattice_output.txt`, `outputs/prior_art_phase79.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.

## 0. Factors and n24 — independent full-kernel audit

`scripts/audit_p79_lattice.py` → `outputs/independent_phase79_lattice.json`:
all six factors use exact K from brief, full-kernel column-split MITM, direct
brute hitting and exact trie/EC:

| factor | rank/piv | hit nonzero | D | hist sum | Rφ | R₂ | R_J | Rfull |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| line L123 | 1/[0] | 6 bad0 | 3 | 3 | .1524906629536505 | .08125121108865302 | .08125121108865302 | .08125121108865302 |
| n6best | 2/[0,1] | 48 bad0 | 11 | 11 | .29684740434135803 | .17195478994956304 | .14589101945006422 | .04817111107854677 |
| n12 D153 | 4/[0,1,2,3] | 2400 bad0 | 153 | 153 | .5590882802896155 | .3340663669789654 | .2517945674526234 | −.14440468029020348 |
| n15 D563 | 5/[0,1,2,5,9] | 16806 bad0 | 563 | 563 | .6874849560509904 | .4250354480634151 | .30796384157476275 | −.2749749750577508 |
| n18 D2069 | 6/[0,1,2,3,5,9] | 117648 bad0 | 2069 | 2069 | .8201487036600326 | .5210083565049728 | .3715502260713177 | −.3661345472349433 |
| n21 D7721 | 7/[0,1,2,3,4,7,11] | 823542 bad0 | 7721 | 7721 | .9468978101681307 | .6035790071966778 | .4161688672902928 | −.4681753191386666 |

- Other factor metrics: line Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362,Z1.341830377654359; n6 Ea1.7703915576058784,target1.0425173858302763,Cfull.33598508935985066,Z1.8005087623960396; n12 Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838934,Z3.241831803464918; n15 Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Z4.349988393135242; n18 Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,Z5.836946568352741; n21 Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391733,Z7.832192218161073. Matches brief/prior records within rounding≤~1.7e−12.
- **n24 direct** = blockdiag(K21,line): rank8,piv `[0,1,2,3,4,7,11,21]`, **brute ALL5764800 nonzero hittingbad0**, full-kernel MITM **D23163**, hist sum23163, Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.01136990094457184,Rφ`1.0993884731217882`,R₂`.684830218285378`,R_J`.4974200783795286`,Rfull−`.3869241080500121`,H−L2.352277082963618. Additive n21+line same within≤1e−15 (Rφ`1.0993884731217811`). Matches current Phase77 n24 range `1.0993884731214152–.121775`, D23163; beats prior-phase n24 `1.1169961080014525` by `.01760763488`; unchanged.

## 1. New additive products — exact independent metrics

All products are blockdiag of current factor K rows, identity order.
**rank = sum ranks, n = sum n, D = product factor D, hist = exact convolution of factor histograms (sum = D), Cfull/Z multiplicative, Ea/target additive, EC concatenated; additive diffs ≤1.4e−15.** Full histograms saved in JSON. No D-slicing/transport.

| product | composition | rank/n | D | Rφ | R₂ | R_J | Rfull | Cfull |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **n27** | n21+n6best | 9/27 | 84,931 | **1.243745214509489** | .7755337971462408 | .5620598867403572 | −.42000420806011984 | .006498486846214762 |
| **n33** | n21+n12 | 11/33 | 1,181,313 | **1.5059860904577462** | .9376453741756441 | .6679634347429166 | −.6125799994288696 | .002083633774017888 |
| **n36** | n21+n15 | 12/36 | 4,346,923 | **1.6343827662191206** | 1.0286144552600938 | .7241327088650547 | −.7431502941964174 | .0011714958650082305 |
| **n39** | n21+n18 | 13/39 | 15,974,749 | **1.7670465138281628** | 1.124587363701652 | .787719093361611 | −.8343098663736095 | .0006592308054220345 |
| **n42** | n21+n21 | 14/42 | 59,613,841 | **1.8937956203362614** | 1.2071580143933556 | .8323377345805856 | −.9363506382773332 | .00037409721905782195 |
| **n45** | n21+n24 = n21²+line | 15/45 | 178,841,523 | **2.0462862832899127** | 1.2884092254820096 | .9135889456692396 | −.85509942718868 | .00021991199630865 |
| **n48best** | n21²+n6 | 16/48 | 655,752,251 | **2.1906430246776196** | 1.3791128043429186 | .9782287540306491 | −.8881795271987869 | .00012569108757441393 |
| n48a | n24+n24 | 16/48 | 536,524,569 | 2.1987769462435764 | 1.369660436570756 | .9948401567590572 | −.7738482161000242 | .00012927464748937562 |

Additional metrics new records: n27 Ea9.265642064456992,target5.456190130131173,Z14.101930717569086,H−L2.6463117183340703; n33 Ea11.524287390302002,target6.786221902199703,Z25.39064982368501,H−L3.2343809890749746; n36 Ea12.723891873187196,target7.4926241238748705,Z34.06994524180484,H−L3.528415624445427; n39 Ea13.855093931045628,target8.15874671530836,Z45.71608749047432,H−L3.8224502598158794; n42 Ea14.990501013702227,target8.827345488601793,Z61.34323494222287,H−L4.116484895186331; n45 Ea15.754748976813428,target9.27738253560751,Z82.31221610906299,H−L4.410519530556783; n48best Ea16.760892571308105,target9.86986287443207,Z110.4490320271912,H−L4.704554165927235; n48a Ea16.518996939924627,target9.727419582613226,Z110.4490320271912,H−L4.704554165927235.

- Worker agreement: n27 w1 .1.2437452145094783/w4 .1.2437452145095; n33 w1 .1.5059860904577516/w4 .1.5059860904577587; n36 w2 .1.6343827662109316/w4 .1.6343827662191321/w5 .1.6343827662191264; n39 w2 .1.7670465138314233/w3 .1.767046513828174/w5 .1.7670465138281695; n42 w3 .1.8937956203362383/w4 .1.8937956203362845; n45 w3 .2.0462862832898887/w4 .2.046286283289935; n48best w3 .2.190643024677596/w4 DP .2.1906430246776423/w5 .2.1906430246827755; all rounding≤~1.3e−11 (w5 additive expected). No rounding-only new record.

## 2. Old minima, new records, n48 composition erratum

Old reported additive minima (PodS w4 `old_minima_reported`, w3 `prior_minima without_newM`):
n27 `1.2465732363406032` (n15+n12), n33 `1.5076336597110167` (n18+n15), n36 `1.6402974073200598` (n18²), n39 `1.7808284354017636` (oldN D7633+n18), n42 `1.9213594634836113` (oldN²), n45 `2.0624548681529604` (n15³), n48 `2.1951186157620035` (n18+2×n15).

- **All new n27/n33/n36/n39/n42/n45/n48best improve Rφ by .002828021831/.001647569253/.005914641101/.013781921574/.027563843147/.016168584863/.004475591084 respectively.**
- **n48a=n24+n24 is NOT a new record:** Rφ `2.1987769462435764` is worse than old n48 `2.1951186157620035` by +.003658330482 and worse than n48best by .008133921566. It is a valid additive product with lower R₂ `1.369660` (old1.371079), higher R_J `.994840` (old .987478), Rfull less negative/worse; old n48 holds against this composition. **The best n48 additive composition is n48best=n21²+n6, D655,752,251, Rφ2.1906430246776196**, as PodS w3/w4/w5 expected tables show.
- **Arithmetic errata in lead note:** n45=n21+n24=n21+n21+line has Rφ≈2×.9468978101683643+.1524906629536503 = **2.04628628329** (our exact2.0462862832899127), not 1.8937956203367286 (which is only 2×n21/n42). n48=n24+n24 has two n21 blocks plus **two line blocks**, D23163²=536,524,569, Rφ≈**2.1987769462435764**, not 4×.9468978101683643=3.7875912406734572 (four n21 blocks would n=84, D=7721⁴, not n48/D23163²). Best n48 uses n21²+n6.

## 3. Tradeoffs vs old minima — not Pareto all

Lower/more-negative Rfull is better; lower R₂/R_J/Ea/target/Cfull generally improvement. From independent factor metrics (old compositions):
- **n27** vs n15+n12: ΔR₂ +.016432 worse, ΔR_J +.002301 worse, ΔRfull −.000625 better, ΔEa +.007964 worse, Δtarget +.004690 worse, ΔCfull −2.647e−5 better.
- **n33** vs n18+n15: ΔR₂ −.008398 better, ΔR_J −.011551 better, ΔRfull +.028530 worse, ΔEa −.064197 lower, Δtarget −.037803 lower, ΔCfull +1.923e−5 worse.
- **n36** vs n18²: ΔR₂ −.013402 better, ΔR_J −.018968 better, ΔRfull −.010881 better, ΔEa +.004205 worse, Δtarget +.002476 worse, ΔCfull +9.805e−6 worse.
- **n39** vs oldN+n18: ΔR₂ −.016260 better, ΔR_J −.020065 better, ΔRfull +.025968 worse, ΔEa −.044235 lower, Δtarget −.026049 lower, ΔCfull +5.303e−8 worse.
- **n42** vs oldN²: ΔR₂ −.032521 better, ΔR_J −.040131 better, ΔRfull +.051936 worse, ΔEa −.088471 lower, Δtarget −.052097 lower, ΔCfull +6.019e−8 worse.
- **n45** vs n15³: ΔR₂ +.013303 worse, ΔR_J −.010303 better, ΔRfull −.030175 more negative/better, ΔEa +.068825 worse, Δtarget +.040528 worse, ΔCfull −2.289e−6 better.
- **n48best** vs n18+2×n15: ΔR₂ +.008034 worse, ΔR_J −.009249 better, ΔRfull +.027905 worse, ΔEa −.056234 lower, Δtarget −.033114 lower, ΔCfull +6.530e−7 worse.
- **n48a** vs old n48: Rφ worse +.003658; R₂ −.001419 better; R_J +.007362 worse; Rfull +.142236 less negative/worse; Ea −.298129 lower; target −.175557 lower; Cfull +4.237e−6 worse. Not record.
- n24 current direct improves prior n24 `1.1169961080014525` by .01760763488; D23163 vs old22759 higher; record already established Phase77 and unchanged.

**All new lattice records improve Rφ; other metrics are mixed; not Pareto all. No Rφ≤0/no negative R₂ at records/no proof/Θ.**

## 4. Stale/rounding/overflow/transport audit; snapshot

- Factors all current from PHASE79 brief: **n21 D7721** (not old D7633 `.9606797`/`.9594115`/old D7317 `.9694505`), **n18 D2069** (not old D1689 `.839975`), **n15 D563**, **n12 D153** (not old D6218), **n6best D11**, **line D3**. No stale factors, no D-transport/slicing (Phase72/78 lesson); factor full-kernel MITM + exact Cartesian histogram convolution; n24 direct full-kernel/brute anchor.
- Rounding workers/ours ≤~1.3e−11 flagged (w5 additive-expected), all other comparisons ≤~8e−12; none changes ranking or creates false record. Raw K rows/pivots as brief: n21 `[0,1,2,3,4,7,11]`, n24 `[0,1,2,3,4,7,11,21]`; products identity order. Python arbitrary ints for D/hist products; D up to655,752,251; nonzero counts rank16 7^16−1~3.3e13 stated via theorem not enumerated; no int64 overflow in our computations.
- **Snapshot03:15:49:** PodS worker outputs w1–w5 present (w1 n27/n33, w2 n36/n39, w3 n42/n45/n48, w4 factor/lattice DP, w5 audit); **roots PodS/PodE and PodE product outputs absent our poll** (PodE only scripts starting03:15:37). PodS w5 early audit `pass=False` because witnesses absent at its early time; superseded by actual worker outputs and our independent audit. No conflicting valid product found; worker tables agree n48best=n21²+n6 and n48a=n24² separate non-record.
- **Finite additive lattice over limited factor family, not global optimum/all-n proof; no new search/Θ.** R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ sole live positive relaxation all-n unproved; corridor unchanged. α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ open; **n2 global OPEN**; c_H=.027083737 stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; n2 identity≤1.55e−15; no Pod T; no pycache/npy from me. **No complete proof; no corridor movement.**

## Records

n21 CURRENT D7721 `.9468978101681209–.9468978101683643`; n24 current `1.0993884731214152–.121775` D23163; **n27 `1.243745214509489` D84931; n33 `1.5059860904577462` D1,181,313; n36 `1.6343827662191206` D4,346,923; n39 `1.7670465138281628` D15,974,749; n42 `1.8937956203362614` D59,613,841; n45 `2.0462862832899127` D178,841,523; n48best `2.1906430246776196` D655,752,251**; n18 `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; all positive. n48a `.2.1987769462435764` D536,524,569 valid product, not record. No Rφ≤0/no negative R₂/no proof/Θ.
