# p92-w5 submission — PTC audit — **PASS**
Baseline n21 D7721 independently PASS 37/37. No strictly lower coordinate order or new matrix in final poll; key/proposed optimal orders directly validated at Decimal120 are exact ties of the baseline R_phi. w2 exact full 2^21 DP reports identity global optimum (311,351,040 optimal permutations, min non-tight slack 8.0e-5); propagation not triggered, baseline propagation audit 50/50 PASS.
- Baseline R_phi Decimal160: `0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829855180`
- Corrected reference Decimal (w3 Decimal320): `0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797138903261014155775350240573325588298551749340205268979920597331265583454810750337244290581347309973415492167947090215140592988244064227306644443594907829245346584808027501463186110765760933562148686625`
- Brief 149-digit Decimal tail `2584` is wrong after digit 145; true continuation `325588...` — precision/transcription artifact only, baseline unaffected.
- Flags: w1 04_cost_dp boundary phi bug (ln2 at C=1/3) and no final DP result; w1 early 06 decimal had Ephi=0 corruption (fixed later); w1/w3 prefix decomposition validated; w2 tight paths all tie at Decimal100 within 8.94e-97.
- Poll: 29 files, 180 distinct orders, 169 near-band, 8 poll + 18 key orders Decimal120, exact ties only, 0 strictly lower; 1 distinct matrix RREF = baseline only.
- Propagation: Delta=0, unchanged n21/n24/n30/n33/n36/n39/n42/n45/n48/n51/n54/n57/n60/n63 and periodic families; conditional k*Delta formulas in propagation JSON.
- No all-n proof; corridor unchanged; no R_phi<=0; EOH out of scope.
