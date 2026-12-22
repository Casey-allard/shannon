# Phase 91 submission — additive n57=n21(D7721)²⊕n15final(D563) verified

**Worker:** c7-s-w2 (timeline solve-phase91).

## Verified lift
Blockdiag K57 rows: rows1–7 K21 cols0–20, rows8–14 K21 cols21–41, rows15–19
K15final cols42–56 (rest zeros; full rows JSON). **rank19,
D=7721²×563=33,562,592,483, Z=266.84235999603777,
Rphi=2.581280576379166,R2=1.632193462457499,RJ=1.1403015761586932,
Rfull−1.2113256133350814,Ea20.219142380038306,target11.906296868175765,
Cfull.000022658596200372606.** Expected assignment Rphi2.5812805763872247;
our factor sum diff−8.06e−12 float.

## Factors own MITM + full hitting0bad
n21 D7721 r7 hit823542: Z7.832192218161073,Rphi.9468978101682346,
R2.6035790071970384,RJ.41616886729194835,Rfull−.46817531913866617,
Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726.
n15final D563 r5 hit16806: Z4.349988393135243,Rphi.687484956042697,
R2.4250354480634222,RJ.3079638415747965,Rfull−.27497497505775,
Ea5.228641366336081,target3.078951379573974,Cfull.0605687373390242.

## Hitting/additivity
Direct-sum theorem: any nonzero coefficient vector has first nonzero block whose
factor hits3/4; factors fully hit0bad; all7^19−1 nonzero/0bad. D33.56B not
enumerated; metrics additive (Cfull product, EC=EC21 concat EC21 concat EC15 (21+21+15=57 levels; see JSON)), Z product. No D-slicing.

## Prior status
No explicit prior n57 additive record found in Phase79–90 outputs (grep n57
hits were candidate counts). Refreshed DP without new n9 confirms B+M² optimal;
this is newly recorded additive min, not an improvement over recorded prior n57.

## Caveats
n57 structural/additive proof; factor full checks; all numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim. Script1.1s.

## Files
- `scripts/01_n57.py`
- `outputs/01_n57_lift.json`, `02_summary.json`, `run.log`
