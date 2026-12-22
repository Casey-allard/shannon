# Phase 91 / Pod S / c7-s-w2 — refreshed-DP additive n57=n21(D7721)²⊕n15final(D563)

**Write scope:** this directory only (`runs/phase91/pod_s_spectral/w2_n57_lift/`).
Own full MITM factors; structural blockdiag/additive theorem for n57; no D-slicing.

## Result: n57 additive lift verified (newly recorded additive min)

Explicit contiguous blockdiag K57 (19×57):
- rows1–7 K21 (cols0–20, padded36 zeros),
- rows8–14 K21 (cols21–41, padded zeros before/after),
- rows15–19 K15final (cols42–56, padded zeros).

**rank19; D=7721²×563=33,562,592,483; Z=7.832192218161073²×4.349988393135243
=266.84235999603777.**
- **Rphi=2.581280576379166, R2=1.632193462457499,
  R_J=1.1403015761586932, Rfull=−1.2113256133350814,
  Ea=20.219142380038306, target=11.906296868175765,
  Cfull=.000022658596200372606.**
- Expected assignment Rphi2.5812805763872247; our factor sum
  2×.9468978101682346+.687484956042697=2.581280576379166 (diff −8.06e−12
  float/phi rounding).  Factor sum check Rphi/R2 in JSON.
- Full K57 rows and 57-level EC in `01_n57_lift.json` (`K57`).

## Factors independently verified (own MITM + full hitting0bad)
- **n21 D7721:** rank7, hit all823542/0bad, Z7.832192218161073,
  Rphi=.9468978101682346, R2=.6035790071970384, RJ=.41616886729194835,
  Rfull=−.46817531913866617, Ea7.4952505068511135, target4.4136727443008965,
  Cfull=.019341592981391726.
- **n15final D563:** rank5, hit all16806/0bad, Z4.349988393135243,
  Rphi=.687484956042697, R2=.4250354480634222, RJ=.3079638415747965,
  Rfull=−.27497497505775, Ea5.228641366336081, target3.078951379573974,
  Cfull=.0605687373390242.
(Assignment factor values differ ~1e−11/8e−12 float; no conflict.)

## Hitting / additive theorem
Direct sum of three hitting codes (two n21, one n15): any nonzero coefficient
vector has a first nonzero block; that factor codeword hits a coordinate3/4.
Both factor types fully checked bad0 (n21 all823542, n15 all16806); only all-zero
coefficient gives zero codeword (allowed). Therefore all7^19−1 nonzero
codewords hit by direct-sum theorem; **D array33.56B not enumerated**.  Weighted
entropy/collision DP additive across blockdiag: R2/RJ/Rfull/Ea/target/Cfull add,
Cfull=product, EC=concat.  No D-slicing.

## Prior additive-min status
Search of prior Phase79–90 recorded outputs found **no explicit n57 additive
record/min** (Phase84 `n57` grep hits were candidate-count strings "latest n57",
not length57 records).  Refreshed DP without new n9 shows the same
**B+M² = n15final⊕n21²** combo is optimal additive for n57.  Therefore this is
**newly recorded/verified additive min**, not an improvement over a previously
recorded n57 min.  Script total1.1s.

## Caveats
n57 hitting by direct-sum theorem/factor full checks; metrics additive from
factor evals; no direct D33B enumeration; all numeric double; no exact rational
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_n57.py`
- `outputs/01_n57_lift.json`, `02_summary.json`, `run.log`
