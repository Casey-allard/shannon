# Phase 89 / Pod S / c7-s-w2 — NEW additive n48 record 2.186011801049 (n21⊕n18⊕n9Kopt)

**Write scope:** this directory only (`runs/phase89/pod_s_spectral/w2_n48_lift/`).
Own full MITM factors; direct product evals for n18⊕n9 and n21⊕n9; structural
blockdiag for n48 via direct-sum theorem; **no D-slicing**.

## HEADLINE: n48 additive record verified

Explicit contiguous blockdiag K48 (16×48): rows1–7 K21 padded27 zeros; rows8–13
K18 padded; rows14–16 K9opt padded39 zeros. **rank16,
D=7721×2069×47=750,813,203, Z=7.832192218161073×5.836946568352741×
2.4159773526158603=110.44903202719118.**
- **Rphi=2.1860118010494647, R2=1.2673439294944202,
  R_J=.8749285470766146, Rfull=−.9588331092092888,
  Ea=16.89823351797483, target=9.950737822164012,
  Cfull=.00012441289655768355.**
- Expected factor sums assignment2.18601180104486; our factors2.1860118010494647
  (~4.6e−12 float/phi). Full K48 rows and 48-level EC in `01_n48_lift.json`.
- **Improves old n48 record 2.1906430246775965 by .0046312236281.**

## Factors independently verified (own MITM + full hitting342/117648/823542)
- **n21 D7721:** rank7, hit all823542/0bad, Z7.832192218161073,
  Rphi=.9468978101682346, R2=.6035790071970384, RJ=.41616886729194835,
  Rfull=−.46817531913866617, Ea=7.4952505068511135, target4.4136727443008965,
  Cfull=.019341592981391726.
- **n18 D2069:** rank6, hit all117648/0bad, Z5.836946568352741,
  Rphi=.8201487036631887, R2=.5210083565050319, RJ=.37155022607157306,
  Rfull=−.3661345472349442, Ea=6.3598434241945165, target3.745073971007466,
  Cfull=.03408358381113028.
- **n9 Kopt D47:** K rows read from Phase88 PodE `PHASE88_RESULTS.json`
  new_records.n9_order_optimized_record.K; own MITM:
  rank3, hit all342/0bad, Z2.4159773526158603,
  Rphi=.41896528721804116, R2=.142756565792352? (JSON), RJ, Rfull,
  Ea3.0431395869292004, target1.7919911068556502,
  Cfull=.18872433680952677.  (assignment .418965287216711; ~1.3e−12 float.)

## Direct small-product additivity validation
- **n27 = n18⊕n9:** D=2069×47=**97,243**, full direct D array built; direct eval
  **Rphi=1.2391139908852429, R2=.6637649222933026**; additive factor sum
  .8201487036631887+.41896528721804116=1.2391139908812298 (diff4.0e−12);
  EC=EC18 concat EC9; D/Z/Cfull product.
- **n30 = n21⊕n9:** D=7721×47=**362,887**, full direct D array built; direct
  eval **Rphi=1.3658630973895125, R2=.7463355730002048** (=new n30 record);
  additive sum .9468978101682346+.41896528721804116=1.3658630973862758
  (diff3.2e−12); D/Z/Cfull product; EC concat.
- **Equivalence:** n39⊕n9 = (M+N)+C =1.767046513828149+C →
  2.1860118010494647; n30⊕n18=(M+C)+N → same; all have same D=750,813,203,
  rank16, Z110.44903202719118, metrics; verified additive.

## Hitting proof for n48
Direct sum of three hitting codes: any nonzero coefficient vector c=(c21,c18,c9)
has a first nonzero block; its factor codeword hits coordinate3/4 in that block.
Each factor full hitting checked bad0; all-zero coefficient gives zero codeword
(allowed). Therefore all7^16−1 nonzero codewords hit; **full n48 enumeration
750M not feasible**, structural direct-sum theorem used (as permitted).

## Timings/coverage
3.0s total: factor MITM+hitting; direct n27 D97,243 eval; direct n30 D362,887
eval; structural n48 additive stats. No full n48 enumeration; no n39/n48 direct.

## Caveats
n48 hitting by direct-sum theorem/factor full checks; metrics additive from
factor evals; all numeric double; no exact rational certificate; no global-min/
all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_n48.py`
- `outputs/01_n48_lift.json`, `02_summary.json`, `run.log`
