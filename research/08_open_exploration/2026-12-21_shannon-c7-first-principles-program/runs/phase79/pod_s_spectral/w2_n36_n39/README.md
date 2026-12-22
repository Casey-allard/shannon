# Phase 79 / Pod S / c7-s-w2 — NEW additive lifts n36 .1.63438277 / n39 .1.76704651

**Write scope:** this directory only (`runs/phase79/pod_s_spectral/w2_n36_n39/`).
Full-kernel MITM for all factors; direct-sum theorem for huge product hitting;
no D-slicing.

## Factors independently verified (full MITM + full hitting)
- **n21 current D7721:** K rows as assigned; own split10+11 MITM:
  rank7, hitting True all823542/0bad, D=7721, Z=7.832192218161073,
  Rphi=.9468978101682346, R2=.6035790071970384, R_J=.41616886729194835,
  Rfull=−.46817531913866617, Ea=7.4952505068511135,
  target=4.4136727443008965, Cfull=.019341592981391726.
  (assignment Rphi .9468978101681191; ~1.2e−13 float/phi rounding.)
- **n15final D563:** K rows read from Phase69 w5 `phase69_baselines.json`
  key n15_final_D563; own split7+8 MITM: rank5, hitting all16806/0bad,
  D=563, Z=4.349988393135243, Rphi=.687484956042697,
  R2=.4250354480634222, R_J=.3079638415747965, Rfull=−.27497497505775,
  Ea=5.228641366336081, target=3.078951379573974, Cfull=.0605687373390242.
  (assignment Rphi .6874849560509868; ~8.3e−12 rounding.)
- **n18new D2069:** K rows as given; own split9+9 MITM: rank6,
  hitting all117648/0bad, D=2069, Z=5.836946568352741,
  Rphi=.8201487036631887, R2=.5210083565050319, R_J=.37155022607157306,
  Rfull=−.3661345472349442, Ea=6.3598434241945165,
  target=3.745073971007466, Cfull=.03408358381113028.
  (assignment Rphi .8201487036600299; ~3.2e−12 rounding.)

## n36 = n21 ⊕ n15final — NEW additive minimum
K36 = blockdiag K21 (rows1–7 padded15 zeros) + K15 (rows8–12 padded21 zeros).
- **rank12 =7+5; D=7721*563=4,346,923; Z=7.832192218161073*4.349988393135243
  =34.069945241804845.**
- Hitting: direct sum of two hitting codes; factor hits fully verified
  (n21 all823542/0bad; n15 all16806/0bad) ⇒ every nonzero product codeword
  hits first or second block; all7^12−1 nonzero/0bad by theorem (full13.8B
  enumeration not run).
- **Additive metrics (factor sums): Rphi=.1.6343827662109316,
  R2=1.0286144552604606, R_J=.7241327088667449,
  Rfull=−.7431502941964157, Ea=12.723891873187194,
  target=7.492624123874869, Cfull=.0011714958650082296;**
  EC = EC21 concat EC15 (36 levels in JSON).
- Expected assignment sum `.9468978101681191+.6874849560509868
  =1.6343827662191059`; our evaluator1.6343827662109316 (~8e−12 float).
- **Beats previous additive n36 min n18new² `1.6402974073200598` by
  `.005914641109`.**

## n39 = n21 ⊕ n18new — NEW additive minimum
K39 = blockdiag K21 (rows1–7 padded18 zeros) + K18 (rows8–13 padded21 zeros).
- **rank13=7+6; D=7721*2069=15,974,749; Z=7.832192218161073*5.836946568352741
  =45.716087490474315.**
- Hitting: direct-sum theorem with n21 hit full823542/0bad and n18 hit
  full117648/0bad ⇒ all7^13−1 nonzero/0bad by theorem (full96.9B enumeration not
  run).
- **Additive metrics: Rphi=1.7670465138314233,
  R2=1.1245873637020702, R_J=.7877190933635214,
  Rfull=−.8343098663736099, Ea=13.85509393104563,
  target=8.15874671530836, Cfull=.0006592308054220342;**
  EC=EC21 concat EC18 (39 levels in JSON).
- Expected assignment sum `.9468978101681191+.8201487036600299
  =1.767046513828149`; our1.7670465138314233 (~3e−12 float).
- **Beats previous additive n39 min n21base+n18 `1.7808284354017636` by
  `.013781921570`.**

## Method/caveats
Factors built by own full MITM (no D-slicing); full hitting checked on all three
factors.  Products n36/n39 use additive theorem + direct-sum hitting; direct
D-product arrays not enumerated (sizes4.35M/15.97M, evaluations additive).  No
Rphi≤0.  No order optimization of lifts; all numeric double; no exact rational
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
Script total0.6s.

## Files
- `scripts/01_lifts.py`
- `outputs/01_lifts.json` (full K36/K39 rows/EC), `02_summary.json`, `run.log`
