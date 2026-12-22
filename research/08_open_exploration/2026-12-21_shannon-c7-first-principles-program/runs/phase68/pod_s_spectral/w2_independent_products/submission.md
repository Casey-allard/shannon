# Phase 68 CORRECTED submission — final n15 D563 products: n21 .98433236 / n24 1.11716775 NEW records

**Worker:** c7-s-w2 (timeline solve-phase68 correction).

## Correction
Final n15 is **D563**, canonical ordered RREF rows (see README/JSON), NOT stale
D451. Old D451/D4961/D18491 products are superseded and not current.

## Final n15 factor (own MITM)
rank5,hitting16806/0bad,D563,**Rphi=.687484956042697,R2=.4250354480634222,
Rfull−.27497497505775,Ea5.228641366336081,target3.078951379573974,
Cfull.0605687373390242** (assignment .6874849560509868/.425035448063415;
~8e−12 float). n6min D11 .2968474043464955; n9C1 D41 .42968279113892316;
H3 D3 .1524906629527299.

## n21 = n15final⊕K6min — NEW RECORD
Full rows first5 K15 padded6 + K6min. **rank7,hitting all823542/0bad full
enumeration,D6193,Rphi .9843323603892946,R2 .5969902380132792,
RJ .4538548610249018,Rfull−.22680386397920316,Ea6.999032923941959,
target4.1214687654042494,Cfull.020350192627265378.** Additivity matches
factors. **Beats previous n21 .9887710714387765 by .004438711049.**

## n24 = n15final⊕n9C1 — NEW RECORD additive
Full rows first5 K15 padded9 + K9C1. **rank8,D23083,Z10.509473441956604;
hitting expected all5764800/0bad by direct-sum theorem (factor hit checks; full
enumeration not run). Additive Rphi1.1171677471816202,R2.6864869357149026,
RJ.5105934147124651,Rfull−.32211941757830753,Ea8.129929224589787,
target4.787411307849974,Cfull.01150133814127166**; EC=EC15+EC9. Direct n24
eval omitted int64 overflow. **Beats previous n24 1.1181765605792329 by
.001008813398.**

## Final lattice
n15 .687484956043; n18 additive n15+H3 .839975618995 (order not rerun);
n21 .984332360389 n15+n6min; n24 1.117167747182 n15+n9C1; n27
1.246573236332 n15+n12new; n30 1.374969912085 n15². No further additive
improvement beyond new n21/n24 records.

## Caveats
n24 direct eval omitted int64 overflow (additive only); full n24 hitting count
by direct-sum theorem; factor lattice limited to available factors; no
global-min/all-n proof; all numeric double; no exact rational certificate; no
finite-only Theta(C7) claim. Corrected run0.9s.

## Files
- `scripts/02_final_correction.py`
- `outputs/01_products_lattice_FINAL.json`, `01_products_lattice.json`,
  `02_summary.json`, `run_final.log`
