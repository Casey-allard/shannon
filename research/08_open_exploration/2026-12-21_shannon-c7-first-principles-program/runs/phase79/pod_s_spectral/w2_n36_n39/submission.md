# Phase 79 submission — NEW additive lifts n36 .1.634382766211 and n39 .1.767046513831

**Worker:** c7-s-w2 (timeline solve-phase79).

## Independent factors (own full MITM + full hitting0bad)
n21 D7721 rank7/hit823542: Rphi .9468978101682346,R2 .6035790071970384,
RJ .41616886729194835,Rfull−.46817531913866617,Ea7.4952505068511135,
target4.4136727443008965,Cfull.019341592981391726,Z7.832192218161073.
n15final D563 rank5/hit16806: Rphi .687484956042697,R2 .4250354480634222,
RJ .3079638415747965,Rfull−.27497497505775,Ea5.228641366336081,
target3.078951379573974,Cfull.0605687373390242,Z4.349988393135243.
n18new D2069 rank6/hit117648: Rphi .8201487036631887,R2 .5210083565050319,
RJ .37155022607157306,Rfull−.3661345472349442,Ea6.3598434241945165,
target3.745073971007466,Cfull.03408358381113028,Z5.836946568352741.
(assignment factor Rphi .9468978101681191/.6874849560509868/.8201487036600299;
our values differ ~1–8e−12 float/phi.)

## n36=n21⊕n15final NEW additive min
K36 blockdiag rows in JSON; **rank12,D4346923,Z34.069945241804845;
Rphi1.6343827662109316,R2 1.0286144552604606,RJ .7241327088667449,
Rfull−.7431502941964157,Ea12.723891873187194,target7.492624123874869,
Cfull.0011714958650082296.** Hitting by direct-sum theorem: both factors fully
hit0bad ⇒ all7^12−1 nonzero/0bad. **Beats previous additive n36 n18new²
1.6402974073200598 by .005914641109.**

## n39=n21⊕n18new NEW additive min
K39 blockdiag rows in JSON; **rank13,D15974749,Z45.716087490474315;
Rphi1.7670465138314233,R2 1.1245873637020702,RJ .7877190933635214,
Rfull−.8343098663736099,Ea13.85509393104563,target8.15874671530836,
Cfull.0006592308054220342.** Hitting by direct-sum theorem: factors n21/n18
fully hit0bad ⇒ all7^13−1 nonzero/0bad. **Beats previous additive n39
n21base+n18 1.7808284354017636 by .013781921570.**

## Method/caveats
Full MITM factors; product metrics additive (D/Z/Cfull product); full product
hitting by direct-sum theorem (no 13.8B/96.9B enumeration); no n36/n39 order
optimization; no Rphi≤0; all numeric double; no exact certificate; no
global-min/all-n proof; no finite-only Theta(C7) claim. Script0.6s.

## Files
- `scripts/01_lifts.py`
- `outputs/01_lifts.json`, `02_summary.json`, `run.log`
