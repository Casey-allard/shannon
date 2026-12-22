# Phase 70 submission — n21 .972639366616 / n24 1.116996108010 NEW records

**Worker:** c7-s-w2 (timeline solve-phase70).

## n18new factor independently verified
K18 rows as assigned; own split9+9 MITM: rank6,hitting117648/0bad,D2069,
Z5.83694656835274, **Rphi=.8201487036631887,R2=.5210083565050319,
RJ=.37155022607157306,Rfull−.3661345472349442,Ea6.3598434241945165,
target3.745073971007466,Cfull.03408358381113028.**
(assignment .8201487036600299 etc;3.2e−12 rounding.)

## n21=n18new⊕L3 — NEW RECORD
Full rows first6 K18 padded3 +L3. **rank7,hitting all823542/0bad full
enumeration,D6207,Rphi .9726393666160051,R2 .6022595675939515,
RJ .4528014371602831,Rfull−.2848833361462919,Ea7.124091387305717,
target4.195111018013184,Cfull.020035938722389516.** Additivity matches factors.
**Beats previous n21 .9843323603923446 by .011692993776.**

## n24=n18new⊕K6min — NEW RECORD additive
Full rows first6 K18 padded6 +K6min. **rank8,D22759,Z10.509473441956603;
hitting expected all5764800/0bad by direct-sum theorem (factor checks; full enum
not run). Additive Rphi1.1169961080096842,R2.6929631464545953,
RJ.5174412455216371,Rfull−.31796343615639744,Ea8.130234981800395,
target4.787591356837742,Cfull.011451575952486567**; EC=EC18+EC6. Direct n24
eval omitted int64 overflow. **Beats previous n24 1.1171677472001178 by
.000171639190.**

## Lines / lattice
All8 hitting lines equal: Rphi .1524906629527299,R2 .08125121108865302,
RJ=.08125121108865235,Rfull=.08125121108865258. Lattice n15 .687484956051
n15final; n18 .820148703663 n18new; n21 .972639366617 n18new+H3 NEW;
n24 1.116996108005 n18new+n6min NEW; n27 n15final+n12new1.246573236341 current
(n18+n9C1=1.249831495 worse); n30 n15final²1.374969912102 current
(n18+n12new1.379236984,n18+2K6min1.413843512 worse). No further additive best.

## Caveats
n24 direct eval omitted int64 overflow (additive only); full n24 hitting via
direct-sum theorem; lattice available factors only; no global-min/all-n proof;
all numeric double; no exact rational certificate; no finite-only Theta(C7)
claim. Script total3.6s.

## Files
- `scripts/01_products_lattice.py`
- `outputs/01_products_lattice.json`, `02_summary.json`, `run.log`
