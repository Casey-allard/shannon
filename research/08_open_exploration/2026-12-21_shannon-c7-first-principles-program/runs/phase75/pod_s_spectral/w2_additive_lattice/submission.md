# Phase 75 submission — N(D7633) additive variants: NEW n24 record 1.113170394694

**Worker:** c7-s-w2 (timeline solve-phase75).

## N=n21new(D7633) independent full MITM
K21 rows as assigned; own split10+11 MITM: **rank7,hitting all823542/0bad full
enumeration,D7633,Z7.832192218161073,Rphi .9606797317417337,
R2 .6198393001169062,RJ .436254... (JSON),Ea7.539485984017253,
target4.43972136265206,Cfull.01934003706397179** (assignment Rphi
.9606797317418057;7e−14 float).

## n24=N⊕L3 — NEW RECORD
K24 first7 N padded3 + [0_21|1,2,3]. **rank8,D22899; hitting expected all
5764800/0bad by direct-sum theorem (N full hit checked; L3 hitting); direct
compact eval D=N×Dline:** **Rphi=1.1131703946941842,
R2=.7010905112046713,RJ=.51748546562954,Rfull−.412892279045729,
Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899894.**
Additivity diff−2.8e−13. **Beats previous n24 1.1169961080013877 by
.003825713307.** (Expected1.1131703946954562; our1.1131703946941842 ~1.3e−12.)

## Other N additive variants — no improvement
n27=N⊕K6min D83963: Rphi1.2575271360882292,R2.7917940900664697 (worse than
current n27 1.2465732363406032). n30=N⊕n9C1 D312953: Rphi1.3903625228806569,
R2.8812907877683867 (worse than current n30 1.3749699121019736).
n33=N⊕n12new D1167849 Rphi1.519768012031; lattice min n33=n18new+n15final
1.507633659711. n36=N⊕n15final D4297379 Rphi1.648164687793; lattice min n36=n18²
1.640297407320. n42=N² D58262689 Rphi1.9213594634834674,R2 1.239678600234.
All8 hitting lines equal Rphi .1524906629527299,R2 .08125121108865302.

## Lattice (n15..42)
n15 .687484956051 current; n18 .820148703660 current; n21 .960679731742 current;
n24 1.113170394694 NEW; n27 1.246573236341 current stays; n30 1.374969912102
current stays; n33 1.507633659711; n36 1.640297407320; n39 1.780828435402;
n42 1.921359463483.

## Caveats
Huge products additive only; n24 hitting by direct-sum theorem (not full5.76M
enum); no order opt of new n24; all numeric double; no exact rational cert; no
global-min/all-n proof; no finite-only Theta(C7) claim. Script2.5s.

## Files
- `scripts/01_products_lattice.py`
- `outputs/01_products_lattice.json`, `02_summary.json`, `run.log`
