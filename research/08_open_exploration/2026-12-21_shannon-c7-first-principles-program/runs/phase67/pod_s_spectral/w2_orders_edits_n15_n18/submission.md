# Phase 67 submission — n15 D539/n18 D1617 deep searches; w1 candidate pending independent check

**Worker:** c7-s-w2 (timeline solve-phase67).

## Our D539/D1617 result: no lower Rphi
n15 baseline D539,rank5,hitting16806/0bad,Rphi=.7019461728973959,
R2=.42917146275873774,RJ=.3182126942523338,Rfull−.1876798872364409,
Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566.
n18 D1617,rank6,hitting117648/0bad,Rphi=.854436835850136,
R2=.5104226738474202,RJ.3994639053409945,Rfull−.1064286761477891,
Ea5.790955907966492,target3.4100773858161415,Cfull.03674883664773286.
(Assignment Rphi differs4–7e−12 float rounding; not a new lower result.)

### Orders
n15 2359 unique evals (105 swaps+500 random+1800 anneal+8 assumed block
interleaves): best Rphi identity .7019461728973959; bestR2
.24686381990151673 at perm [0,3,4,7,10,6,14,13,8,9,1,12,11,5,2]
(Rphi.79267109273). Assumed12+3 block perms all worse (n15new not product).
n18 903 evals (153 swaps+150 random+600 anneal+8 interleaves): best Rphi
identity .854436835850136; bestR2 .27637850165527533 at perm
[0,1,4,12,7,17,3,8,6,10,15,14,13,16,2,11,5,9] (Rphi.97300308517).
n18 product interleaving invariant8.88e−16.

### Edits/shears/twists
n15 single450 rank5,199 hitting MITM: best tie baseline [0,3,4,4], no improve.
n18 single sample36 rank6,18 hitting MITM: best tie baseline [2,2,6].
n18 upper twists20 random Φ5×3: best Rphi.98030931668 (worse).
n18 lower-left line-row5 random t: best.90981585629 (worse).
No Rphi below baselines or≤0.

## w1 new candidate (external, not verified here)
Lead relayed w1 n15 record candidate Rphi .7000072712166232,R2 .4257401471622231,
D451 beating D539; predicted n18 .8524979341702737. K rows not received; not
independently validated before wrap.

## Coverage/caveats
Exact n15 order DP not run; n18 edits sample36 only; no n15 general twists/n18
two-entry/rows; w1 candidate pending independent check. All numeric double; no
exact certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
Script total38.7s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
