# Phase 69 submission — FINAL n15 D563/n18 D1689 deep searches: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase69).

## Result / baselines
n15 D563 rank5/hit16806 bad0: **Rphi=.687484956042697,R2=.4250354480634222,
RJ=.3079638415747965,Rfull−.27497497505775,Ea5.228641366336081,
target3.078951379573974,Cfull.0605687373390242.**
n18 D1689 rank6/hit117648 bad0: **Rphi=.839975618995437,
R2=.5062866591521029,RJ.3892150526634466,Rfull−.19372376396909763,
Ea5.992889329447283,target3.5289884265796916,Cfull.035605161609234846.**
(record values .6874849560509868/.8399756190046381; ~8e−12 float; no new lower;
no Rphi≤0.)

## Orders
n15:2345 unique evals (105 swaps+500 random+1800 anneal+8 assumed block perms);
best Rphi identity .687484956042697; bestR2 .17694674916724873 at perm
[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14] (Rphi.814278686636). 12+3 assumed block
perms worse (not product).
n18:894 unique evals (153 swaps+150 random+600 anneal+8 interleavings); best
Rphi identity .839975618995437; bestR2 .258197960255929 at perm
[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14,15,16,17] (Rphi.966769349588). Product
interleaving invariant8.88e−16.

## Edits/twists
n15 single450 rank5,200 hitting MITM: best tie baseline [0,0,6]; no improve.
n18 single sample36 rank6,19 hitting MITM: best tie baseline [2,2,6]; no improve.
n18 upper twists20: best Rphi1.02718397623 (worse). n18 lower-left5: best
.89128180936 (worse). No n15 two-entry/rows/twists or n18 multi-edit before wrap.

## Coverage/caveats
Exact n15 order DP not run; n18 edits sample36; n15 two-entry/rows/twists not
run; no global-min/all-n proof; all numeric double; no exact rational cert; no
finite-only Theta(C7) claim. Total47.6s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
