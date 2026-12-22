# W3 Phase-67 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase67, tree-6be26c8968d658d3). **Scope:** only `runs/phase67/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Profiles

n15 D539: K15 rank5; RREF pivots[0,1,2,4,5]=I5, free cols[3]+6..14; **RREF open-cell degrees5×10=50**; rankA9=5,rankB6=4,MI(9|6)=4ln7; hitting16806 bad0; Z4.349988393; Rphi.701946172904,R2.429171462759,RJ.318212694252,Rfull−.187679887236,Ea5.026707945,target2.960040339,Cfull.062514268545; gap.272774710; b* margin.571280044; Iq15.028887974890,ratio21.410314.

n18 D1617=n15new⊕H3: rank6,first15=5,last3=1,MI(15|3)=0; **hitting117648 bad0**; Rphi.854436835857,R2.510422673847,RJ.399463905341,Rfull−.106428676148,Ea5.790955907966,target3.410077385816,Cfull.036748836648; gap**.344014162010**; b* margin**.723765169950**; Iq=15.02888797489+3.14774861574=18.17663659063,ratio≈**21.273**; per-symbol.047468713.

## 2. Symmetry/degrees

- Row basis GL5 exact invariance; RREF canonical.
- **Column sign flips ±1:** group2^15=32768; preserve hitting/D/weights/conditionals/Rphi/R2/RJ/Rfull fixed order. **K15 sign orbit=16384, stabilizer2** (global−1). Sign-normalize after RREF; quotient up to16384. Column scaling only±1.
- Coordinate permutations preserve hitting/D/target/Rfull but Rphi/R2 order-dependent; Phase66 60 random n15 orders all Rphi worse identity (best random.794959477; min randomR2.398365467 at Rphi.857184821). n18 product: interleavings preserving internal order of n15 factor/H3 invariant; arbitrary full18 permutations reorder n15 factor and change Rphi/R2; product additivity exact.
- Other pivot sets/Grassmannian boundary untested; free cell50 entries,3^10=59049 D enumeration; hit check16806.

## 3. Local n15 mutation probe (single free RREF entry)

60 random single-entry changes in free columns[3,6..14], rows0..4, new value random≠old; hit check16806:
- **33/60 valid (55%)**,27 invalid; valid D range479–571.
- **None lowers Rphi below .701946173.** Two valid mutations ([3,10]5→2 and [2,8]2→5) give identical Rphi/R2/D539 (symmetry/flat equivalent); remaining31 strictly worse Rphi **.713473–1.00065** (best distinct .713473774743 at [3,7]0→2,D479,R2.427727535; next .717256 at [0,9]/[0,6]).
- R2 can drop below record .429171: min **.371227735** at [0,7]6→4(D539),Rphi .758796070. Local moves trade Rphi up for R2 down. Immediate single-entry neighborhood has no Rphi improvement; need multi-entry/anneal/uphill acceptance.

## 4. Candidate moves / guidance

1. Multi-entry/anneal in50 free RREF entries with hitting rejection/repair; single-entry valid moves often raise Rphi → SA/tabu/deeper paths. Target near-det/deterministic reshaping: EC nondeg1–6,8,11, near-det6 .968896,11 .828773,4 .859304; h negative4,6,7,9–15 offset positive1–3,5,8.
2. Pivot/orbit changes beyond fixed pivot set; coordinate order hillclimb (identity Rphi best sampled; some orders lower R2); sign flips symmetry only.
3. Nonproduct n18 perturbations/shears/twists/line placement; K18 hit check117648 (~7×) and D1617 trie (~3×) cost. Better mutate n15 factor then tensor H3; n18 nonproduct could go below .854437 untested.
4. Factor lattice per-symbol: n12new .046590690 < n15new .046796411 < old n15 .047438596 < n9 .047742532 < n6 .0494746 < H3 .0508302. New n15 second-best factor; n18 record uses H3; product additive; only nonproduct coupling beats sum; improving n12new/n15new propagates.
5. Bounds: Rphi≥R2 strict gaps .272774710/.344014162; b* margins .571280/.723765; Iq ratios21.410/21.273 within max21.497; no universal/all-n lower. Rphi≤0 needs avg h≤0; positive levels dominate; no candidate; Rphi≤0⇒R2≤0.

## 5. Records history/chance

- n15: old D141⊗H3 .721743971(D423)→n12new⊗H3 .711578943(D459)→**n15new .701946173(D539)**; improvements .010165028,.009632770; per-symbol .047438596→.046796411.
- n18: old n9phi² .859365582(D1681)→n12new⊕n6min .855935685(D1683)→**n15new⊕H3 .854436836(D1617)**; improvements .003429898,.001498849; per-symbol .047742532→.047551982→.047468713.
- No theorem forbids lower; non-block D539 found by anneal; immediate single-entry neighborhood no lower but multi-entry/global/nonproduct open; chance via local single-entry alone low; deeper anneal/constrained repair/pivot orbit/n18 twists plausible. No no-go theorem; finite evidence only. No Rphi≤0/all-n.

## Files

- `scripts/01_guidance_probe.py` → `outputs/01_guidance_probe.json` (probe R_J field accidentally=R2; ignore, use Phase66 record RJ)
- README/submission/json

## Verdict/gaps

**Verified/computed:** n15 sign orbit16384/stab2,RREF50 degrees,pivot set; local60:33 valid,2 equal,31 worse Rphi,min distinct .713474,none lower; R2 min.371228 at Rphi.758796; n18 D1617 rank6 product MI0,hitting117648 bad0,gap.344014,b* margin.723765,Iq ratio~21.273. **Open:** no lower found; no theorem forbids; multi-entry/anneal/pivot orbit/n18 nonproduct twists untested; no Rphi≤0/all-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
