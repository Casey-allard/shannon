# Pod S / W3 Phase 67 — deep-search structure/guidance for n15 D539 .701946173 and n18 D1617 .854436836: symmetry, local mutations, bounds/limits

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase67, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase67/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-67 complete; n15 sign orbit16384 (group32768,stab2), RREF free degrees50; n18 product D1617 rank6 MI0,hitting117648 bad0; local60 single-entry n15 mutations:33 hitting-valid,2 symmetry-equal,31 worse Rphi, **none lower**; R2 can drop to.371228 at Rphi.758796; bounds positive; no Rphi≤0; no all-n proof |

## 0. Targets/profiles

* **n15 D539:** K15 rows given; rank5; pivot cols[0,1,2,4,5]=I5, free cols[3]+6..14; RREF open-cell degrees 5×10=**50**; rankA9=5,rankB6=4, MI(9|6)=**4ln7**; D539,hitting16806 bad0,D hist `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}`, Z4.349988393135. Rphi=.701946172904,R2=.429171462759,RJ=.318212694252,Rfull=−.187679887236,Ea5.026707945,target2.960040339,Cfull.062514268545; EC nondeg levels1–6,8,11, deterministic7,9,10,12–15; gap .272774710; b* margin .571280044; Iq=15.028887974890, ratio21.410314.
* **n18 D1617 = n15new⊕H3:** rank6; first15 rank5,last3 rank1,k6 ⇒ MI(15|3)=0 product; hitting 7^6−1=117648 nonzero **bad0** (product check); D=539×3=1617; Rphi=.854436835857,R2=.510422673847,RJ=.399463905341,Rfull=−.106428676148,Ea5.790955907966,target3.410077385816,Cfull.036748836648; **gap .344014162010**; b* margin **.723765169950**; Iq=15.02888797489+3.14774861574=18.17663659063, ratio≈**21.273**; per-symbol .047468713 (n15 .046796411).

## 1. Symmetry/orbit/degrees

* **Row basis GL5:** K→A K no change; RREF canonical; size |GL5(7)| enormous but quotient handled by RREF.
* **Column sign flips ±1:** group size2^15=32768; preserve hitting/D weights/conditionals/Rphi,R2,RJ,Rfull with fixed order; **sign orbit of K15 =16384, stabilizer2** (global−1). Sign-normalize after RREF (first nonzero per column in{1,2,3}) → orbit quotient up to16384; our60 mutation probe uses canonical RREF pivots.
* **Coordinate permutations:** preserve hitting/D/target/Rfull but Rphi/R2 order-dependent; Phase66 60 random n15 orders all Rphi worse than identity (best random .794959477; min random R2 .398365467 at Rphi .857184821). **n18 product order:** interleavings preserving internal order of n15 factor and H3 are invariant; arbitrary full18 permutations reorder n15 factor and change Rphi/R2 (same correction as Phase65; product additivity exact, internal order still variable). H3 line's internal coordinate orders/permutations can also change its row-type EC? H3 order may matter for arbitrary permutations of its 3 coords; identity product order chosen.
* Column scaling only±1 preserves alphabet/hit set. Pivot set changes/Grassmannian boundary: other pivot orbits not explored; free cell 50 entries, 3^10=59049 D enumeration per RREF; hit check16806.

## 2. Local n15 mutation probe (single free RREF entry)

60 random single-entry changes on free columns[3,6..14], rows0..4, new value random≠old; each checked hitting16806:
* **33/60 hitting-valid (55%)**, 27 invalid; valid D range479–571; D often539–569.
* **None lowers Rphi below .701946173.** 2 valid mutations (trial3 [3,10]5→2, trial13 [2,8]2→5) give exactly identical Rphi/R2/D539 to record (symmetry/flat directions despite D-set differing—likely isometric/alternate row form); remaining31 valid all **strictly worse Rphi .713473–1.00065** (best distinct .713473774743 at [3,7]0→2,D479,R2.427727535; next .717256 at [0,9] or[0,6]).
* R2 can be lowered below record .429171 by local moves: min R2 .371227735 at [0,7]6→4 (D539), Rphi .758796070; local moves trade Rphi up for R2 down. Hitting-valid single-entry acceptance high (~55%) but improving Rphi needs multi-entry/anneal/uphill acceptance; immediate neighborhood has no lower.

## 3. Candidate moves to lower Rphi (while preserving hitting)

1. **Multi-entry/anneal in free RREF entries** (50 degrees) with hitting rejection/repair; single-entry valid moves often raise Rphi, so SA/tabu/deeper path needed; target near-det/deterministic levels: n15 EC nondeg1–6,8,11, near-det6 .968896,11 .828773,4 .859304; reshape toward φ small near C→1 while maintain target; h negative levels4,6,7,9–15 offset by positive1–3,5,8.
2. **Pivot/orbit changes** beyond fixed pivot set {0,1,2,4,5}; column permutations/order hillclimb (identity Rphi best sampled; some orders lower R2); sign flips are symmetry only.
3. **Non-product n18 perturbations:** product additive; shear/twist 18D or change line placement/first15 block; K18 hitting check117648 (~7× n15) and D1617 trie (~3× differences); direct random single-entry on n18 likely lower acceptance/cost. Better mutate n15 factor then form product; nonproduct 18D shears/twists untested could go below .854437.
4. Product lattice: n12new per-symbol .046590690 < n15new .046796411 < old n15 .047438596 < n9 .047742532 < n6 .0494746 < H3 .0508302. New n15 is second-best factor; combine with n12new/n9/H3 via products; n18 product record uses H3. Improving n12new or new n15 factor propagates additively. Nonproduct coupling only route below additive sum; no product beats sum.
5. Bounds/trackers: Rphi≥R2 strict gaps .272774710(n15),.344014162(n18); b* margins .571280044/.723765170 positive; Iq ratios21.410/21.27 within known max21.497; no universal/all-n lower. Rphi≤0 would need avg h≤0; positive levels dominate; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.

## 4. Records history / chance/lower routes

* n15: old D141⊗H3 .721743971(D423) → n12new⊗H3 .711578943(D459) → **n15new .701946173(D539)**; improvements .010165028, .009632770. Per-symbol .047438596→.046796411.
* n18: old n9phi² .859365582(D1681) → n12new⊕n6min .855935685(D1683) → **n15new⊕H3 .854436836(D1617)**; improvements .003429898, .001498849. Per-symbol .047742532→.047551982→.047468713.
* No theorem forbids lower; non-block D539 discovered by anneal; immediate n15 single-entry neighborhood no lower, but multi-entry/global/nonproduct searches open. Chance of finding lower via local single-entry alone low; deeper anneal/constrained hitting repair/pivot-orbit/n18 twists plausible routes. No no-go theorem; only finite evidence/bounds above. No Rphi≤0/all-n proof; no finite-only Θ claim.

## 5. Files

* `scripts/01_guidance_probe.py` → `outputs/01_guidance_probe.json` — sign orbit/stabilizer,60 single-entry mutation results incl33 valid, D/Rphi/R2/Rfull, bounds summary. (Probe R_J field accidentally equals R2; ignore R_J here; use record R_J from Phase66.)
* Supporting Phase66 values cited: outputs/01_n15new_structure.json.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified/computed:** n15 sign orbit16384/stab2, RREF50 degrees, pivot set; local60:33 valid,2 equal,31 worse Rphi, min distinct .713474, none lower; R2 min .371228 at Rphi .758796; n18 D1617 rank6 product MI0,hitting117648 bad0,gap.344014,b* margin.723765,Iq ratio~21.273. **Open:** no lower found; no theorem forbids; multi-entry/anneal/pivot orbit/n18 nonproduct twists untested; no Rphi≤0/all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
