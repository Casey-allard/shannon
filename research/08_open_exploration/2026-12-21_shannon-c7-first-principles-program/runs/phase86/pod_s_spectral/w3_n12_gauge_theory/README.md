# Pod S / W3 Phase 86 — gauge/structural theory + full-kernel probes on CURRENT n12 D153 (rank4,Rphi .5590882802896151)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase86, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase86/pod_s_spectral/w3_n12_gauge_theory/` only |
| status | phase-86 complete; baseline D153 reproduced; rowGL8/sign4 exact ties; all66 single swaps no lower Rphi; random50 perms worse; non± scalings0/10; replace1 13/100 valid worse; replace2 0/50,replace3 0/20; shears50/100 valid best Rphi ties base .5590882802896155, none lower; b* margin .538759361799; no Rphi≤0; no all-n proof |

## 0. Baseline / structure

K12 exact rows given/Phase79 w4 n12_current; canonical RREF **pivots [0,1,2,3]**, free columns [4,5,6,7,8,9,10,11] (8 free; RREF degrees4×8=**32**); rank4; hitting2400 bad0; **sign stabilizer exact2** ⇒ orbit2^12/2=**2048**.
MI cuts k|12−k (rA|rB): k=3(3,4)3ln7; k=4(4,4)4ln7; k=6(4,4)4ln7; k=8(4,4)4ln7; k=9(4,3)3ln7. **All cuts positive ⇒ nonproduct standalone; no natural direct-sum product.** D153 not a product kernel.

Full D direct MITM6+6/trie:
**D=153**,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838937; **Rphi.5590882802896155** (task.5590882802896151 diff~4e−16),**R2.33406636697896497**,RJ.25179456745264783,Rfull−.14440468029020348; **gap.22502191331065058**; per-symbol **.0465906900241346**.
Full EC/Elog/Ephi/EC2 arrays in JSON. **b* margin=.5387593617989981>0**; **Iq=12.018593493061891**,ratio**21.496772364529072**.

## 1. Gauge classification

* **rowGL4 (A∈GL4(F7)): exact gauge.** 8 random invertible A full MITM+full hitting2400: all D153,Rphi ties .5590882802896151, no lower.
* **Column sign flips ±1: exact gauge.** 4 random sign full: D153 exact ties, no lower.
* **Column permutations: order-only gauge.** All **66** single transpositions (12 choose2=66) from identity: **none lower Rphi**; many tied base Rphi .5590882802896151 (swaps[2,8],[5,7],[5,8],[5,11] etc; some R2/RJ slight variations); **min R2 .13442345045714976** at swap[2,9],Rphi.624879261513054,RJ.083429303343 (R2/RJ huge lower at Rphi cost); Rfull−.14440468029020348 invariant. 50 random full perms best Rphi **.599069974911**,all worse.
* **Nonzero scalings a∈F7*\{±1}: not hitting gauge.** 10 random single-column non± scalings 0/10 valid; only ±1 preserve hitting generally.
* **Structural replacements/shears** change D/code; hitting filter; none lower Rphi in sample.

## 2. Full-kernel probes (D MITM6+6, full hitting2400)

* rowGL8/8 valid D153 exact ties; sign4/4 valid D153 exact ties.
* orders: all66 swaps no lower; minR2 swap[2,9] .134423450457; random50 min.599069974911.
* non± scalings10:0/10 valid.
* **single-column replacements (100):13 valid/87 invalid (13%)**, valid D range127–193; best Rphi **.6038948188625723** (col8,D127,R2.3863121127556082,RJ.303493713235) >base; next .621096(col1,D159), .664895(col8,D155), .730969,... all worse; min valid R2 .386312>base .334066 (no R2 lower).
* **double-column replacements (50):0/50 valid.**
* **3-column consecutive block replacements (20):0/20 valid.**
* **column shears K[:,j]+=cK[:,k] (100):50 valid/50 invalid (50%)**, valid D range123–161; **best Rphi ties base .5590882802896155** at trial41 dst3/src10/c6,D153 and trial68 dst1/src11/c3,D153 (R2/RJ equal base at print precision); remaining valid shears .571124–? >base; **no lower Rphi**. Next best .571123686361 (dst6/src10/c6,D153,R2.342255672294); .574028(dst2/src4/c1,D149,R2.360133278011); .574570(dst3/src4/c5,D153 & dst3/src0/c3,D153); .580310(dst1/src10/c6,D153); .580808(dst2/src4/c6,D151 & dst8/src9/c3,D151); .585851(dst8/src10/c6,D145); min shear R2 equals base .334066 at tied base shears; next D123 shear59 Rphi.601193,R2.334770>base. **No shear lower Rphi or R2.**
* No lower Rphi candidate found.

## 3. Additive propagation threshold for A=n12 improvement Δ

* **n33 = M21(D7721)⊕A12 current** Rphi **1.5059860904577356** (=.9468978101681191+.5590882802896155; task1.5059860904577516/7344 within rounding),rank11,D=7721×153=1,181,313,Z=7.832192218161073×3.241831803464918, R2/RJ/Rfull additive with M. **Any A improvement Δ>0 lowers n33 Rphi by Δ exactly** (new n33 Rphi=1.5059860904577356−Δ, new D=7721×Dnew, Z/target/Ea/Cfull product; rank11). No threshold barrier; A is the current partner in n33.
* **Other current records unaffected by A alone:** n42=M²,n45=M²+L,n48=M²+F,n39=M+N,n24=M+L,n36=M+B,n30=B² do not contain A; they change only if A enters as a better additive alternative (n12 A currently not in those current mins).
* Factor per-symbol current: M21 .045090373 best,N .045563817,B .045832330,A .046590690,C .047742532,F .049474567,L .050830221. A improvement high-leverage for n33 only among current records.

## 4. Bounds / guidance

* Only structural edits outside rowGL/sign/permutation can lower Rphi; rowGL/sign exact; random permutations raise Rphi; all66 swaps tie at best; minR2 swap[2,9] gives huge R2/RJ reduction at Rphi cost.
* Hitting filter: non±0/10,replace1 13/100,replace2 0/50,replace3 0/20,shears50/100. Structural valid D123–193; best replacement Rphi.603895>base; shears tie base at best (no lower). Seek structured shears/replacements/multi-entry/anneal/row adds/crossover; D153 nonproduct all MI cuts positive.
* Rphi≥R2 strict gap.225021913311; b* margin .538759361799>0; Iq ratio21.496772364529; no Rphi≤0 candidate; below n9 .429682791149 needs **.129405488860 (~23.1%)** cut; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 5. Files

* `scripts/01_n12_gauge.py` → `outputs/01_n12_gauge.json` — baseline full stats; MITM6+6/hitting2400; rowGL/sign/all66 swaps/random50 perms/scalings/replacements/shears; summary; threshold.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict

**Verified/computed:** baseline D153,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838937,Rphi.5590882802896155,R2.33406636697896497,RJ.25179456745264783,Rfull−.14440468029020348,gap.22502191331065058,per.0465906900241346,b* margin.5387593617989981,Iq12.018593493061891,ratio21.496772364529072;sign stab2/orbit2048;all MI cuts positive nonproduct. **Gauge/probes:** rowGL8+sign4 exact ties; all66 swaps no lower(best tie [2,8] etc); random50 min.599070; non± scale0/10; replace1 13/100 valid(D127–193,bestRphi.603895),replace2 0/50,replace3 0/20; shears50/100 valid(D123–161,bestRphi tied base .5590882802896155,no lower Rphi/R2); **no lower Rphi**. **Limits:** finite random sample; no exhaustive structural search; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
