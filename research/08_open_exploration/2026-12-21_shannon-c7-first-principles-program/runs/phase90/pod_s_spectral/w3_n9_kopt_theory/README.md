# Pod S / W3 Phase 90 — n9 Kopt A/B/C invariants, exact all9! order DP, exhaustive structural probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase90, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase90/pod_s_spectral/w3_n9_kopt_theory/` only |
| status | phase-90 complete; A D47 rank3 piv[0,2,4]; A/B/C simple invariants same (D47,weight hist,col signature,pair support) but projective canonical separates A from B/C; exact all9! order DP shows A current identity order is global min Rphi .4189652872167102; R2/RJ can be much lower at other orders; exhaustive3078 replacements (277 valid9.0%),432 shears(130 valid30.1%),45 scalings, rowGL/sign, random multis: **no lower Rphi**; b* margin.401911097314; no Rphi≤0; no all-n proof |

## 0. Canonical invariants A / B / C

All three rank3,D47,Z2.4159773526158603,hitting342bad0,sign stabilizer2/orbit256,weight hist `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`, MI cuts k=3,4 (rA2,rB3) MI2ln7 and k=6 (3,3) MI3ln7 — all positive, nonproduct standalone. Full D-based stats/Rphi/R2/RJ/Rfull:
* **A (Kopt rows given):** canonical pivots **[0,2,4]**, free [1,3,5,6,7,8], degrees18; Rphi **.4189652872167102**,R2**.14275656579235085**,RJ**.08720945371309319**,Rfull−.12452324283567884,Z2.4159773526158603,Ea3.0431395869292017,target1.791991106855651,Cfull.18872433680952672; gap .276208721424359; per .0465516985796345; **b* margin .40191109731368946>0**; Iq9.00136588136487,ratio21.484753405617838.
* **B (known tie rows):** same canonical pivots[0,2,4],same free/degrees, D47,same stats exactly .4189652872167102/.14275656579235085/.08720945371309319, margin/Iq same. Digest differs; simple invariants weight hist,col signature,pair-support multiset all identical.
* **C (identity rows):** canonical pivots[0,1,4],free[2,3,5,6,7,8],degrees18,D47,same weight hist/col signature/pair support. Identity order Rphi **.42467343680296143**,R2.1420959134556723,RJ.09119397710386967,Rfull−.12452324283567884,margin .4073697751921388,Iq9.00136588136487,ratio21.195971071629078 (worse Rphi at identity).
* **Inequivalence evidence:** canonical PG(2,7) projective point multiset over rowGL3+column permutations:
  A = {0,0,1 ×3; 0,1,0; 0,1,1; 1,0,0; 1,0,3; 1,4,2; 1,5,2};
  B = C = {0,0,1 ×3; 0,1,0; 0,1,1; 1,0,0; 1,0,3; 1,1,6; 1,3,5}.
  A differs from B/C at two projective points ⇒ **A is inequivalent to B (and C) under rowGL+coordinate permutation even ignoring signs**; B and C share canonical projective configuration ⇒ related by rowGL/column permutation/signs, and order perm [0,2,1,3,4,5,6,7,8] makes C attain the same .418965 best (see DP). Thus A vs B is genuine inequivalent tie at identity; B/C represent same structure in different order/presentation.

## 1. Complete order structures — exact all 9! DP

Subset-transition increments inc(S,j) (prefix set S, next coord j) computed from D; Held–Karp DP over 2^9 subsets finds **exact global minimum over all362,880 coordinate orders** for Rphi,R2,RJ separately (additive transition costs); verified transition increments. Results:
* **A:** best Rphi **.4189652872167102 at perm [0,1,2,3,4,5,6,7,8] — current identity order is already global Rphi optimum over all9! orders; no order lowers Rphi.** Best R2 **.032853768705292774** at perm[0,1,5,3,2,4,6,7,8] (much lower than base .142756 at Rphi cost); best RJ **−.04045772602630815** at perm[0,1,3,5,2,4,6,7,8].
* **B:** same global min Rphi .4189652872167102 at identity; best R2 .032853768705292774 at [0,1,7,3,2,4,5,6,8]; best RJ −.04045772602630815 at [0,1,3,7,2,4,5,6,8].
* **C:** global min Rphi .4189652872167102 at perm **[0,2,1,3,4,5,6,7,8]** (so identity .424673 not optimal; C reaches same record after order swap); best R2 .032853768705292774 at [0,2,7,3,1,4,6,7,8]; best RJ −.04045772602630748 at [0,2,3,7,1,4,5,6,8].
Conclusion: all three share same global Rphi minimum .4189652872167102 and same best R2/RJ values (within e−15) at different orderings; A identity already optimum. Order cannot lower below .418965 for A/B/C.

## 2. Gauge + exhaustive structural probes on A

Full D MITM4+5/hitting342 per candidate.
* rowGL6/6 valid D47 exact ties .4189652872167102; sign4/4 valid D47 exact ties; no lower.
* **all45 scalings (9 cols × a=2..6):9 valid only a=6 sign flips, non-sign valid0**; D47; no lower.
* **exhaustive single-column replacements:** 3078 rank3 alternatives (each col, v∈F7^3, rank3); **277 valid hit (9.0%),2801 invalid**; valid D range **37–51**; **min valid Rphi ties base .4189652872167102; lower_Rphi0**; other valid worse; **min valid R2 .03923064850964231** at col4 v=[1,5,5] (or [6,2,2]),D45,Rphi.456913163835,RJ−.008661608725,Rfull−.094499834956 (R2/RJ lower at Rphi cost); next minR2 .0540999 at col8 v=[2,2,1],D41,Rphi.495247.
* **exhaustive single-column shears:** 432 total; **130 valid (30.1%),302 invalid**; valid D range **39–51**; **min valid Rphi ties base .4189652872167102; lower0**; best ties at e.g dst0/src1/c3,D47; min valid R2 **.0694417122335762** at dst4/src0/c2,D47,Rphi.467353149460,RJ.009594243002,Rfull−.144715240719 (R2 lower at Rphi cost).
* **double replacements sample100:**1 valid/99; cols[5,8],D49,Rphi.647768040503,R2.379918581111,RJ.266025066390 — worse.
* **3-column consecutive block sample20:**0/20 valid.
* **No lower Rphi candidate found** in exact order DP nor exhaustive/scalar/structural probes.

## 3. Propagation if lower n9 found Δ>0

Current new n9 Kopt A Rphi .4189652872167102. If lower by Δ>0:
* n9 itself new record.
* **n30=n21(D7721)⊕n9 from1.3658630973848302 lowers by Δ** (rank10,D=7721×Dnew,Z product).
* **n48 current2.186011801045 lowers by Δ** (parent current n48; rank/D/Z apply as additive block).
* **n51 current2.3127609075529483 lowers by Δ** (rank17,D=7721²×Dnew,Z product).
Other current records unaffected unless n9 enters alternatives. No lower found, so no actual propagation.

## 4. Bounds / guidance

* Rphi≥R2 strict gap .276208721424; b* margin .401911097313>0; Iq ratio21.484753405618; no Rphi≤0 candidate; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
* Guidance: A current order globally optimal for Rphi among all9!; no order or exhaustive single-column replacement/shear lowers; hitting harsh: single replacements9.0% valid, shears30.1%, double1%, triple0; rowGL/sign exact gauges; non± scalings invalid. Seek multi-entry/anneal/multi-column coordinated edits/crossover/nonproduct twists or use R2/RJ-optimized orders (best R2 .03285 vs base .14276) for additive R2-oriented tracks; A vs B genuine inequivalent tie at identity, B/C projectively equivalent with C needing order [0,2,1,...] to tie; D47 nonproduct all MI cuts positive. Next lower n9 would lower n30,n48,n51 directly.

## 5. Files

* `scripts/01_kopt_theory.py` → `outputs/01_kopt_theory.json` — invariants A/B/C, D weight hist/digests/col signatures/pair support/projective canonical; exact all9! DP; probes/exhaustive replacements/shears/scalings/rowGL/sign/random multis; summary; propagation.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict

**Verified/computed:** A/B/C invariants: D47,rank3,hit342bad0,Z2.4159773526158603,weight hist,stabs/orbits,MI cuts all positive; A/B Rphi.4189652872167102,R2.14275656579235085,RJ.08720945371309319,Rfull−.12452324283567884,margin.40191109731368946,Iq9.00136588136487,ratio21.484753405618; C identity .424673436803 worse but DP order [0,2,1,3,4,5,6,7,8] ties A/B; A vs B/C inequivalent via projective canonical. **Exact all9! DP:** global min Rphi .4189652872167102 for A/B/C; A identity optimal; best R2 .032853768705,RJ−.040457726026 at other perms. **Probes A:** rowGL6/sign4 exact ties;45 scalings sign9/non-sign0; exhaustive3078 replacements277 valid(9.0%) D37–51 minRphi=base tie no lower,minR2.039231; exhaustive432 shears130 valid(30.1%) D39–51 minRphi=base tie no lower,minR2.069442; replace2 1/100 valid worse,replace3 0/20. **No lower Rphi**. **Limits:** exhaustive single-column only; multi-column random sample; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
