# Pod S / W3 Phase 87 — gauge/structural theory + full-kernel probes on CURRENT n9C1 D41 (rank3,Rphi .429682791149131)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase87, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase87/pod_s_spectral/w3_n9_gauge_theory/` only |
| status | phase-87 complete; baseline D41 reproduced; rowGL8/sign4 exact ties; all36 single swaps no lower Rphi; random50 perms worse; non± scalings0/10; replace1 10/100 valid (ties best, no lower); replace2 1/50 valid, replace3 1/20 valid worse; shears53/100 valid (ties best, no lower); b* margin .416840954663>0; no Rphi≤0; no all-n proof |

## 0. Baseline / structure

K9 exact rows/Phase79 w4 n9_C1; canonical RREF **pivots [0,1,6]**, free columns [2,3,4,5,7,8] (6 free; RREF degrees3×6=**18**); rank3; hitting342 bad0; **sign stabilizer exact2** ⇒ orbit2^9/2=**256**.
MI cuts k|9−k (rA|rB): k=3(2,3)2ln7; k=4(2,3)2ln7; k=6(2,3)2ln7. **All cuts positive ⇒ nonproduct standalone; no direct-sum factor.** D41 not a product kernel.

Full D direct MITM4+5/trie:
**D=41**,Z2.4159773526158603,Ea2.901287858253707,target1.7084599282760005,Cfull.18988901942754208; **Rphi.4296827911491303** (task.429682791149131 diff~7e−16),**R2.2614514876514813**,RJ.20262957313766883,Rfull−.04714444252055783; **gap.16823130349764903**; per-symbol **.0477425323499034**.
Full EC/Elog/Ephi/EC2 arrays in JSON; **b* margin=.41684095466321924>0** (matches Phase54 common margin); **Iq=9.08489705994452**,ratio**21.143264862081523**.

## 1. Gauge classification

* **rowGL3 (A∈GL3(F7)): exact gauge.** 8 random invertible A full MITM+full hitting342: all D41,Rphi ties .4296827911491303, no lower.
* **Column sign flips ±1: exact gauge.** 4 random sign full: D41 exact ties .4296827911491299–.4296827911491303, no lower.
* **Column permutations: order-only gauge.** All **36** single transpositions (9 choose2=36) from identity: **none lower Rphi**; best tie base .4296827911491303 (swap[4,5]); **min R2 .11362032469354078** at swap[2,5],Rphi.491751484523404,RJ.079185528764 (R2/RJ huge lower at Rphi cost); Rfull−.04714444252055783 invariant. 50 random full perms best Rphi **.442802655509**, all worse. Identity is single-swap Rphi local optimum.
* **Nonzero scalings a∈F7*\{±1}: not hitting gauge.** 10 random single-column non± scalings 0/10 valid; only ±1 preserve hitting generally.
* **Structural replacements/shears** change D/code; hitting filter; none lower Rphi in sample.

## 2. Full-kernel probes (D MITM4+5, full hitting342)

* rowGL8/8 valid D41 exact ties; sign4/4 valid D41 exact ties.
* orders: all36 swaps no lower; minR2 swap[2,5] .113620324694; random50 min.442802655509.
* non± scalings10:0/10 valid.
* **single-column replacements (100):10 valid/90 invalid (10%)**, valid D range33–43; **best Rphi ties base .4296827911491303** (trial56 col2,D41 and trial83 col6,D41; R2/RJ equal base at print precision); remaining valid .460135–? >base (trial91 col2,D37,Rphi.460135,R2.275435; trial93 col7,D33,Rphi.500883,R2.187716,RJ.166159 — R2/RJ lower at Rphi cost); no lower Rphi.
* **double-column replacements (50):1 valid/49 invalid (2%)**: trial33 cols[5,6],D49,Rphi.647898214295,R2.455076687906,RJ.314744050852 — worse.
* **3-column consecutive block replacements (20):1 valid/19 invalid (5%)**: trial15 cols[6,7,8],D43,Rphi.579579097445,R2.332804617742,RJ.261340067547 — worse.
* **column shears K[:,j]+=cK[:,k] (100):53 valid/47 invalid (53%)**, valid D range33–43; **best Rphi ties base .4296827911491299/.4296827911491303** at trial32 dst3/src0/c1,D41 and trial9 dst5/src2/c3,D41 (R2/RJ equal base at print precision); present many valid ties at D41 e.g trial68/7/17/18/33/61 .444992984439,D41; no lower; minR2 equals? min shear R2 .187716042564 at trial20/96 dst8/src7/c4,D33,Rphi.500883>base (R2 lower at Rphi cost); next .237254733897 at dst6/src2/c1,D39,Rphi.504490. **No shear lower Rphi; structural minR2 .187716<base but at higher Rphi.**
* No lower Rphi candidate found.

## 3. Additive propagation threshold for C=n9C1 improvement Δ

* **n9 itself** new record for any Δ>0.
* **n30 = M21+C current Rphi 1.3765806013172502**; any C improvement Δ>0 lowers M+C by Δ. However **current n30 additive min is B²=2×.6874849560509868=1.3749699121019736**; M+C beats B² iff Δ > **.0016106892152766** (1.3765806013172502−1.3749699121019736). If Δ greater, new n30 record Rphi=1.3765806013172502−Δ, rank10 (7+3), D=7721×Dnew, Z=7.832192218161073×Znew, target/Ea/Cfull product, R2/RJ/Rfull additive with M21; if Δ≤threshold M+C still improves but remains above B².
* **Other current records unaffected by C alone:** n33=M+A,n36=M+B,n39=M+N,n42=M²,n45=M²+L,n48=M²+F,n24=M+L do not contain C; unchanged unless C enters alternatives.
* Factor per-symbol current: M21 .045090373 best,N .045563817,B .045832330,A .046590690,C .047742532,F .049474567,L .050830221. C improvement has leverage on n30 only beyond .00161 threshold.

## 4. Bounds / guidance

* Only structural edits outside rowGL/sign/permutation can lower Rphi; rowGL/sign exact; random permutations raise Rphi; all36 swaps tie best; minR2 swap[2,5] huge R2/RJ reduction at Rphi cost.
* Hitting filter moderate: non±0/10,replace1 10/100,replace2 1/50,replace3 1/20,shears53/100. Structural valid D33–49; best Rphi ties base (replacements/shears D41) but **no lower**; other valid worse; minR2 .187716 at Rphi.500883>base. D41 nonproduct all MI cuts positive.
* Rphi≥R2 strict gap.168231303498; b* margin.416840954663>0; Iq ratio21.143264862082; no Rphi≤0; baseline Rphi .429682791149 is itself n9 record; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 5. Files

* `scripts/01_n9_gauge.py` → `outputs/01_n9_gauge.json` — baseline full stats; MITM4+5/hitting342; rowGL/sign/all36 swaps/random50 perms/scalings/replacements/shears; summary; threshold.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict

**Verified/computed:** baseline D41,Z2.4159773526158603,Ea2.901287858253707,target1.7084599282760005,Cfull.18988901942754208,Rphi.4296827911491303,R2.2614514876514813,RJ.20262957313766883,Rfull−.04714444252055783,gap.16823130349764903,per.0477425323499034,b* margin.41684095466321924,Iq9.08489705994452,ratio21.143264862081523;sign stab2/orbit256;all MI cuts positive nonproduct. **Gauge/probes:** rowGL8+sign4 exact ties; all36 swaps no lower(best tie[4,5]); random50 min.442803; non± scale0/10; replace1 10/100 valid(D33–43,bestRphi ties base),replace2 1/50 valid(D49,.647898),replace3 1/20 valid(D43,.579579); shears53/100 valid(D33–43,bestRphi ties base,minR2.187716 atRphi.500883); **no lower Rphi**. **Limits:** finite random sample; no exhaustive structural search; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
