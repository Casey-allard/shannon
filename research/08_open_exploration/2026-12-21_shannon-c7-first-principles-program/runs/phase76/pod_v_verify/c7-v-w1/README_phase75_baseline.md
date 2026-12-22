# c7-v-w1 — Phase-75 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 75 (goal round 74), timeline solve-phase75, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase75/pod_v_verify/c7-v-w1/; phase0–74 read-only. Pinned env as assigned. Baseline docs README_phase74_baseline.md, submission_phase74_baseline.md; phase74 hash baseline outputs/phase74_hashes_baseline.json.

## Answer — NEW n24 R_phi record `1.113170394695473` from n21 D7633 ⊕ line

Own full direct evaluation of block-diagonal K24 = [K21 D7633 rows |0,0,0] + [0^21|1,2,3], canonical K21 from brief. Own RREF / independent full-kernel MITM / complete product trie / brute chunked all nonzero:
- **rank8, pivots [0,1,2,3,4,5,13,21], hitting bad0/5764800, D22899 (=7633·3), Z10.509473441956603, Ea8.303733947128453, target4.8897584096577775, Cfull.011368986302899895, R_phi `1.113170394695473`, R2 `.70109051120519` >0, RJ `.5174854656282539`, R_full `−.412892279045729`, H−L2.3522770829636175.**
- Independent agreement: w4 clean Rphi `1.1131703946954694`,D22899,brute all5764800 bad0; w5 independent `1.1131703946954703`,D full-kernel MITM22899 equals Cartesian, hist same, brute full bad0; PodS w5 `1.1131703946954623`; own additive sum `1.1131703946954623`; full−sum diff1.07e−14. Brief's expected ~1.1131703946948 is rounded low ~e−12; own full authoritative.
- Full K/EC/hist/walls in `outputs/own_propagation_phase75.json`, `outputs/propagation_phase75_audit.json`.

### Factor own validations
- **n21 D7633 canonical brief rows:** own rank7,pivots[0,1,2,3,4,5,13],hitting bad0/823542,D7633,Z7.832192218161072,Ea7.539485984017253,target4.43972136265206,Cfull.019340037063971794,R_phi `.9606797317418119` (brief .9606797317418057–.7420659 e−14 rounding),R2 `.6198393001165208`,RJ `.43623425453919396`,Rfull `−.4941434901343822`. **Not stale ordered D7317/.967705, not PodS .964476, not n15/n18**; correct current D7633 structural final.
- **Line L=(1,2,3):** own rank1,D3,hitbad0/6,Z1.341830377654359,Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362,R_phi `.1524906629536505`,R2=RJ=Rfull `.08125121108865302`. Matches brief.

### Additivity & old-vs-new tradeoffs
- D exact product7633·3=22899; Z product10.509473441956603; Cfull product.011368986302899895; R_phi/R2/RJ/Rfull/Ea/target additive. Full minus sum: R_phi1.07e−14,R2 1.62e−14,RJ4.07e−13,Rfull1.67e−16,Ea0,target0,Z0,Cfull0.
- **Old n24 own record:** R_phi1.1169961080013708,R2 .6929631464544892,RJ .5174412455222273,Rfull−.317963436156397,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486569,D22759,rank8. Brief range .00138–.00145 matches within e−13.
- **New beats old R_phi by `.0038257133058978` (~`.3425%`) — NEW n24 R_phi record; positive far above n9 `.429682791149` by `.683487603546`; no R_phi≤0.**
- **NOT Pareto all:** **R2 regresses upward +`.0081273647507008`** (old `.6929631464544892` better; new `.70109051120519`, still positive); **RJ slightly regresses upward +`.0000442201060266`** (old `.5174412455222273` better); **Rfull improves more negative by −`.094928842889332`** (new `−.412892279045729` vs old `−.317963436156397`); Ea/target rise (+`.173498965328059`/ +`.102167052820037`); Cfull improves lower by −8.2589649587e−05; D increases +140 (22899 vs22759); Z/H−L unchanged. R_phi/Rfull record only, not all-relaxation improvement.

## Worker audit / anomalies
- **PodV w4 clean:** D22899, Rphi1.1131703946954694,R2 .7010905112052201,RJ .5174854656283534,Rfull−.412892279045729; full brute5764800 bad0; comparisons match own tradeoffs. **PodV w5 independent:** rank8,piv[0,1,2,3,4,5,13,21],hitbad0/5764800,D=full-kernel MITM22899,D sets equal/hist same,Rphi1.1131703946954703,R2 .7010905112052201,RJ .517485465628436,Rfull−.412892279045729; matches own within e−13. **PodS w5:** rank8,D22899,Rphi1.1131703946954623,R2 .7010905112052095,RJ .5174854656284653 matches own; hitting structural direct-sum (not full brute there). **PodS w1 build:** correct K24,D=MITM12_12=MITM13_11=Cartesian22899,rank8; values match. 
- **PodS w2:** correct D22899/rank8/candidate; **φ-grid rounding makes its direct compact Rphi1.1131703946941842 and additive1.1131703946944635 lower by e−12/e−13 vs own full1.113170394695473 and own additive sum; these are rounding artifacts NOT genuine lower records; use own full.** Other additive variants n27+N+K6min1.257527,n30+N+n9C1 1.390363,n33+N+n12 1.519768,n36+N+n15 1.648165,n42 N²1.921359 etc all higher; **no other n24 lift candidate.**
- **PodE:** no genuine search/lower candidate outputs captured—baseline verification only at snapshot. No stale factors/raw-order/pivots/int64/overflow/subset bug: full MITM D22899 and full brute all5764800 bad0, hist has 24 weights; old D22759 both full; no kernel truncation (Phase72 error not repeated). n21 old targets ordered D7317/.967705,PodS .964476,n15/n18 not used in new K24. No Rphi≤0.

## Verdict/carried
Finite additive tensor construction/checks **not global proof/no all-n positivity/no Θ**; no R_phi≤0; R2 positivity already dead finite; R_phi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, n21 `.9606797317418119` D7633, **n24 `1.113170394695473` D22899**.

## Receipts
outputs/selftest_phase75.json,outputs/phase75_claim_audit.json,outputs/propagation_phase75_audit.json,outputs/own_propagation_phase75.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
