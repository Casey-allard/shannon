# W3 Phase-72 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase72, tree-6be26c8968d658d3). **Scope:** only `runs/phase72/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Structures/ranks/symmetry

**N=n18new D2069:** pivots[0,1,2,3,5,9],rank6,MI(9|9)=5ln7; D2069,Rphi.8201487036600299,R2.5210083565049737,gap.299140347155,b* margin.767503866191,Iq17.841640005434,ratio21.754152541.

**n21=N⊕L3:** K21=[K18 padded last3 zeros; row(0^18|1,2,3)]; rank7; **pivots[0,1,2,3,5,9,18]**, free[4,6,7,8,10,11,12,13,14,15,16,17,19,20], RREF degrees7×14=**98**; partition18|3 rankA6,rankB1,k7 ⇒**MI(18|3)=0 product**; zero cols0. Sign stabilizer N block{±I18}(2)×L-line{±I3}(2) ⇒**stab4**, orbit2^21/4=**524288** (block-product reasoning).
Reproduced D**6207**,Z7.8321922181610715,rank7,hitting823542 bad0; **Rphi.9726393666136804**,**R2.6022595675936267**,RJ.4528014371602320,Rfull−.2848833361462903,Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516; **gap.370379799020054**,per.046316160315.
EC=EC_N18+[.587847183,1,1]; Elog=Elog_N+[.531288258,0,0]; Ephi=Ephi_N+[.602527710,0,0]; h=h_N+[.452515361,−.150012349,−.150012349]; gap levels additive sum.370379799020; full arrays JSON. Iq=20.989388621169,ratio21.579826338147.

**n24=N⊕K6min:** K24=[K18 padded last6 zeros; K6min rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] padded18 zeros]; rank8; **pivots[0,1,2,3,5,9,18,19]**, free[4,6,7,8,10,11,12,13,14,15,16,17,20,21,22,23], RREF degrees8×16=**128**; partition18|6 rankA6,rankB2,k8 ⇒**MI(18|6)=0 product**; zero cols0. Sign stabilizer N block2×K6 block**2** (computed exact,K6 orbit32) ⇒**stab4**,orbit2^24/4=**4194304**.
Reproduced D**22759**,Z10.509473441956603,rank8,hitting5764800 bad0; **Rphi1.1169961080013877**,**R2.6929631464545368**,RJ.5174412455216435,Rfull−.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567; **gap.424032961547**,per.046541504500.
EC=EC_N18+[.556706434,.591846535,.924794925,1,1,1]; Elog=Elog_N+[.585717227,.528095228,.100601434,0,0,0]; Ephi=Ephi_N+[.635317067,.597294029,.106713220,0,0,0]; h=h_N+[.469981475,.447281?,−.093012914,−.150012349,−.150012349,−.227378138] see JSON exact; negative N7,9–18 and F level21; positive1–6,8,19,20. Iq=23.994693945084,ratio21.481448120725.
b* margins additive: n21=.767503866191+.152485126292=**.919988992483>0**; n24=.767503866191+.296565517517=**1.064069383709>0** (F margin computed from F EC/EC2). Positive; no universal proof.

## 2. Local factor probes/order

**n21 line:** all49 lines with firstcoord1 tested; only**8 hitting lines**, **all identical Rphi.152490662954,R2.081251211089,D3**; current L=[1,2,3] best/tied. No line entry improvement.
**n24 K6:** all72 single-entry changes to K6 rows tested; **25 hitting-valid**, best Rphi=base**.2968474043413578**, none lower; local optimum.
**N single-entry:** Phase71 60 trials28 hitting,2 equal,26 worse,none lower; N changes preserve product hitting; no single-entry N gain.
**Full random orders:** n21 random Rphi min**1.319635**,max1.577739 vs identity .972639,minR2 .847392; n24 min**1.496413**,max1.772402 vs identity1.116996,minR2 .930086. Product interleavings preserving internal factor order invariant; arbitrary reorder within N/K6 changes Rphi/R2 and raises Rphi strongly; identity favorable. Order local swaps/hillclimb still candidate.
**Shears/twists:** not exhaustively probed; nonproduct coupling could go below additive sums; only nonproduct beats sum.

## 3. Moves/guidance

1. Improve **N factor** best lever: per-symbol N.045563817<B.045832330<A.046590690<C.047742532<F.049474567<L.050830221; N local single-entry none lower; deeper multi-entry/anneal/hitting repair/row adds/crossover from D2069; N gains propagate n18/n21/n24; near-det7 .898,8 .741,9 .880; h negatives7,9–18; order polish crucial in N discovery.
2. Partners: n21 L worst per-symbol .050830, all hitting F7^3 lines equal .152491—no line improvement; must improve N or nonproduct N/L coupling. n24 K6 .0494746 second-weakest, local single-entry no lower; global K6 search or other partner; current N+F best n24 (B+C1.117168 close,A²1.118177).
3. Order polish: identity best sampled; continue local swaps/insertions/DP around identity; random far reorders raise Rphi; target/D/Rfull invariant; Rphi/R2 order-dependent.
4. Nonproduct shears/twists on21D/24D, rank7/8 hitting planes, crossovers N with B/A; hitting checks823542/5764800 expensive; product baseline.
5. Bounds/track: Rphi≥R2 strict gaps.370380/.424033; b* margins .919989/1.064069 positive; Iq ratios21.58/21.48; no universal Iq≤C Rphi. Rphi≤0 needs avg h≤0; products negative N levels offset positive N+partner; n21/n24 positive; no candidate; Rphi≤0⇒R2≤0.
6. n9 absolute: n21 needs**.542956575465(55.82%)** cut; n24 needs**.687313316852(61.53%)**; per-symbol .046316/.046542>N .0455638 but <n9 .0477425; no theorem/no evidence.

## Files

- `scripts/01_products_probe.py` → `outputs/01_products_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** n21=N⊕L3 rank7,pivots[0,1,2,3,5,9,18],free14,degrees98,MI0,D6207,Z7.8321922181610715,Rphi.9726393666136804,R2.6022595675936267,RJ.4528014371602320,Rfull−.2848833361462903,Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516,gap.370379799020,per.046316160315,b* margin.919988992483,Iq20.989388621169,ratio21.579826338147; full EC/Elog/Ephi/h; stab4/orbit524288 expected. **n24:** rank8,pivots[0,1,2,3,5,9,18,19],free16,degrees128,MI0,D22759,Rphi1.1169961080013877,R2.6929631464545368,RJ.5174412455216435,Rfull−.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567,gap.424032961547,per.046541504500,b* margin1.064069383709,Iq23.994693945084,ratio21.481448120725; stab4/orbit4194304 expected. **Probes:** all8 hitting lines identical .152490663; K6 72 mutations25 hitting none below .296847404; N probe none lower; random orders much worse. **Limits:** no full-matrix n21/n24 single-entry/shear exhaustive; no lower found; no theorem forbids; no Rphi≤0/all-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
