# W3 Phase-87 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase87, tree-6be26c8968d658d3). **Scope:** only `runs/phase87/pod_s_spectral/w3_n9_gauge_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Structure/baseline
K9 exact rows/Phase79 w4 n9_C1; canonical pivots[0,1,6],free[2,3,4,5,7,8],degrees18,rank3,hitting342 bad0,signstab2/orbit256. MI cuts k|9−k:3(2,3)2ln7;4(2,3)2ln7;6(2,3)2ln7—**all positive, nonproduct standalone; no direct-sum factor**.
Full D41,Z2.4159773526158603,Ea2.901287858253707,target1.7084599282760005,Cfull.18988901942754208,**Rphi.4296827911491303,R2.2614514876514813,RJ.20262957313766883,Rfull−.04714444252055783,gap.16823130349764903,per.0477425323499034,b* margin.41684095466321924,Iq9.08489705994452,ratio21.143264862081523.** EC/Elog/Ephi arrays JSON.

## Gauge/probes (full D MITM4+5/full hit342)
- rowGL8/8 valid D41 exact ties; sign4/4 valid D41 exact ties — no lower.
- Order: **all36 single swaps** no lower Rphi; best tie base .4296827911491303; **minR2 swap[2,5] R2.11362032469354078 atRphi.491751484523404,RJ.079185528764**; Rfull invariant. 50 random perms bestRphi.442802655509 all worse.
- non± scalings10:0/10 valid.
- replace1 100: **10 valid/90 invalid(10%)**,D33–43; **bestRphi ties base .4296827911491303** at trial56 col2,D41 & trial83 col6,D41 (R2/RJ equal base); other valid worse (.460135–>.562579); trial93 col7,D33 Rphi.500883,R2.187716,RJ.166159 lower R2 atRphi cost. No lower Rphi.
- replace2 50:1 valid trial33 cols[5,6],D49,Rphi.647898214295,R2.455076687906 worse.
- replace3 consecutive-block20:1 valid trial15 cols[6,7,8],D43,Rphi.579579097445,R2.332804617742 worse.
- shears100: **53 valid/47 invalid(53%)**,D33–43; **bestRphi ties base .4296827911491299/.4296827911491303** at trial32 dst3/src0/c1,D41 & trial9 dst5/src2/c3,D41; many ties D41 .444992984439; minR2.187716042564 at trial20/96 dst8/src7/c4,D33,Rphi.500883>base; next .237254733897 at dst6/src2/c1,D39,Rphi.504490. **No shear lower Rphi**; structural minR2<base only at higher Rphi.
- **No lower Rphi candidate** found.

## Additive threshold for C=n9 improvement Δ
- n9 itself new record any Δ>0.
- **n30=M21+C current1.3765806013172502** improves by Δ any Δ>0, but current n30 additive min is **B²=1.3749699121019736**; need **Δ>.0016106892152766** to beat B². If so new n30 Rphi=1.3765806013172502−Δ,rank10(7+3),D=7721×Dnew,Z=7.832192218161073×Znew,target/Ea/Cfull product,R2/RJ/Rfull additive with M21. Otherwise M+C still improves but remains above B².
- Other current records n33=M+A,n36=M+B,n39=M+N,n42=M²,n45=M²+L,n48=M²+F,n24=M+L unchanged unless C enters alternatives.
Factor per-symbol: M21 .045090373 best,N .045563817,B .045832330,A .046590690,C .047742532,F .049474567,L .050830221. C high-leverage only n30 beyond threshold.

## Bounds/guidance
Rphi≥R2 strict gap.168231303498;b* margin.416840954663>0;Iq ratio21.143264862082;no Rphi≤0; baseline n9 record; no theorem/no evidence/no all-n/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural edits outside rowGL/sign/perm can lower Rphi; hitting moderate(non±0/10,replace1 10/100,replace2 1/50,replace3 1/20,shears53/100); structural D33–49,best Rphi ties base,no lower; minR2.187716 atRphi.500883>base; seek structured shears/replacements/multi-entry/anneal/row adds/crossover; D41 nonproduct all cuts positive; C improvement lowers n30 only beyond .00161 threshold.

## Files
README.md,submission.md/json,scripts/01_n9_gauge.py,outputs/01_n9_gauge.json.
