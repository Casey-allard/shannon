# W3 Phase-75 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase75, tree-6be26c8968d658d3). **Scope:** only `runs/phase75/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n21new M=D7633 reproduced

K21 rows given; pivots[0,1,2,3,4,5,13]; free[6,7,8,9,10,11,12,14,15,16,17,18,19,20] (14;RREF degrees98); rank7; rankA9=6,B12=7⇒MI(9|12)=6ln7 (MI10|11=6ln7); zero cols0; hitting823542 bad0; sign stab2/orbit1048576.
PodE n21_lib: **D7633**,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179; **Rphi.9606797317418057**,**R2.6198393001165323**,RJ.43623425454101294,Rfull−.4941434901343822; **gap.340840431625273**; per**.045746653892**.
EC=[.50941793,.55917868,.53311510,.52622549,.55914359,.54591002,.60808885,.89931446,.74077834,.86244612,.89503166,1…×10]: nondeg1–11, deterministic12–21(10); near-det8 .899314,11 .895032,9 .740778,10 .862446.
Elog sum5.059560662769; Ephi sum5.400401094394; gap levels sum.340840431625.
h=[.49288158,.46688239,.48119430,.48520863,.46729734,.48687283,.37026236,−.05335845,.09656228,−.04315048,−.09828651,−.24169719,−.27643581,−.15001235,−.15001235,−.19976661,−.27361778,−.29257844,−.15001235,−.22737814,−.23017551]; sum=Rphi; negatives8,10–21; positives1–7,9.
**b* margin=.902830752884>0**; **Iq=20.744778276529**,ratio**21.593854425259**.
Old D6207 .9726393666136804: improves .0119596348718747; target+.244610344638877,R2+.0175797325229065,gap−.0285393673947.

## 2. n24=M(D7633)⊕L3 direct product verified

K24=M rows padded3 zeros + row[0^21|1,2,3]; rank8; pivots[0,1,2,3,4,5,13,21]; partition21|3 rankA7,rankB1,k8⇒**MI(21|3)=0 product**; sign stab M2×L2=4/orbit4194304 (block reasoning). D=7633×3=**22899**.
Direct product D21×DL trie (weights additive):
**Z=10.509473441956604**,**Ea=8.303733947128453**,**target=4.889758409657778**,**Cfull=.011368986302899892** (Cfull_M.01934003706397179×.5878471827791364),**Rphi=1.1131703946954552**,**R2=.7010905112051855**,**RJ=.5174854656296652**,**Rfull=−.412892279045729**; **gap=.412079883490270**; per**.046382099778977**.
Additivity direct vs sum: Rphi diff−4.4e−16,R2 diff6.7e−16; EC concat M_EC21+[.587847183,1,1] diff3.3e−16. L stats D3,Z1.341830377654,Ea.764247963111,target.450037047006,Cfull.587847182779,Rphi.152490662954,R2/RJ/Rfull.081251211089.
EC full=M EC+[.587847183,1,1]; Elog=M Elog+[.531288258,0,0]; Ephi=M Ephi+[.602527710,0,0]; h=M h+[.452515361,−.150012349,−.150012349]; gap levels add; negatives8,10–21,23,24; positives1–7,9,22.
**b* margin additive=.902830752884+.152485126292=1.055315879176>0**; **Iq≈23.892526892268**,ratio≈21.46 (below N21.754/M21.594).
**NEW n24 record:** Rphi1.1131703946954552 beats old N+F1.1169961080013877 by**.003825713306**; oldD22759→newD22899; beats B+C1.117167747200 by.003997352505; A²1.118176560579 by.005006165884. R2 new.701090511205 vs old.692963146455 higher+.008127364751; gap new.412079883490 vs old.424032961547 shrinks.011953078057; per-symbol new.046382099779 vs old.046541504500.

## 3. Additive variants/factor lattice

Per-symbol: **N=n18new .045563816870** < **M=n21new .045746653892** < B=n15final .045832330403 < A=n12new .046590690024 < C=n9C1 .047742532350 < F=n6min .049474567390 < L=H3 .050830220985. M second-best per-symbol (between N and B).
- **n24 M+L**=**1.1131703946954556**,D**22899**,R2.7010905112051848,per.046382099779 — **new n24 record**; old N+F1.1169961080013877 worse+.003825713306.
- **n27 M+F**=1.2575271360831635,D83963,R2.7917940900660954,per.046575079114 — current B+A1.246573236341,D86139 better by**.010953899742**.
- **n30 M+C**=1.3903625228909366,D312953,R2.8812907877680136,per.046345417430 — current B²1.374969912102,D316969 better by**.015392610789**.
- **n42 M²**=1.9213594634836113,D58,262,689,R21.2396786002330646,per.045746653892467; exact additive; not claimed all-n record.
- Current records: n15 B.687484956051; n18 N.820148703660; n21 M.960679731742 new; n24 M+L1.1131703946954552 new; n27 B+A1.246573236341; n30 B²1.374969912102.
M+L wins n24 because replacing old N+F with M+L removes F(.04947) for 3 extra M length(.04575) plus L(.05083) for3; weighted per improves .0465415→.0463821. M+F/M+C lose n27/n30 due partner quality.

## 4. Bounds/Rphi≤0/limits

Rphi≥R2 strict; M gap.340840431625,n24 gap.412079883490; equality iff uniform conditionals.
b* margins M.902830752884>0,n24 additive1.055315879176>0; all known positive; no universal/all-n lower proof.
Iq M20.744778276529 ratio21.593854425259; n24≈23.892526892268 ratio≈21.46; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; M/n24 negatives offset positives; Rphi .960680/1.113170>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
n24 below n9 .429682791149 needs**.683487603546(≈61.4%)** cut from1.113170394695; M n21 below n9 needs.530996940593(≈55.28%); no theorem/no evidence. No all-n proof; finite only.

## 5. Guidance w1/w2/w4

1.**n24 M+L new record1.1131703946954552,D22899** verified direct product/additivity/EC; keep current n24 baseline. To lower: improve M factor, order polish inside M, nonproduct24D shears/twists/coupling, or better partner than L (weakest per-symbol .050830; all hitting F7^3 lines equal .152490663).
2. Improve M (n21new D7633) via deep multi-entry/anneal/hitting repair/order/row adds/crossover; M gains propagate to n24 M+L and M+F/M+C/M². N remains best per-symbol .045563817; M second .045746654.
3. Additive current: n18 N.8201487; n21 M.9606797; n24 M+L1.1131704; n27 B+A1.2465732 (M+F worse1.2575271); n30 B²1.3749699 (M+C worse1.3903625); n42 M²1.9213595. Products additive; partner quality matters.
4. Order: n24 product interleavings preserving internal factor order invariant; arbitrary reorder M changes Rphi/R2; current M order optimized by PodE; local order hillclimb around M may lower n21 and propagate.
5. Track Rphi≥R2 strict gaps.340840/.412080,b* margins.902831/1.055316 positive,Iq ratios21.594/~21.463; no Rphi≤0/all-n. No finite-only Θ claim.

## Files

- `scripts/01_product75.py` → `outputs/01_product75.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** M rank7,pivots[0,1,2,3,4,5,13],free14,degrees98,MI6ln7,hitting823542 bad0,D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179,Rphi.9606797317418057,R2.6198393001165323,RJ.43623425454101294,Rfull−.4941434901343822,gap.340840431625,b* margin.902830752884,Iq ratio21.593854425259,sign stab2/orbit1048576; EC/Elog/Ephi/h. **n24 direct product:** D22899,Z10.509473441956604,Ea8.303733947128453,target4.889758409657778,Cfull.011368986302899892,Rphi1.1131703946954552,R2.7010905112051855,RJ.5174854656296652,Rfull−.412892279045729,gap.412079883490,per.046382099778977,b* margin1.055315879176,Iq ratio~21.463; additivity~1e−15,EC concat3e−16; **new n24 record beats old1.1169961080013877 by.003825713306**. **Variants:** n27 M+F1.257527136083 worse current B+A1.246573236; n30 M+C1.390362522891 worse current B²1.374969912; n42 M²1.921359463484. **Limits:** no lower beyond M+L; no nonproduct24D/shear tested; no Rphi≤0/all-n; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
