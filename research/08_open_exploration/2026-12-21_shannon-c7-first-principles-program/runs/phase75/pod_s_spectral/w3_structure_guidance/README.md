# Pod S / W3 Phase 75 — n24 = n21new(D7633)⊕L3 new record 1.113170394695; direct product verification, structure, additive variants, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase75, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase75/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-75 complete; n21new D7633 reproduced; direct product n24=M⊕L3 D22899,Z10.509473441956604,Rphi1.1131703946954552,R2.7010905112051855,RJ.5174854656296652,Rfull−.412892279045729; additivity verified ~1e−15; EC concat exact; new n24 record beats old1.1169961080013877 by.003825713306; variants n27/n30 worse than current; b* margins positive; no Rphi≤0; no all-n proof |

## 0. Current n21new D7633 reproduced / structure

K21 rows given; canonical pivots [0,1,2,3,4,5,13]; free [6,7,8,9,10,11,12,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=98); rank7; rank first9=6,last12=7 ⇒ MI(9|12)=6ln7 (MI10|11=6ln7); zero cols0; sign stabilizer exact2/orbit2^21/2=1048576.

PodE n21_lib full MITM/trie:
* **D=7633**, Z=7.832192218161073, E[a]=7.539485984017253, target=4.43972136265206, Cfull=.01934003706397179; **Rphi=.9606797317418057**, **R2=.6198393001165323**, RJ=.43623425454101294, Rfull=−.4941434901343822; **gap=.340840431625273**; per-symbol **.045746653892**.
* EC=[.50941793,.55917868,.53311510,.52622549,.55914359,.54591002,.60808885,.89931446,.74077834,.86244612,.89503166,1,1,1,1,1,1,1,1,1,1]: levels1–11 nondegenerate; **levels12–21 deterministic (10)**; near-det8 .899314,11 .895032,9 .740778,10 .862446.
* Elog=[.67448652,.58358176,.63006727,.64212156,.58307949,.61136048,.51631000,.13728422,.35511404,.18485084,.14130450,0…] sum=5.059560662769.
* Ephi=[.68369946,.63221798,.65944361,.66666856,.63263293,.66157372,.59764050,.14640816,.37122499,.19641920,.15247198,0…] sum=5.400401094394.
* gap Eφ−E(−lnC)=[.00921294,.04863623,.02937635,.02454700,.04955343,.05021324,.08133050,.00912394,.01611095,.01156837,.01116749,0…] sum=.340840431625.
* h=Eφ−Epnz L=[.49288158,.46688239,.48119430,.48520863,.46729734,.48687283,.37026236,−.05335845,.09656228,−.04315048,−.09828651,−.24169719,−.27643581,−.15001235,−.15001235,−.19976661,−.27361778,−.29257844,−.15001235,−.22737814,−.23017551]; sum=.960679731742=Rphi. Negative levels8,10–21; positives1–7,9.
* **b* margin=.902830752884>0**; **Iq=20.744778276529**, ratio **21.593854425259**.
* Old n21 D6207 .9726393666136804: new n21 D7633 improves .0119596348718747; target +.244610344638877, R2+.0175797325229065, gap−.0285393673947.

## 1. n24 = M(n21new D7633)⊕L3 direct product verified

K24 = M rows padded last3 zeros + row [0^21|1,2,3]; rank8; pivots [0,1,2,3,4,5,13,21] (assuming; L pivot at col21); partition21|3: rankA7,rankB1,k8 ⇒ **MI(21|3)=0 product**; sign stabilizer M block2 × L line2 =4; orbit2^24/4=4194304 (block-product reasoning). D=M_D×D_L: 7633×3=**22899**.

Direct product trie (D21×DL, weights additive) computed:
* **Z=10.509473441956604** (Z_M7.832192218161073 × Z_L1.3418303776543588); **E[a]=8.303733947128453**, **target=4.889758409657778**, **Cfull=.011368986302899892** (Cfull_M.01934003706397179 × Cfull_L.5878471827791364); **Rphi=1.1131703946954552**, **R2=.7010905112051855**, **RJ=.5174854656296652**, **Rfull=−.412892279045729**; **gap=.412079883490270**; per-symbol **.046382099778977**.
* Additivity checks direct vs sum: Rphi diff −4.4e−16, R2 diff6.7e−16; EC concat M_EC+L [.587847183,1,1] diff3.3e−16. L stats: D3,Z1.341830377654,Rphi.152490662954,R2.081251211089,RJ.081251211089,Rfull.081251211089,target.450037047006,Ea.764247963111,Cfull.587847182779.
* EC full = M EC21 + [.587847183,1,1]; Elog=M Elog+[.531288258,0,0]; Ephi=M Ephi+[.602527710,0,0]; h=M h+[.452515361,−.150012349,−.150012349]; gap levels add; negative levels8,10–21,23,24; positives1–7,9,22.
* **b* margin additive = .902830752884+.152485126292=1.055315879176>0**. **Iq=20.744778276529+3.147748615739≈23.892526892268**, ratio≈23.892526892268/1.113170394695=21.463? (~21.46; below N 21.754 and n21new 21.594); no universal proof.
* **New n24 record:** Rphi1.1131703946954552 beats old n24 N⊕K6min1.1169961080013877 by **.003825713306**; old D22759→new D22899; vs old B⊕C1.117167747200 improves .003997352505; vs A²1.118176560579 improves .005006165884. R2 new .701090511205 vs old .692963146455 higher +.008127364751; gap new .412079883490 vs old .424032961547 shrinks .011953078057. per-symbol new .046382099779 vs old .046541504500 improves.

## 2. Additive variants from M / factor lattice

Factors per-symbol: **N=n18new .045563816870** < **M=n21new .045746653892** < B=n15final .045832330403 < A=n12new .046590690024 < C=n9C1 .047742532350 < F=n6min .049474567390 < L=H3 .050830220985. M now second-best per-symbol (between N and B).

Variants direct:
* **n24 M+L** =**1.1131703946954556**,D**22899**,R2 .7010905112051848, per .046382099778977 — **new n24 record**; current old n24 N+F1.1169961080013877,D22759 worse +.003825713306.
* **n27 M+F** =1.2575271360831635,D83963,R2 .7917940900660954,per .046575079114 — current n27 B+A1.246573236341,D86139 is better by .010953899742.
* **n30 M+C** =1.3903625228909366,D312953,R2 .8812907877680136,per .046345417430 — current n30 B²1.374969912102,D316969 better by .015392610789.
* **n42 M+M** =1.9213594634836113,D58,262,689,R2 1.2396786002330646,per .045746653892467 (=M per-symbol); exact additive product; not a claimed all-n record; per-symbol below B, above N.
* Other current: n21 M .960679731742 new n21 record; n18 N .820148703660; n15 B .687484956051; n24 M+L new; n27 B+A; n30 B². No further additive improvement for n27/n30 from M due partner quality (F/C per-symbol .04947/.04774 > M's gain vs N? compare); n24 M+L wins because replacing old N+F with M+L removes F(.04947) in favor of M(.04575) for 3 extra length and L(.05083) for3; weighted per improves.

## 3. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; M gap .340840431625; n24 gap .412079883490>0; strict; equality iff every conditional law uniform on support C=1/m a.s.; nonuniform EC ⇒strict.
* **b* margins:** M .902830752884>0; n24 additive1.055315879176>0; all known positive; no universal/all-n lower proof.
* **Iq:** M20.744778276529 ratio21.593854425259; n24≈23.892526892268 ratio≈21.463; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; M/n24 negatives (N-like levels8,10–21 + L/F negatives) offset positives (1–7,9 + L positive/H3 level22); Rphi .960680/1.113170>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
* n24 below n9 absolute .429682791149 needs **.683487603546 (≈61.4%)** cut from1.113170394695; M n21 below n9 needs .530996940593 (≈55.28%); no theorem forbids/no evidence. Per-symbol M .045746654,n24 .046382100 vs n9 .047742532; absolute n24 larger.
* No all-n proof; finite evidence only.

## 4. Guidance for w1/w2/w4

1. **n24 M+L new record 1.1131703946954552,D22899**; verified direct product/additivity/EC; keep as current n24 baseline. To lower n24 further: improve M factor (best lever: M per .045746654 second-best after N), order polish inside M (PodE current order optimized; product interleavings preserve internal order; arbitrary reorder M changes Rphi/R2), nonproduct 24D shears/twists/coupling (product additive; only nonproduct beats sum), or better partner than L per .050830 (weakest factor; all hitting F7^3 lines equal .152490663).
2. **Improve M (n21new D7633)** via deep multi-entry/anneal/hitting repair/order/row adds/crossover; M improvement propagates to n24 M+L and M+F/M+C/M². N remains best per-symbol .045563817; M second .045746654; B third .045832330.
3. Additive lattice current: n18 N .8201487; n21 M .9606797; n24 M+L1.1131704; n27 B+A1.2465732 (M+F worse1.2575271); n30 B²1.3749699 (M+C worse1.3903625); n42 M²1.9213595; products exact additive; compare partner quality when assembling.
4. Order: n24 product interleavings preserving internal factor order invariant; arbitrary reorder N/M changes Rphi/R2; current M/n21 order record optimized by PodE; local order hillclimb around M may lower n21 and propagate to n24.
5. Bounds/track Rphi≥R2 strict gaps .340840/.412080; b* margins .902831/1.055316 positive; Iq ratios21.594/~21.463; no Rphi≤0/all-n. No finite-only Θ claim.

## 5. Files

* `scripts/01_product75.py` → `outputs/01_product75.json` — n21new D7633 full stats/EC/Elog/Ephi/EC2/Epnz/h/gap/b*/Iq/ranks/sign; L stats; direct n24 product D218? D7633×3=22899 stats; additivity checks; EC concat; variants M+L,M+F,M+C,M²; old n24 comparison; n24 b* margin.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified/computed:** M=n21new D7633 rank7,pivots[0,1,2,3,4,5,13],free14,degrees98,MI6ln7,hitting823542 bad0,D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179,Rphi .9606797317418057,R2 .6198393001165323,RJ .43623425454101294,Rfull−.4941434901343822,gap.340840431625,b* margin.902830752884,Iq20.744778276529,ratio21.593854425259,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **n24 direct product verified:** D22899,Z10.509473441956604,Ea8.303733947128453,target4.889758409657778,Cfull.011368986302899892,Rphi1.1131703946954552,R2.7010905112051855,RJ.5174854656296652,Rfull−.412892279045729,gap.412079883490,per.046382099778977,b* margin1.055315879176,Iq ratio~21.463; additivity ~1e−15, EC concat diff3e−16; new n24 record beats old1.1169961080013877 by.003825713306. **Variants:** n27 M+F1.257527136083 worse than current B+A1.246573236; n30 M+C1.390362522891 worse than current B²1.374969912; n42 M²1.921359463484. **Limits:** no lower beyond M+L; no nonproduct24D/shear tested; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
