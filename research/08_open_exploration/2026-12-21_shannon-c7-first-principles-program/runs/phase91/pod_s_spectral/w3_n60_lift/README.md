# Pod S / W3 Phase 91 — verify refreshed-DP additive record n60=n21(D7721)²⊕n18new(D2069)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase91, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase91/pod_s_spectral/w3_n60_lift/` only |
| status | phase-91 complete; n21 D7721 and n18 D2069 direct factors hit0; explicit blockdiag(n21,n21,n18) rank20,D123,341,037,029,Z358.0571846876637; additive n60 Rphi2.7139443239962673 (task expected2.713944323996245; ~2.2e−14 rounding); DP min length60 including new n9 =M²+N (same); no prior explicit n60 record found—newly recorded additive min; direct n39 M⊕N D15,974,749 additivity check completed: Rphi diff4.44e−16,R2 diff1.33e−15,RJ diff1.33e−15,Rfull diff4.44e−16,63.23s; all positive/no Rphi≤0 |

## 0. Factors verified direct

**n21=M D7721:** direct n21_lib full kernel: D7721,rank7,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617; **hitting823542 bad0**. b* margin .8947814065939035; Iq20.770826894880322.
**n18new=N D2069:** direct n18_lib MITM+trie: D2069,rank6,Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,Rphi.820148703660029,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429; **hitting117648 bad0**. b* margin .767503866191205; Iq17.84164000543358.
Both factors full hitting verified; direct-sum hitting theorem: any nonzero coefficient split across blockdiag(n21,n21,n18) has at least one nonzero block whose codeword hits a coordinate in {3,4}; product word has that coordinate; hence product hitting bad0 (no brute 7^20−1 enumeration needed). Additive theorem: D(K)=product of factor D sets, weights additive; Z product; Ea/target/R2/RJ/Rfull additive; Rphi additive; Cfull product; EC/Elog/Ephi concatenate.

## 1. M² and n39 intermediate

**M²=n21²:** D7721²=59,613,841,rank14,Z61.34323494222287,Rphi1.8937956203362383,R2 1.2071580143933858,RJ.8323377345837653,Rfull−.9363506382773323,Ea14.990501013702227,target8.827345488601793,Cfull.0003740972190578217 — matches Phase79 n42.

**n39=M⊕N additive:** rank13,D=7721×2069=**15,974,749**,Z45.71608749047432,Rphi**1.7670465138281481**,R2**1.1245873637016666**,RJ.7877190933634624,Rfull−.834309866373609,Ea13.855093931045628,target8.15874671530836,Cfull.0006592308054220341,gap.6424591501264816,per.045308884969952515,b* margin=1.6622852727851085>0,Iq38.612466900313905,ratio21.851415114514133. Direct product D15,974,749×39 was built and full stats run in63.23s: Rphi1.7670465138281486,R2 1.124587363701668,RJ.7877190933634637,Rfull−.8343098663736086 vs additive sums; additivity diffs Rphi4.44e−16,R2 1.33e−15,RJ1.33e−15,Rfull4.44e−16. Direct confirms additivity.

## 2. n60 = n21²⊕n18new = blockdiag(n21,n21,n18)

Explicit contiguous blockdiag identity order (first n21 7 rows padded39 zeros; second n21 7 rows shifted21; n18 6 rows shifted42), **rank20 (7+7+6)**, **D=7721²×2069=123,341,037,029**, **Z=Z_M²×Z_N=7.832192218161073²×5.836946568352741=358.0571846876637** (task5.83694656835274; rounding).
* **Rphi=2×.9468978101681191+.820148703660029=2.7139443239962673** (task expected2.713944323996245; diff2.2e−14 rounding from factor values).
* **R2=2×.6035790071966929+.5210083565049737=1.7281663708983594**.
* **RJ=2×.4161688672918826+.3715502260715797=1.203887960655345**.
* **Rfull=2×(−.46817531913866617)+(−.3661345472349429)=−1.3024851855122752**.
* **Ea=2×7.4952505068511135+6.359843424194515=21.35034443789674**.
* **target=2×4.4136727443008965+3.7450739710074648=12.572419459609257**.
* **Cfull=(.019341592981391726)²×.03408358381113028=1.275057391926803e−05**.
* **gap=.9857779530979078**; **per-symbol=.04523240539993779**; **b* margin=2×.8947814065939035+.767503866191205=2.557066679379012>0**; **Iq=2×20.770826894880322+17.84164000543358=59.38329379519422**, ratio **21.880807675432585**.
EC/Elog/Ephi concatenate M EC21 twice +N EC18 (full arrays would be 60 levels; stored factor arrays in JSON; additive). Rphi/R2/RJ/Rfull/Ea/target/Cfull/Z/D as above computed exact sum/product.

## 3. Prior status / DP / comparisons

* **Refreshed DP min at length60** over known factors {M21 .9468978101681191,N18 .8201487036600299,new n9 Kopt .4189652872167102,B15 .6874849560509868,A12 .5590882802896155,F6 .2968474043413578,L3 .15249066295365005}: **minimum=2.713944323996268, combination ['M21','M21','N18']** — exactly our n60 construction. So n60=N+M² is already optimal among current additive factors; same factor set/refreshed DP without new n9 also gives N+M².
* **Prior outputs:** no explicit n60 record/lift found in earlier outputs; Phase89 ledger states "n60+ not targeted"; parent confirms prior additive min absent from recorded lifts. Therefore n60 is **newly recorded additive min, NOT an improvement over a recorded prior n60 min** (no prior explicit record to beat).
* Comparisons: current additive chain n42=M²1.893795620336; n45=M²+L2.046286283290; n51=M²+n9 2.312760907553; n54=M²+n12 2.452883900626; n60=M²+N2.713944323996 (longer n higher absolute; per-symbol n42 .045090372 < n60 .045232405 < n51 .045348253 < n54 .045423776 < n45 .045473029). n60 is current best known additive record at n60; no prior explicit comparison.

## 4. Bounds / guidance

Rphi≥R2 strict gap .985777953098>0; b* margin2.557066679379>0; Rphi/R2/RJ positive; Rfull−1.302485; no Rphi≤0 candidate; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`. Guidance: verify n60 in additive ledger as newly recorded min; any future improvement of n21 M lowers n60 by2Δ; improvement of n18 N lowers n60 byΔ; D huge123B so additive theorem/product hitting only, not direct enumeration; direct n39 validates additivity; keep n9new/B/etc separate. No all-n proof.

## 5. Files

* `scripts/01_n60_lift.py` → `outputs/01_n60_lift.json` (factor stats, M2/n39/n60 additive, margins/Iq, DP min, direct_n39 if completed); `outputs/01_n60_lift.log`.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict

**Verified/constructed:** n21 hit823542 bad0,n18 hit117648 bad0; direct factor D7721/D2069 and stats; M² matches Phase79; n60=blockdiag(n21,n21,n18) rank20,D123,341,037,029,Z358.0571846876637,Rphi**2.7139443239962673** (expected2.713944323996245 rounding),R2 1.7281663708983594,RJ1.203887960655345,Rfull−1.3024851855122752,Ea21.35034443789674,target12.572419459609257,Cfull1.275057391926803e−05,gap.9857779530979078,per.04523240539993779,b* margin2.557066679379012,Iq59.38329379519422,ratio21.880807675432585. Hitting bad0 by direct-sum theorem; DP min length60=M²+N; no prior explicit n60 record found (newly recorded additive min, not beating a recorded prior). Direct n39 D15,974,749 additivity completed (diffs≤1.33e−15,63.23s). All positive; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
