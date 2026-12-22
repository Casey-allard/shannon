# W3 Phase-91 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase91, tree-6be26c8968d658d3). **Scope:** only `runs/phase91/pod_s_spectral/w3_n60_lift/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Factors verified direct
- **n21=M D7721:** hit823542 bad0; Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617; margin.8947814065939035,Iq20.770826894880322.
- **n18new=N D2069:** hit117648 bad0; Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,Rphi.820148703660029,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429; margin.767503866191205,Iq17.84164000543358.
Both full hitting verified; direct-sum hitting theorem: any nonzero coefficient split has nonzero block whose codeword hits {3,4}; product word hits -> bad0 (no brute7^20−1). Additive theorem D product, weights additive, Z product,target/Ea additive,Rphi/R2/RJ/Rfull additive,Cfull product,EC/Elog/Ephi concat.

## Intermediates
- **M²=n21²:** D59,613,841,rank14,Z61.34323494222287,Rphi1.8937956203362383,R2 1.2071580143933858,RJ.8323377345837653,Rfull−.9363506382773323,Ea14.990501013702227,target8.827345488601793,Cfull.0003740972190578217 — matches Phase79 n42.
- **n39=M⊕N additive:** rank13,D**15,974,749**,Z45.71608749047432,Rphi1.7670465138281481,R2 1.1245873637016666,RJ.7877190933634624,Rfull−.834309866373609,Ea13.855093931045628,target8.15874671530836,Cfull.0006592308054220341,gap.6424591501264816,per.045308884969952515,margin1.6622852727851085>0,Iq38.612466900313905,ratio21.851415114514133. Direct D15,974,749×39 built/full stats in63.23s: Rphi1.7670465138281486,R2 1.124587363701668,RJ.7877190933634637,Rfull−.8343098663736086; additivity diffs Rphi4.44e−16,R2 1.33e−15,RJ1.33e−15,Rfull4.44e−16 — direct confirms additivity.

## n60=n21²⊕n18new explicit blockdiag(n21,n21,n18)
**rank20(7+7+6),D=7721²×2069=123,341,037,029,Z=7.832192218161073²×5.836946568352741=358.0571846876637.**
**Rphi=2×.9468978101681191+.820148703660029=2.7139443239962673** (expected2.713944323996245; diff2.2e−14 rounding),**R2=1.7281663708983594**,**RJ=1.203887960655345**,**Rfull=−1.3024851855122752**,**Ea=21.35034443789674**,**target=12.572419459609257**,**Cfull=1.275057391926803e−05**,**gap=.9857779530979078**,**per=.04523240539993779**,**b* margin=2.557066679379012>0**,**Iq=59.38329379519422**,ratio**21.880807675432585**.
EC/Elog/Ephi concat M,M,N (factor arrays JSON); D huge123B additive theorem/product hitting only.

## Prior status/DP/comparisons
- **Refreshed DP min length60** over {M21,N18,new n9 Kopt,B15,A12,F6,L3}: **2.713944323996268 = ['M21','M21','N18']** = our n60; without new n9 also N+M².
- **No explicit prior n60 record/lift found in earlier outputs; Phase89 ledger says n60+ not targeted; parent confirms absent from recorded lifts. So newly recorded additive min, not improvement over recorded prior n60 (none existed).**
- Current chain: n42=M²1.893795620336;n45=M²+L2.046286283290;n51=M²+n9 2.312760907553;n54=M²+n12 2.452883900626;n60=M²+N2.713944323996. Longer n higher absolute; per-symbol n42 .045090372 < n60 .045232405 < n51 .045348253 < n54 .045423776 < n45 .045473029. n60 current best known additive at60.

## Bounds/guidance
Rphi≥R2 strict gap.985777953098; margin2.557066679379>0; Rphi/R2/RJ positive; Rfull−1.302485; no Rphi≤0; no theorem/no evidence/no all-n/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Guidance: record n60 as newly recorded additive min; future M improvement lowers n60 by2Δ, N improvement byΔ; D123B uses theorem not direct; direct n39 validates additivity; no all-n proof.

## Files
README.md,submission.md/json,scripts/01_n60_lift.py,outputs/01_n60_lift.json,outputs/01_n60_lift.log.

## Verdict
Verified factors hit0; M² matches Phase79; n60 rank20,D123,341,037,029,Z358.0571846876637,Rphi2.7139443239962673(expected rounding),R2 1.7281663708983594,RJ1.203887960655345,Rfull−1.3024851855122752,Ea21.35034443789674,target12.572419459609257,Cfull1.275057391926803e−05,gap.9857779530979078,per.04523240539993779,margin2.557066679379012,Iq59.38329379519422,ratio21.880807675432585; hitting bad0 by theorem; DP min60=M²+N; no prior explicit n60 record found (newly recorded min,not beating prior); direct n39 D15,974,749 additivity completed diffs≤1.33e−15 in63.23s. No Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
