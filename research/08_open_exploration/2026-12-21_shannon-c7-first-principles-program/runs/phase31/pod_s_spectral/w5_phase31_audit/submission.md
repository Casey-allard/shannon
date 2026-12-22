# w5_phase31_audit — Phase 31 submission to lead `c7-pod-s` (FINAL CORRECTED)

**Worker:** `c7-s-w5` · **task-162** · **tree-6be26c8968d658d3**
**Status:** final re-audit; **pass:true, audit_complete:true**; our earlier envelope G was wrong and is retracted. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase31_audit.py`, outputs `phase31_audit.json`, `phase31_audit.log`, `verify_phase31_audit.json`.

## Baseline verified
D39; EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]; Elog/.Y means=[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0]; Y var=[0,.0047987113,.0299222831,.0014574891,0,.0126132540,0,0,0]; ΣElog=1.6558385738039125; Σ−lnEC=1.628725244937079; Σgaps=.0271133288668336; **R2=.006290758767103055,RJ=−.02082257009973043,R2−RJ=.0271133288668335**; Cfull=.1915275531742883,Rfull=.003175784868794329,H−L=.8821039061113574. Full C/Y κ3,κ4 per level in phase31_audit.json; w2 baseline moments match.

## Corrected envelope G
Our earlier audit erroneously used L=.5888626; correct **L=ln7=1.9459101490553132**. G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)], d=L−μ, extremizer {a=μ−v/d,L}, P(L)=v/(d²+v).
- Correct G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]; **ΣG=.015618537452138882**; matches updated w2/w3 and lead. Old G/sumG=.02509619 and earlier positive lower bound +.0042736 are retracted.
- Verified sharp/lower envelope: v≤μd; extremizer gap=G within1.6e−16; G≤actual gaps all levels.
- **−RJ=.02082257009973043; ΣG−(−RJ)=−.005204032648<0 ⇒ fails c=0.**
- **Threshold −RJ+c0n=.0271133288668337; margin=−.0114947914147<0 ⇒ fails c0n.** c_env=(ΣG+RJ)/n=−.000578225850<0. Corrected envelope proves nothing positive at baseline.

## w4 flattening verified
14042 tested; best R2 baseline .006290758767; negative_R2_count0; R2_lower_count0; gap_lower_count1. Best gap candidate rows [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]], φ=[[1,5],[3,3],[4,1]] independently verified K343,0 hitting bad,D33,C=.197507888236,Ea=2.534639520717,target=1.492554432836; **RJ=.108207721679,R2=.125286163881,Rφ=.483797849567,Rfull=.129422322167**, gap=.017078442202<baseline gap .027113328867; R2 much worse, baseline remains best R2.
- **w1 corrected output now matches** our independent mean/var/EC/κ3/κ4/gaps/R2/RJ/Rphi to float precision; earlier erroneous intermediate output is superseded and flagged in w1 README/submission. No remaining w1 discrepancy.
