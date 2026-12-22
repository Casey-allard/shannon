# w5_phase64_audit — Phase 64 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-252** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Iq formula/samples computed; no Phase64 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase64_baselines.json`, `outputs/verify_phase64_audit.json` (valid JSON).

## Iq samples
Iq=logM−logZ−target uniform; M=7^(n−rankK). n9 C1 Iq9.08489705994452; D141 12.146232673254032 (Z3.241831803464918); D153v2 12.018593493061891; n15new 15.166342108796346 (Zline1.341830377654359); n18/n21 pending factor Z.

## Pending
No Phase64 w1/w2/w4 ratio candidates/adversarial q or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w1/w2/w3/w4 present)
New archive D133 candidate independently verified: K rows [[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]]; rank4,hitting2400 bad0,D133,Z3.2418318034649185,Rφ .5640953422540909,R2 .34586434164697977,target2.196383598737044,Iq12.194759052223652,ratio21.618258721112877 exact. Max observed ratio21.49677→21.6183; no blowup, Rφ>0/no≤0. w1 D15321.4967723645; w4 max21.496772364529,min n9C0 17.70575158,coset n9C1 adversarial max20.9255661722<base21.1433,minRφ.4341003556,no q increased; w2 n9 coverage empty flagged. w3 identity Iq+Rφ+G=H(p)−target,G≥0; ratio bound; C21.5 plausible,C22 conservative; bounds22.6/~40.77,mixtures37–40; no proof. n18/n21 Iq samples pending; semi-audit; no finite-only Θ claim.

## w1 final ratios docs/outputs confirmed
D133 H(p)15.567281,H(Y|X)3.372522,Z3.2418318034649185,target2.196383598737044,R2 .34586434164698,RJ .28368175649036,Rfull−.00564941245048,Iq12.194759052223652,ratio21.618258721112877; D14321.539457 below;D15321.496772; no ratio>D133 in197 archive. Samples n9C1 9.084897,n9C0 9.143809,D14112.146233,D15312.018593,n15 15.166342,n18 18.171647,n21 21.103491. n9 Z2.415977 correct; prompt3.2418318 is n12. No Iq≤22Rφ counterexample/no proof/no Rφ≤0; semi-audit; no finite-only Θ claim.
