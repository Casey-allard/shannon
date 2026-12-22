# w5_phase44_audit — Phase 44 semigroup/non-product SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-201** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase44/pod_s_spectral/w5_phase44_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded. No independent full shear/twist recompute.

## Findings
- Semigroup targets verified: a=.021955432225,b=.006290758767; 2a=.043910864451; a+b=.028246190993; 2b=.012581517534; 2a+b=.050201623218 (all match arithmetic within1e−12 rounding).
- **w1 n12:** all343 shears per3 K9 bases; best n9bestR2 shear s[0,1,3] R2=.049675300895,Rφ=.656772268 (>.2a .043910864451, no beat; split .08754); n9bestRphi shear best Rφ=.278329658; orbit6 baseline R2=.352755895; K*² order-min R2=.04391086445084,D121; block-order .061494215950.
- **w2 n15:** all2401 s n12best+line; best R2=.122611039929 s[2,5,0,0],D429 (≫a+b .028246190993); direct base R2=.028246190992527,D429; permutations106 bestR2 unchanged; bestRφ .796292650 at R2 .245204613. No drop/negative.
- **w4 n18 twists:** 341 tested; best R2 baseline .065866296676,D1331,n12bestR2⊕n6bestR2, lower_direct false, negative false; >>2b .012581517534. n21 twists pending.
- **w3 factorization:** K* n6,H n3,n9 baseline indecomposable over coordinate bipartitions; direct products n12K*² order-min,n15,n18,n21 MI0 for block partition; semigroup matches products; n9 b from shear K6base+L. Qualitative; no universal semigroup claim for arbitrary non-product K.
- Known baselines match prior phases. Semi-audit caveat: candidate values from summaries/messages; n21 pending; no finite-only Θ claim.

## URGENT ADDENDUM — NEW n12 nonsemigroup witness independently verified
K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]] (K9=n9bestgap,s=[4,2,2]).
- Independent checks: **rank4 over F7; all2400 nonzero K vectors enumerated, hitting bad0; direct 3^12 D enumeration D=149; Z=3.2418318034649185.** Clean recomputation with p36.stats on independently built D matches w1: Ea3.84309280552469,target2.263053643645233,Cfull.111023022266802, **RJ=−.00323473552371434,R2=.04042893361482491,Rφ=.6619989804046229,Rfull−.06503595227842762**; EC list matches w1.
- **R2 .04042893361482491 < semigroup 2a .0439108644508406 by .003481930836.** This REFUTES the n12 semigroup R2 target/lower-bound conjecture. Old "no beat" statements apply only old candidates. Rφ .66199898 > known n12 best Rφ (.573899 or base .654844), not lower; R2/Rφ remain positive; RJ/Rfull negative allowed; H−L12=1.1761385414818104>0.
- Other results unchanged; n21 twists pending. No finite-only Θ claim.
