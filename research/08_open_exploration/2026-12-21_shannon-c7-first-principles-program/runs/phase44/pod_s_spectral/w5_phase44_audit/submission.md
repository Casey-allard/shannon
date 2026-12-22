# w5_phase44_audit — Phase 44 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-201** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded.

## Findings
- Semigroup arithmetic verified: a=.021955432225,b=.006290758767; 2a=.043910864451; a+b=.028246190993;2b=.012581517534;2a+b=.050201623218 within1e−12 rounding.
- **w1 n12:** best n9base shear s[0,1,3] R2=.049675300895,Rφ=.656772268 >2a .043910864451; best n9base Rφ shear .278329658; orbit6 .352755895; K*² order-min .04391086445084,D121; block-order .061494215950. No beat/negative.
- **w2 n15:** all2401 shears; best R2=.122611039929,s[2,5,0,0],D429 ≫a+b .028246190993; direct base .028246190992527,D429; 106 perms bestR2 unchanged,bestRφ .796292650 at R2 .245204613. No drop/negative.
- **w4 n18 twists:**341 tested; best R2 baseline .065866296676,D1331,n12best⊕n6best,R2≫2b .012581517534; lower_direct false, negative false. n21 twists pending.
- **w3:** K*,H,n9 base indecomposable over coordinate bipartitions; direct products n12K*² order-min,n15,n18,n21 MI0; semigroup matches products; n9 b shear K6base+L. No universal claim; qualitative.
- Semi-audit from summaries/messages; no independent full recompute; n21 pending; no finite-only Θ claim.

## URGENT ADDENDUM — NEW n12 nonsemigroup witness independently confirmed
K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]] (K9=n9bestgap,s=[4,2,2]).
Independent: rank4; all2400 nonzero hitting bad0; D=149 by direct3^12 enumeration; Z=3.2418318034649185; clean recompute matches w1: **R2=.04042893361482491 <2a=.0439108644508406 by .003481930836**, Rphi=.6619989804046229,RJ=-.00323473552371434,Rfull=-.06503595227842762,H-L=1.1761385414818104. **Semigroup R2 target refuted at n12.** Rphi not lower; R2/Rphi positive, no≤0. Old candidates unchanged; n21 pending; no finite-only Θ claim.
