# Pod S — Phase 26 BLOCKER (task-147, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: search violations of R_J(p)≥Σw_aR_J(p_a) over arbitrary
distributions; equality crystals; exclude equality+P_n quantitatively. No
finite-only Θ claim.

## VERIFIED

1. **Violations exist (arbitrary p non-P_n):** lead witness n2 D=−.04867655767
   (R_J=.19175301573,slice=.24042957340,EC=[.9853517585,.7100181376]); w1
   **90 negative** distributions n2 52/959 min **D=−.09094932236** (support5,
   R_J=.256886832,slice=.347836154,EC=[1,.619051485]); n3 38/494 min
   **D=−.06873338256** (support5,R_J=.194271038,slice=.263004420,
   EC=[.950284936,.731473703,.972198719]); w5 independently matched lead/w1.
   w4 arbitrary n2 R_J negative example: R_J=−.000276158,weighted
   slices=+.000001503,D=−.000277661,EC≈.998206/.999991,E=.0035328 — R_J≥0
   also false off P_n. w2 different-slices example D=−.017228368926. All are
   non-P_n; arbitrary-p slicing/induction inequality FALSE.
2. Known P_n baselines positive and inequality holds: p2 R_J=.234696531457,
   weighted=.110083538881,D=.124612992575; p1² .409999806800/.204999903400,
   D=.204999903400; uniform2 1.407198821570/.703599410785,D=.703599410785;
   p1³ .614999710200/.409999806800,D=.204999903400; p1⊗p2 .439696434857/
   .234696531457,D=.204999903400; uniform3 2.110798232355/1.407198821570,
   D=.703599410785; H .081251211089/~0,D=.081251211089. P_n restriction
   essential; no P_n violation found.
3. **Equality crystals:** independent-set-supported p (W_xy=0 distinct support)
   ⇒ W_SS=I,rows deterministic,EC=1,E=0,target0,R_J=0; slices crystals
   R_J=0; D=0 (0=0) any weights. Verified n1/n2/n3 codes sizes3,9,27; H affine
   line slices size7 R_J≈0. E_q[a]=0⇔support independent.
4. **Positive-R_J equality family:** p=w⊗r with w supported on independent
   set of first coordinate and r arbitrary on Z7^{n−1}: first-coordinate rows
   deterministic, slices all r ⇒ R_J(p)=R_J(r)=weighted slice,D=0. w=[.2,.3,.5]
   on {0,2,4}: n2 w⊗uniform7 R_J=.703599410785,D=4.4e−16; n3
   w⊗uniform49 R_J=1.407198821570,D=2.0e−15. Not all first-marginal-
   independent distributions equality (different slices D<0 above). Single-
   slice δ⊗q D=0: n2 δ⊗p1 R_J=.205,r∞.21056; n3 δ⊗p2 .234697,δ⊗p1² .410,
   r∞.06347. w2 random310:18 |D|<1e−9 all predicted families; none outside;
   min positive D=.000637859; no other positive-gap equality found/exhaustive
   proof.
5. **P_n exclusion:** independent-support crystal in P_n would force
   p_x=θ^-n on support and |S|θ^-n=1 ⇒ θ^n=|S|≤α_n, impossible θ²=11.0069>10,
   θ³=36.5173>33 (α1=3<θ). Quantitative support residual bounds:
   r∞≥1/α_n−θ^-n = **n2 .0091480277,n3 .0029187369**; ℓ1 ≥1−α_nθ^-n =
   **n2 .0914802772,n3 .0963183171**. Sampled max crystals n2 m10
   total∞.0600541194,ℓ1.7023148274; n3 m33 total∞.0128723626,ℓ1 1.3317096064;
   R_J≈0,D≈0. Lower bounds rigorous; sampled totals upper bounds not
   exhaustive. Nonzero-R_J equality examples far from P_n (.21056 n2,.06347
   n3); no zero-residual equality found.
6. w3 tradeoff n3 H→crystal: t.001 .082955,.01 .097904,.05 .156390,.2
   .278618(max),.4 .276528,.6 .201115,.8 .098376,1 0; D rises initially
   slope+1.70, reaches0 only at residual .01287; no D→0 near P_n. **w3 p2
   tradeoff bug flagged:** w3 p2 D=.114214659 wrong (naive q weighting;
   correct .124612992575; weighted slice .110083538881 not .12048187).
   w3 crystal exclusion bounds independent/valid; do not use p2 absolute D
   from its tradeoff JSON.
7. w5 final audit pass:true,audit_complete:true,discrepancies empty:
   independently recomputed lead/w1 violations (match), known P_n values,
   crystals, exclusion. No finite-only Θ claim; no P_n violation or R_J≤0
   on P_n.

## REMAINING BLOCKERS

### B1. Arbitrary-p inequality is false
Violations explicit; no universal all-p proof possible. On P_n it holds at
all known points but no proof; induction cannot use arbitrary-p lemma.
Need P_n-specific argument/correction.

### B2. Equality characterization incomplete
Found crystal family (R_J=0) and positive-R_J w⊗r family; no exhaustive
characterization/proof only these exist; w2 random310 supports
but non-exhaustive. Equality distributions exist with nonzero R_J and far
from P_n (.06347). No equality inside P_n found; crystal exclusion rigorous.

### B3. Exclusion quantitative only for crystals
Crystal P_n residual rigorous (.009148/.002919 support; .09148/.09632 ℓ1).
Other equality families: sampled distances .06347+, no general uniform lower
bound/proof; tradeoff D vs residual not globally bounded; w3 p2 tradeoff
numeric bug. Cannot quantitatively exclude all equality distributions from
near P_n yet.

### B4. P_n positivity/surplus unproved
No proof R_J≥0 or D>0 on P_n; no P_n violation found. No finite-only Θ claim;
corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **Arbitrary-p slicing inequality FALSE (90+ violations; min D−.090949 n2,
> −.068733 n3; lead −.048677; R_J≥0 also false off P_n). Equality crystals
> (independent support,R_J=0) and positive-R_J w⊗r family exist; no crystal
> in P_n with rigorous residual bounds .009148/.002919. Nonzero equality
> examples far from P_n (.06347). P_n positivity/surplus remains empirical;
> arbitrary-p induction dead; need P_n-specific global inequality.**
