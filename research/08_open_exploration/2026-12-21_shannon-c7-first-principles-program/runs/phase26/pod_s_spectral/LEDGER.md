# Pod S — Phase 26 LEDGER (task-147, tree-6be26c8968d658d3)

Statuses: VERIFIED, NUMERICAL, NEGATIVE, OPEN. All writes under
`runs/phase26/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AK1 | Arbitrary-p violation lead/w1/w4 | VERIFIED NEGATIVE | lead n2 D=−.04867655767 (R_J.19175301573,slice.24042957340,EC[.9853517585,.7100181376]); w1 90 negatives n2 52/959 min D−.09094932236 support5 (R_J.256886832,slice.347836154,EC[1,.619051485]); n3 38/494 min D−.06873338256 support5 (R_J.194271038,slice.263004420,EC[.950284936,.731473703,.972198719]); w5 independently matched; w4 arbitrary R_J negative−.000276158,weighted+.000001503,D−.000277661,EC.998206/.999991,E.0035328; w2 D−.017228368926. All non-P_n. |
| AK2 | Known P_n baselines/surplus | VERIFIED | p2 R_J.234696531457,weighted.110083538881,D.124612992575;p1² .4099998068/.2049999034,D.2049999034;uniform2 1.40719882157/.703599410785,D.703599410785;p1³ .6149997102/.4099998068,D.2049999034;p1⊗p2 .439696434857/.234696531457,D.2049999034;uniform3 2.110798232355/1.40719882157,D.703599410785;H .081251211089/~0,D.081251211089. All positive; no Pn violation. |
| AK3 | Equality crystals | VERIFIED | Support independent ⇒ W_SS=I,det rows,EC=1,E=0,target0,RJ=0; slices crystals RJ0; D=0(0=0). Verified n1 [0],[0,2],[0,2,4],n2 S1² size9,n3 S1³ size27 uniform+Dirichlet,RJ≤2e−15; H affine-line slices size7; E_q[a]=0⇔independent support. |
| AK4 | Positive-RJ equality w⊗r + δ⊗q | VERIFIED | w supported independent first coordinate, r arbitrary: first symbol deterministic,slices all r ⇒ RJ(p)=RJ(r)=weighted slice,D=0. w[.2,.3,.5] on{0,2,4}: n2 w⊗uniform7 RJ.703599410785,D4.4e−16; n3 w⊗uniform49 RJ1.40719882157,D2.0e−15. Not all first-marginal independent (different slices D−.017228). Single-slice δ⊗q D=0: n2 δ⊗p1 RJ.205,r∞.21056;n3 δ⊗p2 .234697,δ⊗p1² .410,r∞.06347. w2 random310:18 |D|<1e−9 all predicted families; min positive D.000637859; no other equality found/nonexhaustive. |
| AK5 | P_n exclusion crystals | VERIFIED rigorous | Pn crystal ⇒ px=θ^-n support, |S|θ^-n=1 ⇒ θ^n=|S|≤αn impossible θ²11.0069>α2=10,θ³36.5173>α3=33. Support∞ residual≥1/αn−θ^-n: n2 .0091480277,n3 .0029187369; ℓ1≥1−αnθ^-n: n2 .0914802772,n3 .0963183171. Sampled max crystals n2 m10 total∞.0600541194,l1.7023148274; n3 m33 total∞.0128723626,l1 1.3317096064; RJ≈0,D≈0; lower rigorous, totals upper not exhaustive. |
| AK6 | Equality distance/tradeoff w3 | PARTIAL; p2 bug flagged | Nonzero equality examples far Pn: n2 δ⊗p1 r∞.21056; n3 δ⊗p2/δ⊗p1² r∞.06347; no zero-residual equality. n3 H→crystal tradeoff D.082955(.001),.097904(.01),.156390(.05),.278618(.2 max),.276528(.4),.201115(.6),.098376(.8),0(1); D rises slope+1.70 then falls to0 at residual.01287; no D→0 near Pn. **w3 p2 tradeoff baseline D.114214659 wrong (naive q weighting; correct p2 D.124612992575,weighted slice.110083538881); do not use its p2 absolute D. Crystal exclusion bounds valid.** |
| AK7 | w5 audit | PASS | final pass true,audit_complete true,discrepancies empty (early false superseded): independently recomputed lead/w1 violations, known Pn values,crystals,exclusion; no Pn violation/RJ≤0 Pn; no finite-only Θ claim. |
| AK8 | P_n proof/quantitative exclusion other equality | OPEN | No proof R_J≥0 or D>0 on Pn; all known positive; no Pn violation. Equality characterization incomplete; no general uniform exclusion for positive-RJ equality families near Pn beyond samples; no finite-only Θ claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line Phase-26 outcome
Arbitrary-p slicing inequality FALSE (90+ violations; min D−.090949 n2,
−.068733 n3; lead−.048677; R_J≥0 also false off Pn). Equality crystals
(independent support,RJ=0) and positive-RJ w⊗r family; no crystal in Pn,
rigorous residual lower bounds .009148(n2)/.002919(n3); nonzero equality
examples far from Pn (.06347); w3 p2 tradeoff numeric bug flagged. Pn
positivity/surplus unproved; arbitrary-p induction dead; corridor unchanged.
