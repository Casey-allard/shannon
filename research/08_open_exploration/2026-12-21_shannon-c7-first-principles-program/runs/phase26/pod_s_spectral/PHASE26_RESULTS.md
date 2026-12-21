# Pod S — PHASE 26 RESULTS (task-147, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase26/pod_s_spectral/`. **Status:** Phase-26 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** search violations of R_J(p)≥Σ_a w_a R_J(p_a) over arbitrary
distributions (not just P_n); find equality distributions/crystals; test
whether equality plus P_n membership can be excluded quantitatively.

**VERDICT: THE ARBITRARY-p SLICING INEQUALITY IS FALSE.** Many explicit
violations found at n=2 and n=3 (non-P_n distributions). Lead witness n2:
R_J=.19175301573, weighted slice=.24042957340, **D=−.04867655767**. w1 found
**90 negative-surplus arbitrary distributions**: n2 52/959, min
**D=−.09094932236** (support5; R_J=.256886832,slice sum=.347836154,
EC=[1,.619051485]); n3 38/494, min **D=−.06873338256** (support5;
R_J=.194271038,slice=.263004420,EC=[.950284936,.731473703,.972198719]).
w5 independently recomputed lead/w1 witnesses. w4 separately found arbitrary
n2 p with **R_J itself negative**: R_J=−.000276158, weighted slices
=+.000001503,D=−.000277661,EC≈.998206/.999991,E=.0035328 — so R_J≥0 also
fails off P_n. All known P_n points remain positive and satisfy the
inequality (H surplus .081251211, p2 .124612993, p1² .204999903, uniform
.703599411, p1³ .204999903, p1⊗p2 .204999903, uniform3 .703599411); P_n
restriction is essential. **Equality families:** (i) crystals supported on
independent sets of C7^{⊠n}: q diagonal,E=0,target0,EC=1,R_J=0, slices also
crystals R_J=0, D=0 (0=0); (ii) positive-R_J equality p=w⊗r with w supported
on independent set of first coordinate and r arbitrary on Z7^{n−1}: rows
deterministic in first coordinate, slices all r, R_J(p)=R_J(r)=weighted slice;
tested w=[.2,.3,.5] on {0,2,4}: n2 w⊗uniform7 R_J=.703599410785,D≈4e−16; n3
w⊗uniform49 R_J=1.407198821570,D≈2e−15. Not all first-marginal-independent
distributions are equality; different slices can violate (w2 example D<0).
**P_n exclusion:** no independent-supported crystal lies in P_n: W_SS=I
would force p_x=θ^-n at support and |supp|=θ^n, impossible θ²=11.0069>α2=10
and θ³=36.5173>α3=33. Quantitative support-∞ residual lower bounds
r∞≥1/α_n−θ^-n: **n2 .0091480277, n3 .0029187369**; support/ℓ1 residual
≥1−α_nθ^-n: **n2 .0914802772,n3 .0963183171**. Nonzero-R_J equality examples
δ_a⊗p1 (n2 R_J=.205, residual .21056), δ_a⊗p2/δ_a⊗p1² (n3 R_J=.234697/.410,
residual .06347) are far from P_n. Sampled max crystals n2 m10 residual total
∞.0600541194, ℓ1 .7023148274; n3 m33 total∞.0128723626,ℓ1 1.3317096064.
**Gap flagged:** w3's p2 tradeoff baseline D=.114214659 is wrong (naive q
weighting; correct p2 weighted slice .1100835389, D=.124612993 per
w5/w1/Phase25). Its crystal exclusion bounds are independent/valid; p2 trend
numbers should not be used as printed. n3 H→crystal D initially rises to
.278618 at t=.2 then falls to0 at residual .01287236; no D→0 near P_n. w5
final audit pass true,audit_complete true. No finite-only Θ claim.

---

## 1. R_J/surplus definitions and known P_n baselines

Arbitrary p (Pod E Phase25 c7-e-w2): W=W_{u1}^{⊗n}, m=pᵀWp, M1=sum-site
adjacency-weight matrices, E=(pᵀM1p)/m, target=E ln(1/u1); rows
K_x(y)∝p_yW_xy; sequential EC_i (prefix weights p_x×P(prefix|x));
R_J=Σ−ln(EC_i)−target. First-coordinate slices w_a=Σ_zp(a,z),
p_a(z)=p(a,z)/w_a; D=R_J(p)−Σ_a w_a R_J(p_a).
Known P_n baselines (w1,w2,w5 verified): p2 R_J=.234696531457,
weighted=.110083538881,D=.124612992575; p1² .409999806800/.204999903400,
D=.204999903400; uniform2 1.407198821570/.703599410785,D=.703599410785;
p1³ .614999710200/.409999806800,D=.204999903400; p1⊗p2
.439696434857/.234696531457,D=.204999903400; uniform3 2.110798232355/
1.407198821570,D=.703599410785; H .081251211089/~0,D=.081251211089.
Known P_n all positive surplus; no P_n violation found.

## 2. Arbitrary-p violations (w1,lead,w4,w2,w5)

- Lead witness (rng seed0, alpha .05, 18th sample; saved
  `lead/outputs/lead_violation_example.json`): n2 R_J=.19175301573020034,
  weighted slice=.2404295734038709, **D=−.04867655767367**,
  EC=[.9853517585,.7100181376]; threshold support12 D≈−.04936.
- w1 broad search **90 negative arbitrary distributions**: n2 52/959, min
  **D=−.09094932236** (sparse5,a3.0,support5; R_J=.256886832,
  weighted=.347836154,EC=[1,.619051485]); n3 38/494, min
  **D=−.06873338256** (ball_frac.25,a1.0,support5; R_J=.194271038,
  weighted=.263004420,EC=[.950284936,.731473703,.972198719]). All90 p-lists
  saved `02_random_search.json`; best vectors `04_witnesses.json`/npy.
- w5 independently recomputed lead/w1 witnesses: lead D=−.04867655767367;
  w1 n2 D=−.09094932236; n3 D=−.06873338256. Genuine violations, not
  numerical error. All are non-P_n distributions.
- w4 arbitrary n2 p with R_J negative: R_J=−.000276158, weighted
  slices=+.000001503,D=−.000277661,EC≈.998206/.999991,E=.0035328; saved
  `w4_equality_theory/outputs/arbitrary_p_negative_example.npy`. Thus
  unrestricted R_J≥0 also false; no P_n negative found.
- w2 examples: weights .2,.3,.5 on {0,2,4} with slices uniform7/crystal/delta:
  R_J=.123491513231, weighted=.140719882157,D=−.017228368926<0.
Interpretation: slicing/induction inequality is not universal; it holds at
known P_n points but cannot be used as an all-p lemma. Violations do not
refute positivity/weak-TRMI on P_n or collision floors.

## 3. Equality distributions/crystals (w2,w4,w5)

1. **Crystal family:** p supported on independent set S of C7^{⊠n}
   (W_xy=0 for distinct x,y∈S). Then W_SS=I; rows K_x=δ_x deterministic,
   C_i=1,E=0,target0,**R_J=0**; every slice has independent support likewise
   R_J=0; D=0 (0=0) for any positive weights. Equivalent E_q[a]=0. Verified
   n1 sets [0],[0,2],[0,2,4], n2 S1² size9, n3 S1³ size27 uniform+Dirichlet;
   R_J≤2e−15; H's seven affine-line slices size7 are crystals R_J≈0.
2. **Positive-R_J equality family:** p=w⊗r with w supported on independent
   set of first coordinate and r arbitrary on Z7^{n−1}. First-coordinate
   symbol deterministic, rows reduce to r; slices all r; weighted slice
   sum=ΣwR_J(r)=R_J(r)=R_J(p), D=0. Tested w=[.2,.3,.5] on {0,2,4}:
   n2 w⊗uniform7 R_J=.703599410785,D=4.44e−16; n3 w⊗uniform49
   R_J=1.407198821570,D=2.0e−15. Not all first-marginal-independent
   distributions are equality: different slices yield D=−.017228 above.
   Single-slice δ_a⊗q also D=0 with R_J=R_J(q) (w3: n2 δ⊗p1 R_J=.205,r∞
   .21056; n3 δ⊗p2 .234697,δ⊗p1² .410,r∞ .06347).
3. Random search w2 310 distributions:18 have |D|<1e−9 all in predicted
   families, none outside; min positive D=.000637859; min D=−.058529386.
   Union of disjoint crystals not independent; uniform full n2 D=.703599>0.
   No positive-gap equality beyond these families found; no exhaustive proof.

## 4. P_n exclusion / quantitative distance (w3,w2,w4)

- Independent-support crystal **cannot lie in P_n**: W_SS=I would require
  at support (Wp)_x=p_x=θ^-n and sum support mass=|S|θ^-n=1 ⇒ θ^n=|S|≤α_n,
  impossible θ²=11.0069157>α2=10, θ³=36.5172833>α3=33 (also α1=3<θ).
- Rigorous support-∞ lower bounds for any crystal support m≤α_n:
  r∞≥|1/m−θ^-n|≥1/α_n−θ^-n: **n2 .0091480277,n3 .0029187369**.
  Support/ℓ1 residual ≥1−α_nθ^-n: **n2 .0914802772,n3 .0963183171**.
- Sampled max crystals: n2 m10 support residual .00914803,total∞
  .0600541194,ℓ1 .7023148274; n3 m33 support .0029187369,total∞
  .0128723626,ℓ1 1.3317096064; R_J≈0,D≈0. Lower bounds rigorous; sampled
  totals are upper bounds on min over crystals, not exhaustive.
- Positive-R_J equality examples far from P_n: n2 δ⊗p1 residual .21056;
  n3 δ⊗p2/δ⊗p1² residual .06347; no zero-residual equality found.
- n2 max-crystal residual .060054; n3 .012872; sampled min nonzero equality
  residual .06347 n3; all much larger than P_n residuals ~1e−15 at H/p2.
- **Gap flagged (w3 p2 bug):** w3 `tradeoff_p2_to_crystal_n2` lists p2
  D=.114214658869; correct p2 surplus is .124612992575 (weighted slice
  .110083538881, not .12048187). w3 appears to use naive q-prefix weighting
  for p2 (the error Pod E w5 flagged: naive .12048 vs correct .11008354).
  Its p2 tradeoff absolute D values should not be used. Its crystal
  exclusion bounds are support arguments independent of this and valid.
- n3 H→crystal tradeoff (w3; H baseline correct): t=.001 D=.082955,.01
  .097904,.05 .156390,.2 .278618(max),.4 .276528,.6 .201115,.8 .098376,
  1 0; D initially rises (slope +1.70), reaches0 only at residual .01287;
  no D→0 near P_n. No general D lower bound near P_n proved.

## 5. Audit (w5 final)

pass:true, audit_complete:true (early false superseded), discrepancies empty.
Independently implemented arbitrary-p R_J/slices: known P_n values match;
lead witness recomputed D=−.0486765577; w1 best n2 D=−.0909493224,n3
D=−.0687333826; verified non-P_n only. Equality crystals n1/n2/n3 R_J≈0
(D≈0); H seven crystal slices; δ×p1/δ×p2 equality; w3 crystal distances;
no equality in P_n; R_J≥0 false arbitrary p (w4 negative example) but no
P_n violation; no finite-only Θ claim.

## 6. Status / gaps

**Established:** arbitrary-p slicing inequality false (explicit many
violations n2/n3, min D−.090949 at n2,−.068733 at n3); unrestricted R_J≥0
false (negative example); known P_n positive saturating; equality crystals
and positive-R_J product family; no crystal in P_n with rigorous support
residual bounds .009148(n2)/.002919(n3); nonzero equality examples far from
P_n (.06347); sampled min crystal residual .01287 n3.
**Open:** characterize all equality distributions (only families found; no
exhaustive proof); general positive D lower bound/violation on P_n; w3 p2
tradeoff numeric bug; no quantitative exclusion of arbitrary equality
families uniformly beyond sampled; no finite-only Θ claim. Corridor
unchanged.

## 7. Files

`PHASE26_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (lead_violation_example.json),
`w1_violation_search/`, `w2_equality_crystals/`, `w3_exclusion_quant/`,
`w4_equality_theory/`, `w5_phase26_audit/`.
