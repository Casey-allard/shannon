# c7-v-w5 (Phase 26) — universal X-slice superadditivity REFUTED; arbitrary n2 negative R_J; crystal equality excluded from P_n; iteration no c n; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json` (6 candidates), `submission.md`,
`scripts/{common.py,build_submission.py,audit_superadditivity.py,resolve_p2_slices.py}`,
`outputs/{superadditivity_independent_check.txt,p2_slices_discrepancy.txt,prior_art_phase26.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — universal superadditivity is FALSE for arbitrary p

- **Independent evaluator** (`scripts/audit_superadditivity.py`) reproduces
  w3's saved worst sparse and Dirichlet counterexamples exactly to printed
  precision. Definitions: `W=W_u1^{⊗n}`, `m=pᵀWp`, `q(x,y)=p_xp_yW_xy/m`,
  sequential `C_i`, `R_J=Σ−ln(E_q C_i)−target`, target=`E_q[a]ln(1/u1)`;
  slice `R_J(p_a)` uses slice's own energy `m_a` and target.
- **w3 counterexamples:** n2 Dirichlet400: **54/400 violations**,
  `minΔ=−.051215901510`, median `.23225178`, max `.6906052`, min R_J
  `−.002589484958`, 18/400 negative R_J. Sparse n2 300: **45/300**, min
  Δ `−.080240653737`. Explicit sparse support6 indices
  `[15,30,35,36,40,41]`, weights
  `[.003005524543,.386206393245,.256296055273,.102947218896,.104162726375,.147382081668]`:
  **parent R_J=.230551524257, weighted slice=.310792177994,
  Δ=−.080240653737**, R2=.320810696189. My independent recompute exact.
  Fresh n2 200 Dirichlet: **35 violations, minΔ=−.094587116361**,
  min R_J `−.000996562003`.
- **Other independent violations:** Pod V w1 updated sparse
  `Δ=−.053226154929`, dense `−.025733480914`; Pod S lead seed17 alpha.05
  `D=−.048676557674`, R_J=.19175301573, slice sum .240429573404; Pod S w1
  **best n2 D=−.090949322356**, R_J=.256886831573, slice sum
  .347836153929, EC `[1,.619051485]`, support5; **best n3 D=−.068733382559**,
  R_J=.194271037838, slice sum .263004420398; Pod E w4 random surplus min
  `−.01013389932`. On tested P_n/face points Δ is positive **empirically
  only**: p2 authoritative `.114214658869`, H `.08125121`, p1² .205,
  uniform n3 .70359941, S62 u1 .07587417, S65 .08561139, p* .08515684; no
  proof on P_n.

## 1. Arbitrary n2 R_J/R2 can be negative

- w3 saved negative example: **R_J=−.00153229794871583,
  R2=−.001340994581796713**, target .025182268967808136; my independent
  evaluator exact, Δ=−.001534087594.
- w3 random n2 min R_J `−.002589484958`, 18/400 negative; fresh min
  `−.000996562003`.
- Pod V w1 worst: **R_J=−.01954182387918365, R2=−.01902027339507142**,
  EC `[.9749241834,.9999963925]`, target .044941003013, weighted slice
  `6.318537286e−7`, Δ=−.019542455733.
- Pod S w4 explicit random n2 p: R_J=−.000276158, weighted slice
  +.000001503, D=−.000277661, EC≈.9982/.99999, E=.0035328.
- **n1 arbitrary:** w3 1000 random min `−2.22e−16`; my fresh 2000 min
  `−2.57e−16`, none<−1e−12; root 25k ≥0. n1 positivity plausible but
  unproved. n2 arbitrary negative means off-face `H−L<0`; **no
  counterexample inside P_n/global face found**.

## 2. Equality: crystals proved; excluded from P_n; δ⊗q equality far from P_n

- **Independent-set/crystal equality proved:** support S independent in
  C7^{⊠n} (no adjacent pair) ⇒ W_SS=I, K_x=δ_x, C_i=1, E[a]=0, target0 ⇒
  **R_J=R2=Rφ=Rfull=0**; slices/restrictions remain independent ⇒ slice
  R_J=0; weighted-slice equality Δ=0 for arbitrary weights. Verified n1
  `[0],[0,2],[0,2,4]`, n2 code `{(0,0),(2,2),(4,4)}`; max-set n2 size10
  R_J≈2.2e−16, n3 size33≈2.0e−15.
- **Crystals excluded rigorously from P_n:** if p∈P_n, Wp=T_n1 positive
  all vertices; on independent support `(Wp)_x=p_x` ⇒ p_x=T_n each ⇒
  `1=|S|T_n` ⇒ `θ^n=|S|≤α(C7^n)`. Exact α(C7²)=10<θ²=11.006915699,
  α(C7³)=33<θ³=36.517283269 ⇒ impossible. Support deviation lower bounds:
  `r∞≥1/α_n−T_n=.00914802772` n2, `.00291873688` n3;
  `ℓ1≥1−α_nT_n=.0914802772` n2, `.0963183171` n3. Sampled uniform max
  crystal totals: ∞ `.0600541194` n2/`.0128723626` n3; ℓ1 `.7023148274`/
  `1.3317096064` (totals include outside contributions; not exhaustive).
- **Nonzero-R_J equality δ_a⊗q:** single slice w_a=1 ⇒ Δ=0,
  R_J(p)=R_J(q) by tensor additivity. q∈P_{n−1}: n2 δ⊗p1 R_J=.205000,
  residual∞ .21056; n3 δ⊗p2 .234697, residual .06347; n3 δ⊗p1² .410000,
  residual .06347. Not near P_n; no D→0 at residual→0.
- **Tradeoff:** n3 H→max crystal D rises to .278618 at t=.2 then returns0
  only at residual .01287236; n2 p2→crystal D decreases slowly to0 at
  residual .06005412 (dD/dr≈−.90). No near-P_n equality; no other equality
  family fully characterized; positive-gap equality not found; equality
  inside P_n would not be crystal (excluded).

## 3. Iteration yields at best nonnegativity, not linear c n

- Even if universal `R_J(p)≥Σw_aR_J(p_a)` held every level and n1 R_J≥0,
  recursion gives `R_J(p)≥Σ_leaf mass(z) R_J(p_leaf)≥0` only. n1 leaves are
  distributions, not necessarily point masses: p1 leaf R_J=.20499990,
  uniform leaf .70359941, H leaf0. No linear `c n` without a positive lower
  bound on the sum of per-level mixing surpluses/amortized potential.
- w4 numeric iteration: p2 surplus .11421466 leaf .12048187; p1³ levels
  .205/.205; p1⊗p2 levels .114215/.205; H surplus .08125121 leaf0 levels
  0/.081251; uniform n3 .70359941 both levels; S62 s=.6 (w4 u1 slice/energy
  eval) RJ .16814791 surplus .05198555 leaf .05476507; S65 .06106059;
  p* .06817007; Hdef .08125121 leaf0; S20 .07237349; p1⁴ .205 each; p2²
  levels .114215,.120482,.114215; S20² .072373,.092199,.072373. Surpluses
  vary; `H^m` concentrates one .081251 per H block; zero-gap crystals
  possible. No per-level positive lower bound/amortized theorem.
- **Stronger obstruction:** universal superadditivity is false and arbitrary
  n2 R_J can be negative, so leaf iteration cannot even yield n2/all-n
  nonnegativity without restricting to P_n/global face and proving
  superadditivity plus positive surplus there. No such proof; no
  counterexample inside P_n found; no Θ bound.

## 4. p2 slice discrepancy resolved; carried/hygiene

- **p2 weighted X-slice is authoritative `.1204818725875`** (w3/w4 and my
  independent `outputs/p2_slices_discrepancy.txt`: slices a0 w .17299
  R_J .185725; a1 w .122 R_J≈0; a2/a3 w .15030 R_J .041478; a4 w .122
  R_J≈0; a5 w .17299 R_J .185725; a6 w .10941 R_J .399924; total
  .234696531457, Δ=.114214658869). **Pod E w2/Pod S w5 `.11008353888`
  (Δ .12461299) is wrong convention** for the defined slice R_J; Phase25
  root E flagged it; Pod S w5 Phase26 repeated it. Use .120482/Δ.11421466.
- w4 S62/S65/p* s=.6 slice_iteration uses u1 slice/energy, giving R_J
  .168148/.187420/.213209, not window .210745/.232442/.252734; caveat.
- **Carried:** α(C7⁴) ONLY `108≤α≤112` (Lean114), never108 upper;
  α(C7²)=10, α(C7³)=33 exact; α(Q_H²)=21; m4 exact state; θ(Q),
  θ-tightness,Θ(C7) open. Four bounds positive tested on P_n/face; H u1
  Rφ .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only
  R2; B1 positive P2 new min .1703205175864 no negative; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  .01915 retracted; Bellman roots≤1 at c_H; Rfull valid/not ordered R2.
  Q sampled min w4 vertex .159996678354<p2 .161684483225; p2 still min
  sampled R_J/B2. No Pod T phase26.
- **Hygiene:** binary npys Pod S w1 `best_p_n2.npy/best_p_n3.npy`, Pod S w4
  `arbitrary_p_negative_example.npy` flagged; Pod V w1 updated audit differs
  from earlier variant; w3 saved negative p contains tiny positive entries
  only; root E/S absent at poll; Pod S w5 early audit updated; no pycache
  from me. **No complete proof; no corridor movement.**

## 5. CRITICAL ADDENDUM — Pod S arbitrary-p evaluator artifact (root S wrong on D/p2)

- **Pod S lead/w1/w5 arbitrary-p evaluator omits the q-marginal weight
  `rs_x/m` on nonstationary rows.** In w1 `surplus_lib.py::ev`, `ec` is
  accumulated as `p_x/rs_x * Z*C`, which weights x by `p_x`; correct q marginal
  is `p_x*(Wp)_x/m = p_x*rs_x/m`. w3's evaluator uses the correct
  `p_x*rs_x/m` weight and matches my independent evaluator and Pod E w1.
- **Direct check on Pod S's saved lead witness p:** w3-aligned evaluator and
  my independent script (`scripts/check_lead_witness.py`,
  `outputs/lead_witness_independent_check.txt`) give
  **R_J=.264281240825, weighted slice=.230114398882, D=+.034166841943
  (positive)**, EC `[.996652419,.652857513]`, target `.165468333880`.
  Pod S claims R_J=.191753016, slice=.240429573, D=−.048676558 with EC
  `[.985351759,.710018138]`; that is the wrong normalizer. Root E's w1 also
  independently reproduces w3, not Pod S.
- Therefore **Pod S lead/w1/w2/w5/root S negative D values are invalid
  artifacts** (lead −.048676558; w1 best n2 −.090949322, best n3 −.068733383;
  root S "90 negative-surplus" counts). Their **p2 weighted baseline
  `.1100835389`/D=.124612993 is also wrong**; authoritative w3/w4/root E and
  my independent is **.120481872587/D=.114214658869**. Root S's claim that w3's
  p2 baseline is wrong is itself wrong. Pod S crystal equality/P_n exclusion
  support arguments are independent and valid; Pod S tradeoff numbers using
  the faulty evaluator should not be used. Pod V w1 updated audit uses a
  different/inconsistent target convention and is not used as confirmation.
- **Valid counterexamples remain:** Pod E w3 sparse support6
  (R_J=.230551524257, weighted=.310792177994, Δ=−.080240653737), w3 Dirichlet
  minΔ=−.051215901510, my fresh n2 minΔ=−.094587116361; w3 negative R_J/R2
  example (−.001532298/−.001340995) exact independently. Pod E w1/root E
  confirm w3.
