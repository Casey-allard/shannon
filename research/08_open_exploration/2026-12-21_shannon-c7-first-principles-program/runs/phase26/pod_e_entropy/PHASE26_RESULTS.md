# PHASE 26 RESULTS — Pod E: universal X-slice superadditivity FALSE for arbitrary p; arbitrary n2 R_J can be negative; face points still positive

**Program:** Shannon C7 first-principles program · **Phase:** 26 (goal round 25)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-146`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line — universal inequality REFUTED

1. **`R_J(p)≥Σ_a w_a R_J(p_a)` is FALSE for arbitrary probability p** on
   V_n (same u1 kernel, slices `p_a=p(a,·)/w_a`).
   - **w3 sparse n2 counterexample** support6 indices `[15,30,35,36,40,41]`,
     weights `[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,
     .1473820817]`: parent `R_J=.23055152`; first-slice masses `[0,0,
     .00300552,0,.38620639,.61078808,0]`; slices R_J a2=0,a4=0,a5
     `.50883799`; **weighted slice `.31079218`, Δ=−`.08024065`**.
   - **w1 independently confirms w3 exactly:** parent R_J `.2305515243172555`, weighted slice `.3107921780460451`, Δ `−.08024065372878958` (parent EC `[.8944822938,.7139116443]`, target `.217954718151`). w1 random arbitrary: n2 945/4686 Δ<0 min `−.1185452358`, 12 negative R_J min `−.0015726748`; n3 360/1250 Δ<0 min `−.0468426138`, 20 negative R_J min `−.0087310656`; n1 25615 min ~−2.3e−16. p2 correct weighted `.120481872587`, Δ `+.114214658869`; w2 `.110084` was missing root row mass on nonstationary slices. Equality point/deterministic/independent-set/line crystals.
   - **w2 confirms** over 4000 targeted n2 distributions: **361/4000 Δ<0**;
     min Δ `−.1209107858175` at support6 (`R_J=.2084798941`, weighted slice
     `.3293906799`). n3 random: 45/740 Δ<0, min Δ `−.0954187925` support6
     (`R_J=.1273466`, weighted `.2227654`, EC≈[1,1,.7439488], Λ=.095345639).
   - **w4 n4 counterexamples (seed20261230):** rand298 support16
     `R_J=.0250664981`, weighted slice `.0352003974`, **Δ=−.0101338993**;
     rand297 support14 `R_J=.0058604962`, Δ=−.0083028058; rand303 support21
     **`R_J=−.0071725270`**, weighted≈0, Δ=−.0071725270; rand305 support25
     `R_J=−.0004805160`, Δ=−.0048144361. n2/n3 random min Δ ~−3e−17/−6.7e−16;
     n1 R_J≥0.
2. **Arbitrary n2 R_J can be NEGATIVE** (off-face, consistent with
   `R_J≤H−L` where H−L can be negative off face): **w2 min
   `R_J=−.0074102721773` support6** (EC=[.9432742311,1.0], Λ=.0558776386,
   83/4000 R_J<0); w3 random min `−.00258948` (18/400), example
   `R_J=−.00153230`, R2 `−.0013410`. This does NOT refute positive bounds at
   global minimizers/face; arbitrary p is not a global minimizer.
3. **n1 arbitrary R_J≥0** empirically: w3 1000 min ~−2.2e−16; w2 2000 min
   ~−2.2e−16; root 25k sample consistent. No real negative n1 found; likely
   n1 R_J≥0 (equality at point masses/independent-set crystals), unproved.
4. **Face/global candidates still satisfy inequality with positive surplus
   and positive R_J; no face/global counterexample** (empirical):
   w4 surpluses min **S62 u1 `.05198555`**; S65orig `.06106059`; p*
   `.06817007`; H `.08125121` (only top level; slices leaf0); Hdef
   `.08125121`; p2² `.11421466`; p2 `.11421466`; p1²/p1³/p1⊗p2/p1⁴
   `.20499990`; S20 `.07237349`; S20² `.07237349`; uniform n2/n3 `.70359941`.
   w3/Phase25 p2 exact weighted slice `.120482`; w2's earlier `.110084` was
   incorrect/not used. H×H surplus `.08125121`; H^m per-block `.08125121`.
5. **Equality characterization (numeric/analytic):** w2: any distribution
   supported in a single first-coordinate slice `p=δ_a⊗q` has only slice q,
   `R_J(p)=R_J(q)`, Δ=0; point masses. w4: equality point masses and uniform
   on independent sets/codes (`R_J=0`, Δ=0); no other equality found.
   Whether these are all equality cases unproved. w3: equality at least for
   `p=δ_a⊗q` (tensor additivity; point masses both0).
6. **Iteration does NOT yield an all-n linear gap:** universal inequality is
   false, so leaf iteration cannot be used. Even if it held with n1 R_J≥0,
   recursion to leaves yields only `R_J(p)≥Σ_leaf mass·R_J(leaf)≥0`
   (nonnegativity), not `c n`; need quantitative per-level mixing
   surplus/amortized drift. w4 iteration: p1^m/uniform per-level surplus
   constant ⇒ linear; H surplus only top level; p2²/S20² irregular positive;
   arbitrary n4 has negative level surplus. True conditional suffix laws are
   row-weighted Y-slices, not X-slices; Phase25 obstruction stands. No
   linear-gap proof; no face/global counterexample.

## 1. Status / audit

- Universal X-slice superadditivity **refuted** at n2 (w2/w3), n3 (w2), n4
  (w4); arbitrary n2 R_J negative; n1 nonnegative empirically. Face/global
  candidates all positive and inequality holds with surplus (empirical).
  No invalid support-E L used. No proof of face-only inequality or n1 R_J≥0.
- **Missing:** quantitative face-only superadditivity/mixing inequality or
  amortized potential giving `R_J≥c n`; universal arbitrary-p route dead.
  w1/w5 docs status recorded in ROSTER; w5 PTC audit pending/see member
  report; no unconditional Theta claim.
- If uniform `R_J≥c n` (or R2/R_phi/B2) proved ⇒ `H−L≥c n` ⇒
  `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ` via Phase-7 (H c=.02708374→β≈.02258).
  All conditional/unproved. Global certification unchanged: K1 n=2
  `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
  Corridor unchanged; EOH out of scope.
