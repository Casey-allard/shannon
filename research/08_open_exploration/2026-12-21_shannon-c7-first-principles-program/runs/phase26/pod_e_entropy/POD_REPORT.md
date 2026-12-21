# POD E REPORT — Phase 26 (goal round 25): universal X-slice superadditivity REFUTED; arbitrary n2 R_J negative off-face; face points still positive; no linear gap

**Program:** Shannon C7 first-principles program · **Phase:** 26 (goal round 25)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-146`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Universal X-slice superadditivity is FALSE for arbitrary p

`R_J(p)≥Σ_a w_a R_J(p_a)` **refuted** (same u1 kernel; `p_a=p(a,·)/w_a`).
- **w3/w1 exact sparse n2 counterexample:** support6 indices
  `[15,30,35,36,40,41]`, weights `[.0030055245,.3862063932,.2562960553,
  .1029472189,.1041627264,.1473820817]`: parent `R_J=.2305515243172555`,
  parent EC `[.8944822938,.7139116443]`, target `.217954718151`; first-slice
  masses `[0,0,.00300552,0,.38620639,.61078808,0]`; slice R_J a2=0,a4=0,a5
  `.50883799`; **weighted slice `.3107921780460451`, Δ=−`.08024065372878958`**.
  w1 independently confirms exactly.
- **w2 targeted:** 4000 n2 distributions 361/4000 Δ<0, min Δ
  `−.1209107858175` support6 (`R_J=.2084798941`, weighted `.3293906799`);
  n3 740 random 45 negative, min Δ `−.0954187925` support6 (`R_J=.1273466`,
  weighted `.2227654`, EC≈[1,1,.7439488], Λ=.095345639).
- **w1 random:** n2 945/4686 Δ<0 min `−.1185452358`; n3 360/1250 min
  `−.0468426138`; n1 25615 min ~−2.3e−16.
- **w4 n4 (seed20261230):** rand298 support16 `R_J=.0250664981`, weighted
  `.0352003974`, Δ `−.0101338993`; rand297 support14 `R_J=.0058604962`,
  Δ `−.0083028058`; rand303 support21 **`R_J=−.0071725270`**, weighted≈0,
  Δ `−.0071725270`; rand305 support25 `R_J=−.0004805160`, Δ `−.0048144361`.

**Arbitrary n2 R_J can be negative:** w2 min `−.0074102721773` support6
(EC=[.9432742311,1.0], Λ=.0558776386, 83/4000 R_J<0); w3 random min
`−.00258948` (18/400), example `R_J=−.00153230`, R2 `−.0013410`; w1 12/4686
negative min `−.0015726748`; n3 w1 20/1250 min `−.0087310656`. Off-face,
consistent with `R_J≤H−L` where H−L can be negative; not a global minimizer.
**n1 arbitrary R_J≥0 empirically:** w1 25615 min ~−2.3e−16; w2 2000 min
~−2.2e−16; w3 1000 min ~−2.2e−16; root 25k consistent; likely true
(equality point masses/crystals), unproved.

**Face/global candidates still positive with positive surplus (no face/global
counterexample, empirical):** w4 min S62 u1 `.05198555`; S65orig `.06106059`;
p* `.06817007`; S20/S20² `.07237349`; H/Hdef/H×H `.08125121`; p2/p2²
`.11421466`; p1²/p1³/p1⊗p2/p1⁴ `.20499990`; uniform n2/n3 `.70359941`.
Correct p2 weighted slice `.120481872587`, Δ `+.114214658869`; w2 old
`.110084` missing root row mass on nonstationary slices, superseded.

## 2. Equality, iteration, missing theorem

- **Equality:** single first-coordinate slice `p=δ_a⊗q` gives Δ=0; point
  masses; deterministic/independent-set/line crystals `R_J=0`,Δ=0; no other
  equality found; exhaustive classification unproved.
- **Iteration does not give linear gap:** universal inequality false so leaf
  iteration unavailable. Even if true + n1 R_J≥0, recursion yields only
  `R_J(p)≥Σ_leaf mass·R_J(leaf)≥0` (nonnegativity), not `c n`; needs
  quantitative per-level mixing surplus/amortized drift. w4: p1^m/uniform
  per-level surplus constant ⇒ linear; H surplus only top level; p2²/S20²
  irregular positive; arbitrary n4 has negative level surplus. True
  conditional suffix laws are row-weighted Y-slices, not X-slices; Phase25
  obstruction stands.
- **Missing:** face-only quantitative superadditivity/mixing inequality or
  amortized potential giving `R_J≥c n`, or n1 R_J≥0 proof; universal
  arbitrary-p route dead. No invalid support-E L used. No unconditional
  Theta bound. w1/w2/w3/w4 docs present; w5 outputs/scripts present but
  README/submission missing at finalization (recorded honestly). If uniform
  R_J≥c n (or R2/R_phi/B2) proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional
  Θ<θ via Phase-7 (H c=.02708374→β≈.02258). Global certification unchanged:
  K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global
  OPEN. Corridor unchanged; EOH out of scope.
