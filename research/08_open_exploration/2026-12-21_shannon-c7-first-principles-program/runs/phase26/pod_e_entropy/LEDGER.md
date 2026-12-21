# LEDGER (Phase 26) — Pod E, task-146

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `refuted`, `unproved`, `open`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-26 results | Status |
| :--- | :--- | :--- | :--- |
| U1 | **Universal X-slice superadditivity** | FALSE. w3/w1 sparse n2 support6 indices [15,30,35,36,40,41] weights [.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]: parent R_J .2305515243, EC [.8944822938,.7139116443], target .217954718151; slice masses [0,0,.00300552,0,.38620639,.61078808,0]; slice R_J a2=0,a4=0,a5 .50883799; weighted .3107921780; Δ −.0802406537. w2 4000 targeted n2 361/4000 Δ<0 min −.1209107858 support6; n3 45/740 negative min −.0954187925. w1 random n2 945/4686 min −.1185452358; n3 360/1250 min −.0468426138. w4 n4 rand298 Δ−.0101338993,rand297 −.0083028058,rand303 R_J−.0071725270,rand305 R_J−.0004805160 Δ−.0048144361. Not all-n proof | **refuted arbitrary p** |
| N1 | **Arbitrary n2 R_J negative** | w2 min −.0074102721773 support6 (EC [.9432742311,1.0],Λ.0558776386,83/4000<0); w3 random min −.00258948 18/400 example R_J−.00153230,R2−.0013410; w1 12/4686 negative min−.0015726748; n3 w1 20/1250 min−.0087310656. Off-face consistent with R_J≤H−L; no face/global counterexample. n1 empirical ≥0: w1 25615 min~−2.3e−16,w2 2000 ~−2.2e−16,w3 1000 ~−2.2e−16; root25k consistent | **refuted universal R_J≥0; n1 unproved** |
| F1 | **Face/global candidates positive** | w4 surpluses min S62 u1 .05198555,S65orig .06106059,p* .06817007,S20/S20² .07237349,H/Hdef/H×H .08125121,p2/p2² .11421466,p1²/p1³/p1⊗p2/p1⁴ .20499990,uniform n2/n3 .70359941; correct p2 weighted slice .120481872587 Δ+.114214658869; w2 old .110084 missing root row mass superseded. No face/global counterexample; inequality empirical only | **lab face positive** |
| E1 | **Equality** | single first-coordinate slice p=δ_a⊗q gives Δ=0; point masses; deterministic/independent-set/line crystals R_J=0 Δ=0; no other equality found; exhaustive unproved | **empirical** |
| I1 | **Iteration/linear gap** | Universal inequality false so leaf iteration unavailable; even if true+n1≥0 recursion gives only R_J≥Σleaf mass R_J≥0 not cn; needs per-level mixing surplus/amortized drift. w4 p1^m/uniform per-level surplus constant→linear; H surplus only top level; p2²/S20² irregular positive; arbitrary n4 negative level surplus. True conditional suffix row-weighted Y-slice not X-slice; Phase25 obstruction stands | **no linear gap** |
| M1 | **Missing** | face-only quantitative superadditivity/mixing inequality or amortized potential giving R_J≥cn, or n1 R_J≥0 proof; universal arbitrary-p route dead. No invalid support-E L | **open** |
| C1 | **Conditional chain** | uniform R_J≥cn (or R2/Rphi/B2) ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; H c=.02708374→β≈.02258. No proof/no unconditional Theta bound | **conditional** |
| A1 | **Audit** | w1 independent confirmation w3 exact; w2 confirmation; w4 n4 counterexamples; w5 PTC PASS5/5 docs present; audit flag: w2 stored extrema not reproducible under normalized q (w5 +.00605664/+.06879262 vs w2 −.00741027/−.12091079); w2 numeric minima need recalculation; qualitative refutation stands via w3/w1/w4 | **audit** |

## Verdict

- **Universal X-slice superadditivity REFUTED for arbitrary p** (exact n2
  sparse counterexample Δ−.0802406537; random w2/w1/w4 confirmations, n2/n3/n4
  negative Δ). **Arbitrary n2 R_J can be negative off-face** (min
  −.0074102722), consistent with R_J≤H−L; n1 empirical ≥0 unproved.
- **Face/global candidates still positive and satisfy inequality with positive
  surplus (empirical; min S62 u1 .05198555); no face/global counterexample.
  Equality single-slice/product point masses/crystals. Iteration does NOT
  give all-n linear gap; only nonnegativity at best.** Missing quantitative
  face-only mixing/amortized potential. No unconditional Theta bound;
  corridor unchanged; EOH out of scope.
