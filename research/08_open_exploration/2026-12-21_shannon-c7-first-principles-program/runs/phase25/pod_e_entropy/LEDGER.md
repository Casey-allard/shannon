# LEDGER (Phase 25) — Pod E, task-144

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-25 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **Slice-face claim** | FALSE at H/p2/nonproducts. Face slices only products/uniform: p1²→p1(5/5 energyθ^-1),p1³→p1²,p1⁴→p1³,p1⊗p2 first→p2(5/5),uniform n3→n2(7/7). w1 90+7 slices only34 face; all p2,p2²,H,H×H,S62,S65,p*,S20 nonface. H n3 all7 first/last slices uniform affine lines (x1,x2)=(3a+2t,t),mass1/7,density1/49, nonface crystals q diagonal C_i=1 E[a]=0 slice R_J=R2=Rphi=0; energy .142857 vsθ^-2 .090852 residual .052005170575,maxbad Fourier1; H entire gap .081251 mixing. H×H slices q_a⊗pH n5 energy/KKT excess .00142412485,maxbad1/49,slice R_J=R2 .0812512111; H^m first slice R_J=(m−1)*.08125121, deficit2cH=.054167 constant. p2 all7 nonface supports2–4 energies .448–.680 vsθ^-1 .301417,excess .14650–.37852,maxbad .488–.772,KKT neg a2,3,6; slice R_J [.185725,0,.041478,.041478,0,.185725,.399924],R2 0–.36389;p2² all7 nonface slice R_J .23470–.58426. S62/S65/p* u1 0/7 face res .200/.167/.237; ranges S62 .07385–.27473,S65 .06064–.26163,p* .01064–.32947,S20 0–.44096,Hdef0; all slice R_J≥0 | **refuted** |
| E1 | **Entropy/mixing identities and deficits** | Chain rule H(Y|X)=H(Y1|X)+EH(Y_suffix|X,Y1) exact residual≤6.66e−16; suffix cond given X,Y1 ∝p_{y,z}W(x_suf,z), not normalized X-slice. Weighted X-slice R_J below parent: p2 .120482 vs .234697 Δ.114215; S62 .134870/.210745 Δ.075874; S65 .146831/.232442 Δ.085611; p* .167577/.252734 Δ.085157; H0/.081251 Δ.081251; uniform n3 1.407199/2.110798 Δ.703599. Naive gap R_J−(first-level+ΣwR_Jslice) negative p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual nonzero p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645. H slice energy excess .052 far below .300 deficit; no positive amortized correction | **lab deficits; no identity** |
| C1 | **w2 candidate inequality** | R_J(p)≥Σw_aR_J(p_a) held all10 tested; surplus p1²/p1³/p1⊗p2 +.205,H +.081251,uniform +.703599,p2 +.124613(w2 weighted .110084 vs w3/w4 exact .120482),S62 u1eval +.067947(min),S65 +.080540,p* +.068997,H×H +.08125121. No counterexample, but weighted sum not bounded; w4 full induction gap negative; disagreement w2 weighted p2 vs w3/w4 noted; w3/w4 authoritative | **empirical; no induction** |
| B1 | **B1 mixing negative** | Full H B1 −.037884 while all slices B1=0; B2 mixing +.047051; induction must use nonlinear B2/R_J not B1 | **negative** |
| O1 | **Missing theorem** | global amortized mixing inequality R_J(p)≥Σw_aR_Jmod(p_a)+M(p)+c n, or conditional/Y-prefix potential with expected drift≥c per coordinate on nonface slices, controlling zero-gap line-uniform slices/energy excess/KKT slack; H×H/H^m amortized block correction .081251 per H block for arbitrary n not multiple3. No invalid support-E L | **open** |
| C2 | **Conditional chain** | uniform R_J≥c n (or R2/Rphi/B2) ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; H c=.02708374→β≈.02258 | **conditional** |
| A1 | **Audit (w5)** | PTC report PASS checks parents.known_values; slices.face_membership; slices.chain_amortized_gaps; audit.phase25_member_claims; audit.phase25_inventory. w2 10-point decomposition residual≤6.66e−16; w3 first/last slices+weighted deficits; w4 slice tables/gaps; w1 90+7 slices; no negative/counterexample; no amortized proof | **audit** |

## Verdict

- **Slices of global minimizers are NOT face points at H/p2/S62/S65/p*/H×H/
  nonproducts; face only products/uniform. H slices are zero-gap line-uniform
  crystals; H entire gap .081251 is mixing. p2 slices nonface energies above
  face.**
- **No X-slice entropy identity; suffix conditional is row-weighted Y-slice;
  weighted slice R_J below parent; naive slicing induction gaps negative;
  no positive amortized correction/potential found. w2 candidate
  R_J≥ΣwR_Jslice held tested but insufficient; B1 mixing negative, B2 positive
  mixing necessary.**
- **No proof/counterexample; no amortized potential; no unconditional Theta
  bound; corridor unchanged; EOH out of scope.**
