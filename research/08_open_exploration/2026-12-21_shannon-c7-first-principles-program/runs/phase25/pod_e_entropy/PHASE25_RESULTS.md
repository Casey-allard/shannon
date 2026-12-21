# PHASE 25 RESULTS — Pod E: slice-face claim FALSE at H/p2; no naive slicing induction; amortized potential open

**Program:** Shannon C7 first-principles program · **Phase:** 25 (goal round 24)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-144`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line

1. **Slice-face claim is FALSE at tight/nonproduct points.** First-coordinate
   normalized slices `p_a=p(a,·)/w_a` (w3/w4/w2, u1):
   - **Face slices:** p1²→p1 (5/5, energy θ^-1), p1³→p1² (5/5),
     p1⊗p2→p2 (first slices 5/5; last slices 7/7 NONface), uniform n3→n2
     (7/7).
   - **NONface:** **H n3 all 7 first and 7 last slices are uniform on affine
     lines of 7 points in F7²**, mass1/7, density1/49; **nonface crystals**
     (`q` diagonal, all `C_i=1`, `E[a]=0`, **slice R_J=R2=R_phi=0**); energy
     `1/7=.142857` vs θ^-2 `.090852`, residual `.05201`. H's entire gap
     `R_J=R2=.08125121`/R_phi `.15249066` is mixing/first-level. **p2 n2 all
     7 slices nonface**, supports2–4, energies `.448–.680` vs θ^-1
     `.301417`; slice R_J by a `[.185725,0,.041478,.041478,0,.185725,
     .399924]` (two zero-gap slices mass .122 each). **S62/S65/p* at u1 0/7
     face** (res max .200/.167/.237); Hdef/S20 s=.6 nonface. **H×H** first
     slices `line⊗H` on n5 nonface: residual .0014, R_J=R2 `.08125121`,
     R_phi `.15249066`, mass1/7; `H^m` first slice `line⊗H^{m−1}`:
     R_J=`(m−1)*.08125121`; per-n deficit vs c_H(3m−2) constant
     `2c_H=.054167`.
2. **No X-slice entropy identity (w3):** chain rule
   `H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1)` is exact but suffix conditional given
   `X=x,Y1=y` is proportional to `p_{y,z}W(x_suf,z)` (row-weighted Y-slice),
   NOT normalized X-slice `p^(x1)`. Weighted X-slice R_J lies below parent:
   p2 `.120482 vs .234697` (Δ .114215); S62 `.134870 vs .210745` (Δ .075874);
   S65 `.146831/.232442` (Δ .085611); p* `.167577/.252734` (Δ .085157); H `0
   vs .081251` (Δ .081251); uniform n3 `1.407199 vs 2.110798` (Δ .703599).
   w2 entropy-chain identity residual `≤6.66e−16`; but mixing term is essential.
3. **Naive slicing induction fails (w4):** gap
   `R_J−(first-level+Σw_aR_J(slice))` negative: p2 `−.073006`, H `−.300025`,
   S62 `−.104051`, S65 `−.103813`, p* `−.032707`, Hdef `−.308208`, S20
   `−.052540`; target residual nonzero: p2 `.035827`, H `.300025`, S62
   `.076366`, S65 `.073607`, p* `.020202`, Hdef `.308208`, S20 `.020645`.
   H slice energy excess weighted `.052` far below `.300` deficit; no positive
   amortized correction found. No counterexample to R_J>0; all slice R_J≥0 and
   totals positive. Slice R_J ranges: S62 `.07385–.27473`, S65
   `.06064–.26163`, p* `.01064–.32947`, S20 `0–.44096`, Hdef all0.
4. **Candidate inequality `R_J(p)≥Σw_aR_J(p_a)` (w2) held on all 10 tested
   points** (surplus p1²/p1³/p1⊗p2 +.205; H base .081251, weighted slice0,
   surplus +.081251; uniform n2/n3 +.703599; p2 base .234697, weighted
   `.110084` per w2 (w3/w4 give `.120482` exact-weight value), surplus
   `.124613`; S62 u1 eval +.067947; S65 +.080540; p* +.068997; H×H R_J
   .16250242, weighted .08125121, surplus .08125121). No induction
   counterexample, but this inequality alone does not give a lower bound on
   weighted slice sum; w4's full induction gap is negative. **w2 weighted
   `.110084` differs from w3/w4 `.120482`; w3/w4 slice tables authoritative;
   w2 qualitative no-counterexample conclusion stands.**
5. **B1 mixing negative at H:** full B1 `−.037884` while all H slices B1=0;
   B2 mixing `+.047051`. So induction must use nonlinear B2/R_J, not B1.
6. **Missing theorem:** no valid all-n induction or amortized potential. Need
   global amortized mixing inequality
   `R_J(p)≥Σw_aR_J^mod(p_a)+M(p)+c n`, or conditional/Y-prefix potential with
   expected drift≥c per coordinate on nonface slices, controlling zero-gap
   line-uniform slices/energy excess/KKT slack; H×H/H^m need amortized block
   correction `.081251` per H block for arbitrary n not multiple3. No invalid
   support-E L used. No proof/counterexample; all tested R_J/R2/R_phi positive.

## 1. Audit / status

w5 PTC harness report PASS checks `parents.known_values`;
`slices.face_membership`; `slices.chain_amortized_gaps`;
`audit.phase25_member_claims`; `audit.phase25_inventory`. w2 10-point slice
decomposition; w3 first/last slice analysis and weighted X-slice deficit; w4
slice tables/naive induction gaps/amortized tests; w1 slice evaluator.
**No counterexample to true floors; no amortized potential proof; no
unconditional Theta bound.** If uniform R_J≥c n (or R2/R_phi/B2) proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (H c=.02708374→β≈
.02258). Global certification unchanged: K1 n=2 `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH
out of scope.
