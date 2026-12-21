# POD E REPORT — Phase 25 (goal round 24): slices of global minimizers NOT face points at H/p2; no naive induction; amortized potential open

**Program:** Shannon C7 first-principles program · **Phase:** 25 (goal round 24)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-144`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Slice-face claim FALSE at H/p2/nonproducts

First-coordinate normalized slices `p_a=p(a,·)/w_a` at u1. **Face slices only
products/uniform:** p1²→p1 (5/5 energyθ^-1), p1³→p1², p1⁴→p1³, p1⊗p2 first→p2
(5/5), uniform n3→n2 (7/7). w1 90 ordinary+7 H×H slices: only34 face; **all
p2,p2²,H,H×H,S62,S65,p*,S20 nonface**.

**H n3:** all7 first and7 last slices uniform on affine lines of7 points
`(x1,x2)=(3a+2t,t)`, mass1/7, density1/49; **nonface crystals** (`q`
diagonal, all `C_i=1`, E[a]=0, **slice R_J=R2=R_phi=0**); energy
`1/7=.142857` vs θ^-2 `.090852`, constant KKT/energy excess
`+.052005170575`, maxbad Fourier1. **H's entire gap R_J=R2 `.08125121`/
R_phi `.15249066` is mixing/first-level.**

**p2 n2:** all7 nonface supports2–4, energies `.448–.680` vs θ^-1 `.301417`;
energy excess `.14650–.37852`, maxbad Fourier `.488–.772`, KKT on-support
negative a=2,3,6; slice R_J by a `[.185725,0,.041478,.041478,0,.185725,
.399924]` (two zero-gap slices mass .122 each), range0–.34957; R2
0–.36389; B2 a0 `.177819`. p2² all7 nonface excess `.01331–.03439`, slice
R_J `.23470–.58426`.

**H×H** slices `q_a⊗pH` n5 nonface: energy/KKT excess `.00142412485`,
maxbad Fourier1/49, slice R_J=R2 `.0812512111`, Rphi `.15249066`, mass1/7;
`H^m` first slice `line⊗H^{m−1}` R_J=`(m−1)*.08125121`, per-n deficit vs
c_H(3m−2) constant `2c_H=.054167`. S62/S65/p* u1 0/7 face; Hdef/S20 s=.6
nonface. Slice R_J ranges S62 `.07385–.27473`, S65 `.06064–.26163`, p*
`.01064–.32947`, S20 `0–.44096`, Hdef0. All slice R_J≥0; no counterexample.

## 2. No X-slice identity; naive induction gaps negative

Chain rule `H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1)` exact (w2 residual≤6.66e−16),
but suffix conditional given `X=x,Y1=y` ∝ `p_{y,z}W(x_suf,z)` (row-weighted
Y-slice), NOT normalized X-slice. Weighted X-slice R_J below parent: p2
`.120482 vs .234697` (Δ .114215); S62 `.134870 vs .210745` (Δ .075874);
S65 `.146831/.232442` (Δ .085611); p* `.167577/.252734` (Δ .085157); H `0
vs .081251` (Δ .081251); uniform n3 `1.407199 vs 2.110798` (Δ .703599).
w5 amortized gaps parent−avg own-m slice: products `.204999903`, uniform n3
`.703599411`, H `.081251211`, H×H `.081251211`, p2 `.114214659`, S62
`.094582254`, S65 `.106082561`, p* `.107694551`.

**Naive induction gap `R_J−(first-level+Σw_aR_J(slice))` negative (w4):**
p2 `−.073006`, H `−.300025`, S62 `−.104051`, S65 `−.103813`, p* `−.032707`,
Hdef `−.308208`, S20 `−.052540`; target residual nonzero p2 `.035827`, H
`.300025`, S62 `.076366`, S65 `.073607`, p* `.020202`, Hdef `.308208`, S20
`.020645`. H slice energy excess weighted `.052` far below `.300` deficit; no
positive amortized correction found.

**w2 candidate `R_J(p)≥Σw_aR_J(p_a)` held all10 tested:** surplus p1²/p1³/
p1⊗p2 +.205; H +.081251; uniform n2/n3 +.703599; p2 +.124613 (w2 weighted
`.110084`; w3/w4 exact weighted `.120482`; w3/w4 authoritative), S62 u1eval
+.067947 min, S65 +.080540, p* +.068997, H×H +.08125121. No induction
counterexample but weighted slice sum not bounded; full gap negative. **B1
mixing negative at H:** full `B1=−.037884` while slices B1=0; B2 mixing
`+.047051`; induction needs nonlinear B2/R_J, not B1.

## 3. Missing theorem / audit

**Missing theorem:** global amortized mixing inequality
`R_J(p)≥Σw_aR_J^mod(p_a)+M(p)+c n`, or conditional/Y-prefix potential with
expected drift≥c per coordinate on nonface slices, controlling zero-gap
line-uniform slices/energy excess/KKT slack; H×H/H^m need amortized block
correction `.081251` per H block for arbitrary n not multiple3. No invalid
support-E L used. No proof/counterexample; all tested R_J/R2/R_phi positive.

w5 PTC harness report PASS checks `parents.known_values`;
`slices.face_membership`; `slices.chain_amortized_gaps`;
`audit.phase25_member_claims`; `audit.phase25_inventory`. w1 90+7 slices; w2
10-point decomposition+entropy identity; w3 first/last slices/weighted
deficits; w4 slice tables/naive gaps. If uniform R_J≥c n (or R2/R_phi/B2)
proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (H
c=.02708374→β≈.02258). No unconditional Theta bound. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
