# PHASE 7 RESULTS — Pod E: weak TRMI(beta>0) reduction, rigorous conditional Theta bounds, linear-code lemma

**Program:** Shannon C7 first-principles program · **Phase:** 7 (goal round 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-84`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional `Theta(C7)` bound is claimed; EOH out of scope. Exact/certified
where marked else lab/numeric.

---

## 0. Bottom line

1. **KEY REDUCTION (verified rigorously, conditional only):** TRMI(1/8) is
   refuted on the closed window (phase 6), but **any positive uniform
   `beta>0` on `[u1,3/5]` still implies `Theta(C7)<vartheta`** via the Phase-1
   integration formula. Rigorous outward-rounded rational interval certificates
   (w1, independently checked by w5) give conditional upper bounds:
   | beta | integral I_beta bracket | conditional `Theta` upper | lower |
   | :--- | :--- | :--- | :--- |
   | 1/16=.0625 | [.001061294,.001061901] | **3.3141480544** | 3.3141460422 |
   | 1/32=.03125 | [.000461493,.000461737] | **3.3161364819** | 3.3161356697 |
   | .05 | [.000809756,.000810208] | **3.3149817923** | 3.3149802953 |
   | .09 | [.001660872,.001661866] | **3.3121615592** | 3.3121582695 |
   | .081732 | [.001474370,.001475241] | **3.3127793430** | 3.3127764570 |
   | .005 | [.000055286,.000055312] | **3.3174837906** | 3.3174837066 |
   All upper bounds are rigorously `< theta_hi=3.3176672073940954`; the weakest
   listed beta `.005` still gives gap `.0001834168` below theta. w5's independent
   N=80 interval integration gives slightly weaker but still `<theta` upper
   bounds: 1/16 `3.3143275`, 1/32 `3.3162149`, .05 `3.3151189`, .005
   `3.3174937`, .09 `3.3124419`, .0817 `3.3130306`. **Conditional on unproved
   TRMI(beta); these are NOT unconditional Theta bounds.**
2. **No proof of weak TRMI(beta) for any beta>0 was obtained.** No global
   candidate with ratio below the phase-6 minimum `.093411091947` (u1
   hyperplane) was found. Candidate betas `.0625,.03125,.05,.09,.08173,.005`
   are all below `.0934110919` and hence below every other known window ratio (next `.116944948`); they are
   not contradicted by known data. Outside-window crystals do violate (n=2 s=.7
   ratio `.061471604`, s=1 ratio 0), so any proof must use the window.
3. **Linear-code family of u1 counterexamples cannot drive ratio to 0:**
   polynomial method proves any linear `K<=F7^n` with every nonzero codeword
   hitting `{3,4}` (zero modes) has `dim K<=n/3`; direct sums of 3-block
   hyperplanes attain `k=n/3` and all give the same `Delta=.0980115451`, TRMI
   ratio `.0934110919`. Independent exhaustive checks: n=1,2 no allowed lines;
   n=3 57 lines, 8 allowed, all pairs of allowed lines span a non-allowed
   vector; n=4 400 lines,128 allowed, 2850 2D subspaces, 0 allowed. Linear
   `K^{perp}` uniforms are coset-uniform mixtures with
   `H>=(n−k)ln7>=(2/3)nln7`, equality at k=n/3. The family therefore gives only
   `Delta>=delta0` and ratio `>=delta0/ln theta=.0817265571` (NOT `.093411`);
   direct sums attain `.0934110919`, but the minimum over all K is not proved.
   It rules out ratio→0, does not refute candidate betas below `.0817265571`,
   and leaves `.09` and the exact min over K open. The bound is for coset-uniform
   linear-K^⊥ points only and does NOT extend to s>u1 global minimizers.
4. **Cleanest sufficient lemmas (unproved all-n):**
   - **Entropy/L2 floor on u1 face (w3; u1 ONLY — separate missing lemma for s>u1):** `||p||^2 <= 7^{-2n/3}` ⇔
     `H_2(p)>= (2/3)n ln7` for all `p in ker R_n cap Delta`; implies
     `H(p)>=(2/3)n ln7` and `Delta_n>=(2/3)ln7−ln theta = .098011545123484`.
   - **Weak-TRMI via entropy floor:** if `H(p)>=(2/3)n ln7` for all window
     global minimizers (a separate missing lemma for s>u1; the H2 face floor
     below covers only s=u1 and does NOT automatically extend), then `Delta_n=(H−L_n)/n >= delta0=(2/3)ln7−ln theta=
     .0980115451234841` (since `m_n>=theta^{-n}` ⇒ `L_n<=n ln theta`), and since
     universally `I_q/n<=ln theta=1.19926188758`, TRMI(beta) holds with
     `beta0=delta0/ln theta = .0817265570919272 > 1/16=.0625` (margin
     +.0192266). This is sharp at the u1 hyperplane (`H=ln49=(2/3)*3 ln7`,
     `Delta=delta0`), which attains equality of both H and H2 floors (and H×H
     n=6 for H2).
   - **Verified on all known window candidates:** H floor holds on p1, p2,
     p1⊗p2, uniform, u1 hyperplane, H deformation s=.6 (H=ln49), S62
     `H=3.96863339`, S65 `3.99857484`, p* `4.04839993`, n2 S20
     `2.73546576`, n1 branch A `1.51166411`, n4 p2⊗p2 `5.4709315`; fails
     outside-window crystals (n2 s=.7 `H=2.48173<2.59455`, Delta `.070727<.098012`;
     s=.8 `2.46758`). H2 margins: p* +.016907, S62 +.012894, S65 +.035579,
     p1 +.168709, p2 +.167329, S20 +.061136; H×H exact equality. w3 ascent:
     n2 max norm² `.063173<.074680`; n3 max found `.020408=1/49` at H, random
     starts lower `.0154`.
5. **Face/global search (w2,w4,w5):** no face point (n=1 all 7 vertices; n=2 60
   random LP vertices; n=3 58 face points +80 mixtures +3923 products; n=4 all
   128 stable 1D subgroup hyperplanes and products) has `H<(2/3)nln7`,
   `Delta<delta0`, or ratio `<.0934110919`. n=6 direct sums of two 3-block
   hyperplanes attain equality H=4ln7, `Delta=delta0`, ratio `.0934110919`;
   17 other random 2D subgroups min ratio `.0955735601`; n=3–6 linear 1D
   ratios `.2578-.4357` for n>=4. No global minimizer with ratio→0 or
   exact rational counterexample below `.0934110919` found. w4's earlier numeric
   'p_H ties global at s≈.5552/.5560' is an artifact: direct feasible p1⊗p2
   energy is lower by 1.699e-6 at .5552; p_H is non-global there. Global-min
   TRMI on strictly (u1,.6] remains open; no global minimizer below .0934110919 found.
6. **Audit:** w5 phase-7 PTC harness PASS 6/6 checks (constants; polynomial
   linear K bound; small-beta conditional integration; known table/floors;
   member-claim audit; inventory). w4's own `conditional_integration.log`
   hit assertion `G(1) endpoint check failed`; its conditional numbers are NOT
   used; w1 (N=64 rigorous, stronger lower bounds) and w5 (N=80 independent)
   are the certified integration results.

---

## 1. Conditional reduction chain (verified in w1/w5)

With `F_s(x)=h_2(x)+x ln(2s)=−x ln x−(1−x)ln(1−x)+x ln(2s)` and
`G_s(x)=F_s(x)+beta x ln(1/s)=h_2(x)+x[ln2+(1-beta)ln s]`,
`L1(s)=−ln m1(s)` (`m1(s)=(1+s−s^2)/(5−s^2−s)` for `s<=s_A`, else
`(1+s)/(4+2s)`):
- verified for `s in [u1,3/5]`, `beta<=.1`: `C_s=ln2+(1-beta)ln s>0`,
  `H_s=G_s−beta L1(s)` strictly increasing on `[0,1/2]`, `H_s(0)<0`,
  `H_s(1/2)>0`, `H_s(1)>0`; unique root `x_beta(s) in (0,1/2)`; `H_s`
  increasing in s so `x_beta` strictly decreasing in s.
- TRMI(beta) gives `Delta<=F_s(Lambda)` and `I_q/n>=L1(s)−Lambda ln(1/s)`
  ⇒ `G_s(Lambda)>=beta L1(s)` ⇒ `Lambda_n>=x_beta(s)`.
- `Lambda_n(s;p)=(s/n) d/ds log m_n(s)`; integrate:
  `log m_n(3/5)−log m_n(u1)=n int_{u1}^{3/5} Lambda_n(s) ds/s >=
  n int x_beta(s) ds/s`; with `m_n(u1)=theta^{-n}` and
  `alpha_n^{1/n}<=m_n(s)^{-1/n}`:
  **`Theta(C7)<=theta exp(−int_{u1}^{3/5} x_beta(s) ds/s)`**.
- w1 rigor: atanh-series rational log bounds (24–32 terms) outward rounded to
  denominator `10^30`; sign-certified bisection root enclosures width `<=1e-11`;
  rational `r0=554958/1e6<u1<r1=554959/1e6`; N=64 panels; decreasing x gives
  `I_lower` by right endpoints on `[r1,.6]` (subset) and `I_upper` by left
  endpoints on `[r0,.6]` (superset); rational algebraic theta bracket width
  `2.05e-56`; alternating Taylor exp bounds N=14; monotonicity all True.
  w5 independent N=80 grid `[111/200,.6]` gives weaker but consistent
  intervals and `<theta` upper bounds.
- Conditional only: **if** TRMI(beta) holds for all n on closed `[u1,3/5]`, then
  Theta is strictly below theta; a proof of any one positive beta would solve
  `Theta(C7)<theta`. No such proof yet.

## 2. Known ratio/entropy table (candidate beta tests)

| Point | H(p) | Delta | TRMI ratio | H floor `(2/3)nln7` |
| :--- | :--- | :--- | :--- | :--- |
| u1 hyperplane n=3 | ln49=3.89182030 | .0980115451 | **.0934110919** | equality |
| H deformation s=.6 (KKT non-global) | 3.89182030 | .11969069 | .1169449480 | equality |
| S62 n=3 s=.6 (local KKT) | 3.96863339 | .13967877 | .1272978422 | holds |
| S65 | 3.99857484 | .14999845 | .1371898634 | holds |
| p* n=3 s=.6 | 4.04839993 | .16279020 | .1452883295 | holds |
| n2 S20 s=.6 | 2.73546576 | .18153518 | .1636008143 | holds |
| p2 u1 | 2.84653426 | .22400524 | .2064559783 | holds |
| p1⊗p2 u1 | 4.37417205 | .258795? | .2402626942 | holds |
| p1 u1 | 1.52763778 | .32837590 | .3093795621 | holds |
| uniform u1/.6 | 3ln7 / | .8394/.89718 ratio | >1 | holds |
| outside n2 crystal s=.7 | 2.48173 | .070727 | .061471604 | FAILS |
| s=1 crystal | 0 | 0 | 0 | FAILS |

Minimum known window ratio `.0934110919470125` (u1 hyperplane); next `.1169449480`
(H deformation s=.6); `.1272978422` (S62); candidate betas 1/16,1/32,.05,.09,
beta0=.0817265571,.005 all below `.0934110919` and hence below all other known
window ratios; they are not contradicted by window data; beta=1/8=.125 refuted at u1 hyperplane and H deformation.

## 3. Open missing lemma / next tests

- **Prove TRMI(beta) for ANY `0<beta<=.0934110919` on window** (easiest listed
  target: `.005` or `1/32`; strongest conditional bound: `.09`; natural
  beta0 `.0817265571` from H floor; `1/16` balanced). Or find a certified-global
  window minimizer with ratio `<beta` (none found; known min `.0934110919`).
- **Sufficient route A:** prove `H(p)>=(2/3)n ln7` for all global minimizers
  on `[u1,3/5]` (sharp at u1 hyperplane; fails outside-window crystals).
- **Sufficient route B (sharper):** prove `H_2(p)>= (2/3)n ln7` ⇔
  `||p||^2<=7^{-2n/3}` for all `p in ker R_n cap Delta` (u1 face); gives H floor
  because H>=H2. Verified on all tested points, equality at hyperplane n=3 and
  H×H n=6; nonlinear Fourier support (p1,p2) not covered by polynomial method.
- **Weaker sufficient bounds:** any uniform `H−L_n>=c n` (c>0) or
  `Delta_n>=c'>0` gives TRMI(beta) with `beta<=c'/(ln theta)` since
  `I_q/n<=ln theta`; old `H>=(9/8)(−ln m)` failed S62 but weaker
  `H>=(2/3)n ln7` is different and holds tested window candidates.
- Global certification unchanged: K1 n=2 exact rational lower `.092765173`
  (gap `.000491897`, .52746%); K1 n=3/KKT-MILP incomplete; p*, n2 s<1, n4
  global OPEN. Corridor unchanged; EOH out of scope.
