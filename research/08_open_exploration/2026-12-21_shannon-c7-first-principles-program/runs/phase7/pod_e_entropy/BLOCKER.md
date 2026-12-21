# BLOCKER (Phase 7) — prove weak TRMI(beta>0); any positive uniform beta would give Theta<theta conditionally

**Task:** `task-84` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional `Theta(C7)` bound proved. EOH out of scope. Natural logs.

## 1. Reduction now rigorously certified (conditional only)

**Suppose TRMI(beta) holds for some uniform `beta>0` on `[u1,3/5]`:**
`Delta_n(s;p)>=beta I_q(X;Y)/n` for all n and all global minimizers p.
Then the Phase-1 chain (verified rigorously with rational interval arithmetic by
w1, independent w5) gives
`Theta(C7)<=theta exp(−int_{u1}^{3/5} x_beta(s) ds/s)<theta`,
where `x_beta(s)` is the unique root in `(0,1/2)` of
`G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s)`, `F_s(x)=h2(x)+x ln(2s)`,
`L1(s)=−ln m1(s)`, `m1=(1+s−s^2)/(5−s^2−s)` for `s<=s_A`, else `(1+s)/(4+2s)`.

Certified conditional bounds (w1; w5 independent weaker bounds in parentheses):
| beta | I_beta bracket | conditional Theta upper |
| :--- | :--- | :--- |
| 1/16=.0625 | [.001061294,.001061901] | **3.3141480544** (w5 3.3143275) |
| 1/32=.03125 | [.000461493,.000461737] | **3.3161364819** (w5 3.3162149) |
| .05 | [.000809756,.000810208] | **3.3149817923** (w5 3.3151189) |
| .09 | [.001660872,.001661866] | **3.3121615592** (w5 3.3124419) |
| .081732 | [.001474370,.001475241] | **3.3127793430** (w5 .0817 3.3130306) |
| .005 | [.000055286,.000055312] | **3.3174837906** (w5 3.3174937) |

All `< theta_hi=3.3176672073940954`. **Conditional only** — TRMI(beta) is
unproved. Natural beta0 from the H floor is `.0817265570919272` (brief rounded
`.081732` by ~5e-6). `beta=1/8` is refuted (phase 6); candidate betas are all
`<.0934110919`, the minimum known window ratio.

## 2. Missing lemma: weak TRMI

**Target:** prove for SOME uniform `0<beta<=.0934110919`:
`Delta_n(s;p)>=beta I_q/n` for all `n>=1`, all global minimizers p, all
`s in [u1,3/5]`. Since code-supported uniform p has `Delta=0,I_q=ln k>0`,
TRMI(beta>0) implies non-crystallinity on the window automatically.
Easiest listed target `.005` or `1/32`; strongest conditional bound `.09`;
natural `beta0=.0817265571`; `1/16` balanced. No proof obtained; no global
counterexample below `.0934110919` found.

### Sufficient route A: entropy floor `H(p)>=(2/3)n ln7`

If every window global minimizer satisfies `H(p)>=(2/3)n ln7`, then
`L_n=−ln m_n<=n ln theta` gives
`Delta_n=(H−L_n)/n >= (2/3)ln7−ln theta = .0980115451234841=:delta0`.
Also `I_q/n<=ln theta=1.19926188758` (since `L_n/n<=ln theta` and
`I_q/n=L_n/n−Lambda ln(1/s)`), so TRMI(beta) holds with
`beta0=delta0/ln theta=.0817265570919272>1/16=.0625` (margin +.0192266).
Sharp at u1 hyperplane: `H=ln49=(2/3)*3 ln7`, `Delta=delta0`, ratio
`.0934110919`. Holds on all tested window candidates (p1, p2, p1⊗p2, uniform,
H, H deformation s=.6, S62, S65, p*, S20, n4 product); FAILS outside-window
crystals (n2 s=.7 H=2.48173<2.59455; s=.8 2.46758), so window/global input is
essential. Unproved.

### Sufficient route B (sharper, w3): H2/face floor

For all `p in ker R_n cap Delta` (u1 face), `||p||^2<=7^{-2n/3}` ⇔
`H_2(p)>= (2/3)n ln7`; since `H>=H2`, this implies route A. Verified on all
tested face/known points; equality at hyperplane n=3 (`norm²=1/49`) and H×H
n=6 (`1/2401`, `H2=4ln7`); margins p* +.016907, S62 +.012894, S65 +.035579,
p1 +.168709, p2 +.167329, S20 +.061136; outside n2 crystal s=.7 fails by
−.291962. Heuristic norm² ascent n=2 max `.063173<.074680`; n=3 max `.020408=
bound` at H; random starts lower `.0154`. Unproved; nonlinear Fourier support
(p1,p2) not covered by polynomial method.

### Linear-code family: bounded, cannot drive ratio→0 (proved)

Any linear `K<=F7^n` with every nonzero codeword hitting `{3,4}` has
`dim K<=n/3` (polynomial method: `g_i=f_i^2−2`; `P=prod g_i` degree `2n`
vanishes on `K\{0}`, nonzero at 0; indicator of 0 on K has degree `6k`;
`2n>=6k`). Direct sums of 3-block hyperplanes `span(1,2,3)` attain `k=n/3`
and give the same `Delta=.0980115451`, ratio `.0934110919`; linear `K^perp`
uniform points are coset-uniform mixtures with `H>=(n−k)ln7>=(2/3)nln7`.
Exhaustive checks: n=1,2 no allowed lines; n=3 57 lines/8 allowed, all pairs
span non-allowed; n=4 400 lines/128 allowed, 2850 2D/0 allowed; n=6 all64
direct-sum 2D equality and 17 other 2D min ratio `.0955735601`. So the linear
family gives only ratio>=delta0/ln theta=.0817265571 (NOT .093411); direct sums attain .0934110919 but min over all K is not proved; it only rules out ratio->0 and does not refute beta<.0817265571.

## 3. Known data / least falsifiers

Known ratios: u1 hyperplane `.093411091947` (global, minimum known; H=ln49,
Delta=.0980115451); H deformation s=.6 boundary KKT/SOSC non-global
`.116944948`; S62 `.1272978422`; S65 `.1371898634`; p* `.1452883295`; n2 S20
`.1636008143`; p2 `.2064559783`; p1⊗p2 `.2402626942`; p1 `.3093795621`;
uniform `.8394(u1)/.89718(.6)`. Outside-window n2 crystal s=.7 `.061471604`,
s=1 `0` (window proof must exclude).

Face/global search (w2,w4,w5): no point with `H<(2/3)nln7`, `Delta<.0980115451`,
or ratio `<.0934110919` among n=1 all7 vertices, n=2 60 LP vertices, n=3 58
face points +80 mixtures +3923 products, n=4 128 stable 1D hyperplanes and
products; w4's numeric 'p_H ties global at s≈.5552/.5560' is an artifact (direct p1⊗p2 energy lower by 1.699e-6 at .5552; p_H non-global); no lower ratio; no exact/global counterexample at s>u1; linear 1D ratios for n>=4
`.2578-.4357`. Outside-window crystals fail H/Δ.

**Least falsifiers for weak TRMI:** a certified-global window minimizer with
`nDelta < beta I_q` (or `Delta<delta0`, `H<(2/3)nln7`) for candidate beta below
`.0934110919`; or a nonlinear u1 face point with `norm²>7^{-2n/3}` (refutes H2
floor). **Least sufficient proof:** any uniform positive `H−L_n>=c n` (c>0) or
`Delta>=c'>0` yields TRMI(beta) with `beta<=c'/(ln theta)`.

## Bottom line

Any positive uniform beta>0 on closed `[u1,3/5]` would rigorously imply
`Theta(C7)<theta` (conditional bounds certified for beta down to `.005`, gap
`.0001834`); no proof of weak TRMI was obtained; minimum known window ratio
`.0934110919`; linear-code family bounded at rate 1/3 and cannot drive ratio→0.
Sufficient unproved floors: `H>=(2/3)n ln7` on window global minimizers, or
sharper `||p||^2<=7^{-2n/3}` on u1 face. Corridor unchanged; EOH out of scope.
