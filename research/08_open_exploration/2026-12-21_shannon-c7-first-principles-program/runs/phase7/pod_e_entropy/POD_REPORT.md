# POD E REPORT — Phase 7 (goal round 6): any positive uniform beta would solve Theta<theta; weak-TRMI proof open

**Program:** Shannon C7 first-principles program · **Phase:** 7 (goal round 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-84`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional `Theta(C7)` bound is claimed. EOH out of scope.

## Headline

1. **CONDITIONAL REDUCTION PROVED/CERTIFIED:** If TRMI(beta) holds for ANY uniform
   `beta>0` on the closed window `[u1,3/5]` (all n, all global minimizers), then
   `Theta(C7)<vartheta`. Rigorous rational interval integration (w1, N=64;
   independently checked by w5 N=80) gives:
   - `beta=1/16=.0625`: conditional `Theta <= 3.3141480544` (w5 `3.3143275`)
   - `1/32=.03125`: `<= 3.3161364819` (w5 `3.3162149`)
   - `.05`: `<= 3.3149817923` (w5 `3.3151189`)
   - `.09`: `<= 3.3121615592` (w5 `3.3124419`)
   - `.081732`: `<= 3.3127793430` (w5 `.0817` `3.3130306`)
   - `.005`: `<= 3.3174837906` (w5 `3.3174937`)
   all `< theta_hi=3.3176672073940954` (weakest `.005` gap `.0001834168`).
   Natural `beta0=.0817265570919272` (brief `.081732` rounded ~5e-6).
   **Conditional on unproved TRMI(beta); not unconditional Theta bounds.**
2. **No proof of TRMI(beta) for any beta>0 was obtained.** Minimum known window
   ratio stays `.0934110919470125` at the phase-6 u1 hyperplane (global);
   candidate betas are all below it (hence below every other known window ratio; the next ratios are):
   H deformation s=.6 `.116944948`, S62 `.1272978422`, S65 `.1371898634`,
   p* `.1452883295`, n2 S20 `.1636008143`, p2 `.2064559783`, p1⊗p2
   `.2402626942`, p1 `.3093795621`, uniform `.8394/.89718`. Outside-window
   crystals fail (n2 s=.7 `.061471604`, s=1 `0`), so window/global structure is
   essential.
3. **Linear-code u1 counterexample family cannot drive ratio→0 (proved):**
   polynomial method: any linear `K<=F7^n` with every nonzero codeword hitting
   zero modes `{3,4}` has `dim K<=n/3` (`g_i=f_i^2−2`; `P=prod g_i` degree2n
   vanishes on K\{0}, nonzero at0; indicator `prod(1−y_j^6)` degree6k; 2n>=6k).
   Direct sums of 3-block hyperplanes attain `k=n/3`, giving the same
   `Delta=.0980115451`, ratio `.0934110919`; coset-uniform mixtures have
   `H>=(n−k)ln7>=(2/3)nln7`. This gives only ratio `>=delta0/ln theta=.0817265571` (NOT `.093411`); direct sums attain `.0934110919`, but the minimum over all K is not proved; it rules out ratio→0 only and does not refute beta below `.0817265571`. The bound is for linear K^perp at u1 only and does NOT extend to s>u1 global minimizers. Independent checks: n1,2 no allowed lines; n3 57
   lines/8 allowed, all pairs span non-allowed; n4 400 lines/128 allowed, 2850
   2D/0 allowed; n6 all64 direct-sum 2D equality and 17 other 2D min ratio
   `.0955735601`.
4. **Cleanest sufficient unproved route:** prove `H(p)>=(2/3)n ln7` for all
   global minimizers on `[u1,3/5]` (separate from the u1-face H2 floor; the
   latter does NOT automatically extend to s>u1 global minimizers) (sharp at u1 hyperplane; fails outside
   crystals). Then `Delta_n=(H−L_n)/n >= (2/3)ln7−ln theta=.0980115451234841=:
   delta0` (`L_n<=n ln theta`), and since universally `I_q/n<=ln theta=
   1.19926188758`, get TRMI(beta0) with `beta0=delta0/ln theta=
   .0817265570919272>1/16` (margin +.0192266). Holds all tested window
   candidates: p1 1.52764, p2 2.84653, p1⊗p2 4.37417, uniform 3ln7, H 3.89182
   equality, H s=.6 3.89182, S62 3.96863339, S65 3.99857484, p* 4.04839993,
   n2 S20 2.73546576, n1 branchA .6 1.51166411, n4 p2⊗p2 5.4709315; fails
   outside n2 crystals s=.7 2.48173<2.59455 and s=.8 2.46758. Unproved.
5. **Sharper sufficient lemma (w3):** for all `p in ker R_n cap Delta` (u1
   face), `||p||^2<=7^{-2n/3}` ⇔ `H_2(p)>=(2/3)n ln7`; since `H>=H2` implies
   the H floor. Verified all known face/global points; equality at hyperplane
   n=3 (`norm²=1/49`) and H×H n=6 (`1/2401`); margins p* +.016907, S62
   +.012894, S65 +.035579, p1 +.168709, p2 +.167329, S20 +.061136; outside
   n2 crystal s=.7 fails by −.291962. Heuristic norm² ascent n2 max
   `.063173<.074680`; n3 max `.020408=bound` at H; random starts `.0154`.
   Nonlinear Fourier support (p1,p2) not covered by polynomial method; unproved.
6. **Face/global search (w2,w4,w5):** no face point below H/Δ/ratio floors:
   n1 all7 vertices; n2 60 random LP vertices minH 2.92468; n3 58 face points
   minH=ln49 equality; 80 mixtures minH 4.00298; 3923 products minH 5.41946
   (n4 floor 5.18909); n4 all128 stable 1D hyperplanes H=3ln7=5.83773.
   Structured subgroups n4/n5 higher; n6 direct sums equality, other 2D
   `.0955735601`. w4's numeric claim that p_H ties global at s≈.5552/.5560 is an artifact:
   direct feasible p1⊗p2 energy is lower by 1.699e-6 at .5552; p_H is
   non-global. Global-minimizer TRMI on strictly (u1,.6] remains open; no
   exact/global counterexample at s>u1; no ratio→0 construction.
7. **Audit (w5):** phase-7 PTC harness PASS 6/6 checks: constants; polynomial
   linear K bound; conditional small-beta integration (independent N=80, all
   bounds <theta but weaker than w1); known table/floors; member-claim audit;
   inventory. w4's own conditional integration log hit assertion `G(1) endpoint
   check failed`; not used in results.

## Conditional chain (verified)

`F_s(x)=h2(x)+x ln(2s)`; `G_s(x)=F_s(x)+beta x ln(1/s)=h2(x)+x[ln2+(1−beta)ln s]`;
`L1(s)=−ln m1(s)`. For `s in [u1,.6]`, `beta<=.1`: `C_s=ln2+(1−beta)ln s>0`,
`H_s=G_s−beta L1(s)` increasing on `[0,1/2]`, `H_s(0)<0,H_s(1/2)>0,H_s(1)>0`;
unique root `x_beta(s) in (0,1/2)`; `x_beta` decreasing in s.
TRMI(beta) ⇒ `Lambda_n(s)>=x_beta(s)`; `Lambda_n=(s/n)d/ds log m_n`; integrate
from `u1` (where `m_n=theta^{-n}`) to `3/5`; with `alpha_n^{1/n}<=m_n(s)^{-1/n}`:
`Theta<=theta exp(−int x_beta(s) ds/s)`. w1 rigor: atanh-series rational log
bounds (24–32 terms) outward to denom 1e30, sign-certified bisection width
`<=1e-11`, rational `u1` bracket `[554958/1e6,554959/1e6]`, N=64 panels,
rational theta bracket width `2.05e-56`, Taylor exp N=14. w5 independent grid
`[111/200,.6]` N=80. w4 integration assertion failed; not used.

## Missing lemma / next tests

**Prove TRMI(beta) for SOME uniform `0<beta<=.0934110919` on `[u1,3/5]`**, or
certify a global minimizer with ratio `<beta`. Easiest listed target `.005` or
`1/32`; strongest conditional `.09`; natural `beta0=.0817265570919272`;
`1/16` balanced. Sufficient unproved: `H>=(2/3)n ln7` on window global
minimizers, or `||p||^2<=7^{-2n/3}` on u1 face. Linear-code family bounded
(rate<=1/3), cannot drive ratio→0. Least falsifiers: certified-global window
minimizer with `nDelta<beta I_q` or `Delta<delta0`/`H<(2/3)nln7`; nonlinear
face point with `||p||^2>7^{-2n/3}`. Global certification unchanged (K1 n=2
exact rational `.092765173`, gap `.000491897`, .52746%; p*/n2 s<1/n4 open).
Corridor unchanged; EOH out of scope.
