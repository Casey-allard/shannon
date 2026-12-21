# POD E REPORT — Phase 11 (goal round 10): Gibbs-coupling entropy bound REFUTED at uniform global minimizers

**Program:** Shannon C7 first-principles program · **Phase:** 11 (goal round 10)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-100`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## Headline — stated Gibbs-coupling target is FALSE for every c>0

The target `M_bin(p):=Σ_x p_x h_bin(p_x/m_n) − n Lambda ln(1/s) >= c n`
(`h_bin(t)=−t ln t−(1−t)ln(1−t)`, `c>0`) for all window global minimizers is
**refuted for every c>0 (already c=0) at the exact UNIFORM global minimizers at
s=u1 for all n>=2.** Uniform `p=1/7^n` lies in `Pn=ker R_n cap Delta` at u1,
so is an exact global minimizer with `W_{u1}^{⊗n}p=theta^{-n}1`,
`m=theta^{-n}`, `r=p_x/m=theta^n/7^n`, `Lambda_n=2u1/(1+2u1)=.5260475418`.

Exact `M_bin` (w1,w2,w3,w4 + lead independently): n1 `+.382019891`
(c .382019891); **n2 `−.086832451` (c −.043416226); n3 `−.590250355`
(c −.196750118); n4 `−1.039214211` (c −.259803553); n5 `−1.435940525`;
n6 `−1.796570127`; n7 `−2.134953004`; n8 `−2.460406511`; c→−.3097697262.**
`h_bin(r)→0` while `n Lambda ln(1/s)` grows linearly.

**Not only uniform:** exact global `K^perp` n4 `M=−.40453350`, n5
`−.97400924`; `H⊗H` n6 `−.21307754`; nonuniform `p1^4` n4 `−.022906638`.
**Vertex-restricted version also fails:** H is a face vertex (T=49, rankE49);
tensor powers `H^{⊗m}` are global vertices with `M_bin`: m1 n3 `+.117456`;
m2 n6 `−.2130775`; m3 n9 `−.671861`; m4 n12 `−1.182279`; m5 n15 `−1.711047`
→−∞. The `h1(t)=−t ln t` alternative fails even at H n3 `−.23090754`, p2
`−.017538`, p3 `−.090280`, S62 `−.042060`, p* `−.018661`; binary h is intended
and both fail uniform global.

**This is NOT a refutation of TRMI or the true entropy gap `H−L_n>0`.**
Uniform has `H−L=n ln(7/theta)` (n3 `2.239944784`, grows `.746648n`); `M_bin`
is only a weak binary-h lower bound on `H(Y|X)`. No global counterexample to
the true entropy/collision/PZ floors or weak TRMI found. **No weak-TRMI proof;
no solution.**

## New mechanism — cap-aware row entropy φ_s: proved but insufficient

Each row `K_x` has diagonal `r_x` and all off-diagonal atoms `K_xy=r_yW_xy<=s`
for compatible `y!=x` (`a>=1`). Since `s∈[u1,.6]>1/2`, the minimum entropy of a
distribution with one atom r and all other atoms <=s is
`φ_s(r)=h_bin(r)` if `r>=1−s`; else
`φ_s(r)=−r ln r−s ln s−(1−r−s)ln(1−r−s)`.
Proved `H(Y|X)>=Σp_xφ_s(r_x)>=Σp_x h_bin(r_x)`.
**But also insufficient:** uniform u1 `r→0`, `φ_s(r)→h_bin(s)=.687` bounded
while target grows linearly `n*.3097697`. `Psi=Σpφ_s−target`: n1 `+.382020`,
n2 `+.376014`, n3 `+.002639` (tiny), **n4 `−.394651`, n5 `−.768574`,
n6 `−1.118733`, n7 `−1.452226`, n8 `−1.775378`** →−∞; `H⊗H` n6 `−.213078`.
So `Σpφ_s>=nΛln(1/s)+cn` is false on global minimizers too. φ_s repairs
`p1^4 +.290171`, `H⊗p1² +.061524`, `H⊗p2 +.053406`, uniform n2 `+.376014`,
n3 `+.002639`; window candidates H n3 `.117456`, H_s.6 `.149966`, S62
`.274159`, S65 `.277468`, p* `.267864`, n2 S20 `.285856`, p1⊗p2 `.334283`,
p2⊗p2 `.331774`. Not enough uniformly.

## Slack explanation / positive margins / audit

`M_bin=H−L−Δ` with `Δ=Σp_x(1−r_x)H(w_x)>=0` (off-diagonal conditional entropy
dropped). Actual `H(Y|X)−Σp h_bin(r)`: H n3 `.744072−.567493=.176579`;
uniform n2 `2.112835−.532707=1.580128`; uniform n3 `3.169253−.339059=2.830194`;
H×H n6 `1.488143−.686997=.801146`; p* `.687011−.399742=.287269`; S62
`.676854−.505655=.171199`. Uniform u1 `H(Y|X)=n*1.056418`, `Σpφ` bounded,
`H−L=n*.746648>0`; H×H `H−L=.588069`, `M_bin=−.213078`, `Δ=.801147`.
**A proof must use the full row entropy `H(K_x)` / off-diagonal
compatible-neighbor structure (multiplicity `C(n,a)2^a`, actual weights
`r_y s^a`, KKT/coverage/support), not only diagonal `r_x` or cap `s`.**

Positive sparse margins (not uniform proof): H n3 `.11745586` c`.039151954`;
Hdef s=.6 `.149966/.049989`; S62 `.247836/.082612`; S65 `.243936/.081312`;
p* `.201101/.067034`; n2 S20 `.249466/.124733`; p1 `.242940`; p2 `.263733`;
p1⊗p2 `.197735`; p2⊗p2 `.227417`; n4 p1⊗H `.033585` c`.008396` tightest
positive. 36-row table 29 positive/7 nonpositive; min positive c `.013957156`
at p1²⊗p2 n4,u1; next p2⊗p2 `.031352168`; H `.039151954`; p1³ `.046665622`.
Quadratic `h_bin(t)>=4ln2 t(1−t)` verified; `M_quad` positive sparse H n3
`.076345`, n4 p1⊗H `.009535`, negative uniform/H×H `−.215436` (insufficient).
w5 phase-11 PTC harness PASS 7/7 checks; independently verified uniform
refutation n2/n3/n4, p1^4 negative, true `H−L` positive (uniform n3
`2.239944784`), φ_s failure n4 `−.394651`/H×H `−.213077`, positive
nonuniform margins.

## Missing lemma / next tests

**Drop the binary/cap Gibbs-coupling lower bounds as uniform targets** (false
at uniform global n>=2 and H^{⊗m} vertices m>=2; φ_s false uniform n>=4,
H×H). **Still open/unrefuted:** true entropy gap `H−L_n>=c n` (`c>0`), any
positive weak TRMI, collision `||p||²<=m_n^{17/16}`, PZ condition
`E_q[a²]<=E2_max` (or LP), `H>=(17/16)L_n`/`H>=(2/3)nln7`; or certified global
counterexample. A viable proof must control full off-diagonal row entropy
`H(K_x)` (e.g. multiplicity `C(n,a)2^a` with weights `r_y s^a`, KKT/coverage/
support), not just diagonal `r_x`. Least falsifiers: certified-global window
minimizer with `H−L_n<=0`/`c_i<=0`, collision/PZ failure; none found. All Theta
statements conditional/unproved; global certification unchanged: K1 n=2
exact rational `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global
OPEN. Corridor unchanged; no unconditional Theta claim; EOH out of scope.
