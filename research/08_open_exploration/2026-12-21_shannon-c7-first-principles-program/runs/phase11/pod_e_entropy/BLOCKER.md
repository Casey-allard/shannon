# BLOCKER (Phase 11) — Gibbs-coupling binary-entropy bound REFUTED; true entropy gap/TRMI open

**Task:** `task-100` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. HEADLINE — target REFUTED at exact uniform global minimizers

Target: `M_bin(p):=Σ_x p_x h_bin(p_x/m_n) − n Lambda_n ln(1/s) >= c n` for some
`c>0`, all window global minimizers, `h_bin(t)=−t ln t−(1−t)ln(1−t)`.
**FALSE for every c>0 (already c=0) at the UNIFORM global minimizers at `s=u1`
for all `n>=2`.** Uniform `p=1/7^n` lies in `Pn=ker R_n cap Delta` at u1, hence
is an exact global minimizer with `W_{u1}^{⊗n}p=theta^{-n}1`, `m=theta^{-n}`,
`r=p_x/m=theta^n/7^n`, `Lambda_n=2u1/(1+2u1)=.5260475418`.

Exact `M_bin` (w1,w2,w3,w4 + lead): n1 `+.382019891` (c .382019891);
**n2 `−.086832451` (c −.043416226); n3 `−.590250355` (c −.196750118);
n4 `−1.039214211` (c −.259803553); n5 `−1.435940525`; n6 `−1.796570127`;
n7 `−2.134953004`; n8 `−2.460406511`; c→−.3097697262.** `h_bin(r)→0` while
`nLambda ln(1/s)` grows linearly.

**Not only uniform:** exact global `K^perp` n4 `M=−.40453350`, n5
`−.97400924`; `H⊗H` n6 `−.21307754`; nonuniform `p1^4` n4 `−.022906638`.
**Vertex-restricted version also fails:** H is a face vertex (T=49, rankE49);
tensor powers `H^{⊗m}` global vertices have `M_bin`: m1 n3 `+.117456`; m2 n6
`−.2130775`; m3 n9 `−.671861`; m4 n12 `−1.182279`; m5 n15 `−1.711047` →−∞.
`h1(t)=−t ln t` alternative fails at H n3 `−.23090754`, p2 `−.017538`, p3
`−.090280`, S62 `−.042060`, p* `−.018661`.

**This is NOT a refutation of TRMI or the true entropy gap `H−L_n>0`.**
Uniform has `H−L=n ln(7/theta)` (n3 `2.239944784`, grows `.746648n`); M_bin is
only a weak binary-h lower bound on `H(Y|X)`. No global counterexample to true
entropy/collision/PZ floors or weak TRMI found. **No weak-TRMI proof; no
solution.**

## 2. New cap-aware row bound φ_s — proved, also insufficient

Each row K_x has diag r_x and every off-diagonal atom `K_xy=r_yW_xy<=s`
(`a>=1`). Since s∈[u1,.6]>1/2 the minimum entropy of a distribution with atom
r and all others <=s is
`φ_s(r)=h_bin(r)` if `r>=1−s`; else
`φ_s(r)=−r ln r−s ln s−(1−r−s)ln(1−r−s)`.
Proved `H(Y|X)>=Σp_x φ_s(r_x)>=Σp_x h_bin(r_x)`. **But also insufficient:**
uniform u1 `r=(theta/7)^n→0`, `φ_s(r)→h_bin(s)=.687` bounded while
`nΛln(1/s)=n*.3097697` grows. `Psi=Σp_xφ_s(r_x)−nΛln(1/s)`: n1 `+.382020`,
n2 `+.376014`, n3 `+.002639` tiny, **n4 `−.394651`, n5 `−.768574`,
n6 `−1.118733`, n7 `−1.452226`, n8 `−1.775378`** →−∞; `H⊗H` n6 `−.213078`.
So `Σpφ_s>=nΛln(1/s)+cn` is FALSE on global minimizers too. φ_s repairs
`p1^4 +.290171`, `H⊗p1² +.061524`, `H⊗p2 +.053406`, uniform n2 `+.376014`,
n3 `+.002639`; window candidates H n3 `.117456`, H_s.6 `.149966`, S62
`.274159`, S65 `.277468`, p* `.267864`, n2 S20 `.285856`, p1⊗p2 `.334283`,
p2⊗p2 `.331774`. Not enough uniformly.

## 3. Exact slack / why coupling bound loses

`M_bin=H−L−Δ` with `Δ=Σp_x(1−r_x)H(w_x)>=0` (off-diagonal conditional entropy
dropped by binary merge). Actual `H(Y|X)−Σp h_bin(r)`: H n3
`.744072−.567493=.176579`; uniform n2 `2.112835−.532707=1.580128`; uniform n3
`3.169253−.339059=2.830194`; H×H n6 `1.488143−.686997=.801146`; p*
`.687011−.399742=.287269`; S62 `.676854−.505655=.171199`. Uniform u1
`H(Y|X)=n*1.056418`, `Σpφ_s` bounded, `H−L=n*.746648>0`. H×H `H−L=.588069`,
`M_bin=−.213078`, `Δ=.801147`. **Proof must use full row entropy H(K_x) /
off-diagonal compatible-neighbor structure (multiplicity C(n,a)2^a with actual
weights r_y s^a, KKT/coverage/support), not only diagonal r_x or cap s.**

## 4. Positive margins and missing lemma

Sparse window M_bin positive: H n3 `.11745586` c`.039151954`; Hdef s=.6
`.149966/.049989`; S62 `.247836/.082612`; S65 `.243936/.081312`; p* `.201101/
.067034`; n2 S20 `.249466/.124733`; p1 `.242940`; p2 `.263733`; p1⊗p2
`.197735`; p2⊗p2 `.227417`; n4 p1⊗H `.033585` c`.008396` tightest positive.
36-row table 29 positive/7 nonpositive; min positive c `.013957156` at
p1²⊗p2 n4,u1; next p2⊗p2 `.031352168`; H `.039151954`; p1³ `.046665622`.
Quadratic `h_bin(t)>=4ln2 t(1−t)` verified; `M_quad` positive sparse H n3
`.076345`, n4 p1⊗H `.009535`, negative uniform/H×H `−.215436` (insufficient).
Positive margins are not a uniform proof.

**Drop the stated binary/cap Gibbs-coupling lower bounds as uniform targets**
(false at uniform global n>=2 / H^{⊗m} vertices m>=2; φ_s false uniform n>=4,
H×H). **Still open/unrefuted:** true entropy gap `H−L_n>=c n` (`c>0`), any
positive weak TRMI, collision `||p||²<=m_n^{17/16}`, PZ condition, H floors; or
certified global counterexample. A proof must control full off-diagonal row
entropy H(K_x), not just diagonal r_x. w5 phase-11 audit (7 PASS reported).
All Theta statements conditional/unproved; global certification unchanged: K1
n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; no unconditional Theta claim; EOH out of scope.
