# PHASE 11 RESULTS — Pod E: Gibbs-coupling entropy bound REFUTED; true entropy gap/TRMI still open

**Program:** Shannon C7 first-principles program · **Phase:** 11 (goal round 10)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-100`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

---

## 0. HEADLINE — the stated Gibbs-coupling sufficient inequality is REFUTED

Target was: for all window global minimizers,
`M_bin(p):=Σ_x p_x h_bin(p_x/m_n) − n Lambda_n ln(1/s) >= c n` for some `c>0`
(`h_bin(t)=−t ln t−(1−t)ln(1−t)`). **This is FALSE for every `c>0` (already
false at `c=0`) at the exact UNIFORM global minimizers at `s=u1` for all `n>=2`.**

- Uniform `p=1/7^n` lies in `P_n=ker R_n cap Delta` at `s=u1`, hence is an exact
  global minimizer with `W_{u1}^{⊗n}p=theta^{-n}1`, `m=theta^{-n}`,
  `r=p_x/m=theta^n/7^n`, `Lambda_n=2u1/(1+2u1)=.5260475418` (independent of n).
- Exact `M_bin` (w2/w3/w1/w4 independently; lead matched): n=1 `+.382019891`
  (c=.382019891); **n=2 `−.086832451` (c=−.043416226); n=3 `−.590250355`
  (c=−.196750118); n=4 `−1.039214211` (c=−.259803553); n=5 `−1.435940525`;
  n=6 `−1.796570127`; n=7 `−2.134953004`; n=8 `−2.460406511`;**
  `c_p→−Lambda ln(1/u1)=−.3097697262` as n→∞. `h_bin(r)→0` while
  `n Lambda ln(1/s)` grows linearly.
- **Not just uniform:** exact global `K^perp` n4 `M=−.40453350`, n5 `−.97400924`;
  `H⊗H` n6 `M=−.21307754`; nonuniform `p1^4` n4 `M=−.022906638`. So **even a
  vertex-restricted or nonuniform version fails**: w3 shows face vertex `H`
  (T=49, rank49) and its tensor powers `H^{⊗m}` are global vertices with
  `M_bin`: m=1 n3 `+.117456`; m=2 n6 `−.2130775`; m=3 n9 `−.671861`;
  m=4 n12 `−1.182279`; m=5 n15 `−1.711047` → `−∞`.
- **`h_1(t)=−t ln t` version also fails** at H n3 `M_h1=−.23090754`, p2
  `−.017538`, p3 `−.090280`, S62 `−.042060`, p* `−.018661`. Binary h is the
  intended target; both fail as uniform global statements.
- **This does NOT refute TRMI or the true entropy gap `H−L_n>0`.** Uniform has
  `H−L=n ln(7/theta)` (n3 `2.239944784`, n1.. grows linearly `.746648n`);
  `M_bin` is only a weak binary-h lower bound on `H(Y|X)`. No global
  counterexample to the true entropy/collision/PZ floors or weak TRMI was found.

## 1. New mechanism: cap-aware row entropy bound φ_s — proved but also insufficient

For each row `x`, `K_x` has diagonal `r_x=p_x/m` and every off-diagonal atom
`K_xy=r_yW_xy<=W_xy<=s` for `y!=x` compatible (`a>=1 => W=s^a<=s`). Since
`s in [u1,.6]` is `>1/2`, the minimum entropy of a distribution with one atom
`r` and all other atoms `<=s` is
`φ_s(r)=h_bin(r)` if `r>=1−s`; else
`φ_s(r)=−r ln r−s ln s−(1−r−s)ln(1−r−s)`
(if off-diagonal mass `1−r<=s`, a single atom attains `h_bin(r)`; if `1−r>s`,
fill one atom at cap `s`, remainder `1−r−s<=1−s<=s` fits a second; splitting
more only increases entropy). **Proved:** `H(Y|X)>=Σp_x φ_s(r_x)>=Σp_x h_bin(r_x)`.

**But `Σp_x φ_s(r_x)` also fails the target for large n:** at uniform u1
`r=(theta/7)^n→0`, `φ_s(r)→h_bin(s)=.687` (bounded) while
`n Lambda ln(1/s)=n*.3097697` grows linearly, so
`Psi=Σp_x φ_s(r_x)−n Lambda ln(1/s)` is n1 `+.382020`, n2 `+.376014`,
n3 `+.002639` (tiny), **n4 `−.394651`, n5 `−.768574`, n6 `−1.118733`,
n7 `−1.452226`, n8 `−1.775378`** → `−∞`. `H⊗H` n6 `Psi=−.213078`. So
`H(Y|X)>=Σp φ_s(r_x)>=nΛln(1/s)+cn` is FALSE on global minimizers too.
φ_s repairs some points: `p1^4` `Psi=+.290171`, `H⊗p1²` `+.061524`, `H⊗p2`
`+.053406`, uniform u1 n2 `+.376014`, n3 `+.002639`; window candidates:
H n3 `+.117456`, H_s.6 `+.149966`, S62 `.274159`, S65 `.277468`, p*
`.267864`, n2 S20 `.285856`, p1⊗p2 `.334283`, p2⊗p2 `.331774`. Not enough
uniformly.

## 2. Exact slack / why the coupling bound loses

`H(Y|X)=Σp_x H(K_x)`; merging off-diagonal atoms gives `M_bin=H−L−Δ` with
`Δ=Σp_x(1−r_x)H(w_x)>=0` (`w_x` = off-diagonal conditional distribution).
Binary/cap merge drops all off-diagonal entropy. Actual slacks
`H(Y|X)−Σp h_bin(r)`: H n3 `.744072−.567493=.176579`; uniform n2
`2.112835−.532707=1.580128`; uniform n3 `3.169253−.339059=2.830194`; H×H n6
`1.488143−.686997=.801146`; p* `.687011−.399742=.287269`; S62
`.676854−.505655=.171199`. For uniform u1 `H(Y|X)=n*1.056418` while
`Σpφ_s` is bounded; `H−L=n*.746648>0`. `H×H`: `H−L=.588069`,
`M_bin=−.213078`, `Δ=.801147`. **A proof must use the full row entropy
`H(K_x)` / off-diagonal compatible-neighbor structure (cardinality caps by
a-distance with actual row weights), not only diagonal `r_x` or cap `s`.**

## 3. Positive margins (sparse/nonuniform) and audit

`M_bin` positive at sparse window candidates: H n3 `.11745586` c`.039151954`;
Hdef s=.6 `.149966/.049989`; S62 `.247836/.082612`; S65 `.243936/.081312`;
p* `.201101/.067034`; n2 S20 `.249466/.124733`; p1 `.242940`; p2 `.263733`;
p1⊗p2 `.197735`; p2⊗p2 `.227417`; n4 p1⊗H `.033585` c`.008396` (tightest
positive); 36-row table 29 positive/7 nonpositive; min positive c
`.013957156` at p1²⊗p2 n4,u1; next p2⊗p2 `.031352168`; H `.039151954`;
p1³ `.046665622`. Quadratic lower bound `h_bin(t)>=4 ln2 t(1−t)` verified
all rows (w3); `M_quad` positive at sparse H n3 `.076345`, n4 p1⊗H `.009535`,
negative at uniform/H×H `−.215436` (also insufficient). These positive margins
are **not** a uniform proof; the target is refuted by uniform/vertex families.

w5 phase-11 PTC harness audit: see w5 outputs (PASS 7 checks reported; final
count in w5 README/report). Independently verified uniform refutation, φ_s
failure, positive margins, and that true `H−L` remains positive/unrefuted.

## 4. Missing lemma / next tests

**The stated Gibbs-coupling inequality `Σp h_bin(p_x/m)>=nΛln(1/s)+cn` must be
dropped** (false for every c>0 on uniform global minimizers at u1 n>=2; even
vertex-restricted version fails on H^{⊗m}, m>=2). The cap-aware φ_s row bound
is proved but also fails the target at uniform n>=4 and H×H.

**Still open and unrefuted:** prove the true entropy gap `H(p)−L_n>=c n`
(`c>0`), any positive weak TRMI, collision `||p||²<=m_n^{17/16}`, PZ condition
`E_q[a²]<=E2_max`, or `H>=(17/16)L_n`/`H>=(2/3)nln7`; or certify a global
counterexample. A viable proof must control the full off-diagonal row entropy
`H(K_x)` (e.g. use multiplicity `C(n,a)2^a` of compatible neighbors at each
a-distance together with their weights `r_ys^a`, KKT/coverage, support), not
just diagonal `r_x`. Least falsifiers remain a certified-global window
minimizer with `H−L_n<=0`/`c_i<=0`, collision/PZ failure, etc.; none found.
All Theta statements conditional/unproved; global certification unchanged:
K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%); p*, n2 s<1,
n4 global OPEN. Corridor unchanged; no unconditional Theta claim; EOH out of
scope.
