# BLOCKER (Phase 9) — new mechanisms for entropy/collision floor; second-moment lemma unproved

**Task:** `task-92` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Status

**No proof of `H>=(17/16)L_n`, collision `||p||²<=m_n^{17/16}`
(`q_x<=m_n^{1/16}`), or ANY positive linear gap `H>=L_n+c n` (`c>0`) was
obtained; no certified-global counterexample found.** All 28 known window
candidates have `c_i=(H−L)/n>0`; minimum `c=.0980115451` at u1 hyperplane n=3
and H×H n=6. Outside-window n2 crystals: minimum `c=.069888612` at s=.95
(s=.70 `.070727`); s=1 codes `c=0`. Window/global structure essential.

If any `c>0` in `H>=L_n+c n` is proved, then `Delta>=c`, `I_q/n<=ln theta`, so
`TRMI(beta)` holds with `beta=c/ln theta>0`; Phase-7 integration then gives
conditional `Theta<theta`. `beta=1/16` needs `c>=ln theta/16=.07495386797`.
Thresholds `c(beta)=beta ln theta`: 1/16 `.074953867`; 1/32 `.037476934`;
.05 `.059963094`; .005 `.005996309`; .09 `.107933569`; beta0
`delta0=.098011545`; 1/8 `.149907735`. `c>=beta ln theta` is sufficient not
necessary (S62 `c=.139679<.149908` yet TRMI1/8 holds via ratio `.127298`).

## 2. New positive mechanism — Paley–Zygmund second-moment lemma (w1,w3)

With `a=#{i:x_i~y_i}` under q: `mu=E_q[a]=n Lambda_n`, `E2=E_q[a²]`.
`q_x=Pr_q[a=0] <= 1−mu²/E2 = Var(a)/(Var(a)+mu²)` (PZ); two-moment LP over
`a in {0..n}` gives tighter `B_LP`. Trivial `a²<=n a` gives `E2<=n mu`,
recovering mean-only `q_x<=1−Lambda` (equivalently uniform variance
`Var<=n² Lambda(1−Lambda)`; deficit `D=nE−E2=E_q[a(n−a)]>=0`).

**Empirically PZ is sharper:** `B_PZ<=m_n^{1/16}` holds **16/16** tested window
points; trivial `1−Lambda<=m_n^{1/16}` holds only **11/16** (fails n3
s=.56,.58,.6, S62, S65). Actual E2: S62 `B_PZ=.75880`, `B_LP=.75543` (threshold
`.80104`); S65 `.74845/.74504` (thr `.80109`); p* `.74713/.71570` (thr
`.80051`); n4 p2⊗p2 `.63750/.59649` (thr `.74338`); hyperplane `.74525`; Hdef
`.69832`; n2 S20 `.77863/.75330`; p1 `.76589`; p2 `.72860/.69534`; p1⊗p2
`.60121/.55208`.

**New sufficient lemma (unproved):** prove
`E_q[a²] <= (n Lambda_n)²/(1−m_n^{1/16})` (PZ version; or LP `E2_max`) for all
window global minimizers. Then `q_x<=1−(nΛ)²/E2<=m_n^{1/16}` ⇒
`H2>=(17/16)L_n` ⇒ `H>=(17/16)L_n` ⇒ TRMI(1/16) ⇒ conditional
`Theta<=3.3141480544`. Clean analytic target in `(Lambda_n,E2,m_n)`.

E2 thresholds (actual, trivial nE): S62 `1.32976` (actual1.05611, trivial
1.51413; needs 12.2% reduction); S65 `1.43450` (1.09819,1.57679; 9.0%); p*
`.76761` (.59799,1.16658; 34.2%); p2⊗p2 `1.45836` (.99184,2.39847; 39.2%).
For hyperplane, Hdef, n1 p1, n2 p2, n2 S20, p1⊗p2 trivial `E2<=nE` already
gives `B_LP<=threshold` (hyperplane a∈{0,n}, E2=nE exact). Deficit `D` actual
vs required: S62 `.45802` vs `.18437`; S65 `.47860` vs `.14229`; p* `.56859`
vs `.39897`; p2⊗p2 `1.40663` vs `.94011`. Hyperplane/Hdef have a∈{0,n}, `D=0`
yet pass, so no universal `D>0`; need lower bound on D. Exact variance identity
`Var_q(a)=s d/ds E[a]=D_s² ln m`; no global bound on D proved. PZ alone does
NOT prove stronger `H>=(2/3)n ln7` floor (PZ<=exp(L−floor) passes only 13/16;
fails p*,S62,S65 as bound though actual qx passes). Correction: w1 note
"actual E2 below threshold all tested" has p1 u1 exception (`E2_actual=.234113
>threshold .054809`), but PZ/LP qx bound still passes there
(`.765887<=.927786`); note overstated only, no bound violation.

## 3. Vertex/box-character structure and support-count correction

`P_n=ker R_n cap Delta` ⇔ Fourier vanishes on `B^n\{0}`, `B={0,±1,±2}`,
`|B|=5`. Vertex criterion: with `E_S` rows characters `b in B^n`, `V_S` rows
`b in B^n\{0}`, p vertex iff `rank(E_S)=T` ⇔ `rank(V_S)=T−1` with unique
positive nullvector; hence `T<=5^n`. Verified: n1 p1 T5 rankE5/V4; n2 p2
nonlinear nonuniform T21 E21/V20 (weights .007442-.084430, H2.846534, norm²
.063173); n2 p1⊗p1 T25; n3 p1³ T125; n3 p1⊗p2 T105; n3 hyperplane p_H T49
E49/V48; uniform n1/n2/n3 T7/49/343 rankE5/25/125<T not vertices. Box kernel
`K_B` PSD max eig `5^n`; `<p,K_B^{⊗n}p>=Σ_{B^n}|p_hat|²=1` verified p1,p2,H;
gives only lower norm bound `||p||²>=5^{-n}`, not upper.
`phi(x)=1+2cos(2πx/7)+2cos(4πx/7)=[5,1.8019377358,−1.2469796037,
.4450418679,.4450418679,−1.2469796037,1.8019377358]`.

**Correction:** support `T>=7^{2n/3}` does NOT imply `H>=log T` (always
`H<=ln T`, strict nonuniform: p1 T5 H1.527638<ln5 1.609438; p2 T21
H2.846534<ln21 3.044522). Even T=49 with cap `p_x<=m=theta^{-3}=.0273842934`
allows `H_min≈3.607123 <(2/3)*3ln7=3.891820` (36 atoms at m, remainder on one
atom, rest→0). **Support/cap counting alone cannot prove entropy floor; weight/
entropy control essential.**

## 4. Other mechanisms / obstructions

- Copositivity/outside directions corrected: for r probability, t∈[0,1],
  `Q(t)=2t((Wp)·r−m)+t²(r^TWr+m−2(Wp)·r)>=0` for all t iff `(Wp)·r>=m` (KKT
  coverage) and `r^TWr>=m` (global min definition); no new upper bound
  (`r=δ_z` gives only `(Wp)_z>=m`; earlier `(1+m)/2` algebra corrected).
- Cap+collision water-filling threshold `N2_cap(m)` solving
  `minH(m,N2)=17/16L` is only .3–1.3% above `m^{17/16}` (hyperplane `.021936`
  vs `.021870`; S62 `.023103` vs `.023019`; S65 `.023125` vs `.023044`; p*
  `.022793` vs `.022765`; n2 S20 `.081447` vs `.080406`). Actual N2 below;
  proving `N2<=N2_cap(m)` slightly weaker than H2 floor, unproved. At
  `N2=m^{17/16}`, water-filling minH exceeds target by `+.00228` at hyperplane.
- Nonlinear u1 vertices p1,p2 remain; linear polynomial theorem not applicable
  to p1 (Fourier support `{0,3,4}` non-additive); `K_B` only lower norm bound;
  SOS/copositivity target `7^{-2n/3}(Σp)²−||p||²>=0` on `V_A∩R_+` has no all-n
  certificate. s>u1 needs global minimality beyond KKT/SOSC: p_H at s=.6 is
  KKT non-global with `H=H2=ln49`, PZ `.69832<=.80188`, fails TRMI(1/8) but
  passes entropy/collision floors.
- Searches: w4 `ker R_3∩Δ` restricted to H (49 points) has 249 rows rank49
  nullity0 ⇒ only uniform pH on H; n2 12-start FISTA s=.5552–.6 best m
  `.0908673183→.0932570702`, c `.223674→.181535`, margins positive, matches
  exact .56–.60; u1 n3 300 random mixtures min gap17 `.657416`, gap23 `.588243`,
  norm margin `.006621`, qx margin `.241799`, beta `.293205`; structured
  n4/n5 K^perp, n6 direct sum equality, products pass. w2 vertex search: n1 7;
  n2 825 unique vertices supports22–25 min H2.89899 max norm ratio `.78428`
  0 violations; n3 470 vertices supports123–125 plus extra149 incl 56
  hyperplane cosets support49 (merged supports49–125, max norm ratio
  `.933165`) 0 violations; n4 896 linear cosets support343; caveat random
  enumeration missed p2 support21 and low-support vertices; rank criterion
  covers them explicitly; nonexhaustive. w3: n2 80 random LP vertices T23–25
  H2.926770–3.075879 max norm² .060713<.074680. w5 PTC PASS 5/5; rank checks
  numeric not formal certificates; vertex lists nonexhaustive.

## 5. Missing lemma / least falsifiers

**Prove one of:** `H>=(17/16)L_n`; collision `q_x<=m_n^{1/16}` /
`||p||²<=m_n^{17/16}`; second-moment lemma
`E_q[a²]<=(n Lambda_n)²/(1−m_n^{1/16})` (or LP `E2_max`); or ANY positive
linear gap `H>=L_n+c n` (`c>0`) for all window global minimizers. Alternatively
certify a global minimizer violating. Separate: (i) u1 nonlinear vertices
`p in ker R_n cap Delta` — weight-sensitive vertex/character argument for
`||p||²<=7^{-2n/3}` or H floor (support/cap counting insufficient); (ii) s>u1
global minimizers — global minimality beyond KKT/SOSC. Least falsifiers:
certified-global window minimizer with `H<(17/16)L_n`, `q_x>m_n^{1/16}`,
`||p||²>m_n^{17/16}`, `E2>(nΛ)²/(1−m_n^{1/16})`, or `c_i<=0`; nonlinear face
vertex with `||p||²>7^{-2n/3}`; exact crystal global minimizer in window. None
found. All Theta statements conditional/unproved. Global certification
unchanged: K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%); p*,
n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta claim; EOH
out of scope.
