# POD E REPORT — Phase 9 (goal round 8): new mechanisms for weak entropy/collision floor

**Program:** Shannon C7 first-principles program · **Phase:** 9 (goal round 8)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-92`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## Outcome

1. **No proof of `H>=(17/16)L_n`, collision `||p||²<=m_n^{17/16}`
   (`q_x<=m_n^{1/16}`), or ANY positive linear gap `H>=L_n+c n` (`c>0`) was
   obtained; no certified-global counterexample found. All 28 known window
   candidates have `c_i=(H−L)/n>0`; min `c=.0980115451` at u1 hyperplane n=3
   and H×H n=6. Next: pH non-global `.11969069`; S62 `.13967877`; S65
   `.14999845`; p* `.16279020`; n2 .6 `.18153518`; n4 S20² `.18153518`; n2
   refined s=.56-.58 `c=.215676,.203101,.197340`. Outside n2 crystals min
   `c=.069888612` at s=.95 (s=.70 `.070726858`); s=1 codes `c=0`.
2. **Positive-gap implication:** if `H>=L_n+c n` with `c>0`, then `Delta>=c`,
   `I_q/n<=ln theta` ⇒ `TRMI(beta)` with `beta=c/ln theta>0` ⇒ conditional
   `Theta<theta` via Phase-7 integration. Thresholds `c(β)=β ln theta`:
   1/16 `.074953867`; 1/32 `.037476934`; .05 `.059963094`; .005 `.005996309`;
   .09 `.107933569`; β0 `delta0=.098011545`; 1/8 `.149907735`. Sufficient not
   necessary (S62 c=.139679<.149908 yet TRMI1/8 ratio .127298 holds).
3. **NEW positive mechanism — Paley–Zygmund second-moment bound (w1,w3):**
   with `a=#{adjacent coords}` under q, `μ=E_q[a]=n Lambda_n`, `E2=E_q[a²]`,
   `q_x=Pr[a=0]<=1−μ²/E2=Var/(Var+μ²)`. Trivial `a²<=n a` gives `E2<=nμ` and
   recovers mean-only `q_x<=1−Lambda` (uniform variance bound is exact trivial).
   **PZ is sharper empirically: PZ bound `<=m_n^{1/16}` holds 16/16 tested
   window points; trivial `1−Lambda` only 11/16** (fails n3 s=.56,.58,.6,S62,
   S65). Actual two-moment LP `B_LP` even tighter: S62 `B_PZ=.75880`, `B_LP=
   .75543` (threshold `.80104`); S65 `.74845/.74504` (.80109); p* `.74713/
   .71570` (.80051); n4 p2⊗p2 `.63750/.59649` (.74338); hyperplane `.74525`;
   Hdef `.69832`; n2 S20 `.77863/.75330`; p1 `.76589`; p2 `.72860/.69534`;
   p1⊗p2 `.60121/.55208`. PZ alone does NOT prove strong H floor (passes 13/16;
   fails p*,S62,S65 as bound though actual qx passes).
   **New sufficient lemma (unproved):** `E_q[a²] <= (n Lambda_n)²/(1−m_n^{1/16})`
   (PZ; or LP `E2_max`) for all window global minimizers ⇒ `q_x<=m_n^{1/16}` ⇒
   H2≥17/16L ⇒ H≥17/16L ⇒ TRMI(1/16) ⇒ conditional `Theta<=3.3141480544`.
   E2 thresholds (actual, trivial nE): S62 `1.32976` (actual1.05611, trivial
   1.51413; needs 12.2% reduction); S65 `1.43450` (1.09819,1.57679; 9.0%); p*
   `.76761` (.59799,1.16658; 34.2%); p2⊗p2 `1.45836` (.99184,2.39847; 39.2%).
   Hyperplane, Hdef, n1 p1, n2 p2, n2 S20, p1⊗p2 trivial `E2<=nE` already
   suffices. Deficit `D=nE−E2=E_q[a(n−a)]`: actual vs required S62 `.45802` vs
   `.18437`; S65 `.47860` vs `.14229`; p* `.56859` vs `.39897`; p2⊗p2
   `1.40663` vs `.94011`; hyperplane/Hdef have a∈{0,n}, D=0 yet pass, so no
   universal D>0; need lower bound. Variance identity `Var_q(a)=s d/ds E[a]=
   D_s² ln m`; no global bound on D. Correction: w1 note "actual E2 below
   threshold all tested" has p1 u1 exception (`.234113>.054809`), but PZ/LP qx
   bound passes there (`.765887<=.927786`); note overstated only.
4. **Vertex/box-character structure (w3,w5,w2):** `P_n=kerR_n∩Delta` ⇔
   Fourier vanishes on `B^n\{0}`, `B={0,±1,±2}`, `|B|=5`; vertex iff
   `rank(E_S)=T` (E rows chars `B^n`) ⇔ `rank(V_S)=T−1` unique positive
   nullvector; `T<=5^n`. Verified n1 p1 T5 E5/V4; n2 p2 nonlinear nonuniform
   T21 E21/V20 (weights .007442-.084430, H2.846534, norm² .063173); n2 p1⊗p1
   T25; n3 p1³ T125; n3 p1⊗p2 T105; n3 hyperplane T49 E49/V48; uniform
   n1/n2/n3 T7/49/343 rankE5/25/125<T not vertices. Box kernel `K_B` PSD max
   eig `5^n`; `<p,K_B^{⊗n}p>=Σ_{B^n}|p_hat|²=1` verified; only lower norm
   bound `||p||²>=5^{-n}`. `phi(x)=1+2cos(2πx/7)+2cos(4πx/7)=[5,1.8019377358,
   −1.2469796037,.4450418679,.4450418679,−1.2469796037,1.8019377358]`.
5. **Correction — support-count route insufficient:** `T>=7^{2n/3}` does NOT
   imply `H>=log T` (always `H<=ln T`, strict nonuniform: p1 T5 H1.527638<
   ln5=1.609438; p2 T21 H2.846534<ln21=3.044522). Even T=49 with cap
   `p_x<=m=theta^{-3}=.0273842934` allows `H_min≈3.607123 <(2/3)*3ln7=
   3.891820` (36 atoms at m, remainder one atom). Support/cap counting alone
   cannot prove entropy floor; weight/entropy control essential.
6. **Other mechanisms/obstructions:** copositivity/outside directions corrected:
   `Q(t)=2t((Wp)·r−m)+t²(r^TWr+m−2(Wp)·r)>=0` all t∈[0,1] iff `(Wp)·r>=m` and
   `r^TWr>=m`; no new upper bound (r=δ_z only `(Wp)_z>=m`; earlier `(1+m)/2`
   algebra corrected). Cap+collision `N2_cap(m)` solving minH=17/16L is only
   .3–1.3% above m^{17/16}: hyperplane `.021936` vs `.021870`; S62 `.023103`
   vs `.023019`; S65 `.023125` vs `.023044`; p* `.022793` vs `.022765`; n2 S20
   `.081447` vs `.080406`; actual N2 below; proving N2<=N2_cap slightly weaker
   unproved; at N2=m^{17/16} water-filling minH exceeds target `+.00228` at
   hyperplane. Entropy concave min at vertex; nonlinear p1,p2 remain; linear
   polynomial theorem not applicable p1 (Fourier support `{0,3,4}` non-additive);
   K_B only lower norm; SOS/copositivity `7^{-2n/3}(Σp)²−||p||²>=0` on V_A∩R_+
   no all-n cert. s>u1 needs global minimality beyond KKT/SOSC: p_H at s=.6 is
   KKT non-global with H=H2=ln49, PZ `.69832<=.80188`, fails TRMI(1/8) but
   passes entropy/collision floors.
7. **Searches/audit:** w4 `ker R_3∩Δ` restricted H (49 pts) has 249 rows rank49
   nullity0 ⇒ only uniform pH on H; n2 12-start FISTA s=.5552–.6 best m
   `.0908673183,.0909177883,.0911630,.0917286,.0922654,.0927757,.0932570702`,
   c `.223674,.222538,.215676,.203101,.197340,.190271,.181535`, gap17
   `.29745→.21480`, gap23 `.25116→.14092`, margins positive, matches exact
   .56–.60; u1 n3 300 random mixtures H,p1³,p1⊗p2,uniform min gap17 `.657416`,
   gap23 `.588243`, norm margin `.006621`, qx margin `.241799`, beta `.293205`;
   structured n4/n5 K^perp, n6 direct sum equality, products pass. w2 vertices:
   n1 7; n2 825 unique supports22–25 min H2.89899 max norm ratio `.78428` 0
   violations; n3 470 supports123–125 + extra149 incl 56 hyperplane cosets
   support49 (merged49–125 max norm ratio `.933165`) 0 violations; n4 896
   linear cosets support343; caveat random enumeration missed p2 support21 and
   low-support vertices; rank criterion covers explicitly; nonexhaustive. w3 n2
   80 LP vertices T23–25 H2.926770–3.075879 max norm² `.060713<.074680`; n3 H
   T49=7²<5³=125 H=floor norm²=1/49 equality. w5 PTC harness PASS 5/5 checks
   (constants; vertex box-rank criterion; positive-gap thresholds/candidates;
   member-claim audit; inventory); rank checks numeric not formal certificates;
   vertex lists nonexhaustive.

## Missing lemma / next tests

**Prove one of:** `H>=(17/16)L_n`; collision `q_x<=m_n^{1/16}` /
`||p||²<=m_n^{17/16}`; second-moment lemma
`E_q[a²]<=(n Lambda_n)²/(1−m_n^{1/16})` (or LP `E2_max`); or ANY positive
linear gap `H>=L_n+c n` (`c>0`) for all window global minimizers. Or certify a
global minimizer violating. Separate: (i) nonlinear u1 face vertices
`p in ker R_n cap Delta` — weight-sensitive vertex/character argument for
`||p||²<=7^{-2n/3}` or H floor (support/cap counting insufficient); (ii) s>u1
global minimizers — global minimality beyond KKT/SOSC. Least falsifiers:
certified-global window minimizer with `H<(17/16)L_n`, `q_x>m_n^{1/16}`,
`||p||²>m_n^{17/16}`, `E2>(nΛ)²/(1−m_n^{1/16})`, or `c_i<=0`; nonlinear face
vertex with `||p||²>7^{-2n/3}`; exact crystal global minimizer in window. None
found. If proved, TRMI(1/16) gives conditional `Theta<=3.3141480544`; any
positive c gives conditional `Theta<theta`; still conditional/unproved. Global
certification unchanged: K1 n=2 exact rational `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
Theta claim; EOH out of scope.
