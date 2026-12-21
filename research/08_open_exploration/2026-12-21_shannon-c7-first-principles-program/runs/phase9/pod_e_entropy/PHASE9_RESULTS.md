# PHASE 9 RESULTS — Pod E: new mechanisms for weak entropy/collision floor

**Program:** Shannon C7 first-principles program · **Phase:** 9 (goal round 8)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-92`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

---

## 0. Bottom line

1. **No proof of entropy-gap `H(p)>=(17/16)L_n`, collision
   `||p||²<=m_n^{17/16}` (`q_x<=m_n^{1/16}`), or ANY positive linear gap
   `H>=L_n+c n` with `c>0` was obtained. No certified-global counterexample
   found.** All known window candidates satisfy the floors; tightest remains
   u1 hyperplane n=3 with `c=(H−L)/n=.0980115451`, gap17 `+.06917303`.
   Outside-window n2 crystals: min `c=.069888612` at s=.95 (s=.70 `.070727`),
   s=1 codes `c=0`; window/global structure essential.
2. **New positive mechanism — Paley–Zygmund second-moment bound (w3):**
   with `a=#{i:x_i~y_i}` under q, `μ=E_q[a]=n Lambda_n`, `E2=E_q[a²]`,
   `q_x=Pr_q[a=0] <= 1−μ²/E2 = Var(a)/(Var(a)+μ²)`.
   Trivial `a²<=n a` gives `E2<=nμ` and recovers mean-only `q_x<=1−Lambda`;
   **PZ is sharper empirically: PZ bound `<=m_n^{1/16}` holds 16/16 tested
   window points, whereas trivial `1−Lambda<=m_n^{1/16}` holds only 11/16**
   (fails n3 s=.56,.58,.6,S62,S65). Exact at n=1 and at H (PZ=q_x=.74525).
   **New sufficient lemma (unproved):** if for all window global minimizers
   `E_q[a²] <= (n Lambda_n)²/(1−m_n^{1/16})`, then
   `q_x<=1−(nΛ)²/E2<=m_n^{1/16}` ⇒ H2≥(17/16)L_n ⇒ H≥(17/16)L_n ⇒
   TRMI(1/16) ⇒ conditional `Theta<=3.3141480544<theta`. Clean analytic target
   in `(Lambda_n,E2,m_n)`. PZ alone does not prove strong `H>=(2/3)nln7` floor
   (PZ≤exp(L−floor) passes only 13/16, fails p*,S62,S65 as a bound though
   actual q_x passes). w1 confirmed PZ/two-moment LP bounds pass all tested;
   mean-only fails S62/S65. Correction: w1's note "actual E2 below threshold at
   all tested" has p1 u1 exception: `E2_actual=.234113 > threshold .054809`,
   but PZ/LP qx bound still passes there (`qx=.765887<=.927786`); only note
   overstated, no bound violation. No universal E[a²] bound proved.
2b. **w1 two-moment LP and thresholds:** two-moment LP over a∈{0..n} gives tighter `B_LP` than PZ. Actual E2: S62 B_PZ `.75880`, B_LP `.75543` (threshold `.80104`); S65 `.74845/.74504` (thr `.80109`); p* `.74713/.71570` (thr `.80051`); n4 p2⊗p2 `.63750/.59649` (thr `.74338`); hyperplane `.74525`; Hdef `.69832`; n2 S20 `.77863/.75330`; p1 `.76589`; p2 `.72860/.69534`; p1⊗p2 `.60121/.55208`. Sufficient second-moment lemma: `E[a²] <= E2_max(n,Λ,m)` s.t. `B_LP<=m^{1/16}` (PZ version `E2<=E²/(1−m^{1/16})`). Thresholds E2_max (actual, trivial nE): S62 `1.32976` (actual1.05611, trivial1.51413; needs 12.2% reduction); S65 `1.43450` (1.09819,1.57679; 9.0%); p* `.76761` (.59799,1.16658; 34.2%); p2⊗p2 `1.45836` (.99184,2.39847; 39.2%). For hyperplane, Hdef, n1 p1, n2 p2, n2 S20, p1⊗p2 trivial `E2<=nE` already gives B_LP<=threshold (hyperplane a∈{0,n}, E2=nE exact). Equivalent deficit form `D=nE−E2=E_q[a(n−a)]>=0`; uniform Var<=n²Λ(1−Λ) is exactly trivial `E2<=nE`, so only mean-only. Need D>=D_min: S62 actual `.45802` vs required `.18437`; S65 `.47860` vs `.14229`; p* `.56859` vs `.39897`; p2⊗p2 `1.40663` vs `.94011`. Hyperplane/Hdef have a∈{0,n}, D=0 yet pass, so no universal D>0. Exact variance identity `Var_q(a)=s d/ds E[a]=D_s² ln m`; no global bound on D proved. **Copositivity/outside directions corrected:** for r probability, t∈[0,1], `Q(t)=2t((Wp)·r−m)+t²(r^TWr+m−2(Wp)·r)>=0` for all t iff `(Wp)·r>=m` (KKT coverage) and `r^TWr>=m` (definition global min); no new upper bound (r=δ_z gives only `(Wp)_z>=m`; the earlier `(1+m)/2` algebra was corrected). **Cap+collision water-filling threshold** N2_cap(m) solving minH(m,N2)=17/16L is only .3–1.3% above m^{17/16}: hyperplane `.021936` vs `.021870`; S62 `.023103` vs `.023019`; S65 `.023125` vs `.023044`; p* `.022793` vs `.022765`; n2 S20 `.081447` vs `.080406`. Actual N2 below; proving N2<=N2_cap(m) is slightly weaker than H2 floor, unproved. At N2=m^{17/16}, water-filling minH exceeds target by +.00228 at hyperplane.

3. **Vertex/box-character structure (w3,w5,w2):** face
   `P_n=ker R_n cap Delta` ⇔ Fourier vanishes on `B^n\{0}`, `B={0,±1,±2}`,
   `|B|=5`; vertices support `T<=5^n` with independent box characters.
   Criterion: with `E_S` rows characters `b in B^n`, `V_S` rows `b in B^n\{0}`,
   `p` vertex iff `rank(E_S)=T` ⇔ `rank(V_S)=T−1` and unique positive
   nullvector. Verified known points: n1 p1 T=5 rankE5/rankV4; n2 p2 nonlinear
   nonuniform T=21 rankE21/rankV20; n2 p1⊗p1 T=25; n3 p1^3 T=125; n3 p1⊗p2
   T=105; n3 hyperplane p_H T=49 rankE49/rankV48; uniform n1/n2/n3 T7/49/343
   rankE5/25/125 <T not vertices. Box kernel identity
   `<p,K_B^{⊗n}p>=Σ_{B^n}|p̂|²=1` verified on p1,p2,H; `K_B` PSD max eig `5^n`
   gives only lower norm bound `||p||²>=5^{-n}` (not upper).
   `phi(x)=1+2cos(2πx/7)+2cos(4πx/7)=[5,1.8019377358,−1.2469796037,
   .4450418679,.4450418679,−1.2469796037,1.8019377358]`.
4. **Correction to support-count route:** support lower bound `T>=7^{2n/3}` does
   NOT imply `H>=log T` (always `H<=ln T`, strict nonuniform: p1 T=5
   H=1.527638<ln5=1.609438; p2 T=21 H=2.846534<ln21=3.044522; only uniform H
   n3 has equality). Even `T=49` plus cap `p_x<=m=theta^{-3}=.0273842934`
   allows `H_min≈3.607123 < (2/3)*3ln7=3.891820` (36 atoms at m, remainder on
   one atom, rest→0). **Support/cap counting alone cannot prove entropy floor;
   weight/entropy control essential.**
5. **Candidate `c_i=(H_i−L_i)/n` table (w4): all 28 known window candidates
   `c>0`; min `c=.0980115451` at u1 H (n3) and H×H n6.** Next: pH non-global
   `.11969069`; S62 `.13967877`; S65 `.14999845`; p* `.16279020`; n2 .6
   `.18153518`; n4 S20² `.18153518`; n2 refined s=.56-.58 `c=.215676,.203101,
   .197340`. Outside n2 crystals min `c=.069888612` at s=.95 (s=.70
   `.070726858`); s=1 codes `c=0`. Any window `c<=0` would refute; none. w4
   exact row check: constraint matrix for `ker R_3∩Δ` restricted to H (49
   points) has 249 rows, rank49, nullity0 → only uniform pH on H (no
   nonuniform-supported-H face point). n2 12-start FISTA at s=.5552,.556,.56,
   .57,.58,.59,.6 best m `.0908673183,.0909177883,.0911630,.0917286,.0922654,
   .0927757,.0932570702`, c `.223674,.222538,.215676,.203101,.197340,.190271,
   .181535`; gap17 `.29745→.21480`; gap23 `.25116→.14092`; all margins positive;
   matches exact `.56-.60`; no violation. u1 n3 300 random convex mixtures of
   H,p1³,p1⊗p2,uniform: min gap17 `.657416`, gap23 `.588243`, norm margin
   `.006621`, qx margin `.241799`, beta `.293205`; no violation. Structured
   n4/n5 K^perp, n6 direct sum equality, products pass.
6. **Vertex enumeration (w2 late, non-exhaustive):** n1 7 vertices; n2 825
   unique vertices supports 22–25, min H `2.89899`, max norm ratio `.78428`,
   0 violations; n3 470 vertices supports 123–125, 0 violations; n4 896 linear
   coset points support343. **Caveat:** enumeration missed known p2 (support21)
   and n3 hyperplane H (support49), so it is nonexhaustive; rank criterion
   covers them explicitly. w3: n2 p2 T=21<25 nonuniform `.007442-.084430`
   H2.846534 norm² .063173; 80 random n2 LP vertices T∈{23,24,25}, H∈[2.926770,
   3.075879], max norm² .060713<.074680; n3 H T=49=7²<5³=125, H=floor,
   norm²=1/49 equality. All sampled vertices pass floors.
7. **Other mechanisms/obstructions:** entropy concave ⇒ min at vertex
   (phase8); nonlinear vertices p1,p2 remain; linear Fourier polynomial theorem
   not applicable to p1 (support {0,3,4} non-additive); `K_B` gives only lower
   norm bound; SOS/copositivity target `7^{-2n/3}(Σp)²−||p||²>=0` on
   `V_A∩R_+` has no all-n certificate; p_H at s=.6 is KKT non-global with
   H=H2=ln49 and PZ `.69832<=.80188`, so KKT/coverage doesn't separate global
   minimizers. w1 tested cap+collision minH at 6 points (passes but needs
   universal collision bound). Any positive `c>0` in `H>=L_n+c n` gives
   `TRMI(beta=c/lnθ)>0`; thresholds `c(β)=β lnθ`: 1/16→`.074953867`;
   1/32→`.037476934`; .05→`.059963094`; .005→`.005996309`; .09→`.107933569`;
   β0→`δ0=.098011545`; 1/8→`.149907735`. `c>=β lnθ` sufficient not necessary
   (S62 c=.139679<.149908 yet TRMI1/8 holds via ratio .127298).
8. **Audit:** w5 phase-9 PTC harness PASS 5/5 checks (constants; vertex
   box-rank criterion; positive-gap thresholds/candidates; member-claim audit;
   inventory). Rank checks numeric not formal certificates; vertex lists
   nonexhaustive.

---

## 1. Missing lemma / least falsifiers

**Open target:** prove entropy-gap `H>=(17/16)L_n`, or sufficient
collision/H2 `q_x<=m_n^{1/16}` / `||p||²<=m_n^{17/16}`, or the new
**second-moment lemma** `E_q[a²] <= (n Lambda_n)²/(1−m_n^{1/16})`, or ANY
positive linear gap `H>=L_n+c n` (`c>0`), for all window global minimizers.
Alternatively certify a global minimizer violating. Least falsifiers:
certified-global window minimizer with `H<(17/16)L_n`, `q_x>m_n^{1/16}`,
`||p||²>m_n^{17/16}`, `E2>(nΛ)²/(1−m_n^{1/16})`, or `c_i<=0`; nonlinear u1-face
vertex with `||p||²>7^{-2n/3}` or H floor violation; exact crystal global
minimizer in window. None found.

**Separate tasks:** (i) u1 face `p in ker R_n cap Delta` nonlinear vertices —
prove `||p||²<=7^{-2n/3}` (H2 floor) or entropy floor with weight-sensitive
vertex/character argument; support/cap counting insufficient. (ii) s>u1 global
minimizers — global minimality beyond KKT/SOSC (p_H non-global saturates
H/H2 floors). If entropy-gap proved, TRMI(1/16) gives conditional
`Theta<=3.3141480544`; any positive c gives some positive beta hence
conditional `Theta<theta`; all still conditional/unproved. Global certification
unchanged: K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; no finite-only/unconditional
Theta claim; EOH out of scope.
