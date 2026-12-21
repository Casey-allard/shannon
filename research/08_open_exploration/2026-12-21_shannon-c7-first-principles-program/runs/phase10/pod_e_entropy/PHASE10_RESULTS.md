# PHASE 10 RESULTS — Pod E: grand proof sprint on entropy-gap / weak TRMI / PZ second moment

**Program:** Shannon C7 first-principles program · **Phase:** 10 (goal round 9)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-96`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## 0. Bottom line

1. **No proof of ANY uniform `beta>0` TRMI, nor `H>=L_n+c n` (`c>0`), nor the
   PZ second-moment condition `E_q[a²]<=E2_max=(n Lambda_n)²/(1−m_n^{1/16})`,
   was obtained. No certified-global counterexample found.** All 28 known window
   candidates pass PZ/two-moment-LP targets; trivial `q_x<=1−Lambda` fails 11/28.
   Tightest PZ margin `+.042234` at n3 S62 (H×H `+.043861`, S65 `+.049895`, H
   `+.053376`, p* `+.053381`); tightest E2 deficit vs PZ E2max `+.160019` at p*
   (S62 `+.224178`, S65 `+.276842`). Outside n2 crystals s=.70–.95 FAIL PZ/LP
   (s=.70 PZ margin `−.058321`, E2 deficit `−.066419`, LP margin `−.048905`).
2. **Two structural corrections/obstructions from the derivative-shape attack
   (w1,w3,w5):**
   - **Fixed-p vs envelope:** for a fixed `p`, `m_p(s)=∑_{a=0}^n c_a s^a`,
     `c_a>=0`; under q, `E_q[a]=s m_p'/m_p`, `E_q[a²]=E_q[a]+s²m_p''/m_p`
     (`=E²+Var`), verified residuals `<=1.4e-17`. For the envelope
     `m_n=min_p m_p`, only the first derivative survives:
     `s m_n'/m_n=E_q[a]`. The second derivative `s²m_n''/m_n` includes the
     `p'(s)` response and is **NOT** `E2−E²`; at p* s=.6, `Var_p(a)=.446779`,
     `E2=.597992`, while branch `D_t² ln m_n≈−1.725`. Exact rational n=1
     BranchA confirms: total-envelope formula gives `−7200/316231≈−.022199`
     (negative impossible) vs actual E2 `720/3131=.229958`; difference
     `−79740/316231`. Fixed-p formula holds (`pH` F=(1+2s³)/49 gives E=162/179,
     E2=486/179 exact at s=3/5). Earlier brief suggestion using total
     `m_n''` is invalid; w3's fixed-p `m_p` use is correct.
   - **log m_n numerically CONCAVE in `t=ln s`** (opposite of fixed-p
     log-convexity): n1 exact `D_t² ln m1=−736020/9803161=−.07508<0` at s=.6
     (dense [−.07508,−.03325]); n2 −1.602,−.788,−1.007,−.738,−1.749,−.390,−.024
     at s=.56,.58,.60,.625,.65,.70,.80; n3 −3.003,−1.725,−2.662,−.891 at
     .58,.60,.62,.625; p* branch .6025–.6175 −1.702…−2.015,−3.886. Slopes E[a]
     decrease along branches. This is a **numerical observation, not a
     theorem**; even if proved it gives only slope ordering/lower bounds on
     m_n, not an upper bound on E2. Coefficient positivity of fixed p gives
     only lower bounds (Var≥0, E2≥E², E2≥E), no upper E2.
3. **Exact `a`-distribution extremal obstruction (w3):** for `a∈{0..n}` with
   mean μ, `max E[a²]=nμ` is attained by two-point `{0,n}`. The u1 hyperplane
   AND Hdeformation at s=.6 realize `a∈{0,n}`: E2=nE, `D=nE−E2=0`,
   `PZ=1−Λ=q_x` exactly (u1 `.745251`; s=.6 `.698324`). Hence **no universal
   bound `E2<=c nμ` with `c<1` can follow from a∈[0,n] plus mean alone**; the
   trivial `a²<=na` is sharp at H. PZ still passes weak target there
   (`.74525<=.79863`; `.69832<=.80188`). Any proof of the PZ sufficient lemma
   needs extra global-minimality structure distinguishing H (passes weak
   floors) from p*,S62,S65 where interior `a` mass is essential (trivial
   `1−Λ` fails target there). Pure two-moment bounds cannot prove PZ.
   Exact a-distributions: p1 n1 `{0,1}` (.765887,.234113); p2 n2 `{0,1,2}`
   (.695342,.221249,.083410); H n3 u1 `{0,3}` (.745251,.254749); H n3 s=.6
   `{0,3}` (.698324,.301676); S62 (.701091,.163008,.066001,.069900); S65
   (.684669,.181098,.058202,.076032); p* (.705607,.210024,.074272,.010098).
   (Fixed-p identities verified residuals `<=1.4e-17`; S62 E=.5047094268,
   E2=1.0561098037, Var=.8013781982.)
4. **LSI/SDPI obstruction (w1):** equilibrium kernel K has eigenvalue1
   multiplicity = compatibility component count: 2(n1),3(n2),2(p*),3(S62),
   6(S65) ⇒ full spectral gap 0; standard LSI/SDPI unavailable. Smallest
   nonzero `K_T` eigenvalues tiny: S62 `.001372`, S65 `.001120`, p* `.001231`;
   restricted spectral/LSI bound very weak, no positive entropy gap obtained.
5. **PZ/two-moment verification (w2,w4,w5):** all 28 window candidates pass
   PZ and LP target; trivial `1−Λ` fails 11/28. Tightest values:
   - H n3 u1: μ=.764248,E2=2.292744,D=0,target .798627,PZ=LP=qx=.745251,
     margin +.053376; E2maxPZ=2.900459, deficit .607715; LP threshold 2.29274
     (equality).
   - S62: E=.504709,E2=1.056110,D=.458018,target .801036,PZ bound .758802,
     margin +.042234; E2maxPZ=1.280288, deficit .224178; B_LP=.755427 margin
     +.045609; E2maxLP=1.329761, LP deficit .273651.
   - S65: E=.5256,E2=1.09819,D=.47860,target .80109,PZ margin +.049895;
     E2maxPZ=1.3888, deficit .276842; LP threshold 1.43450.
   - p*: E=.388861,E2=.597992,D=.568591,target .80051,PZ margin +.053381;
     E2maxPZ=.75801, deficit .160019; B_LP=.715705, LP margin +.05300;
     E2maxLP=.76761, LP deficit .169618.
   - Hdef s=.6: μ=.90502793,E2=2.71508380,D≈0, qx=PZ=LP=.69832402, target
     .80187963, margin +.10355561; E2maxPZ=4.1342, margin 1.41914822; passes
     PZ/Hgap/TRMI(1/16) but is KKT non-global and fails TRMI(1/8) ratio
     .116944948.
   - p2 n2: μ=.38806821,E2=.55488785,D=.22124858,PZ=.72859932, LP=qx=
     .69534161,target .86078739, LP margin +.16544579, E2 margin .52688872.
   - p1³: μ=.70233954,E2=1.03119343,D=1.07582520,PZ margin +.27698591;
     p1⊗p2 E=.6365,E2=1.5808,D=.8958; n4 p2⊗p2 E=.9193,E2=.99184,D=1.40663.
     Family minima: n1 PZ +.16189947/E2 +.52486982; n2 60 LP PZ
     +.161488998/E2 +.7818813; n3 hyperplane cosets+uniform+30 LP PZ
     +.05337606/E2 +.60771540.
   - Structured n4 K^perp K=343: E=1.789801,E2=5.202294,D=1.956909,PZmargin
     .356719,E2def 7.163842; n5 K=2401: E=2.421208,E2=7.681768,D=4.424273,
     PZmargin .450586; n6 H×H: E=1.528496,E2=5.753638,D=3.417338,PZmargin
     .043861,E2def .696749. All pass.
   - **n=1 caveat (w5):** E2=E forced since a∈{0,1}; w1's LP threshold
     `.054809` is an infeasibility artifact. PZ E2max `.758983>.234113` actual
     and PZ/LP both pass.
   - Outside n2 crystals s=.70–.95 fail PZ/LP; s=.70 PZ margin −.058321, E2
     deficit −.066419, LP margin −.048905; s=1 fail.
6. **Searches (w2,w3,w4):** w4 targeted n3 multistart at s=.6 (12 starts,3000
   iters): best local m=.028734677425 (supp73)>global p* .028437990688; H=
   4.099026,c=.183125,gap17 .327522,gap23 .207206,norm² .0185746,qx .646418,
   E=.535108,E2=.972431,D=.632893,PZmargin .095491,E2def .466705,trivial
   margin −.020598; not global, passes PZ/LP/H. w2 quadratic Frank-Wolfe norm
   ascent n2 best norm² .06108908<threshold .07467971; n3 best .01560848<
   .02040816; did not exceed n3 hyperplane 1/49 or n2 p2 .06317316. w3 25
   distinct random LP vertices of P_3: all support T=125=5^3, H∈[4.492678,
   4.547828]>ln49=3.891820, norm²∈[.012335,.013481]<1/49=.020408; min weights
   1e−5–1.5e−4, max .02297–.02539; no low-support<49 vertex found; H special
   vertex T=49 equality not hit by generic objectives (evidence only). No
   exact rational violation; none exceeded hyperplane norm floor.
7. **Carried obstructions:** box kernel `K_B` only lower norm bound; support
   `T>=7^{2n/3}` doesn't imply H≥logT; T=49 with cap allows H_min≈3.607<3.892;
   naive degree-2 SOS defect −||v||²<0 on ker A; nonlinear p1,p2; s>u1 global
   minimality beyond KKT/SOSC (p_H non-global saturates H/H2/PZ floors at .6
   yet fails TRMI(1/8)); cap+collision N2_cap only .3–1.3% above m^{17/16},
   unproved; copositivity only KKT+global-min condition.
8. **w5 phase-10 PTC harness PASS 6/6 checks:** core.constants; pz_bounds.table;
   pz_bounds.e2max_thresholds; derivative.identities_audit; pz_chain.implications;
   audit.phase10_inventory. Chain verified: PZ condition ⇒ qx≤m^{1/16} ⇒
   H2≥17/16L ⇒ H≥17/16L ⇒ nΔ≥L/16≥I_q/16 ⇒ TRMI(1/16) ⇒ conditional
   `Θ≤3.3141480544`. This does NOT imply strong H≥(2/3)nln7 or TRMI(1/8):
   Hdef passes PZ/Hgap/TRMI(1/16) but fails 1/8 and is non-global at s=.6.

## 1. Missing lemma / next tests

**Open target:** prove ANY of: `H>=(17/16)L_n`; collision
`q_x<=m_n^{1/16}` / `||p||²<=m_n^{17/16}`; PZ second-moment condition
`E_q[a²]<=E2_max=(n Lambda_n)²/(1−m_n^{1/16})` (or LP `E2_max`); or ANY
positive `H>=L_n+c n`. Or certify a global minimizer violating. **No new E2
upper bound proved from derivatives/coefficients/LSI; pure moment bounds
cannot prove PZ (H extremal D=0); LSI/SDPI unavailable (spectral gap0);
numerically log m_n is concave, not useful for E2 upper.** Least falsifiers:
certified-global window minimizer with `H<(17/16)L_n`, `q_x>m_n^{1/16}`,
`||p||²>m_n^{17/16}`, `E2>E2_max`, `D<D_min`, or `c_i<=0`; nonlinear u1 face
vertex with `||p||²>7^{-2n/3}` or H floor violation; exact crystal global
minimizer in window. None found. Separate: (i) nonlinear u1 face
`p in ker R_n cap Delta` weight-sensitive vertex/character argument;
(ii) s>u1 global minimizers global optimality beyond KKT/SOSC. If proved,
TRMI(1/16) gives conditional `Theta<=3.3141480544`; any positive c gives
conditional `Theta<theta`; all conditional/unproved. Global certification
unchanged: K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta
claim; EOH out of scope.
