# POD E REPORT — Phase 10 (goal round 9): grand proof sprint on entropy-gap / weak TRMI / PZ second moment

**Program:** Shannon C7 first-principles program · **Phase:** 10 (goal round 9)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-96`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## Outcome

1. **No proof of ANY uniform `beta>0` TRMI, nor `H>=L_n+c n` (`c>0`), nor the
   PZ second-moment condition `E_q[a²]<=E2_max=(n Lambda_n)²/(1−m_n^{1/16})`,
   was obtained. No certified-global counterexample found.** All 28 known window
   candidates pass PZ and two-moment LP; trivial `q_x<=1−Lambda` fails 11/28.
   Tightest PZ margin `+.042234` at n3 S62 (H×H `+.043861`, S65 `+.049895`, H
   `+.053376`, p* `+.053381`); tightest E2 deficit vs PZ E2max `+.160019` at p*
   (S62 `+.224178`, S65 `+.276842`). Outside n2 crystals s=.70–.95 FAIL PZ/LP
   (s=.70 PZ margin `−.058321`, E2 deficit `−.066419`, LP margin `−.048905`).
2. **Envelope second-derivative formula is INVALID (w1,w3,w5 correction).**
   Fixed p: `m_p(s)=∑c_a s^a`, `c_a>=0`; `E_q[a]=s m_p'/m_p`,
   `E_q[a²]=E_q[a]+s²m_p''/m_p=E²+Var` (residuals `<=1.4e-17`). Envelope
   `m_n=min_p m_p`: only first derivative survives `s m_n'/m_n=E_q[a]`;
   `s²m_n''/m_n` includes `p'(s)` response and is NOT `E2−E²`. At p* s=.6
   `Var_p(a)=.446779`, `E2=.597992`, branch `D_t² ln m_n≈−1.725`. n=1 BranchA
   total-envelope RHS `−7200/316231≈−.022199` (negative impossible) vs actual
   E2 `720/3131=.229958`, difference `−79740/316231`. Fixed-p pH
   F=(1+2s³)/49 gives E=162/179, E2=486/179 exact at s=3/5. Earlier brief
   suggestion using total `m_n''` is invalid; w3's fixed-p use is correct.
3. **log m_n numerically CONCAVE in `t=ln s`** (opposite fixed-p
   log-convexity): n1 exact `D_t² ln m1=−736020/9803161=−.07508<0` at s=.6
   (range [−.07508,−.03325]); n2 −1.602,−.788,−1.007,−.738,−1.749,−.390,−.024
   at s=.56,.58,.60,.625,.65,.70,.80; n3 −3.003,−1.725,−2.662,−.891 at
   .58,.60,.62,.625; p* branch .6025–.6175 −1.702…−2.015,−3.886. Slopes E[a]
   decrease along branches. **Numerical observation, not theorem**; even if
   proved gives only slope ordering/lower m_n bounds, not upper E2. Coefficient
   positivity only gives lower bounds `Var>=0,E2>=E²,E2>=E`; no upper E2.
4. **Exact `a`-distribution extremal obstruction (w3):** for `a∈{0..n}` with
   mean μ, `max E[a²]=nμ` at two-point `{0,n}`. u1 hyperplane AND Hdef s=.6
   realize `a∈{0,n}`: E2=nE, `D=nE−E2=0`, `PZ=1−Λ=q_x` exactly (`.745251`/
   `.698324`). Hence **no universal `E2<=c nμ` with c<1 from a∈[0,n]+mean**;
   trivial `a²<=na` sharp at H. PZ still passes weak target there
   (`.74525<=.79863`; `.69832<=.80188`), but p*,S62,S65 need interior a mass
   (trivial fails target). Any PZ proof needs extra global-minimality structure;
   pure two-moment bounds cannot prove PZ. Exact a-distributions: p1 `{0,1}`
   (.765887,.234113); p2 `{0,1,2}` (.695342,.221249,.083410); H u1 `{0,3}`
   (.745251,.254749); H .6 `{0,3}` (.698324,.301676); S62 `{0,1,2,3}`
   (.701091,.163008,.066001,.069900); S65 (.684669,.181098,.058202,.076032);
   p* (.705607,.210024,.074272,.010098); S62 E=.5047094268, E2=1.0561098037,
   Var=.8013781982.
5. **LSI/SDPI obstruction:** equilibrium K eigenvalue1 multiplicity = component
   count: 2(n1),3(n2),2(p*),3(S62),6(S65) ⇒ spectral gap0; standard LSI/SDPI
   unavailable. Smallest nonzero K_T eigenvalues tiny S62 `.001372`, S65
   `.001120`, p* `.001231`; restricted spectral/LSI very weak, no positive
   entropy gap.
6. **PZ/two-moment table (w2,w4,w5):** all 28 window candidates pass PZ/LP;
   trivial `1−Λ` fails 11/28. Key rows (E/μ, E2, D, target `m^{1/16}`, margin,
   E2maxPZ, deficit): H u1 `.764248,2.292744,0,.798627,+.053376,2.900459,
   .607715` (PZ=LP=qx=.745251); S62 `.504709,1.056110,.458018,.801036,
   +.042234,1.280288,.224178` (B_LP=.755427 margin +.045609, E2maxLP=1.329761,
   LPdef .273651); S65 `.5256,1.09819,.47860,.80109,+.049895,1.3888,.276842`
   (E2maxLP 1.43450); p* `.388861,.597992,.568591,.80051,+.053381,.75801,
   .160019` (B_LP=.715705 margin +.05300, E2maxLP .76761, LPdef .169618); Hdef
   s=.6 μ=.90502793,E2=2.71508380,D≈0,qx=PZ=.69832402,target .80187963,margin
   +.10355561,E2maxPZ=4.1342,E2margin1.41914822 (non-global; fails TRMI1/8
   ratio .116944948); p2 μ=.38806821,E2=.55488785,D=.22124858,PZ=.72859932,
   LP=qx=.69534161,target .86078739,LPmargin +.16544579,E2margin .52688872;
   p1³ μ=.70233954,E2=1.03119343,D=1.07582520,PZmargin .27698591; p1⊗p2
   E=.6365,E2=1.5808,D=.8958; n4 p2⊗p2 E=.9193,E2=.99184,D=1.40663.
   **n=1 caveat:** E2=E forced; w1 LP threshold `.054809` is an infeasibility
   artifact; PZ E2max `.758983>.234113` and PZ/LP pass. Structured n4 K^perp
   K343 E=1.789801,E2=5.202294,D=1.956909,PZmargin .356719; n5 K2401
   E=2.421208,E2=7.681768,D=4.424273,PZmargin .450586; n6 H×H E=1.528496,
   E2=5.753638,D=3.417338,PZmargin .043861,E2def .696749; all pass.
   Outside s=.70–.95 fail; s=.70 PZmargin −.058321,E2def −.066419,LPmargin
   −.048905; s=1 fail.
7. **Searches:** w4 n3 multistart s=.6 (12 starts,3000 iters) best local
   m=.028734677425 (supp73)>global p* .028437990688; H=4.099026,c=.183125,
   gap17 .327522,gap23 .207206,norm² .0185746,qx .646418,E=.535108,E2=.972431,
   D=.632893,PZmargin .095491,E2def .466705,trivial margin −.020598; not global;
   passes PZ/LP/H. w2 Frank-Wolfe norm ascent n2 best norm² .06108908<thr
   .07467971; n3 best .01560848<thr .02040816; did not exceed n3 hyperplane
   1/49 or n2 p2 .06317316. w3 25 random LP vertices P_3: all support125=5^3,
   H∈[4.492678,4.547828]>ln49, norm²∈[.012335,.013481]<1/49; min weights
   1e−5–1.5e−4,max .02297–.02539; no low-support<49 vertex found; H T49
   equality not hit generically (evidence only). Family minima n1 PZ
   +.16189947/E2 +.52486982; n2 60 LP PZ +.161488998/E2 +.7818813; n3
   hyperplane cosets+uniform+30LP PZ +.05337606/E2 +.60771540. No exact
   rational violation; no certified-global counterexample.
8. **Chain/audit:** w5 PTC harness PASS 6/6 checks (core.constants;
   pz_bounds.table; pz_bounds.e2max_thresholds; derivative.identities_audit;
   pz_chain.implications; audit.phase10_inventory). PZ condition ⇒ qx≤m^{1/16}
   ⇒ H2≥17/16L ⇒ H≥17/16L ⇒ nΔ≥L/16≥I_q/16 ⇒ TRMI(1/16) ⇒ conditional
   `Θ≤3.3141480544`. Does NOT imply strong H≥(2/3)nln7 or TRMI(1/8): Hdef
   passes PZ/Hgap/TRMI1/16 but fails1/8 and is non-global.

## Missing lemma / next tests

**Prove ANY of:** `H>=(17/16)L_n`; collision `q_x<=m_n^{1/16}` /
`||p||²<=m_n^{17/16}`; PZ condition `E_q[a²]<=E2_max=(n Lambda_n)²/(1−m_n^{1/16})`
(or LP `E2_max`); or ANY positive `H>=L_n+c n`, for all window global
minimizers. Or certify a global minimizer violating. **No new E2 upper bound
from derivatives/coefficients/LSI; pure moment bounds cannot prove PZ (H
extremal D=0); LSI/SDPI unavailable (spectral gap0); log m_n numerically
concave, not useful for E2 upper.** Least falsifiers: certified-global window
minimizer with H<(17/16)L_n, q_x>m_n^{1/16}, ||p||²>m_n^{17/16}, E2>E2_max,
D<D_min, or c_i<=0; nonlinear u1 face vertex ||p||²>7^{-2n/3} or H floor
violation; exact crystal global minimizer in window. None found. Separate:
(i) nonlinear u1 face `p in ker R_n cap Delta` weight-sensitive vertex/
character argument; (ii) s>u1 global minimizers global optimality beyond
KKT/SOSC. If proved, TRMI(1/16) gives conditional Θ≤3.3141480544; any positive
c gives conditional Θ<θ; all conditional/unproved. Carried: box kernel only
lower norm; support/cap counting insufficient; quadratic SOS defect −||v||²<0
on ker A; cap+collision N2_cap only .3–1.3% above m^{17/16}, unproved. Global
certification unchanged: K1 n=2 exact rational `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
Theta claim; EOH out of scope.
