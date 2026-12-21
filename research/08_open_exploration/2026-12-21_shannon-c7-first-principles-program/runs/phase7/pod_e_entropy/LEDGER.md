# LEDGER (Phase 7) — Pod E, task-84

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `conditional`, `exact`, `lab`, `open`, `negative`. No
unconditional Theta bound; all Theta numbers below are **conditional on
unproved TRMI(beta)**. EOH out of scope.

| ID | Item | Phase-7 results | Status |
| :--- | :--- | :--- | :--- |
| W1 | **Weak-TRMI reduction** | Any uniform `beta>0` on closed `[u1,3/5]` ⇒ `Theta<=theta exp(−int x_beta(s) ds/s)<theta` via Phase-1 chain `F_s,G_s,x_beta,Lambda_n>=x_beta`, integration, `m_n(u1)=theta^{-n}`. w1 rigorously verified: C_s>0, H_s increasing on [0,1/2], unique root x_beta∈(0,1/2), x_beta decreasing; atanh rational log bounds, bisection width<=1e-11, rational u1 bracket, N=64 panels, theta bracket width 2.05e-56; w5 independent N=80 check | **proved conditional reduction** |
| W2 | **Certified conditional Theta bounds** | w1: beta 1/16 I∈[.001061294,.001061901], Θ≤3.3141480544 (lower3.3141460422); 1/32 I∈[.000461493,.000461737], Θ≤3.3161364819; .05 I∈[.000809756,.000810208], Θ≤3.3149817923; .09 I∈[.001660872,.001661866], Θ≤3.3121615592; .081732 I∈[.001474370,.001475241], Θ≤3.3127793430; .005 I∈[.000055286,.000055312], Θ≤3.3174837906; all <theta_hi=3.3176672073940954. w5 weaker but consistent N80 bounds all <theta. w4 integration assertion failed; not used | **conditional only** |
| W3 | **Known ratios / minimum** | min known window ratio .0934110919470125 at u1 hyperplane (H=ln49, Δ=.0980115451, global); then H deformation s=.6 .116944948 (KKT non-global); S62 .1272978422; S65 .1371898634; p* .1452883295; n2 S20 .1636008143; p2 .2064559783; p1⊗p2 .2402626942; p1 .3093795621; uniform .8394(u1)/.89718(.6); outside n2 crystal s=.7 .061471604, s=1 0. Candidate betas .0625,.03125,.05,.09,.08172656,.005 all <.0934110919, above other known window ratios; not contradicted | **exact/lab table; open** |
| K1 | **Polynomial linear-code lemma** | For linear K<=F7^n every nonzero codeword hits {3,4}: `g_i=f_i^2−2`, `P=prod g_i` degree2n vanishes on K\{0}, P(0)≠0; on K equals nonzero multiple of `prod(1−y_j^6)` degree6k ⇒ k<=n/3. Direct sums of 3-block hyperplanes attain k=n/3, same Δ=.0980115451, ratio .0934110919; linear K^perp uniforms (u1 face only) are coset-uniform mixtures with H>=(n−k)ln7>=(2/3)nln7, giving only ratio>=δ0/lnθ=.0817265571 (NOT .093411); minimum over all K not proved; does not extend to s>u1 global minimizers. Exhaustive: n1 1/0 allowed; n2 8/0; n3 57 lines/8 allowed, all pairs span non-allowed; n4 400 lines/128 allowed, 2850 2D/0 allowed; n6 all64 direct-sum equality +17 other 2D min ratio .0955735601 | **proved** |
| E1 | **Entropy floor route A** | If H(p)>=(2/3)n ln7 for all window global minimizers: Δ=(H−L_n)/n≥(2/3)ln7−lnθ=.0980115451234841=δ0; since I_q/n≤lnθ=1.19926188758, TRMI(β0) with β0=δ0/lnθ=.0817265570919272>1/16. Sharp at u1 hyperplane (H=ln49, Δ=δ0, ratio .0934110919). Holds tested window candidates: p1 1.52764, p2 2.84653, p1⊗p2 4.37417, uniform, H 3.89182 eq, H s=.6 3.89182 eq, S62 3.96863339, S65 3.99857484, p* 4.04839993, n2 S20 2.73546576, n1 branchA .6 1.51166411, n4 p2⊗p2 5.4709315. Fails outside crystal n2 s=.7 H=2.48173<2.59455, s=.8 2.46758; unproved all-n | **sufficient unproved** |
| E2 | **H2/face floor route B (w3)** | s=u1 face ONLY (does NOT automatically extend to s>u1 global minimizers; separate missing lemma): for all p∈ker R_n∩Δ, ||p||²≤7^{-2n/3} ⇔ H2≥(2/3)nln7 ⇒ H floor at u1. Verified known points; equality hyperplane n3 (1/49) and H×H n6 (1/2401); margins p* +.016907, S62 +.012894, S65 +.035579, p1 +.168709, p2 +.167329, S20 +.061136; outside n2 crystal s=.7 fails by −.291962. Ascent n2 max norm² .063173<.074680; n3 max .020408=bound at H, random .0154. Nonlinear p1,p2 not covered by polynomial method | **sufficient unproved** |
| E3 | **Face / global search** | w2: no face point H<floor/Δ<δ0/ratio<.0934110919: n1 all7 vertices; n2 60 LP vertices minH2.924682; n3 58 face points minH=ln49 equality; 80 mixtures minH4.00298; 3923 products minH5.419458>n4 floor5.18909; n4 all128 stable1D hyperplanes H=3ln7=5.83773. w4/w5: candidate table all window pass/outside fail; structured subgroups match; w4 numeric p_H ties global at s≈.5552/.5560 is an artifact (direct p1⊗p2 energy lower by 1.699e-6 at .5552; p_H non-global); global-min TRMI on strictly (u1,.6] open; no exact/global counterexample s>u1; no ratio→0 | **negative coverage; open** |
| A1 | **Audit (w5)** | phase-7 PTC harness PASS 6/6: constants; polynomial linear K bound; conditional small-beta integration; known table/floors; member-claim audit; inventory. w1 N64 stronger I_lower than w5 N80. w4 conditional integration log assertion 'G(1) endpoint check failed' recorded/not used | **audit PASS** |
| O1 | **Other/obstructions** | old H>=(9/8)(−lnm) fails S62; RENYI(3/2)/LP fail at u1 hyperplane and H deformation; all-KKT/SOSC refuted s>u1 (phase6); TRMI(1/8) globally refuted closed window; S62 blocks stronger bounds | **negative/carried** |

## Verdict

- **Any positive uniform beta>0 for TRMI on closed `[u1,3/5]` would prove
  `Theta(C7)<theta`** conditionally; rigorous conditional upper bounds certified
  for beta down to `.005` (upper `3.3174837906<theta`, gap `.0001834`); `1/16`
  gives `3.3141480544`; `.09` gives `3.3121615592`. **No proof of weak TRMI
  obtained; all Theta bounds conditional only.**
- Minimum known window ratio `.0934110919` (u1 hyperplane); no global
  counterexample below it found; linear-code family bounded by rate 1/3
  (polynomial method), cannot drive ratio→0; linear K^perp gives only ratio>=.0817265571 (NOT .093411); direct sums attain .0934110919 but min over all K not proved; H2/face floor is s=u1 only and does not automatically extend to s>u1 globals.
- Cleanest sufficient unproved lemma: `H(p)>=(2/3)n ln7` on window global
  minimizers, or sharper `||p||^2<=7^{-2n/3}` on u1 face (u1 only; s>u1 entropy
  floor is a separate missing lemma), giving TRMI(beta0)
  with beta0=.0817265570919272.
- Corridor unchanged; no unconditional Theta bound; EOH out of scope.
