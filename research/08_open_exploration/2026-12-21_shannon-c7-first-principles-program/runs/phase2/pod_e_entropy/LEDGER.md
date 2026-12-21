# LEDGER (Phase 2) — Pod E, task-60

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6
(`c7-pod-e`, `c7-e-w1..w5`). **Corridor unchanged**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved` (all-n written), `exact` (exact finite computation), `candidate`
(definition + calibration, all-n open), `obstruction`, `refuted-subclass`,
`closed-direction`, `lab`, `open`. No finite/lab is a Theta bound. **EOH is out of
scope** (locally refuted at S62/S65 in phase 1) and not revived.

## 1. Primary object TRMI(1/8)

| ID | Item | Phase-2 positive results | Phase-2 negative results / obstructions | Status |
| :--- | :--- | :--- | :--- | :--- |
| E1 | **TRMI(1/8)**: `Delta_n(s;p) >= (1/8) I_q(X;Y)/n`, all n, s in [u1,3/5], global minimizers; plus non-crystallinity | exact n=1 Branch-A interval certificate `[277479/500000,3/5]` (150 Fraction cells): `G>=0.1936053344>0`, ratio lower bound `.3064137451`; exact rational G>0 at s=5/8,13/20,7/10,4/5,9/10; n=2 all 11 rational KKT re-solved exact, G>0 for s<=13/20 (at 3/5 G interval [0.0856646753,0.0856646847], ratio [0.1636008121,0.1636008166]); n=3 p* exact G>0 [0.0681969632,0.0681969769], ratio [.1452883275,.1452883317]; S62/S65 exact G>0 [.0075639810,.0075639946]/[.0399838659,.0399838795]; n=4 products pass; broad KKT/SOSC scans 0 violations | **no all-n proof**; **no certified-global counterexample inside window at n=3/4**; w3 correction label rows; global OPEN | **candidate** |
| E2 | Sharp beta / boundary | worst window global-candidate beta `.1452883` at p* (global open; n2 .1636008, n1 .3097-.3108, n3 refined .234327/.192130/.164061/.154905/.145288, n4 p2xp2 .163601); smallest anywhere in window exact local KKT S62 `.12729784` (margin +.0022978; S65 `.13718986`; random swap improved S65 to `.135323`) | certified-global n=2 crystals s=.70-.95 beta `.0607058-.0616311 << 1/8`; s=1 crystals beta 0; n=2 S16 local crossing root `s=0.6594985657972391` exact bracket [2060933/3125000, 65949857/100000000] width 1e-8; n=3 continuation root `0.6154724588237206` bracket [1538681/2500000, 246189/400000] width 1e-7; interior branch global status OPEN | **exact/lab data** |
| E3 | Universal all-n identities (phase1 + phase2) | cap-defect KL identity `n Delta=H(p)+log m_n=sum p_x log(m_n/p_x)`; at KKT `K_xx=p_x/m` so `nDelta=E_p[-log K_xx]`; `eta=1-q_x>=Lambda_n`; `q_x<=1-Lambda`; `Delta>=log(1/q_x)/n>=-log(1-Lambda)/n>=Lambda/n`; variance bounds; `L1=-log m1 <= (1/n)log(1/m_n) <= log vartheta`; `I_q/n>=c_I(s)>=log(vartheta u1)=.6103992818` | too weak for targets (at p* Lambda/n=.04321 vs (1/8)Iq/n=.14006) | **proved** |
| E4 | Kernel trace/spectral identities (w3) | `Tr K=sum lambda_j=1/m`; `Tr M^2=1+chi^2=sum lambda_j^2`; `q_x=m sum d_x^2`; `Tr M^2>=q_x/m`; `pi_j=m lambda_j` probability with `pi_j<=m`; Schur–Horn `nDelta=m sum phi(d)>=H(pi)-L_n>=0`; Rényi-on-pi `nDelta>=L_n-ln(1+chi^2)` (weak: .2637 vs .4884 at p*) | verified <=1.1e-14 on all exact rows; Schur–Horn route too weak | **proved** |
| E5 | Spectral sufficient **S8** | `I_q<=D_2=ln(1+chi^2)`; S8 `nDelta>=(1/8)ln(1+chi^2)` implies TRMI; tensorizes; holds window candidates (ratios n1 .304738, n2 .161060, p* .143224, window min .302052) | **fails exact local KKT S62** (`.124248<1/8`), S65 .133804; crystals 0; strictly stronger than TRMI at S62 => global-only, not KKT/SOSC consequence | **candidate (global-only)** |
| E6 | **RENYI(3/2)** sufficient candidate (w1) | `8 n Delta >= D_{3/2}`, `D_alpha=1/(alpha-1)ln(p^T W_{s^alpha}p/m^alpha)=D_alpha(q||p⊗p)>=D_1=I_q`; **survives S62/S65** (ratios 1.004390/1.081989; p* 1.153203; all 10 window rows min 1.153203); α threshold at S62 `alpha*=1.693414985`; α=7/4 fails S62 (.998808) | fails outside-window crystals s=.70,.75 (ratios .490878,.492454); unproved; implies S8? no, weaker (D_{3/2}<=D_2 by Hölder) | **candidate (strongest sufficient sublemma)** |
| E7 | Spectral gap / LSI / SDPI | — | K reducible on all computed non-crystal candidates: eig1 mult 2(n1,p*),3(n2,S62),6(S65),10(crystal); spectral gap 0; within-class gaps n1 .075775, n2 .011440, p* .001669, S62 .000149 (shrink with n); no n-uniform Poincaré/LSI/SDPI | **obstruction** |
| E8 | HGR / FKG / Griffiths / correlation | KKT+SOSC gives only quadratic association `E_q[g(X)g(Y)]>=(E_p g)^2` | no total order on 7 vertices makes W_s MTP2 (0/5040); product-lattice FKG/Griffiths/HGR unavailable (odd-cycle frustration); no non-quadratic HGR entropy bound; cross-covariances can be negative (S62 C1<0) | **obstruction** |
| E9 | Other proof-route screening | — | `H>=(9/8)(-ln m)` fails S62; water-filling conditional entropy short S62 by .004189; Rényi-conditional .551878<.616343; Rényi-2/collision nDelta>=-ln q_x insufficient at p* (lower .348665 vs RHS .420172, deficit .071508) and S62/S65/crystals; linear Delta>=Lambda/n far weak; cap+collision distributional bound fails p*/S62/S65/crystal; S8 fails S62; Shannon–Rényi2 gap reformulation `G=H-H2>=I_q/8+ln q_x` (p* .139673 vs .071476; S62 .063919 vs .056355; crystal s=.70 .050250 vs .196437 FAIL) | **negative results** |
| E10 | KKT/SOSC empirical scans | n=1 15 KKT min .291527; n=2 248 local min .152143, fresh w2 23/s at .56/.58/.60 min .197646/.179102/.163601; n=3 70 local min .148446, fresh w2 6/11/11 min .241198/.192190/.154920; extended 97/99/99; S62 .12729784/S65 .13718986; random swap from S65 -> .135323; all 0 violations | all-KKT/SOSC not refuted; any KKT-only constant capped at S62 `.12729784` by S62/S65 | **lab evidence (not proof)** |
| E11 | Product stability / symmetry / non-crystallinity | products stable (Delta, Iq/n weighted averages, beta preserved); p2^2 .163601, p2⊗p* .152613, p*^2 .145288 | non-product minimizers win n=2 (m1^2=.09420645>m2=.09325707) and n=3 (m3=.02843799<m1m2=.02862346) => product induction cannot start; symmetry averaging raises energy 1.0592x; non-crystallinity product-vs-code route closed (needs upper bound Theta<1/base; all bases >=1/vartheta; at s=3/5 1/m1=101/31=3.2580645<Theta_lo) | **proved / closed-direction; non-crystallinity open** |
| E12 | Global certification | DNN exact vartheta^{-n}; K1 n=2 numeric `.0910803631/.0919545961/.0927651729` at s=.56/.58/.60 (w2/w4 agree, Stage-30 match); rational LDL^T cert `m_K1>=92765173/1000000000=.092765173` at n=2,s=.60, `h_orbit_rationals` + reconstruction saved; K1 closes 79.5% DNN gap, leaves .000491897 (0.527%) to candidate; K1 n=3 orbit data `N=343,|G|=48,Kh=1536,Kd=19,Ktr=2867->564 unique` constructed | K1 n=2 alone not exact; KKT-MILP n=2 case A infeasible, B cases incomplete; w2 prior uncut/cut MILP gaps 31%/17.4%; K1 n=3 SCS incomplete (no bound); n=3 p* DNN gap 3.705%, Lasserre-2 3.239%; spectral PSD impossible s=.6 (λ_min=−.0811626<0); no n=3/n=4 global cert | **partial: rigorous K1 n=2 lower bound only** |
| E13 | Certified-global outside-window counterexamples | n=2 S13=9K1+K4 crystal certified global Stage 30 at s=.70,.75,.80,.85,.90,.95: exact m=1/(9+4/(1+s)^2), ratios TRMI .0614716/.0616311/.0616055/.0614259/.0611186/.0607058; s=1 crystals | both outside stated window; refute any enlargement containing s>=.70. w3 correction: its n2_crystal_s.70/.80/.90 rows use max-code m=.1, not true crystals; verdict unchanged via true crystals | **exact + cited certified global** |
| E14 | Conditional implication (unchanged, conditional only) | TRMI(1/8) => Lambda floor via F_s(Lambda); conditional `Theta<=3.3093664483`; beta=1/7 =>3.3078383416 | unproved; non-crystallinity separate; NOT corridor movement | **conditional** |

## 2. Phase-2 verdict

- **No all-n proof of TRMI(1/8)**; **no certified-global counterexample inside
  `[u1,3/5]` at n=3/4**. Only certified-global TRMI failures are outside the
  window: n=2 crystals s>=.70 (ratios .0607-.0616) and s=1 crystals.
- **New all-n tools:** kernel trace/spectral identities, Schur–Horn entropy
  inequalities, spectral sufficient S8 (global-only; fails S62), Rényi sufficient
  RENYI(3/2) (survives S62/S65; unproved).
- **Obstructions:** K reducible/zero spectral gap on candidates; no MTP2 order
  (0/5040) so FKG/HGR/Griffiths lattice tools unavailable; Rényi-2, stronger-H,
  water-filling, cap+collision all fail at S62 or p*; non-crystallinity route
  closed; product induction fails.
- **Global certification:** exact DNN floor vartheta^{-n}; K1 n=2 lower bound plus
  rational LDL^T certificate strictly below candidate (gap 0.527%); K1 n=3 SCS
  incomplete; KKT-MILP incomplete; p*, n=2 s<1, n=4 global OPEN.
- **Remaining obligations (BLOCKER.md):** prove M-TRMI* (or RENYI(3/2), or S8
  with global minimality), prove non-crystallinity on `(u1,3/5]`, and/or certify
  global minimizers at n=2 s<1 or n=3 p*. Conditional Theta value 3.3093664483 is
  conditional only; corridor unchanged. EOH remains out of scope.
