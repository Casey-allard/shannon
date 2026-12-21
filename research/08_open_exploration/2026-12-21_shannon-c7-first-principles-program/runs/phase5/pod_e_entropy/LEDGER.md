# LEDGER (Phase 5) — Pod E, task-72

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `exact`, `candidate`, `obstruction`, `refuted-subclass`,
`lab`, `open`. No finite/lab is a Theta bound. **EOH out of scope** (not revived).
New clue: random non-stationary p violate TRMI(1/8) by large margins ⇒ TRMI not
universal; stationarity/KKT is essential.

| ID | Item | Phase-5 positive results | Phase-5 negative results / obstructions | Status |
| :--- | :--- | :--- | :--- | :--- |
| S1 | **Stationary class theorem** `W_s^{otimes n}p=m1` | proved all n,s: eigenvalues `1+2s cos(2pi k/7)`; only zero on [u1,1] at s=u1 (k=3,4); W_s invertible s>u1 ⇒ unique stationary p=uniform `7^{-n}1`, `m=(1+2s)^n/7^n`; exact rational det nonzero at s=.56,.58,.6,.625,2/3,.7,.8,.9,1 (w5) | uniform s=1 is stationary non-minimizer (stationarity does not imply global) | **proved** |
| S2 | **Uniform stationary TRMI/RENYI(3/2)/RENYI-LP** | proved all n, s∈[u1,1]: `Δ_n=log(1+2s)`, `I_q/n=log(7/(1+2s))+(2s/(1+2s))log s<=log7`; `8Δ_n>=5.973186>log7>=I_q/n`; RENYI `D_{3/2}<=D_∞=log(7/(1+2s))<=logθ=1.199262<<8Δ`; RENYI-LP `F_n<=1`, `8Δ>=L_n` iff `9log(1+2s)>=log7`, min 4.774>0; ratios: TRMI .8394096(u1), .8971767(.6), 1.2966069(1); RENYI min 6.55574; LP ratio min ~6.5 (n=1/2), →~4.98 for large n at u1 (w1/w4) | none; huge margins | **proved** |
| S3 | **s=u1 face** | `W_{u1}=θ^{-1}J+R` (`R>=0,R1=0`), `R_n=W^{⊗n}−θ^{-n}J^{⊗n}>=0`, `R_n1=0`; stationary p⇒`R_np=(m−θ^{-n})1`; pairing with 1⇒m=θ^{-n}, p∈ker R_n∩Δ=Argmin_n(u1); affine face dim 7^n−5^n (2,24,218); linear kernel dim 7^n−5^n+1 (3,25,219); all stationary=global minimizers | face samples all pass: n1 exact min TRMI .30937956; n2 sampled min .206456 (w1/w3; w2 .253162); n3 p1⊗p2 .240263, sampled .288883/.284159; sufficient floor Δ≥(1/8)lnθ=.1499077359 (H≥(9/8)nlnθ=1.34917n) or q_x≤θ^{-n/8}; unproved all-n; known u1 min entropy ~.224 | **proved classification; face floor open** |
| S4 | **KKT class n=1** | exhaustive 127 supports at 11 rational s∈[u1,.6]: 15 valid exact KKT each, 0 violations; min TRMI .29152725 at s=3/5 (saddle support {0,1,2,3,4,5}, m=83/270); others .30938-.31080; min RENYI 2.31065; LP margin≥1.4229; exact rational residuals/slacks (w2,w3,w4,w1) | s=1: 15 KKT, 14 violations outside window; min at saddle ⇒ TRMI not local-min-only at n=1 | **exact exhaustive (n=1)** |
| S5 | **KKT class n=2** | 40/40/40/39/39 distinct exact rational KKT at s=.56/.57/.58/.59/.60, 0 violations; min TRMI .19764613/.18488532/.17910182/.17210966/.16360081; S20 s=.6 TRMI .16360084, RENYI 1.29770193, LP margin .66632711; local/support-swap scans find no TRMI<1/8; S65 start improved .13532328 (>1/8) | search not exhaustive over supports; S62 not KKT for s<.6 | **exact/scanned; open** |
| S6 | **KKT class n=3** | 7/11/12 distinct exact rational KKT at s=.56/.58/.60, 0 violations; min TRMI .24356170/.17839816/.15331925 (lowest s=.6 support70 m=.028722272); p* s=.6 .14528833 (RENYI 1.15320286, LP .51585673); scans 70+ local min .148446/.1615 | S62 exact KKT at s=.6 only: TRMI .1272978422 tightest anywhere (margin +.00229784; RENYI 1.00438962; LP margin .01176522); S65 .13718986; TRMI(1/7) fails both; off-support slack S62 negative for s<.6 (-.000548 at .59, -.001321 at .58, -.002050 at .57, -.002739 at .56); not refuted not proved; any KKT-universal constant ≤.1272978422 | **exact/scanned; open** |
| S7 | **KKT negative sampling** | — | random-support KKT search without SOSC filter: 8000 n2,s=.6, 4000 n3,s=.6, 2500 n3,s=.58 → 0 feasible KKT supports; 4000 multi-swap around S62 → 0 new local KKT | **lab evidence (supports non-generic)** |
| S8 | **Global certification** | unchanged: K1 n=2 exact rational `m>=92765173/10^9=.092765173` (gap .000491897, .52746%; replayed w2/w5); KKT-MILP tightened highspy 20s B1a TimeLimit incumbent candidate .093257070168 dual .09276517 gap .0052747, B2/B1b no incumbent dual K1 floor; case A H40 not ruled out (DNN .101101859, FISTA .103866731, threshold .102848412) | K1 n=3 incomplete; no global cert; p*/n2 s<1/n4 OPEN; no certified-global window counterexample; only outside-window n2 Stage-30 crystals s=.70-.95 TRMI .0607-.0616/RENYI .486-.492 and s=1 crystals | **partial/unchanged** |
| S9 | **Audit (w5)** | 11/11 PASS: exact rational determinants/invertibility; unique uniform stationary residual 0 n=1,2,3 at 8 rational s; exact interval TRMI/RENYI/LP certificates uniform; stationary/face consistency | — | **audit PASS** |
| S10 | **Other obstructions (carried)** | — | S62 blocks S8/alpha=2, H>=(9/8)(-lnm), waterfill, conditional-Rényi, cap+collision; α threshold 1.693414965; PSD W_{s^{3/2}} weak; spectral gap0/reducible; no MTP2 (0/5040); non-crystallinity product-vs-code closed; product induction fails; symmetry averaging invalid | **negative results** |

## Verdict

- **Stationary class solved:** TRMI(1/8), RENYI(3/2), RENYI-LP proved for all n and
  s∈(u1,1] at the unique uniform stationary point; at s=u1 stationary points =
  global minimizers (face), all sampled/known pass, face entropy floor open.
- **KKT class:** no exact rational counterexample found at n=1 (exhaustive), n=2,
  n=3 (extensive exact rational + scans); all-KKT TRMI(1/8) is not refuted and
  not proved; S62 exact ratio `.1272978422` remains tightest anywhere.
- **Global class:** unchanged; RENYI(3/2)/RENYI-LP sharp sufficient unproved
  sublemmas; global certification open; conditional Θ≤3.3093664483 conditional
  only; corridor unchanged; EOH out of scope.
