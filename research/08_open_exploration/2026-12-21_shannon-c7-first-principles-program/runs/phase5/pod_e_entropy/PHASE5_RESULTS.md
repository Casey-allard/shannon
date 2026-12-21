# PHASE 5 RESULTS — Pod E: TRMI(1/8) on stationary/KKT classes (goal round 4)

**Program:** Shannon C7 first-principles program · **Phase:** 5 (goal round 4)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-72`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
EOH out of scope; no finite-only Theta claim. Exact/certified where marked else lab/numeric.

---

## 0. Bottom line

1. **New clue confirmed as motivation:** TRMI(1/8) is not universal over all
   probability vectors (random non-stationary p at n=1,2 violate it by large
   margins). Stationarity/KKT is essential.
2. **STATIONARY CLASS SOLVED (all n, s in (u1,1]):** `W_s^{otimes n} p = m 1`
   has a **unique** solution `p = uniform on V_n`, `m=(1+2s)^n/7^n`, because
   `W_s` is invertible for `s>u1` (eigenvalues `1+2s cos(2pi k/7)`; at k=3 this
   is `1-2s cos(pi/7)`, zero only at `s=u1`). On this stationary point
   **TRMI(1/8), RENYI(3/2), and RENYI-LP are all PROVED** for all `n`:
   `Delta_n=log(1+2s)`, `q=q_1^{otimes n}`, `I_q/n=I_1(s)<=log7`;
   `8 Delta_n >= 8 log(1+2u1)=5.973186 > log7 >= I_q/n` (TRMI ratio
   `Delta/(I_q/n)` min `.8394096` at u1, `.8971767` at s=.6, `1.2966069` at s=1;
   independent of n); RENYI(3/2) `D_{3/2}<=D_infty=log(7/(1+2s))<=log theta=1.199262
   <<8Delta` (ratio min `6.55574`); RENYI-LP `F_n<=1` ⇒ `B_LP<=L_n` and
   `8Delta>=L_n` iff `9log(1+2s)>=log7`, min at u1 `4.774>0`.
3. **s=u1 face:** at `s=u1`, `W=theta^{-1}J+R` (`R>=0, R1=0`) and
   `W^{otimes n}=theta^{-n}J^{otimes n}+R_n` (`R_n>=0, R_n1=0`). Stationary
   `p` satisfies `R_n p=(m-theta^{-n})1`; pairing with `1` forces `m=theta^{-n}`
   and `p in ker R_n cap Delta = Argmin_n(u1)` (linear kernel dim `7^n-5^n+1`=3,25,219; affine face dim `7^n-5^n`=2,24,218).
   Thus **all stationary points at u1 are global minimizers**, and TRMI at u1 is
   the u1-slice of the global-minimizer problem. Known/sampled face points pass
   with margin: n=1 exact min TRMI `.30937956`; n=2 sampled min `.206456`
   (w1/w3; w2 `.253162`); n=3 known p1⊗p2 `.240263`, sampled min `.288883`
   (w1) / `.284159` (w2); no face counterexample. Sufficient conditions on the
   face: `I_q/n<=log theta`, so TRMI follows from `Delta_n>=(1/8)log theta
   =.1499077359` (equiv `H(p)>=(9/8)n log theta=1.34917 n`), or from collision
   `q_x<=theta^{-n/8}` via `Delta>=log(1/q_x)/n`. All-n face entropy/collision
   floor OPEN (known numerical u1 min entropy ~.224 > .1499).
4. **KKT CLASS (boundary KKT) NOT REFUTED and NOT PROVED.** No exact rational
   KKT falsifier found at n=1,2,3 in the window; full-support KKT = stationary
   (solved). Exhaustive/scan results:
   - **n=1:** exhaustive over all 127 supports at 11 rational s in [u1,.6]
     (w2; w3/w4 overlapping grids): 15 valid exact KKT points per s, **0
     violations**. Min TRMI ratio `.29152725` at s=3/5 (at a saddle; support
     `{0,1,2,3,4,5}`, m=83/270 exact), other s min `.30938-.31080`; min RENYI
     `2.31065`, LP margin >=`1.4229`. At s=1: 15 KKT, 14 TRMI violations
     (outside window).
   - **n=2:** w2 40 FISTA starts at s=.56,.57,.58,.59,.60 -> 40/40/40/39/39
     distinct exact rational KKT, 0 violations; min TRMI
     `.19764613/.18488532/.17910182/.17210966/.16360081`; at s=.6 S20 exact
     TRMI `.16360084`, RENYI `1.29770193`, LP margin `.66632711`. w1/w4 local
     scans (248 local KKT etc.) and support-swap search s=.56-.60 find no
     TRMI<1/8; best `.163601`; S65 start improved to `.13532328` (>1/8).
   - **n=3:** w2 12 starts at s=.56,.58,.60 -> 7/11/12 distinct exact rational
     KKT, 0 violations; min TRMI `.24356170/.17839816/.15331925` (lowest at .6,
     support70, m=.028722272); w3/w1 scans 70+ local KKT min `.148446`/`.1615`.
     Exact p* s=.6 TRMI `.14528833`, RENYI `1.15320286`, LP margin `.51585673`.
     **S62** remains the tightest exact rational KKT anywhere: TRMI
     `.1272978422` (G=+.00756399, margin +.00229784 over 1/8), RENYI(3/2)
     `1.00438962`, LP margin `.01176522`; S65 `.13718986`; TRMI(1/7) fails both
     (TRMI(1/8) holds). S62/S65 are KKT only at s=3/5: off-support slack becomes
     negative for s<.6 (S62: -.000548 at .59, -.001321 at .58, -.002050 at .57,
     -.002739 at .56), so they are not KKT at s<.6.
   - Random-support KKT search without SOSC filter: 8000 trials n=2,s=.6, 4000
     n=3,s=.6, 2500 n=3,s=.58 → 0 feasible KKT supports (negative sampling;
     feasible KKT supports are highly non-generic); 4000 multi-swap around S62
     → 0 new feasible local KKT.
   - Any KKT-universal TRMI constant is capped by S62 at `.1272978422`.
5. **Global certification unchanged from Phase 4:** exact rational K1 n=2
   certificate `m_K1>=92765173/1000000000=.092765173` (gap to candidate
   `.000491897`, 0.52746%); K1 n=3 and KKT-MILP incomplete; tightened KKT-MILP
   n=2, s=.60 (highspy 20s, K1 LB + stage-30 cuts): B1a TimeLimit incumbent
   candidate `.093257070168`, dual `.09276517`, gap 0.5275%; B2/B1b no
   incumbent (dual K1 floor); no improvement; case A H40 not ruled out (DNN
   `.101101859`, FISTA `.103866731`, threshold `.102848412`); p*, n=2 s<1, n=4
   global OPEN; no certified-global counterexample inside window (only n=2
   Stage-30 crystals s=.70-.95 fail TRMI `.0607-.0616` / RENYI `.486-.492`,
   and s=1 crystals).
6. **w5 PTC harness:** 11/11 PASS; independently verified stationary eigenvalue/
   invertibility facts (exact rational determinants at s=.56,.58,.60,.625,2/3,
   .7,.8,.9,1; det nonzero for s>u1; exact zero at u1 only), unique uniform
   stationary exact rational n=1,2,3 at 8 rational s with `Wp=m1` residual 0,
   exact all-n uniform TRMI/RENYI/RENYI-LP interval certificates (e.g. at s=.6
   TRMI ratio [0.8971766613,0.8971766638]; RENYI ratio ~7.04706; LP ratio
   ~7.04706; at s=.7 TRMI ratio ~1.01518), and consistency of stationary/face
   claims.

---

## 1. Stationary-class theorem (proved)

Let `lambda_k(s)=1+2s cos(2pi k/7)`, `k=0..6`. On `[u1,1]`, `lambda_0>0`,
`lambda_1=1+1.24698s>0`, `lambda_2=1-0.44504s>0`; `lambda_3=1-2s cos(pi/7)=
1-s/u1`, zero only at `s=u1` (negative for s>u1). Hence:

- `s in (u1,1]`: `W_s` invertible, `W_s^{otimes n}` invertible. Since
  `W_s 1=(1+2s)1`, `W_s^{-1}1=(1+2s)^{-1}1`, and
  `W_s^{otimes n}{}^{-1}1=(1+2s)^{-n}1`. Stationary
  `W^{otimes n}p=m1` gives `p=m(1+2s)^{-n}1`; `sum p=1` forces
  `m=(1+2s)^n/7^n`, `p=7^{-n}1` (unique).
- Uniform stationary formulas (all n):
  `Delta_n=log(1+2s)`, `Lambda_n=2s/(1+2s)`,
  `q=q_1^{otimes n}` with `q_1(x,y)=W_s(x,y)/(7(1+2s))` (diag `1/(7(1+2s))`,
  14 adjacent ordered entries `s/(7(1+2s))`),
  `I_q/n=log(7/(1+2s))+(2s/(1+2s))log s <= log7`.
  TRMI: `8Delta_n>=8log(1+2u1)=5.973186>log7>=I_q/n`;
  RENYI(3/2): `D_{3/2}<=D_infty=log(7/(1+2s))<=log theta=1.199262<8Delta_n`;
  RENYI-LP: `F_n<=1 => B_LP<=L_n` and `8Delta_n>=L_n` iff
  `9log(1+2s)>=log7`, min at u1 `4.774>0`.
- `s=u1`: `W_{u1}=theta^{-1}J+R` with `R>=0`, `R1=0`; tensor
  `W_{u1}^{otimes n}=theta^{-n}J^{otimes n}+R_n`, `R_n>=0`, `R_n1=0`.
  Stationary `p` ⇒ `R_n p=(m-theta^{-n})1`; `1^T` gives `m=theta^{-n}`, hence
  `p in ker R_n cap Delta=Argmin_n(u1)` (converse immediate). Dimension
  kernel dim `7^n-5^n+1`=3,25,219; affine face dim `7^n-5^n`=2,24,218 for n=1,2,3. Thus all stationary points at u1 are
  global minimizers; TRMI there is the u1 face of the global problem.

## 2. KKT class: status

Full-support KKT = stationary (solved). Boundary KKT: `(Wp)_x=m` on `supp p`,
`(Wp)_x>=m` off support. No exact rational falsifier found at n=1 (exhaustive
127 supports over 11 rational s), n=2 (exact rational KKT 40/40/40/39/39 across
s=.56-.60 plus support-swap/local scans), n=3 (7/11/12 exact rational KKT at
s=.56/.58/.60 plus local scans 70+); S62 exact ratio `.1272978422` is the
tightest anywhere, margin `+.00229784` over 1/8. Independent w1/w3 scans and w4
support-swap search agree; w2 exact rational KKT enumeration resets all
residuals to 0 and off-slacks positive. No KKT counterexample exists in the
enumerated/searched sets; all-KKT TRMI(1/8) remains open and not refuted.
KKT-universal TRMI constant cap: `<=.1272978422` (S62; TRMI(1/7) fails).

## 3. Missing lemma / next steps

- **Stationary class:** solved (TRMI, RENYI(3/2), RENYI-LP all proved for
  s∈(u1,1], all n; uniform formulas exact).
- **s=u1 face:** all stationary points are global minimizers. Need either the
  face entropy floor `Delta_n>= (1/8) log theta=.1499077359` (equiv
  `H(p)>=(9/8)n log theta`) or collision floor `q_x<=theta^{-n/8}` for all
  `p in ker R_n cap Delta`, all n; known/sampled points pass with min Δ≈.224;
  unproved all-n.
- **KKT class:** prove TRMI(1/8) (or RENYI(3/2)/RENYI-LP) for all boundary KKT
  points in window, or find an exact rational KKT falsifier at n>=2 (search
  space not exhausted; S62 tightest). Any KKT-universal constant <=.12729784.
- **Global class:** unchanged phase-4 sufficient RENYI(3/2)/RENYI-LP; global
  optimality of n=2 s<1, n=3 p*/continuation, n=4 open; certified-global
  failures only outside window.
- Conditional `Theta(C7)<=3.3093664483` remains conditional only; corridor
  unchanged; EOH out of scope.
