# CALIBRATION — Pod E exact small checks (C5, G27, C7 n<=3), numerical laboratory data

All numbers below are from pinned runs
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Sources are the member dirs listed in `ROSTER.json`; exact (rational/algebraic)
computations are marked **[exact]**, certified numerical/SDP values **[num]**,
recorded constants **[record]**, and finite-level laboratory data **[lab]**.
No finite row is a `Theta(C7)` bound.

---

## 1. Ground constants

| Quantity | Value | Source / kind |
| :--- | :--- | :--- |
| `s7 = 2 cos(pi/7)` | `1.8019377358048383`, root of `s^3-s^2-2s+1=0` | **[exact]** lead, w1, w5 |
| `u1(C7) = 1/s7 = 1/(2cos(pi/7))` | `0.5549581320873712` (`= -x^2+x+2` with `x=s7`) | **[exact]** lead, w1 |
| `vartheta(C7)` | `7cos(pi/7)/(1+cos(pi/7)) = 7/(1+2u1) = 3.3176672073940954` (high precision `...095392733...`) | **[exact]** w5, lead |
| `1/vartheta(C7)` | `0.3014166091678203` | **[exact]** lead, w5 |
| `vartheta(C5)` | `sqrt(5) = 2.23606797749979 = 5cos(pi/5)/(1+cos(pi/5))` | **[exact]** w5, lead |
| `u1(C5)` | `1/(2cos(pi/5)) = 0.6180339887498948` | **[exact]** lead |
| W32.3 window | `(7/vartheta, sqrt(5)] = (2.109916264174742, 2.23606797749979]` | **[exact/num]** w5, lead |
| `vartheta(C7bar)` | `2.109916264174742 = 7/vartheta(C7)`; `vartheta(C7)vartheta(C7bar)=7` | **[num]** SDP w5; homomorphism identity |

---

## 2. C5 calibration

- `alpha(C5)=2`, `alpha(C5^2)=5` exact (diagonal code witness, B&B + MILP) — **[exact]** w5.
- `Theta(C5)=vartheta(C5)=sqrt(5)`, `C(C5,U)=lambda(C5,U)=log sqrt(5)`.
- Lead independent theta-body SDP (`members/c7-pod-e/scripts/lead_lambda_c5.py`,
  `outputs/lead_lambda_c5.json`): minimizing `-sum P_i log x_i` over the C5
  theta-body Gram representation gives
  `lambda(C5,U)=0.8047189574` vs `log sqrt5 = 0.8047189562` (err `<1e-9`; the
  minimizer `x=(0.447215,...)` ≈ `(1/sqrt5,...,1/sqrt5)`), and
  `lambda(C5,P*)=0.1417522505` vs record `0.141752247105` (err `3e-9`), with
  optimal theta-body point `x=(0.976641, 0.051697, 0.021758, 0.021758, 0.946703)`.
  PSD residuals `~1e-9`; CLARABEL. **[num]**.
- w5/w2 coupling and SDP checks reproduce `lambda(C5,p*) in [0.141752239, 0.141752253]`,
  `theta_w = 367.5885577389` (record), `exp(lambda+sum p log q)=theta_w` to `1.1e-13`.
- **C5 even powers at `u1`:** `W_{u1}(C5) = (1/sqrt5) J + R`, `R>=0`, so
  `m_n(u1)=5^{-n/2}`; for even `n`, uniform code minimizers have
  `Delta_n(s)=Lambda_n(s)=0` for all `s in [u1,1]`. EOH reads `0>=0`; TRMI must not
  be applied to C5 at `s=1`-type crystals (it would be false there). This is the
  **degenerate C5 branch** warning; C5 gives no strict gap, consistent with
  `Theta(C5)=vartheta(C5)`.
- w4 exact C5 calibration at n=1 (all 8 rational `s in (u1,1]`, all 32 supports):
  EOH holds; min `Delta/sqrt(Lambda) = 0.581492`; at `s=u1` uniform ratio `≈1.082`.
  w1: TRMI holds on C5 window data (n=1 exact; even powers 0=0).
- **Weighted pentagon `C5[q]`, `q=(359,19,8,8,348)`** (all [exact]/[num] in w5 and lead):
  `|q|=742`; `alpha_w=367` (max at `{0,2}`); diagonal code `{(i,2i mod 5)}` weight
  `sum_i q_i q_{2i} = 134753` **[exact]**; `alpha_w^3=49475407` **[record]**;
  `theta_w=367.5885577388696` (record `367.5885577389`, err `3e-11`, inside record
  rational bracket `[367.588537328, 367.589300180]`);
  `p*=(0.7009033385,0.0131837240,0.0102275579,0.0084503708,0.2672350087)` (matches
  record to `9.5e-9`); `lambda(C5,p*)=0.14175224707` with recorded p* (record
  `0.141752247105`, diff `3.4e-11`).
- Recorded `H_f(C5)=5/2 != sqrt5` (uniform-calibration failure of the killed
  type-refined fractional-Haemers candidate; w1/w2 note it is a calibration failure,
  not a proof of no strict gap at non-uniform `P`).
- **Correction (2026-12-21, Pod S w1 audit verified against primary Step-19
  synthesis):** a strict weighted-C5 gap `C(C5,P)<lambda(C5,P)` does NOT by itself
  imply `Theta(C7)<vartheta` as written. The letter inequality is
  `Theta(C7)^5 >= Theta_w(H6)`, and `Thm D2` is
  `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)`; both put `Theta_w(P*)` on the
  lower-bound side of `Theta(C7)^5`. Weighted-C5 is an open separate question and
  possibly a lower-bound-side object; no new reduction is established in this pod.
  The primary TRMI/EOH candidates are unaffected.

---

## 3. G27 positive control

Definition: 27-line collinearity graph = `SRG(27,10,1,5)` = complement of the Schläfli
graph; adjacency spectrum `10^1, 1^20, (-5)^6`.

| Item | Value | Source / kind |
| :--- | :--- | :--- |
| `alpha(G27)` | **6**, exactly 72 maximum independent sets | **[exact]** w5 (B&B + MILP; corrects brief typo "7") |
| `omega(G27)` | `3` | **[exact]** w5 |
| `vartheta(G27)` | **9** (rational primal `X=(I+J-A)/54` with eig `1/3^1,1/9^6,0^20`; dual `M=9I+(9/5)A-J >= 0`; SDP `9.000000000009`) | **[exact]** w5 |
| Haemers rank (`rank(I-A)`) | **7** (eigs `-9^1,0^20,6^6`) ⇒ `Theta(G27) <= 7` | **[exact]** w5 / calibration_suite |
| Bracket | `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)` | **[exact]** w5 |

Any new spectral point / corner must satisfy `f(G27)<=7`; the Lovász theta point
gives `9` and the collective-handle object collapses to it (`f_coll(G27)=9`), so both
fail this control as expected. Mixed-LM at G27 (w3): `Psi_{1,0}=9`, `Psi_{1,1}=6`,
`Psi_{2,0}=81` exact; feasible `Psi_{2,1}>=54=9*6`, `Psi_{2,2}>=36=6^2`; consistent
with `Theta(G27)<=7`.

---

## 4. C7 small-level exact calibration

### 4.1 n = 1

- `m_1(u1)=1/vartheta=0.3014166091678203`; `W_{u1}` eigenvalues
  `{2.109916, 1.692021(x2), 0.753020(x2), 0(x2)}`; uniform `p` gives
  `p^T W_{u1} p = 0.3014166091678203` **[exact]** w5/lead.
- Exact phase diagram (w1, w4; verified by exhaustive rational KKT over all `2^7`
  supports at rational `s`, and algebraically; branch meets at
  `s1* = (sqrt5-1)/2 = 0.61803398875`):
  ```
  m_1(s) = (1+s-s^2)/(5-s-s^2) = (s^2-s-1)/(s^2+s-5)   on [u1, s1*]   (support {0,1,2,3,5}, K1⊔P4, 5 states)
  m_1(s) = (1+s)/(2(2+s)) = (1+s)/(4+2s)              on [s1*, 1]    (support {0,1,3,5}, K2⊔2K1, 4 states)
  ```
  At `s1*`: `m = s1*/2 = 1/(1+sqrt5) = 0.3090169944`. At `s=u1`:
  `m_A(u1) = (5+2x-2x^2)/7 = 1/vartheta` in `Q(x)`, `x=2cos(pi/7)`.
  At `s=3/5`: `m_1(3/5)=31/101 = 0.3069306931`, support `{0,1,2,3,5}`,
  weights `(25,10,10,25,31)/101` (index 0..6) or rotations; 15 KKT supports.
- w1 listed higher-s lowest-m strict local KKT `n=3` candidates: `s=.56` support105
  `m=.027536244880`, `D=.25338771`; `s=.58` support90 `m=.028041300171`,
  `D=.18236326`; `s=.62` support57 `m=.028772690706`, `D=.12227959`; `s=.625` support57;
  `s=.70` support51; at `u1` `p1⊗p2 in Argmin` (`m=theta^{-3}`); at `s=1` uniform
  33-code `Delta=0`. **[lab]** (strict local, global not certified except u1/s=1).

### 4.2 n = 2

- `alpha_2=10` exactly, 980 maximum independent sets; witness e.g.
  `(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4),(6,6)` (w5,
  `members/c7-e-w5/outputs/calibration_report.json`) **[exact]**.
- `m_2(u1)=vartheta^{-2}=1/11.0069156990=0.090852...`; `W_{u1}^{otimes 2}-vartheta^{-2}J^{otimes 2}`
  min eig `-1.36e-15` **[num]** lead.
- Exact rational KKT / strict-local minimizers at `s=3/5` (w1, w4; support S20):
  `m_2(3/5)=143104/1534511 = 0.0932570702`; weights positive, exact residual 0,
  off-support slacks positive, exact tangent PD (`lambda_min(K_T)≈0.002496`,
  `lambda_min(W_tangent)≈0.09626`). Global status: exact KKT+strict local; prior
  S30 K1 bracket `m_2(0.60) in [0.092765, 0.093257]`, not equality proved.
  Other rational values (w1):
  `s=14/25: 13190812676266797/144694809804295625 = 0.0911629981`;
  `s=29/50: 60526034141811/655999347571844`;
  `s=5/8: 3431/36376`; `s=13/20: 123899/1300872`; `s=7/10: 289/3001`;
  `s=4/5: 81/829`; `s=9/10: 361/3649`; `s=1: 1/10` (exact max-code).
- n=2 exact stats at `s=3/5` (w4):
  `H=2.7354657601`, `Delta=0.1815351781`, `E[a]=0.2998087542`,
  `Var_q(a)=0.3161472329`, `Lambda=0.1499043771`, `Vh=0.0936715720`,
  `Vr=0.2265247568`, `C1=0.2606271414`, `Theta_n=-0.1288040889`,
  `Gamma=0.0448112380`, `q_x=0.7533031297`, `eta=0.2466968703`,
  `I_q=2.2192454100`, `H(Y|X)=0.5162203501`.

### 4.3 n = 3 at `s = 3/5` — saved exact `p*`

- `p*`: support 87 (list in `members/c7-e-w1/outputs/n3_minimizers.json` /
  `members/c7-e-w4/outputs/n3_pstar_exact.json` and prior `m3-global-certificate/checks/lock_target.py`),
  `m*=2218112/77998197 = 0.028437990688425785`, exact on-support residual 0,
  exact min off-support slack `1833619/1949954925 = 0.000940339172199...`,
  exact rational `C1=898666619600243979412743700309941/2269831773603414973980768808730624
  = 0.3959177195645597`. Global optimality of `p*` remains OPEN
  (level-2 Lasserre lower bound `.02751686`; DNN `.02738429`).
- Exact/numeric stats (w4, w1):
  `H=4.0483999361`, `H_per_n=1.3494666454`, `Delta=0.1627902029`,
  `E[a]=0.3888611069`, `Var_q(a)=0.4467794713`, `Lambda=0.1296203690`,
  `Vh=0.1671534248`, `Vr=0.3272502369`, `C1=0.3959177196`,
  `Theta_n=0.2763884852`, `Gamma=0.0597646172`, `q_x=0.7056065226`,
  `eta=0.2943934774`, `Hq=4.7354107623`, `I_q=3.3613891099`,
  `H(Y|X)=0.6870108262`, `H(a)=0.8133053946`, `H(a|X)=0.5792422053`,
  `a-dist [0,1,2,3]=[0.705607,0.210024,0.074272,0.010098]`.
- Other-s n=3 strict local KKT candidates (w1, **[lab]**): see §4.1; at `s=.58`
  support90 `m=.028041300171` beats old product `.028098059594`.
- `n=4,5` prior data (record/diagnostic): `m_4(3/5)` best product `p2⊗p2` exact
  `m_2^2=0.0086968811`, `C1=0.521254283`; `m_5` best product `p*⊗p2`,
  `C1=0.656545`; no global certificate.

### 4.4 Master table at `s=3/5` (exact minimizer candidates; n=3 p*)

| n | `m_n` | `Delta` | `Lambda=E[a]/n` | `I_q` | `I_q/n` | `C1` | `Theta_n` | `q_x` |
| :-: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `31/101` | 0.3305308041 | 0.2299584797 | 1.0636646285 | 1.0636646285 | 0.21081758 | 0.16595055 | 0.77004152 |
| 2 | `143104/1534511` | 0.1815351781 | 0.1499043771 | 2.2192454100 | 1.1096227050 | 0.26062714 | 0.17100467 | 0.75330313 |
| 3 | `2218112/77998197` | 0.1627902029 | 0.1296203690 | 3.3613891099 | 1.1204630366 | 0.39591772 | 0.27638849 | 0.70560652 |

`Delta_n <= log 3` and `I_q/n >= log(vartheta u1) = 0.6103992818183785` (proved, w1).
Exact decomposition `Delta_n = (H-H_2)/n + log(1/q_x)/n` verified to `2.2e-16` (w1).

---

## 5. Candidate-inequality calibration (laboratory data)

### 5.1 TRMI(1/8): `Delta_n(s) >= (1/8) I_q/n` on `[u1,3/5]` (w1)

- Holds at all computed window minimizers n=1,2,3; min ratio
  `Delta/(I_q/n)=0.1452883295` at n=3, p*, s=3/5. Even `beta=1/7` holds on window
  data (min ratio `0.145 > 1/7=0.142857`).
- **Exact n=1 Branch-A interval certificate** on `[277479/500000, 3/5]` (100 rational
  interval cells, 0 uncertified; rigorous atanh-series log bounds):
  `G=Delta-beta I_q` lower bound `0.1945288033` (beta=1/8), `0.1755608248` (beta=1/7).
  Caveat: continuum-global Branch A vs other KKT branches checked at 9 rational s,
  not symbolic Sturm over the continuum.
- Exact rational checks beta=1/8 at n=2: `s=14/25 G=.158546`, `29/50 .119222`,
  `3/5 .085665`, `5/8 .032351`, `13/20 .012067` hold; `s=7/10 -.146187`,
  `4/5 -.145925`, `9/10 -.147080` fail; n=3 p* at 3/5 `G=.06819697` holds.
- Fails outside window: at `s=1` all n exactly (`Delta_n(1)=0` uniform code,
  `I_q=log alpha_n>0`, `G=-beta log alpha_n<0` certified n=1,2,3); numerically n=2
  `s=.7,.8,.9,1`, n=3 `s=.62,.625,.7,1` fail. Unscaled `Delta>=beta I_q` impossible
  for all n (scaling proof above).
- Product minimizers: `nDelta` and `I_q` additive ⇒ TRMI preserved under products;
  not an all-n proof (products not global at n=3, s=3/5 and s=.58).
- Local KKT scan (s=3/5): n=2 99 local KKT, 0 TRMI(1/8) violations (min ratio
  .163601); n=3 60 local KKT, 0 violations (min .152614).

### 5.2 EOH(9/20,1/2): `Delta_n(s) >= (9/20) Lambda_n(s)^{1/2}` on `[14/25,3/5]` (w4)

- Holds at all tested C7 points: n=1 exact global minimizers at 12 rational
  `s in (u1,1]` (min `Delta/sqrt(Lambda)=0.48177` at s=31/50; at s=3/5 ratio
  `0.68927`); n=2 exact rational KKT at `s=1` (0=0 equality),
  `3/5` ratio `0.46887`, `14/25` `.50363`, and `57/100,23/40,29/50`; n=3 p* at
  `3/5` ratio `0.452159` (min among tested nonzero points); dense grids min
  `0.481214` (n=1, 3999 points), `0.468871` (n=2).
- C5: n=1 exact over all 32 supports at 8 rational s (min `0.581492`); even powers
  `Delta=Lambda=0` equality. Dense grids pass.
- **Fails outside the global-minimizer class**: delta-neighbour mixtures
  `(1-eps)delta_x+eps delta_y`, `y~x`: `Delta~eps log(1/eps)`, `Lambda~1.2eps`,
  `Delta/sqrt(Lambda)->0`; and the exact strict local KKT minima S62, S65 at
  n=3,s=3/5 have ratios `0.340542`, `0.358362` `<0.45` (w4
  `outputs/kkt_counterexample_eoh.json`). So any proof must use global minimality.
- Conditional on EOH: `x0(0.6)=0.004749439`, `x0(0.56)=0.004898177`, integral floor
  `0.000327677`, `Theta <= 3.3165802608`.
- Also recorded secondary ratios at s=3/5 (window/global conjectures, none proved;
  w1): `Delta/(Var_q(a)/n)=1.86659,1.14842,1.09309` for n=1,2,3 holds computed global
  minimizers but fails local KKT (min .821637 at n=2, .697168 at n=3) and n=2 global
  candidates s=.70,.80,.90 (`~.989`); `Delta/(Var_q(r)/n)` min `1.492346`;
  `Delta/(Var_p(h)/n)` min `2.921691`; `Delta/Lambda` min `1.154463`;
  `Delta/(eta/n)` min `1.402637`.

### 5.3 Structural lemmas (proved all-n, w4)

- atom cap `p_x <= m_n(s)`; `|supp p| >= 1/m_n(s) >= alpha_n`;
- cap-defect entropy `Delta_n(s;p) >= -delta m_n(s) log(delta)/n >= 0` where
  `1/m_n(s)=k+delta`, `delta in [0,1)` (sharp at exact codes);
- crystal equivalence `Lambda_n(s;p)=0` iff `p` uniform on a maximum independent
  set and `m_n(s)=1/alpha_n`;
- exact n=1 phase diagram (§4.1); `alpha(C7^2)=10` with 980 max codes.

---

## 6. Weighted-C5 / corner calibration and obstructions

- Known points (w5 exact/SDP; `members/c7-e-w5/outputs/corner_obstruction.json`):
  - `C_theta(G)=TH(bar G)` (Lovász corner): `f(C5)=sqrt5`, `f(C7)=vartheta=3.317667`,
    `f(G27)=9` (fails `<=7`); `C5` self-complementary.
  - `TH(G)` (standard theta body): `f(C5)=sqrt5`, `f(C7)=7/vartheta=2.109916<alpha=3`
    (not spectral), `f(G27)=3`.
  - `VP(G)=conv{1_I}`: `f(C5)=5/2`, `f(C7)=7/3=2.333333<3`, `f(G27)=9/2`.
  - `VP(bar G)` (fractional clique cover): `f(C5)=5/2`, `f(C7)=7/2=3.5`,
    `f(G27)=9`.
  - `QSTAB(C7)=FRAC(C7)`: uniform entropy `log 2`, `f(C7)=2<3`, `f(C5)=2<sqrt5`.
- **VP sandwich obstruction:** if `VP(C7) subset C(C7) subset TH(C7)`, then
  `m(C7) in [3/7, vartheta/7]=[0.428571,0.473952]` and
  `f(C7)=1/m in [7/vartheta, 7/3]=[2.109916,2.333333] < alpha(C7)=3 < sqrt10 <= Theta`.
  Also `VP(C7)` is not contained in `C_theta(C7)` (`max sum C_theta(C7)=2.109916<3`).
- **Parametric families refuted** (w5):
  - F1 `C_lambda=(1-lambda)C_theta+lambda TH`: `f(C5)=sqrt5` for all `lambda`;
    C7 window needs `lambda<=0.031535328` (or `<=0.085844` using only sqrt10);
    G27 `f=9/(1+2lambda)<=7` needs `lambda>=1/7=0.142857` (disjoint); at `lambda=1/7`
    `f(C7)=3.066877<Theta_lo=3.258841`; C3 fails for every `lambda>0` at `E2=K1⊔K1`;
    literal C4 fails for `lambda<0.845024`.
  - F2 mass cap `TH(G)∩{sum x<=beta}`: C7 window `beta in (2.109916,2.148003]` disjoint
    from G27 `beta>=27/7=3.857143`; TH fails C3.
  - F3 vertex cap on `C_theta`: `f(C7)>=vartheta` always; G27=9>7.
  - F4 blend `C_theta` with `QSTAB`: any `s>0` gives `f(C5)<sqrt5=Theta(C5)`.
- **Axiom diagnostics (w5 exact):** `VP` fails C2 upper at `C5^2`:
  `a=(1/2,...,1/2) in QSTAB(C5)=VP(C5)^*`, `I={(i,2i)}` independent of size 5,
  `<chi_I,a⊗a>=5/4>1`; `VP,TH,QSTAB` fail C3 at `E2=K1⊔K1` (cube `[0,1]^2` vs simplex,
  witness `(1,1)`); `FRAC` fails C1 at `K1` (unbounded). Literal C4 failure of
  `C_theta` at fold `C7->C5` recorded (complement-overline convention warning).
- **Collective-handle object (w2):** uniform C5 exact `Lambda_coll=log sqrt5`
  (Gram eigenvalues `sqrt5, (5-sqrt5)/2 (x2), 0 (x2)`, rank 3, handle `<u_i,c>^2=1/sqrt5`);
  weighted `lambda(C5,p*)` direct handle `0.141752252923`, coupling `0.141752239975`;
  `f_coll(C7)=vartheta=3.317667`, `f_coll(C7bar)=2.109916`, product 7; `f_coll(G27)=9`.
  Asymmetric symmetrization lemma SL tested n<=4 (11 types, up to 6 words, sign
  patterns via SOCP): `M_n/||m||` equality to `<1.2e-9`.

---

## 7. Mixed Lovász–Motzkin calibration

- `L_{u1}` exact eigenvalues `{2.109916, 1.692021(x2), 0.554958(x2), 0(x2)}`; PSD rank 5;
  `L_{u1}-(1/vartheta)J >= 0`; `Q=I+A` indefinite eigenvalues
  `{3,1.246980(x2),-0.445042(x2),-1.801938(x2)}` (w3, lead).
- **C5 exact all-`d` identity (w3):** `Psi_{d,k}(C5)=5^{d/2}` for all `d>=1`, `0<=k<d`;
  `k=d` gives `alpha(C5^{⊠d})=5^{d/2}` (d even), `2*5^{(d-1)/2}` (d odd).
  Explicit product-distribution witnesses; new checks `(5,2),(5,3),(6,2),(6,3),(6,5)`
  energy errors `<=1.1e-16`, exact factor energies in `Q(sqrt5)`.
- G27 endpoints: `Psi_{1,0}=9`, `Psi_{1,1}=6`, `Psi_{2,0}=81` exact; feasible
  `Psi_{2,1}>=54`, `Psi_{2,2}>=36`.
- **Beta=1 laboratory proxies (lower bounds on `Psi`) d<=6** (w3 README/02 JSON):
  `(2,1) in [10.317667207, 10.434195979]` (upper from U21-2b; witness only reaches
  beta=inf branch), `(3,1)=34.724870886`, `(3,2)=33.317667207`,
  `(4,2)=111.708450767`, `(4,3)=109.483017844`, `(5,1)=385.388215146` (improved via
  tensor `(4,1)⊗(1,0)`), `(5,2)=372.949180230`, `(5,3)=370.101339386`,
  `(5,4)=368.207750943`, `(6,1)=1278.589857`, `(6,2)=1237.321265275`,
  `(6,3)=1227.873077094`, `(6,4)=1221.590780813`, `(6,5)=367*vartheta=1217.583865114`;
  `(6,6)=alpha_6>=1109` record only.
- `d=5` log slopes (proxies) `-0.04206,-0.03281,-0.00767,-0.00513,-0.00329`
  increasing; `d=6` endpoint slope `-0.09341` (only proxy kink). Rigorous `d=2`
  convexity from U21-2b: `10.4341959791 < sqrt(10)*vartheta = 10.4913848938`.
  Rigorous d=6 prediction from (L): `alpha_6 >= 1217.583865^2/1333.511977 = 1111.73`
  (`>=1112`) or with K2 upper `1217.583865^2/1323 = 1120.57` (`>=1121`); proxy
  threshold `~1213.59` (+9.4%).
- DNN identity `<X_Lov^{otimes d}, M_{d,k}>=1`: CLARABEL numeric `1 ± 1e-13` (w3 script 05).
- `Theta_mix` endpoints: `Theta_mix(0)=vartheta`, `Theta_mix(1)=Theta(C7)`; chord
  lower `(1-theta)log vartheta+theta log Theta`; K2-cover upper
  `(1-theta)log(7/2)+theta log Theta`.
