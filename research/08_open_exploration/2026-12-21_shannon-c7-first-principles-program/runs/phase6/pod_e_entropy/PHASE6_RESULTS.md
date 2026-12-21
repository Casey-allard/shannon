# PHASE 6 RESULTS — Pod E: boundary KKT TRMI and the s=u1 global counterexample

**Program:** Shannon C7 first-principles program · **Phase:** 6 (goal round 5)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-78`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope. Exact/certified where marked else lab/numeric.

---

## 0. HEADLINE — TRMI(1/8) is REFUTED on the closed window `[u1,3/5]`

**Exact rational/algebraic CERTIFIED-GLOBAL counterexample at `n=3`, `s=u1`**
(independently verified by lead, w2, and w5; exact field `Q(u1)` + rigorous
rational interval certificate):

- `H = { x=(x0,x1,x2) in F7^3 : x0 + 2 x1 + 3 x2 = 0 mod 7 }`, `|H| = 49`
  (base-7 support indices `[0,11,15,26,30,41,45,51,62,66,70,81,85,96,102,106,
  117,121,132,136,140,153,157,161,172,176,187,191,197,208,212,223,227,231,242,
  248,252,263,267,278,282,293,299,303,314,318,322,333,337]`).
- `p_x = 1/49` for `x in H`, `p_x=0` otherwise (exact rational probability).
- `m = theta^{-3}` (`theta=7/(1+2u1)=3.3176672073940954`).
- **Global-minimizer proof:** the Fourier transform of `p` is supported on
  `{0} union span(k)`, `k=(1,2,3)`; every nonzero frequency in this line has a
  coordinate in `{3,4}` (the zero-mode frequencies of `W_{u1}`), so
  `p in ker R_3` where `W_{u1}^{otimes 3}=theta^{-3}J^{otimes 3}+R_3`,
  `R_3>=0`, `R_3 1=0`. By the phase-5 theorem, `ker R_n cap Delta =
  Argmin_n(u1)` (all stationary points at u1 are global minimizers), hence
  `p in Argmin_3(u1)` with `p^T W_{u1}^{otimes 3} p = theta^{-3}`.
  Exact field arithmetic over `Q(u1)` (`u1^3=2u1^2+u1-1`) verifies
  `(W_{u1}^{otimes 3}p)_x = theta^{-3}` for every one of the 343 states; `p>=0`,
  `sum p=1`, support 49, off-support slacks zero (full stationary point).
- **Exact statistics** (`q` supported on H×H; independent lead numpy matches w2/w5):
  `H(p)=ln 49 = 3.8918202981106266`;
  `Delta = (ln49 - 3 ln theta)/3 = 0.0980115451234841`;
  `Lambda = E_q[a]/3 = 0.2547493210370668`;
  `I_q = 3 Lambda ln u1 + 3 ln theta = 3.1477486157344563`;
  **TRMI ratio `n Delta / I_q = Delta/(I_q/n) = 0.0934110919470125 < 1/8 =
  0.125`** (violation margin `-0.0315889`).
  w5 rigorous rational-interval certificate: `Delta in [0.09801133199,
  0.09801155960]`, `I_q in [3.14774808534,3.14774959918]`,
  `G = nDelta - I_q/8 in [-0.09943470394,-0.09943383186] < 0`,
  TRMI ratio in `[0.09341085963,0.09341112149]`.
- **RENYI(3/2) also fails at this global minimizer:** `D_{3/2} = 3.2740858587`
  (w5 interval `[3.27408546258,3.27408778678]`), `8 n Delta = 2.35227708296`,
  ratio `8nDelta/D_{3/2} = 0.7184530841 < 1`. RENYI-LP also fails
  (`B_LP >= D_{3/2} > 8nDelta`).
- **Face-floor sufficient conditions fail there:** `Delta = .09801 <
  (1/8) ln theta = .1499077359`; `H = ln49 < (9/8)*3 ln theta = 4.047509`;
  `q_x = 0.745251 > theta^{-3/8} = 0.637805`. S8 / alpha=2 and stronger
  `H>=(9/8)(-lnm)` fail there too.
- Eight stable scalar lines give the same ratio `.093411091947` (w2); w2's
  rational face search found 8 of 14 sampled rational `n=3` face points violate
  TRMI, all eight stable-line hyperplanes at the minimum. The earlier phase-5
  face sampling (min ratio `.206-.309`) **missed these subgroup vertices**.

**Consequences (must be carried to all ledgers):**

1. **TRMI(1/8) as stated for all global minimizers on `s in [u1,3/5]` is FALSE**
   (at the left endpoint `s=u1`, `n=3`). RENYI(3/2), RENYI-LP, S8 and the u1-face
   entropy/collision floors are also refuted on the closed window.
2. The conditional `Theta(C7) <= 3.3093664483` via TRMI(1/8) **cannot be asserted
   on the closed window**; phase-4 conditional numbers using RENYI(3/2)/RENYI-LP
   likewise fail as stated on `[u1,3/5]`.
3. **All-KKT/SOSC strengthening is ALSO REFUTED for `s>u1`:** the same
   hyperplane `p_H=1/49` on `H` is a boundary KKT point for all `s in [u1,.6]`
   with `m_H(s)=(1+2s^3)/49`; at `s=3/5` exact rational `m=179/6125`,
   `Wp=m` on all 49 H states, off-support min `Wp=192/6125>m` (slack `13/6125`),
   strict SOSC (tangent min eig `.6108>0`), but TRMI ratio `.116944948<1/8`,
   RENYI(3/2) ratio `.90317<1`, RENYI-LP fails. Along `s=.556,...,.6` TRMI ratios
   `.093924,.094912,.095906,.098416,.100961,.106154,.111483,.116945` (and
   `.128254` at .62, `.146124` at .65); RENYI ratios `.72245,...,.90317(.6),
   .99279(.62), 1.13543(.65)`. Thus all-KKT/SOSC TRMI(1/8) fails on `(u1,~.614]`
   and RENYI(3/2)/LP through `~.626`. The point is NOT global for `s>u1`
   (`m_H(.6)=.02922449 > p* m=.02843799`). **Remaining open target is
   global-minimizer TRMI/RENYI only on `(u1,3/5]`** (and not all KKT), or a
   weakened beta at u1 (closed-window uniform beta cap `<=.0934110919`; KKT-class
   constant cap `<=.0934110919` as s→u1+). (Full-support KKT = stationary uniform,
   proved TRMI for all `s in (u1,1]`; phase-5 stationary theorem stands.)
4. **Prior claims affected/overturned:** all phase-2..5 statements "no
   certified-global counterexample inside `[u1,3/5]`" (only outside-window
   crystals fail) are superseded by this in-window global counterexample at
   `n=3,s=u1`; phase-5 u1-face floor/sampling claims (`Delta>=.1499077359`,
   `H>=(9/8)n log theta`, `q_x<=theta^{-n/8}`, "no face violation") are FALSE;
   w1/w3/w4 preliminary phase-6 "no u1 face violation" reports were corrected in
   their READMEs (sampling missed the hyperplane vertex). w5/w2/lead exact
   recomputation agrees.

---

## 1. KKT class for `s>u1`: hyperplane p_H refutes all-KKT/SOSC; other KKT searches

- **Hyperplane deformation `p_H` is boundary KKT for all `s in [u1,.6]` (w1/w3,
  lead-verified at s=.6):** for `H` additive subgroup, uniform `p_H=1/49` has
  on-support `Wp=m_H(s)=(1+2s^3)/49` (counts a=0:1, a=3:2). At `s=3/5` exact
  rational `m=179/6125`, `Wp=179/6125` on all 49 H states, off-support min
  `Wp=192/6125` (slack `13/6125`), strict SOSC tangent min eig `.6108>0`;
  TRMI ratio `.116944948<1/8`, RENYI(3/2) `D=3.1805392`, `8nDelta=2.8725765`,
  ratio `.903173<1`, RENYI-LP fails. Along `s=.556,.56,.58,.6,.62,.65` TRMI
  ratios `.093924,.095906,.098416,.116945,.128254,.146124`; RENYI ratios
  `.72245,.737922,.818171,.903173,.99279,1.13543`. Hence **all-KKT/SOSC
  TRMI(1/8) is false on `(u1,~.614]` and RENYI(3/2)/RENYI-LP through `~.626`**.
  `p_H` is NOT global for `s>u1` (`m_H(.6)=.02922449 > p*=.02843799`).
  The remaining open class is **global minimizers only**.
- **n=1 exhaustive** (phase 5, reconfirmed): all 127 supports at 11 rational
  `s in [u1,.6]`: 15 exact KKT each, 0 TRMI violations; min ratio `.29152725`
  at `s=3/5` (a saddle, support `{0,1,2,3,4,5}`, `m=83/270` exact); at `s=u1`
  all 9 n=1 KKT second-order pass (min `.309380`). s=1: 15 KKT, 14 violations
  outside window.
- **n=2:** 40/40/40/39/39 distinct exact rational KKT at `s=.56/.57/.58/.59/.60`,
  0 violations; min TRMI `.19764613/.18488532/.17910182/.17210966/.16360081`;
  S20 `s=.6` `.16360084`, RENYI `1.29770193`, LP margin `.66632711`. Local scans
  and support-swap/anneal search find no TRMI<1/8 (best `.163601`); S65 start
  improved `.13532328`. Random supports at `s=.6`: 20000 trials sizes 4..40 →
  3256 positive support-stationary `W_SS p=m1` but only **1 KKT** (support40,
  m=.098182, min off-slack .001264, TRMI ratio .698015 passes); best positive
  stationary ratio ~0 (support7, min off-slack −.142857) fails coverage. So
  stationarity alone is far from TRMI; off-support coverage removes low-ratio
  points in samples (no analytic coverage→TRMI proof yet).
- **n=3:** 7/11/12 distinct exact rational KKT at `s=.56/.58/.60`, 0 violations;
  min TRMI `.24356170/.17839816/.15331925`; p* `s=.6` `.14528833` (RENYI
  `1.15320286`, LP `.51585673`); **S62** `.1272978422` is the tightest among
  enumerated local/global-candidate KKT excluding the missed hyperplane `p_H`
  (margin `.00229784`; RENYI `1.00438962`; LP `.01176522`), S65 `.13718986`;
  S62/S65 KKT only near `s=.6` (positive weights/slack at `.6`; at `.598/.595/
  .59` off-slack negative; weights negative at `.602/.605`). 4000 random
  support-stationary tries at `s=.6` → 163 positive stationary, 0 KKT; best
  stationary ratio `.049791` fails coverage. Support-swap/anneal around
  S62/S65/p* (5000 proposals each, 1-5 swaps) → 0 new feasible KKT; random
  small supports n=3 2500 trials size2-15 → 0 KKT; n=4 600 trials size2-10 → 0.
- **Independent-set (Δ=0) KKT barrier proved (w4):** for uniform `p` on an
  independent `S`, `|S|=k`, `W_SS=I`, `m=1/k`, `Delta=0`, `I_q=ln k>0`; KKT
  requires `cov(y)=sum_{x in S}W_s^n(y,x)>=1` for all `y notin S`. Summing gives
  `k(1+2s)^n>=7^n`. On `[u1,.6]`: n=1 needs `k>=3.182>alpha_1=3`; n=2
  `k>=10.124>alpha_2=10`; n=3 at s=.6 `k>=32.213` ⇒ only k=33 possible, and all
  1016 Aut(C7^3)-orbits of 33-codes fail coverage (best min coverage 0.6<1);
  n=4 needs `k>=102.495` ⇒ only `k in {107,108}` possible, unresolved. So no
  independent-set KKT in window for n<=3 (would otherwise be an exact TRMI
  counterexample).
- **KKT-universal constant cap:** `p_H` is KKT at `s=u1` with ratio
  `.0934110919` and at `s=3/5` with `.116944948`; as `s→u1+` the ratio tends to
  `.0934110919`, so any KKT-universal TRMI constant on the closed window or on
  `(u1,3/5]` is `<=.0934110919`. The earlier S62 cap `.1272978422` applies only
  to the previously enumerated local/global-candidate KKT subclass. All-KKT
  TRMI/RENYI on `(u1,3/5]` is REFUTED; only global minimizers remain open.

## 2. s=u1 face: corrected structure

- `ker R_n = span(1^{otimes n}) + {tensors with at least one zero-mode factor}`
  (Fourier frequencies in `{0}` or with some coordinate in `{3,4}`).
  `ker R_n cap Delta = Argmin_n(u1)`; every face point is a global minimizer at
  u1. Affine face dim `7^n-5^n` (2,24,218), kernel dim `7^n-5^n+1` (3,25,219).
- **Known passing points** (non-exhaustive): n=1 p1 min ratio `.30937956`;
  n=2 p2 `.206456`; n=3 p1⊗p2 `.240263`; uniform n=1 `.839410`; these pass with
  margins, but the hyperplane/line subgroup vertices at n=3 (and potentially
  higher n) fail TRMI/RENYI at ratio `.0934110919`. Any all-n face entropy floor
  `Delta>=(1/8)log theta=.1499077359` is FALSE (counterexample `Delta=.09801`);
  a proof at u1 would need to target only beta<=.09341109 or restrict to the
  non-hyperplane portion, likely not a uniform floor across the full face.

## 3. Global certification (unchanged; no new cert)

K1 n=2 exact rational lower `m_K1>=92765173/1000000000=.092765173` (gap
`.000491897`, .52746% to candidate `143104/1534511`); K1 n=3/KKT-MILP incomplete
(highspy 20s B1a incumbent `.093257070168` dual `.09276517` gap `.0052747`;
B2/B1b no incumbent dual K1 floor; case A H40 not ruled out: DNN `.101101859`,
FISTA `.103866731`, threshold `.102848412`); p*, n=2 s<1, n=4 global optimality
OPEN. DNN floor `vartheta^{-n}`. Outside-window certified-global n=2 crystals
s=.70-.95 still fail TRMI (`.0607-.0616`)/RENYI (`.486-.492`); s=1 crystals fail.
The new in-window counterexample is at u1 (global minimizer; requires no
optimization certificate because u1 stationary=global theorem).

## 4. Missing lemma / next tests (post-refutation)

- **Original M-TRMI* on `[u1,3/5]` is refuted** at n=3,s=u1; remove it.
- **Open target:** TRMI(1/8)/RENYI(3/2) for all **global minimizers only** on
  the **open/right interval `(u1,3/5]`** (possibly with `s>=s1>u1`), or a
  weakened `beta(u1)<=.09341109` statement. The `u1` endpoint is singular
  (`W_{u1}` rank 5) and admits the hyperplane global minimizers. All-KKT/SOSC
  strengthening is refuted (hyperplane `p_H` is non-global boundary KKT with
  TRMI `.116944948<1/8` at s=.6).
- **Global minimizers `s>u1`:** must use global optimality beyond KKT+SOSC
  (p_H is strict-SOSC KKT). Prove TRMI on `(u1,3/5]` via global minimality /
  copositivity / outside-support energy, or find an exact rational global
  counterexample; all known global candidates pass (`p*` .145288, etc.). No
  exact rational global or KKT counterexample beyond p_H at s>u1 found in
  enumerated supports; S62 `.1272978422` remains the tightest global-candidate
  local KKT, but is no longer the tightest KKT overall (p_H `.116945`).
- **u1 face:** classify all face points; any u1 statement must accommodate the
  hyperplane vertex family at n>=3; no uniform entropy floor over the full face.
- Conditional `Theta` bounds via TRMI/RENYI must not be quoted for the closed
  window; any future conditional bound requires a proof on `(u1,3/5]` plus a
  separate treatment of u1. Corridor unchanged; EOH out of scope.
