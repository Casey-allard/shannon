# BLOCKER (Phase 6) — TRMI(1/8) REFUTED on closed `[u1,3/5]`; open target is `(u1,3/5]`

**Task:** `task-78` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope. Natural logs.

## 1. RESULT THAT SUPERSEDES PRIOR BLOCKER: exact global counterexample at `s=u1`

**TRMI(1/8) is FALSE as stated on the closed window `[u1,3/5]`.** Exact
rational/algebraic certified-global counterexample at `n=3, s=u1`:

- `H = { x in F7^3 : x0 + 2 x1 + 3 x2 = 0 mod 7 }`, `|H| = 49`;
  `p_x = 1/49` for `x in H`, `0` otherwise; `m = theta^{-3}`.
- `p in ker R_3 cap Delta = Argmin_3(u1)` because its Fourier transform is
  supported on `{0} union span((1,2,3))`, and every nonzero frequency in this
  line has a coordinate in `{3,4}` (zero modes of `W_{u1}`). Hence `p` is a
  **global minimizer** at `s=u1` (`W_{u1}^{otimes 3}p = theta^{-3}1` verified
  exactly in `Q(u1)` for all 343 states; `p>=0`, `sum p=1`). This is a
  certified-global point, not a local KKT candidate.
- Exact statistics: `H(p)=ln49=3.8918202981106266`;
  `Delta=(ln49-3ln theta)/3=0.0980115451234841`;
  `Lambda=E_q[a]/3=0.2547493210370668`;
  `I_q=3.1477486157344563`;
  **`n Delta/I_q = Delta/(I_q/n) = 0.0934110919470125 < 1/8=0.125`**
  (w5 rigorous interval `[0.09341085963,0.09341112149]`; `G=nDelta-I_q/8 in
  [-0.09943470394,-0.09943383186]<0`).
- **RENYI(3/2) also fails:** `D_{3/2}=3.2740858587`, `8nDelta=2.3522770830`,
  ratio `0.7184530841 < 1` (w5 interval `[0.71845109871,0.71845327721]`).
  RENYI-LP, S8/alpha=2, stronger `H>=(9/8)(-lnm)`, and the u1-face floors
  `Delta>=(1/8)ln theta=.1499077359`, `H>=(9/8)n ln theta`,
  `q_x<=theta^{-n/8}` all fail at this point (`Delta=.09801`, `H=ln49<4.04751`,
  `q_x=.745251>.637805`).
- Eight stable frequency lines give the same ratio `.093411091947`
  (w2). Rational face search: 8/14 sampled rational n=3 face points violate
  TRMI. Independent verification by lead, w2, w5.

**Immediate retractions:** phase-2..5 "no certified-global counterexample inside
`[u1,3/5]`" status is overturned; TRMI(1/8), RENYI(3/2), RENYI-LP and all u1-face
entropy/collision floors are refuted on the closed window; the conditional
`Theta<=3.3093664483` (and phase-4 conditional numbers) cannot be asserted on
the closed window; earlier phase-5/6 sampling claims "no u1-face violation" are
false (they missed the hyperplane subgroup vertices).

## 2. What survives

- **Stationary class `s in (u1,1]`:** solved/proved (phase 5): unique uniform
  stationary point, TRMI/RENYI(3/2)/RENYI-LP hold with huge margin. At `s=u1`
  all stationary points are global minimizers; some face points (p1,p2,p1⊗p2,
  uniform) pass, but hyperplane vertices at n>=3 fail.
- **Boundary KKT for `s>u1`: ALL-KKT/SOSC strengthening REFUTED by hyperplane
  `p_H` (w1/w3, lead-verified).** For `H={x0+2x1+3x2=0 mod7}`, uniform
  `p_H=1/49` is boundary KKT for all `s in [u1,.6]` with
  `m_H(s)=(1+2s^3)/49`. At `s=3/5` exact rational `m=179/6125`, `Wp=m` on all
  49 H states, off-support min `Wp=192/6125>m` (slack `13/6125`), strict SOSC
  (tangent min eig `.6108>0`), but TRMI ratio `.116944948<1/8`, RENYI(3/2)
  ratio `.903173<1`, RENYI-LP fails. Along `s=.556..,.6`: TRMI ratios
  `.093924,...,.116945`; RENYI `.72245,...,.903173`; hence all-KKT/SOSC
  TRMI(1/8) fails on `(u1,~.614]` and RENYI(3/2)/LP through `~.626`. **`p_H` is
  NOT global for `s>u1`** (`m_H(.6)=.02922449 > p*=.02843799`), so the remaining
  open class is **global minimizers only on `(u1,3/5]`**. Other KKT searches
  (which missed `p_H`):
  exhaustive n=1 all 127 supports ×11 rational `s in [u1,.6]`: 15 exact KKT
  each, 0 violations (min `.29152725` at s=3/5 saddle; at s=u1 9 second-order
  KKT min `.309380`). n=2 40/40/40/39/39 distinct exact rational KKT at
  s=.56/.57/.58/.59/.60, 0 violations, min `.19764613/.18488532/.17910182/
  .17210966/.16360081`; S20 s=.6 `.16360084` (RENYI `1.29770193`, LP
  `.66632711`). n=3 7/11/12 distinct exact rational KKT at s=.56/.58/.60,
  0 violations, min `.24356170/.17839816/.15331925`; p* s=.6 `.14528833`;
  **S62** `.1272978422` is the tightest among enumerated local/global-candidate
  KKT excluding the missed hyperplane p_H (margin +.00229784; RENYI
  `1.00438962`; LP `.01176522`), S65 `.13718986`; S62/S65 are KKT only near
  s=.6 (off-slack negative below, weights negative above). Anneal/support-swap
  around S62/S65/p* and random-support searches found no new low-ratio KKT;
  random n=2 supports: 20000 trials → only 1 KKT (support40 ratio .698015);
  best positive-stationary ratio ~0 fails coverage.
  **KKT-universal cap:** any KKT-universal TRMI constant on the closed window
  or on `(u1,3/5]` is `<=.0934110919` (limit as s→u1+ of p_H; at u1 p_H is
  global/KKT with ratio .0934110919); the old S62 cap `.1272978422` applies only
  to the previously enumerated subclass.
- **Independent-set barrier (w4, proved):** uniform on independent `S` has
  `Delta=0,I_q=ln k>0`; KKT coverage requires `k(1+2s)^n>=7^n`. On window:
  n=1 `k>=3.182>alpha_1`; n=2 `k>=10.124>alpha_2`; n=3 s=.6 `k>=32.213` ⇒ only
  k=33 possible and all 1016 Aut(C7^3)-orbits of 33-codes fail coverage; n=4
  `k>=102.495` ⇒ only `k in {107,108}` possible, unresolved. No independent-set
  KKT in window for n<=3.
- **Global certification unchanged:** K1 n=2 exact rational lower
  `.092765173` (gap `.000491897`, .52746%); K1 n=3/KKT-MILP incomplete; p*,
  n=2 s<1, n=4 global OPEN. Outside-window n=2 crystals s=.70-.95 still fail.

## 3. Remaining missing lemma / next tests

**Open target (narrowed range):** prove TRMI(1/8) (or RENYI(3/2)/RENYI-LP) for
all **global minimizers only** for `s in (u1,3/5]` (or `s>=s1>u1`), i.e.
**excluding the singular endpoint `s=u1`**; alternatively weaken the constant
at u1 (the counterexample caps any uniform beta at `s=u1` by `<=.0934110919`).
All-KKT/SOSC strengthening is refuted (hyperplane `p_H` is strict-SOSC boundary
KKT with TRMI `.116944948<1/8` at s=.6, non-global).

- **Global minimizers `s>u1`:** must use global minimality beyond KKT+SOSC
  (p_H is strict-SOSC KKT); prove via global optimality/copositivity or find an
  exact rational global counterexample; all known global candidates pass
  (`p*` .145288 etc.).
- **u1 face:** classify all face points; hyperplane/zero-mode vertices at n>=3
  refute full-face floors; any u1 statement must accommodate them.
- **Global:** RENYI(3/2)/RENYI-LP only viable on open interval; global
  optimality p*/n2 s<1/n4 open; conditional Theta bound needs a new proof on
  `(u1,3/5]` plus separate u1 treatment (NOT current).
- Least falsifiers for the narrowed target: a certified-global minimizer with
  `s in (u1,3/5]` (or at u1 if beta weakened) violating `8nDelta>=I_q` (or
  `<D_{3/2}`), with exact rationality/global certificate. Exact rational KKT
  counterexamples (like p_H) are already known and only refute the all-KKT
  strengthening.

## Bottom line

TRMI(1/8) is **refuted** on the closed window by an exact in-window global
minimizer at `n=3,s=u1`; RENYI(3/2)/RENYI-LP/face floors also fail there. The
remaining open problem is the open/right interval `(u1,3/5]` boundary KKT (and
global minimizer) class, plus global certification; no `Theta(C7)` bound;
corridor unchanged; EOH out of scope.
