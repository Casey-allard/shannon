# POD E REPORT — Phase 6 (goal round 5): TRMI refuted at s=u1; KKT class refuted; interior global question open

**Program:** Shannon C7 first-principles program · **Phase:** 6 (goal round 5)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-78`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope; no finite-only Theta claim.

## Headline — two exact refutations

### A. Global-minimizer TRMI(1/8) is REFUTED on the closed window `[u1,3/5]`

Exact rational/algebraic certified-global counterexample at **n=3, s=u1**
(independently verified by lead, w2, w3, w5; exact `Q(u1)` + rigorous intervals):

- `H = { x in F7^3 : x0 + 2 x1 + 3 x2 = 0 mod 7 }`, `|H| = 49`;
  `p_x = 1/49` on `H`, `0` else; `m = theta^{-3}`, `theta=7/(1+2u1)`.
- **Global minimizer:** Fourier support of `p` is `{0} union span((1,2,3))`;
  every nonzero frequency in that line has a coordinate in `{3,4}` (zero modes
  of `W_{u1}`), so `p in ker R_3 cap Delta = Argmin_3(u1)` by the phase-5
  theorem. Exact field check: `W_{u1}^{otimes 3}p = theta^{-3}1` for all 343
  states; `p>=0`, `sum p=1`, support 49.
- **Exact stats:** `H=ln49=3.8918202981`; `Delta=.0980115451234841`;
  `Lambda=.2547493210370668`; `I_q=3.1477486157344563`;
  **TRMI ratio `n Delta/I_q = Delta/(I_q/n) = .0934110919470125 < 1/8=.125`**
  (margin `-.0315889`; w5 rigorous interval `[.09341085963,.09341112149]`,
  `G=nDelta-Iq/8 in [-.09943470394,-.09943383186]<0`).
- **RENYI(3/2) also fails:** `D_{3/2}=3.2740858587`, `8nDelta=2.3522770830`,
  ratio `.7184530841<1`; RENYI-LP, S8/alpha=2, stronger `H>=(9/8)(-lnm)`, and
  u1-face floors `Delta>=(1/8)ln theta=.1499077359`, `H>=(9/8)n ln theta`,
  `q_x<=theta^{-n/8}` all fail there (`Delta=.09801`, `H=ln49<4.04751`,
  `q_x=.745251>.637805`).
- Eight stable frequency lines give the same ratio; w2 rational face search:
  8/14 sampled rational n=3 face points violate; w5 independent exact interval
  certificate; w1 exact `Q(u1)` verification.

**Consequence:** TRMI(1/8), RENYI(3/2), RENYI-LP and u1-face floors are FALSE on
the closed window `[u1,3/5]`. Prior phase-2..5 status "no certified-global
in-window counterexample" is overturned; conditional `Theta<=3.3093664483` and
phase-4 conditional numbers cannot be asserted on the closed window. Any rescue
must exclude `s=u1` or weaken beta (at u1 uniform beta cap `<=.0934110919`).

### B. All-KKT/SOSC strengthening is REFUTED for `s>u1` too

The same hyperplane `p_H=1/49` on `H` is an exact **boundary KKT point with
strict SOSC for all `s in [u1,.6]`** (w1/w3, lead-verified at s=.6):

- Counts fixed: a=0:1, a=3:2 ⇒ on-support `Wp = m_H(s)=(1+2s^3)/49`.
- At `s=3/5` exact rational: `m=179/6125`, `Wp=179/6125` on all 49 H states,
  off-support min `Wp=192/6125 > m` (slack `13/6125`), tangent min eig `.6108>0`
  (strict SOSC). TRMI ratio `.116944948<1/8`; RENYI `D=3.1805392`,
  `8nDelta=2.8725765`, ratio `.903173<1`; RENYI-LP fails.
- Along `s=.556,.56,.58,.6,.62,.65`: TRMI ratios
  `.093924,.095906,.098416,.116945,.128254,.146124`; RENYI ratios
  `.72245,.737922,.818171,.903173,.99279,1.13543`; slack positive throughout.
  So all-KKT/SOSC TRMI(1/8) fails on `(u1,~.614]` and RENYI/LP through `~.626`.
- `p_H` is **NOT global** for `s>u1` (`m_H(.6)=.02922449 > p* m=.02843799`).
- **KKT-universal constant:** `<= .11694495` at `s=.6`; if uniform over the
  whole `(u1,3/5]`, the limit `s→u1+` gives `<= .0934110919` (at u1 p_H is
  global/KKT ratio `.0934110919`). The old S62 cap `.1272978422` applies only to
  the previously enumerated local/global-candidate KKT subclass.

## What remains open / other phase-6 results

- **Remaining open target:** TRMI(1/8)/RENYI(3/2) for **global minimizers only**
  on the interior/right interval `(u1,3/5]` (or `s>=s1>u1`), or weakened beta at
  u1. All known global candidates pass (p* s=.6 TRMI `.14528833`, RENYI
  `1.15320286`, LP margin `.51585673`; s=.56-.60 global-candidate ratios
  `.234327,.192130,.164061,.154905,.145288`). No global-minimizer counterexample
  for `s>u1` found; a proof must use global optimality beyond KKT+SOSC.
- **KKT searches other than p_H:** n=1 exhaustive all 127 supports ×11 rational
  s∈[u1,.6]: 15 exact KKT each, 0 violations (min `.29152725` at s=3/5 saddle);
  n=2 40/40/40/39/39 exact rational KKT, 0 violations, min `.16360081`; n=3
  7/11/12 exact rational KKT, 0 violations, min `.15331925`; p* `.14528833`;
  S62 `.1272978422` (S65 `.13718986`) tightest among these enumerated points;
  S62/S65 KKT only near `.6`; anneal/support-swap/random-support searches found
  no other low-ratio KKT (they missed p_H).
- **Independent-set Δ=0 KKT barrier (w4, proved):** uniform on independent S,
  `|S|=k`: `Δ=0`, `I_q=ln k>0`; coverage requires `k(1+2s)^n>=7^n`. Window:
  n=1 `k>=3.182>α1=3`; n=2 `k>=10.124>α2=10`; n=3 s=.6 `k>=32.213` ⇒ only
  k=33, all 1016 Aut(C7^3)-orbits of 33-codes fail coverage; n=4 `k>=102.495`
  ⇒ only k∈{107,108}, unresolved. No independent-set KKT in window n<=3.
- **u1 face structure:** `ker R_n=span(uniform)+tensors with ≥1 zero-mode factor`
  (Fourier support {0} or some coordinate ±3); affine dim `7^n−5^n` (2,24,218),
  kernel dim `7^n−5^n+1` (3,25,219); every face point is global at u1; known
  passing points p1 `.309380`, p2 `.206456`, p1⊗p2 `.240263`, uniform `.839410`;
  hyperplane vertices n>=3 fail `.0934110919`; full-face floors false.
- **Global certification unchanged:** K1 n=2 exact rational lower
  `.092765173` (gap `.000491897`, .52746%); K1 n=3/KKT-MILP incomplete; p*,
  n=2 s<1, n=4 global OPEN; outside-window n=2 crystals s=.70-.95 fail
  TRMI `.0607-.0616`/RENYI `.486-.492`; s=1 crystals fail.
- **w5 phase-6 PTC harness:** PASS 10/10 checks; independently exact-verified the
  u1 global counterexample over `Q(u1)` with rigorous rational intervals;
  verified Fourier/zero-mode characterization, independent-pair failure example,
  face dimensions, phase-5/K1 consistency; recorded KKT deformation correction.

## Affected prior claims (retractions)

1. Phase-2..5 "no certified-global counterexample inside `[u1,3/5]` at n=3/4"
   — overturned by hyperplane global counterexample at n=3,s=u1.
2. TRMI(1/8), RENYI(3/2), RENYI-LP, S8, face entropy/collision floors on closed
   `[u1,3/5]` — refuted at u1; conditional Theta numbers over closed window not
   assertable.
3. All-KKT/SOSC TRMI/RENYI/LP strengthening for s>u1 — refuted by p_H at s=.6
   (and on (u1,~.614]).
4. Phase-5/phase-6 preliminary "no u1-face violation" / "no s>u1 KKT
   counterexample" statements — corrected; searches missed subgroup hyperplane
   p_H. w1/w2/w3/w4/w5 READMEs updated accordingly.

## Missing lemma / next tests

**Interior global-minimizer question (only surviving target):** prove
TRMI(1/8)/RENYI(3/2) for all global minimizers on `(u1,3/5]` (non-crystallinity
plus global optimality), or find an exact rational/certified global counterexample
there. Stationary class `s∈(u1,1]` proved; all-KKT/SOSC class refuted; u1 closed
endpoint refuted. Least falsifiers: certified-global minimizer in `(u1,3/5]`
with `8nDelta<I_q` (or `<D_{3/2}`); conditional Theta bound needs a proof there
(not current). Corridor unchanged; EOH out of scope.
