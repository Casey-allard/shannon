# BLOCKER (Phase 5) — TRMI(1/8): stationary class solved; KKT/global class open

**Task:** `task-72` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope (locally refuted). Natural logs.

## What is now PROVED (stationary class)

For every `n>=1` and every `s in (u1,1]`, the **only** stationary point of
`W_s^{otimes n} p = m 1` on `Delta(V_n)` is the uniform vector
`p=7^{-n}1`, with `m=(1+2s)^n/7^n`. Proof: `W_s` has eigenvalues
`1+2s cos(2pi k/7)`; on `[u1,1]` only `k=3,4` can vanish and only at
`s=u1` (`1-2s cos(pi/7)=1-s/u1`), so for `s>u1` `W_s` is invertible;
`W_s 1=(1+2s)1` gives `p=m(1+2s)^{-n}1`, and `sum p=1` yields the claim.

On this uniform stationary point (all `n`, all `s in [u1,1]`):
`Delta_n=log(1+2s)`, `I_q/n=log(7/(1+2s))+(2s/(1+2s))log s <= log7`.
Hence **TRMI(1/8)** holds: `8Delta_n >= 8log(1+2u1)=5.973186 > log7 >= I_q/n`
(ratio `Delta/(I_q/n)` min `.8394096` at u1, `.8971767` at s=.6, `1.2966069` at
s=1, independent of n). **RENYI(3/2)** holds: `D_{3/2} <= D_infty =
log(7/(1+2s)) <= log theta=1.199262 << 8Delta_n` (ratio min `6.55574`).
**RENYI-LP** holds: `F_n<=1 => B_LP<=L_n` and `8Delta_n>=L_n` iff
`9log(1+2s)>=log7`, min at u1 `4.774>0`.

At `s=u1`: `W_{u1}=theta^{-1}J+R` (`R>=0,R1=0`) and
`W_{u1}^{otimes n}=theta^{-n}J^{otimes n}+R_n` (`R_n>=0,R_n1=0`). Stationary
`p` implies `R_n p=(m-theta^{-n})1`; pairing with `1` forces `m=theta^{-n}` and
`p in ker R_n cap Delta = Argmin_n(u1)` (linear kernel dim `7^n-5^n+1`=3,25,219; affine face dim `7^n-5^n`=2,24,218).
So **all stationary points at u1 are global minimizers**; TRMI there is the
u1 face of the global-minimizer problem.

## Open missing lemma: KKT-class (or global) TRMI(1/8)

For every `n>=1`, every `s in [u1,3/5]`, every **KKT point**
`p in Delta` (`(Wp)_x=m` on `supp p`, `(Wp)_x>=m` off `supp p`):

```
(1) Delta_n(s;p) >= (1/8) I_q(X;Y)/n  <=> 8nDelta_n >= I_q
    <=> 8H(p)+9log m_n(s)-E_q[a]log s >= 0 <=> 7H(p)+H(Y|X)+8log m_n>=0;
(2) non-crystallinity on (u1,3/5] (s=1 crystals fail).
```

Global minimizers are KKT points, so this implies M-TRMI*. Stronger sufficient
unproved sublemmas: **RENYI(3/2)** `8nDelta>=D_{3/2}` and **RENYI-LP**
`8nDelta>=B_LP=L_n+2log F_n`, `F_n=q_x+eta[(1-theta)sqrt(s)+theta s^{n/2}]`,
`theta=(nLambda/eta-1)/(n-1)` (phase 4, proved `D_{3/2}<=B_LP`).

### Status of the KKT/global obligation and evidence

- **No exact rational KKT falsifier found at n=1,2,3 in the window.**
  - n=1: exhaustive all 127 supports at 11 rational s in [u1,.6]: 15 valid exact
    KKT per s, 0 violations; min TRMI `.29152725` at s=3/5 (a saddle,
    support {0,1,2,3,4,5}, m=83/270); min RENYI 2.31065; LP margin >=1.4229.
  - n=2: 40/40/40/39/39 distinct exact rational KKT at s=.56/.57/.58/.59/.60,
    0 violations; min TRMI `.19764613/.18488532/.17910182/.17210966/.16360081`;
    S20 s=.6 TRMI `.16360084`, RENYI `1.29770193`, LP margin `.66632711`.
  - n=3: 7/11/12 distinct exact rational KKT at s=.56/.58/.60, 0 violations;
    min TRMI `.24356170/.17839816/.15331925`; p* s=.6 `.14528833`; S62
    `.1272978422` is tightest anywhere (RENYI `1.00438962`, LP margin
    `.01176522`); S65 `.13718986`; TRMI(1/7) fails both.
  - S62/S65 are KKT only at s=3/5; for s<.6 off-support slack negative.
  - Random-support KKT search without SOSC filter: 8000 trials n=2,s=.6, 4000
    n=3,s=.6, 2500 n=3,s=.58 → 0 feasible KKT supports; 4000 multi-swap around
    S62 → 0 new feasible local KKT. Feasible KKT supports are highly non-generic.
  - Any KKT-universal TRMI constant is capped at `<=.1272978422` by S62.
- **s=u1 face:** all stationary points are global minimizers. All-n face
  entropy floor open: sufficient `Delta_n>=(1/8)log theta=.1499077359`
  (equiv `H(p)>=(9/8)n log theta=1.34917n`), or collision `q_x<=theta^{-n/8}`.
  Known/sampled face points pass with margin: n=1 exact min TRMI `.30937956`;
  n=2 sampled min `.206456`; n=3 known p1⊗p2 `.240263`, sampled `.288883` /
  `.284159`; known numerical u1 min entropy ~.224 > .1499.
- **Global class:** global certification unchanged from phase 4 (K1 n=2 exact
  rational `m_K1>=92765173/1000000000=.092765173`, gap `.000491897`, 0.52746%;
  K1 n=3 / KKT-MILP incomplete; p*, n=2 s<1, n=4 global OPEN). No
  certified-global counterexample inside `[u1,3/5]` at n=3/4; only outside-window
  n=2 Stage-30 crystals `s=.70-.95` (TRMI `.0607-.0616`, RENYI `.486-.492`) and
  s=1 crystals.
- **Other obstructions (phases 2-4):** S62 blocks S8/alpha=2, stronger
  `H>=(9/8)(-lnm)`, water-filling, conditional-Rényi, cap+collision; alpha
  threshold `1.693414965`; PSD `W_{s^{3/2}}` gives only weaker bounds; spectral
  gap 0/reducible; no MTP2 ordering (0/5040); non-crystallinity product-vs-code
  closed; product induction fails n=2/n=3; symmetry averaging raises energy.

## Least falsifiers / next tests

- **KKT falsifier:** exact rational KKT point at n>=2, s in [u1,3/5] with
  `8nDelta<I_q` (or `<D_{3/2}`, or `<B_LP`), verified by exact rational
  KKT/positivity/off-slack arithmetic. Search space not exhausted; S62 remains
  the binding near-tight point.
- **Face falsifier:** `p in ker R_n cap Delta` with `Delta_n<.1499077359` (or
  with `8nDelta<I_q`), all n; known numerical minimum at u1 ~.224.
- **Global falsifier:** certified-global minimizer inside window with
  `8nDelta<I_q`; or exact crystal global minimizer at s in (u1,3/5].
- A KKT-universal proof of TRMI(1/8) (or RENYI(3/2)/RENYI-LP) would be a major
  step: global minimizers are KKT, so it settles the all-n strict branch via the
  phase-4 conditional chain (conditional `Theta<=3.3093664483`). It remains open;
  stationarity alone does not suffice for global minimizers at s>u1 (global
  minimizers are boundary KKT, not the uniform stationary point).

## Bottom line

Stationary class `Wp=m1` fully solved: TRMI(1/8), RENYI(3/2), RENYI-LP proved for
all n, s in (u1,1]; at u1 all stationary points are global minimizers. KKT
class has no violation in exhaustive n=1 and extensive exact rational n=2/n=3
searches; no KKT-universal proof; global all-n proof/certification unchanged and
open. Corridor unchanged; no finite-only Theta claim; EOH out of scope.
