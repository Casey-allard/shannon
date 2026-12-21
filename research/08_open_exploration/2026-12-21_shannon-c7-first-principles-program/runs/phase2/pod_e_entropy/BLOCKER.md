# BLOCKER (Phase 2) — all-`n` TRMI(1/8) / missing lemma and falsifiers

**Task:** `task-60` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound is proved. EOH is out of scope (locally refuted at S62/S65);
not revived. This file replaces the phase-1 blocker for phase 2.

## The one missing all-`n` lemma: M-TRMI*

For every `n >= 1`, every `s in [u1, 3/5]`, and every **global minimizer**
`p in Argmin_n(s)` of `m_n(s) = min_{q in Delta(V_n)} q^T W_s^{otimes n} q`
(natural logs; `W_s=I+sA(C7)`, `a(x,y)=#{i:x_i~y_i}`,
`q(x,y)=p_x p_y W_s^{otimes n}(x,y)/m_n(s)`, `Delta_n=(H(p)+log m_n)/n`,
`I_q=2H(p)-H(q)=H(p)-H(Y|X)`):

```
(1)  Delta_n(s;p) >= (1/8) I_q(X;Y)/n
     equivalently 8 n Delta_n >= I_q, or 8 H(p) + 9 log m_n(s) - E_q[a] log s >= 0,
     or 7 H(p) + H(Y|X) + 8 log m_n(s) >= 0;
(2)  non-crystallinity on (u1,3/5]: no exact uniform-on-maximum-independent-set
     global minimizer there (at s=1 crystals have Delta=0, I_q=log alpha_n>0 so (1) fails).
```

Proved phase-1 conditional: with `I_q/n = Lambda_n log s + (1/n) log(1/m_n)` and
`I_q/n >= log(vartheta u1)=0.6103992818`, M-TRMI* gives the interval entropy floor
`Delta_n >= 0.0762999102` and **conditional** `Theta(C7) <= 3.3093664483`
(s-dependent Lambda-floor route; NOT proved).

### Cleanest sufficient all-`n` sublemmas (either implies M-TRMI*; both unproved)

- **RENYI(3/2)** (w1): `8 n Delta_n >= D_{3/2}`, where
  `D_alpha = 1/(alpha-1) log(p^T W_{s^alpha} p / m_n(s)^alpha) = D_alpha(q || p⊗p)`.
  Since `D_alpha >= D_1 = I_q`, RENYI(3/2) implies TRMI. It **survives exact local
  KKT S62/S65** (ratios `1.004390`, `1.081989` vs threshold 1; p* `1.153203`),
  holds all computed window rows, and fails outside-window crystals
  (`s=.70,.75`: `.490878,.492454`). At S62 the largest admissible alpha is
  `alpha*=1.693414985` (`alpha=7/4` fails, `.998808`).
- **S8 (spectral)** (w3): `n Delta_n >= (1/8) log(1+chi^2(q||p⊗p))`, where
  `chi^2 = sum_{j>=2} lambda_j^2 = Tr M^2 - 1 = p^T W_{s^2} p/m_n(s)^2 - 1`.
  Since `I_q <= log(1+chi^2)`, S8 implies TRMI; it tensorizes (`nDelta` additive,
  `1+chi^2` multiplicative). It holds computed window global candidates but
  **fails exact local KKT S62** (`nDelta/log(1+chi^2)=.124248 < 1/8`) and crystals.
  Thus S8 is strictly stronger than TRMI at S62 and cannot be a KKT/SOSC
  consequence; any proof of S8 needs global minimality or the exact I_q slack
  `I_q < log(1+chi^2)` at KKT points.

Additional sufficient/route tools that were **refuted or too weak**:
`H(p) >= (9/8)(-log m_n)` fails S62; conditional-entropy water-filling short at S62
by `.004189`; Rényi-conditional `.551878 < .616343`; Rényi-2/collision
`nDelta >= -log q_x` insufficient at p* (lower `.348665` vs TRMI RHS `.420172`,
deficit `.071508`); linear `Delta>=Lambda/n` far too weak; cap+collision
distributional bound fails p*/S62/S65/crystal. Clean reformulation:
`G:=H(p)-H_2(p) >= 0`, `nDelta = -log q_x + G`, TRMI `<=> G >= I_q/8 + log q_x`
(p*: G=.139673 vs required .071476; S62: .063919 vs .056355; crystal s=.70:
.050250 vs .196437 FAIL) — any all-n proof must lower-bound the Shannon–Rényi2 gap.

### Structural obstructions any proof must confront

- **Within-support/KKT:** global min `<=>` KKT + copositivity of
  `W_s^{otimes n}-m_n J` on `R_+^{7^n}`; within-support global `<=>` `K_T>=0`
  (local SOSC). Symmetry averaging invalid (`W_s` indefinite for s>u1; D7 wr S2
  averaging of p2(.6) raises energy 1.0592x). Positive reweightings/conditioning
  only give `K_T>=0`. All 2-point copositivity cuts automatic for `m<=1/2`.
  Genuine global content is outside-support copositivity.
- **Spectral gap/LSI:** K is reducible on every computed non-crystal candidate
  (eigenvalue 1 mult 2,3,2,3,6,10 for n=1,n=2,p*,S62,S65,crystal); standard
  spectral gap 0; within-class gaps shrink with n
  (`0.075775 -> 0.011440 -> 0.001669 -> 0.000149`), so no n-uniform
  Poincaré/log-Sobolev/SDPI constant.
- **HGR/FKG/Griffiths:** no total order on 7 vertices makes `W_s` log-supermodular/
  MTP2 (0/5040 orderings); product-lattice FKG/HGR machinery is unavailable
  (C7 odd-cycle frustration). KKT+SOSC gives only quadratic association
  `E_q[g(X)g(Y)] >= (E_p g)^2`; no non-quadratic HGR bound found.
- **Crystals:** s=1 uniform max-codes are global and violate TRMI; no crystal
  global minimizer is known or excluded on `(u1,1)`; the naive product-vs-code
  route to non-crystallinity needs an upper bound `Theta<1/base`, while every
  feasible base is `>=1/vartheta` (closed direction). Non-crystallinity remains a
  genuinely separate open obligation.
- **Product induction:** products are stable (`Delta`, `I_q/n` size-weighted
  averages; `beta` preserved) but non-product minimizers win at n=2
  (`m_1^2=.09420645>m_2=.09325707`) and n=3 (`m_3=.02843799<m_1m_2=.02862346`), so
  product induction cannot start.

## Falsifiers (least decisive tests)

- a **certified-global** minimizer inside `[u1,3/5]` (n=3 or n=4; or certified
  n=2 s<1) with `8 n Delta_n(s;p) < I_q(X;Y)`;
- an exact uniform maximum-independent-set global minimizer at any
  `s in (u1,3/5]` (fails non-crystallinity);
- for RENYI(3/2): a certified-global window minimizer with `8 n Delta < D_{3/2}`;
  for S8: a certified-global window minimizer with `n Delta < (1/8) log(1+chi^2)`.

**Known certified-global counterexamples only outside the stated window:** n=2
Stage-30 crystal phase `S13=9K1+K4` at `s=.70,.75,.80,.85,.90,.95` has exact
`m=1/(9+4/(1+s)^2)` and TRMI ratios `0.0614716, 0.0616311, 0.0616055, 0.0614259,
0.0611186, 0.0607058 << 1/8`; s=1 crystals fail exactly (`Delta=0`,
`I_q=log alpha_n>0`). Every interval enlargement containing `s>=0.70` is refuted.
Interior strict-local KKT branches cross 1/8 at
`s≈0.6154724588` (n=3 continuation; bracket width 1e-7) and
`s≈0.6594985658` (n=2 S16; bracket width 1e-8), but those points are not
globally certified.

## Global certification gap (no new completed certificate)

- DNN lower bound is exactly `vartheta^{-n}` for all n,s>=u1 (proved phase 1).
- n=2 s=3/5: candidate `m=143104/1534511=.093257070168`; DNN `.090851972282`;
  symmetry-reduced Parrilo K1 numeric `.0927651729` (w2/w4 agree; rational LDL^T
  certificate `m_K1 >= 92765173/1000000000=.092765173`, H0 reconstructible via
  `k1_lib`; gap to candidate `.000491897`, 0.527%). **K1 alone does not certify
  `m_2(3/5)`.** K1 values at s=.56/.58: `.0910803631/.0919545961`; K1 at
  s=.70-.80 `.095554052,.096379516,.096967584`.
- KKT-MILP n=2 s=3/5: case A proved infeasible; B cases incomplete
  (w4 logs); no global cert. w2 K1 n=3 constructed (`N=343`, `|G|=48`,
  `Kh=1536`, 564 dedup constraints) but SCS incomplete; no bound.
- n=3 p* global open (DNN gap 3.705%, recorded Lasserre-2 gap 3.239%); n=4 global
  open; spectral PSD impossible at s=.6 (`lambda_min(W_s)=-0.0811626<0`).

## Bottom line

No all-`n` proof of M-TRMI*; no certified-global counterexample inside the window
at n=3/4; no new global certificate beyond exact n=1, K1 n=2 lower bound
(strictly below candidates), and outside-window Stage-30 crystals. The sharpest
surviving sufficient sublemma is RENYI(3/2) (survives S62/S65, unproved); S8 is
global-only; all spectral-gap/LSI/HGR/FKG routes are obstructed as above. The
stated window `[u1,3/5]` is essential (certified-global failure by s=.70).
