# BLOCKER (Phase 4) — TRMI(1/8) / RENYI(3/2): missing all-`n` lemma and falsifiers

**Task:** `task-70` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope (locally refuted); not revived.

## Missing all-`n` lemma (M-TRMI*)

For every `n >= 1`, every `s in [u1, 3/5]`, every **global minimizer**
`p in Argmin_n(s)` of `m_n(s)=min_{q in Delta(V_n)} q^T W_s^{otimes n} q`
(natural logs; `W_s=I+sA(C7)`, `a(x,y)=#{i:x_i~y_i}`,
`q(x,y)=p_xp_yW_s^{otimes n}(x,y)/m_n(s)`, `Delta_n=(H(p)+log m_n)/n`,
`I_q=2H(p)-H(q)=H(p)-H(Y|X)`):

```
(1)  Delta_n(s;p) >= (1/8) I_q(X;Y)/n
     <=> 8 n Delta_n >= I_q
     <=> 8 H(p) + 9 log m_n(s) - E_q[a] log s >= 0
     <=> 7 H(p) + H(Y|X) + 8 log m_n(s) >= 0;
(2)  non-crystallinity on (u1,3/5]: no exact uniform-on-maximum-independent-set
     global minimizer there (at s=1 crystals have Delta=0, I_q=log alpha_n>0; fail).
```

Conditional on M-TRMI*: interval entropy floor and `Theta(C7)<=3.3093664483`
via `I_q/n >= log(vartheta u1)=.6103992818` (NOT proved).

## Sharpest sufficient unproved all-`n` sublemma: RENYI(3/2)

`8 n Delta_n(s;p) >= D_{3/2}(q || p tensor p)`, where
`D_alpha = 1/(alpha-1) log(p^T W_{s^alpha}^{otimes n} p / m_n(s)^alpha)`
is the Rényi divergence of `q` from `p tensor p`; `D_{3/2} >= D_1 = I_q`, so
RENYI(3/2) ⇒ TRMI. Status: holds all computed exact window points; exact
S62 ratio `1.004390` (closest to 1), S65 `1.081989`, p* `1.153203`, n2 `1.297702`,
n1 `2.445-2.460`; fails outside-window crystals (`s=.70-.95`: `.4856-.4925`) and
n2 strict-local s>.6587 / n3 continuation s>.6150. S62 alpha threshold
`alpha*=1.693414965` (alpha=7/4 fails `.998808`; alpha=2/S8 fails `.993988`);
S65 has no threshold in [1,2]. Unproved all-n.

**Weaker explicit sufficient form RENYI-LP (proved endpoint-MGF reduction):**
with `q_x=||p||^2/m_n(s)`, `eta=1-q_x`, `mu=E_q[a]=n Lambda_n`, `n>=2`:
`theta=(mu/eta-1)/(n-1) in [0,1]`,
`F_n = q_x + eta[(1-theta)s^{1/2} + theta s^{n/2}]` (`n=1: F_1=q_x+eta s^{1/2}`);
proved `E_q[s^{a/2}] <= F_n`, hence
`D_{3/2} <= B_LP := L_n + 2 log F_n` (`L_n=-log m_n`), and
```
8 n Delta_n(s;p) >= B_LP   =>   RENYI(3/2) => TRMI(1/8).
```
Equivalently `M_b := m_n F_n <= T := e^{4H(p)} m_n(s)^{9/2}`, a sharp entropy
lower bound `H(p) >= (1/4)log F_n + ...`. Holds all computed exact non-crystal
window points (margins `8nDelta-B_LP`: n1 s=.6 `+1.569563`; n2 s=.6 `+.666327`;
p* `+.515857`; S65 `+.270233`; S62 `+.011765` tightest; crystals negative); exact
at n<=2, within .13-.16% at n=3. Unproved all-n; at S62 existing universal bounds
give only `nDelta>=log(1/q_x)=.3553`, `>=-log(1-Lambda)=.1841`, Schur-Horn `.2684`
vs required `B_LP/8=.417566` (actual `.419036`).

## Why the natural approaches fail / obstructions (Phase 4)

- **PSD `W_{s^{3/2}}` insufficient.** `t=s^{3/2}`; `W_t` PSD iff `t<=u1`, true on
  window (`t<=.464758<u1`; positive definite up to `s<=u1^{2/3}=.6753156482`, so
  PSD cannot encode the .6 cutoff). PSD gives only lower bounds
  `E_{3/2}>=((1+2t)/7)^n`; operator-norm upper bounds are useless; entrywise
  `W_t<=W_s` gives `E_t<=m`, `D_{3/2}<=L_n`, only `H>=(9/8)L_n`, which fails S62
  (deficit `.024663`); Hölder/log-convex moment interpolation gives
  `D_{3/2}<=D_2=ln(1+chi^2)` (S8), which fails S62 by `.002535`.
- **Variance route:** at n=3, S62 actual variance `.801378`, LP max of
  `E[e^{-ca}]` is `.900066<=T=.906057`; universal `Vmax=n^2 Lambda(1-Lambda)=1.259397`
  gives `.909953>T` (fail); sufficient variance threshold `V*=1.078910`. Any all-n
  variance bound `<=1.0789` at S62 would close RENYI there; unproved.
- **Spectral gap/LSI:** K reducible on computed non-crystal candidates (eigenvalue
  1 mult 2/3/2/3/6/10); gap 0; within-class gaps shrink with n
  (`0.0758->0.01144->0.001669->0.000149`) ⇒ no n-uniform Poincaré/LSI/SDPI.
- **HGR/FKG/Griffiths:** no total order on 7 vertices makes `W_s` MTP2 (0/5040);
  product-lattice correlation inequalities unavailable. KKT+SOSC gives only
  quadratic association `E_q[g(X)g(Y)]>=(E_p g)^2`.
- **Other bounds at S62:** stronger `H>=(9/8)(-lnm)` fails; water-filling
  conditional entropy short by `.004189`; conditional Rényi/Rényi-2/cap+collision
  fail at S62 or p*; linear `Delta>=Lambda/n` far weak; S8 and alpha=2 fail S62.
- **Crystals/non-crystallinity:** s=1 uniform max-codes are global and violate
  TRMI; no crystal global minimizer is known/excluded on `(u1,1)`; naive
  product-vs-code route needs an upper bound `Theta<1/base` while every feasible
  base `>=1/vartheta` (closed direction).
- **Products/symmetry:** products product-stable but non-product minimizers win
  n=2 (`m1^2=.09420645>m2=.09325707`) and n=3 (`m3=.02843799<m1m2=.02862346`);
  symmetry averaging raises energy 1.0592x (`W_s` indefinite for s>u1).
- **Global certification gaps:** n=2 K1 exact rational lower bound
  `m_K1 >= 92765173/1000000000=.092765173` (replayed PASS, independent w5
  verification over all 20,825 degree-3 monomials) leaves gap `.000491897`
  (0.52746%) to candidate `143104/1534511`; K1 n=3 incomplete (Kh=1536, 564 dedup
  constraints, SCS/CLARABEL no output; translation-invariant ansatz equals DNN
  `vartheta^{-n}`); KKT-MILP n=2 all cases time-limited (30s); case A not ruled
  out (H40 DNN LB `.101101859` below threshold `.102848412`; implied m2 FISTA
  `.094093542>candidate`); K2 prior numeric record `.093122280` unverified; no
  n=3/n=4 global cert.

## Falsifiers (least decisive tests)

- a **certified-global** minimizer inside `[u1,3/5]` (n=3/n=4, or certified n=2
  s<1) with `8 n Delta_n(s;p) < I_q(X;Y)` (TRMI), or `< D_{3/2}` (RENYI(3/2)),
  or `< B_LP` (RENYI-LP);
- an exact uniform maximum-independent-set global minimizer at any
  `s in (u1,3/5]` (fails non-crystallinity);
- for RENYI(3/2): certified-global window minimizer with
  `8nDelta < D_{3/2}`; for S8: with `nDelta < (1/8)ln(1+chi^2)`.

**Only certified-global failures are outside the window:** n=2 Stage-30 crystals
`S13=9K1+K4` at `s=.70,.75,.80,.85,.90,.95` (exact `m=1/(9+4/(1+s)^2)`, TRMI
ratios `.0607058-.0616311 << 1/8`, RENYI ratios `.4856-.4925 < 1`) and s=1
crystals. Every interval enlargement containing `s>=.70` is refuted. Interior
strict-local KKT crossings: TRMI n=2 `s≈0.6594985658`, n=3 `s≈0.6154724588`;
RENYI(3/2) n=2 `s≈0.6586512840`, n=3 `s≈0.6150034982` (not globally certified).

## Bottom line

No all-`n` proof; no certified-global window counterexample; no new global
certificate beyond the exact rational K1 n=2 lower bound strictly below the
candidate, the incomplete n=3 K1/KKT-MILP searches, and outside-window Stage-30
crystals. The sharpest surviving sufficient sublemma is RENYI(3/2) (equivalently
the explicit RENYI-LP bound `8nDelta>=B_LP`), tightest at S62 (`1.004390`; alpha
threshold `1.693415`). Conditional Theta value `3.3093664483` is conditional only.
