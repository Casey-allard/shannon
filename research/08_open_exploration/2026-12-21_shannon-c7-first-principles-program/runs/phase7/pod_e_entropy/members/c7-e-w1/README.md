# c7-e-w1 — Phase 7: rigorous conditional Theta bounds from weak TRMI(beta)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 7 (`task-84`) |
| Target | Rigorous verification of the Phase-1 small-beta integration chain and conditional `Theta(C7)<vartheta` bounds; known-ratio table; weak-TRMI route |
| Status | **TRMI(beta) itself remains unproved**; conditional Theta bounds for `beta=1/16,1/32,.05,.09,.081732,.005` are now **rigorously certified by outward-rounded rational interval arithmetic** |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **all bounds below are CONDITIONAL on TRMI(beta); no finite-only unconditional Theta claim** |

Prior reports: [README_phase6.md](README_phase6.md),
[README_phase5.md](README_phase5.md), [README_phase4.md](README_phase4.md),
[README_phase2.md](README_phase2.md), [README_phase1.md](README_phase1.md),
[README_phase0.md](README_phase0.md). Natural logs. `W_s=I+sA(C7)`,
`m_n(s)=min_p p^T W_s^{tensor n}p`, `q=p_xp_yW_xy/m`, `K_xy=p_yW_xy/m`,
`Delta_n=(H(p)+ln m_n)/n`, `Lambda_n=E_q[a]/n`,
`I_q=2H(p)-H(q)=n Lambda_n ln s - ln m_n`,
`F_s(x)=h2(x)+x ln(2s)`, `h2(x)=-x ln x-(1-x)ln(1-x)`,
`L1(s)=-ln m1(s)`, `L_n=-ln m_n(s)`.
`u1=1/(2cos(pi/7))=.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

---

## 0. Outcome in one screen

1. **The Phase-1 conditional chain is correct and now rigorously certified.**
   For `beta>0` define
   `G_s(x)=F_s(x)+beta x ln(1/s)=h2(x)+x[ln2+(1-beta)ln s]`.
   Then `G_s` is strictly increasing on `[0,1/2]` and `H_s(x):=G_s(x)-beta L1(s)`
   is strictly increasing in `s`; the unique root `x_beta(s) in (0,1/2)` is
   decreasing in `s`. If TRMI(beta) holds for all global minimisers on `[u1,3/5]`,
   then `Lambda_n(s)>=x_beta(s)` and hence
   ```
   Theta(C7) <= vartheta * exp( - integral_{u1}^{3/5} x_beta(s) ds/s ) < vartheta.
   ```
   All steps (`Delta<=F_s(Lambda)`, `I_q/n>=L1(s)-Lambda ln(1/s)`, TRMI(beta))
   are explicit in §1.
2. **Rigorous interval results** (outward rounded, 64-panel monotone step bounds,
   rational atanh-series log bounds, alternating-Taylor exp bounds; theta bracket
   width `2.05e-56`): for every listed beta the integral and conditional upper
   bound `Theta_upper(beta) < theta_upper(3.3176672073940954)` are certified.

   | beta | `x_beta(u1)` | `x_beta(3/5)` | `I_beta=∫_{u1}^{3/5} x_beta(s) ds/s` rigorous bracket | conditional `Theta` upper | conditional `Theta` lower |
   |---:|---:|---:|---|---:|---:|
   | `1/16=.0625` | .013844428 | .013367346 | `[0.001061294, 0.001061901]` | **3.3141480544** | 3.3141460422 |
   | `1/32=.03125` | .006012014 | .005820187 | `[0.000461493, 0.000461737]` | **3.3161364819** | 3.3161356697 |
   | `1/20=.05` | .010558213 | .010203745 | `[0.000809756, 0.000810208]` | **3.3149817923** | 3.3149802953 |
   | `9/100=.09` | .021684125 | .020902265 | `[0.001660872, 0.001661866]` | **3.3121615592** | 3.3121582695 |
   | `.081732` (near `beta0`) | .019244695 | .018559261 | `[0.001474370, 0.001475241]` | **3.3127793430** | 3.3127764570 |
   | `1/200=.005` | .000718537 | .000698845 | `[0.000055286, 0.000055312]` | **3.3174837906** | 3.3174837066 |

   All conditional upper bounds are strictly below `vartheta`; the gap ranges
   from `.0001834168` (`beta=.005`) to `.0055056482` (`beta=.09`). These are
   conditional on the unproved TRMI(beta) hypothesis; they are **not**
   unconditional Theta bounds.
3. **Known-ratio table / candidate betas.** Minimum known window ratio is
   `.0934110919` at the certified-global u1 hyperplane (Phase 6); next smallest
   known boundary-KKT/SOSC ratio is `.11694495` (same H deformed to `s=.6`),
   then S62 `.12729784`, S65 `.13718986`, p* `.14528833`, n2 S20 `.16360081`,
   n1 p1 `.30937956`, n2 p2 `.20645598`, uniform `.83940960`. All candidate
   betas `1/16,1/32,.05,.09,.081732,.005` lie below `.09341109`, so none is
   contradicted by known window data; `1/8=.125` is refuted at u1.
4. **Weak-TRMI route.** Proving the entropy floor
   `H(p)>=(2/3)n ln 7` for all global minimisers on the window would give
   `Delta_n>=(2/3)ln7-ln vartheta = delta0=.0980115451` and
   `TRMI(beta0)` with `beta0=delta0/ln vartheta=.0817265571` (since
   `I_q/n<=ln vartheta`). The bound is sharp at the u1 hyperplane
   (`H=ln49=(2/3)*3ln7`). It holds at all tested window candidates
   (p1,p2,p1⊗p2,p*,S62,S65,n2 S20,n1 global, H family) with equality at H, and
   fails at outside-window crystals `s=.7,.8` (`H=2.48173,2.46758 <2.59455`).
   It is unproved; the lead's polynomial method covers linear K with
   `k<=n/3`, not general global minimisers.
5. **Easiest target.** Any positive beta gives a strict gap; proof difficulty
   decreases with beta. Among the listed values, `beta=.005` (or `1/32`) is the
   mathematically weakest/easiest TRMI target, while `beta=1/16` is a balanced
   target with conditional upper `3.31414805`; `.09` gives the strongest
   conditional bound `3.31216156` but is closest to the empirical cap
   `.0934110919`; `.081732` is the natural target from the sufficient entropy
   bound `H>=(2/3)n ln7`.

---

## 1. Conditional implication chain (verified)

Let `Lambda_n=Lambda_n(s;p)` and `L_n=-ln m_n(s)`. Proved universal facts:

1. **Entropy–slope upper bound** (reverse envelope):
   `Delta_n(s;p) <= F_s(Lambda_n)` for every minimiser; `F_s(x)=h2(x)+x ln(2s)`.
2. **Rényi/m envelope** (Phase 1): `m_n(s)<=m_1(s)^n`, hence
   `L_n/n >= -ln m_1(s)=L1(s)`; and
   `I_q/n = L_n/n - Lambda_n ln(1/s) >= L1(s) - Lambda_n ln(1/s)`.
   Also `I_q>=0` and `I_q/n<=ln vartheta` (since `L_n/n<=ln vartheta` and
   `-Lambda ln(1/s)<=0`).
3. **TRMI(beta):** `Delta_n(s;p) >= beta I_q(X;Y)/n` for all `n`, all global
   minimisers, `s in [u1,3/5]` (equiv. `n Delta_n >= beta I_q`). Since any
   max-code crystal has `Delta=0, I_q>0`, TRMI(beta>0) implies non-crystallinity
   on the window (no separate clause needed).

Combining:
```
F_s(Lambda_n) >= Delta_n >= beta I_q/n >= beta [ L1(s) - Lambda_n ln(1/s) ].
```
Define
```
G_s(x) = F_s(x) + beta x ln(1/s) = h2(x) + x[ln 2 + (1-beta) ln s]
H_s(x) = G_s(x) - beta L1(s)
```
Then `H_s(Lambda_n)>=0`.

**Monotonicity.**
- For all `s in [u1,3/5]` and `beta<=.1`, `C_s:=ln2+(1-beta)ln s >0`
  (minimum at s=u1, beta=.1: `.1594>0`); hence
  `d/dx H_s(x)=ln((1-x)/x)+C_s >0` for `x<=1/2`, and `H_s(1/2)>0`
  (checked rigorously for every beta in `rigorous_conditional_integration.py`).
  Thus `H_s` is strictly increasing on `[0,1/2]`, with `H_s(0)=-beta L1(s)<0`
  and `H_s(1/2)>0`, so there is a unique root `x_beta(s) in (0,1/2)` and
  `H_s(x)>=0` on `[x_beta(s),1/2]`; also `H_s(1)=ln2+(1-beta)ln s-beta L1(s)>0`
  (verified in interval arithmetic), so `H_s(x)>=0` on `[x_beta(s),1]`.
- For fixed `x>0`, `d/ds H_s(x)=(1-beta)x/s + beta m1'(s)/m1(s) >0`
  because `m1'(s)>0` on Branch A (`m1=(1+s-s^2)/(5-s-s^2)`,
  `m1'=2(1-s)(3-s)/(5-s-s^2)^2>0`). Hence `s |-> x_beta(s)` is **strictly
  decreasing**.
Thus from `H_s(Lambda_n)>=0` we get `Lambda_n >= x_beta(s)`: `H_s<0` on
`[0,x_beta(s))`, and `H_s>=0` on `[x_beta(s),1]` (increasing up to `1/2` and
positive at `1`). Then R30-1 converts the lower bound on Lambda into the Theta
gap:
```
(1/n) ln alpha_n = ln vartheta - ∫_{u1}^{1} Lambda_n(s) ds/s
                <= ln vartheta - ∫_{u1}^{3/5} x_beta(s) ds/s,
```
so `Theta(C7)<=vartheta exp(-I_beta)<vartheta` for any `beta>0` once
TRMI(beta) is proved on `[u1,3/5]`. This proves the conditional implication used
in the Phase-7 brief.

---

## 2. Rigorous interval certification

Artifacts: `outputs/rigorous_conditional_integration.json`,
`scripts/rigorous_conditional_integration.py`.

### 2.1 Method

- **Rational log bounds:** for rational `r>0`, `ln(r)` is enclosed by the
  atanh series `2 atanh((u-1)/(u+1))` after scaling `r` to `u in [1/2,1]`,
  with explicit geometric remainder bound; `ln 2` similarly from `atanh(1/3)`.
  (Same routine as Phase-0 `exact_ineq_check.py`; at most 24-32 terms, rational
  outward rounding to denominator `10^30`.)
- **Root enclosure at rational s:** bisection on `[0,1/2]`, deciding the sign
  of `H_s(mid)` by interval arithmetic `[H_lo,H_hi]` from the rigorous log
  bounds; stop at bracket width `<=1e-11`, then round `lo` down and `hi` up.
  `H_s(0)<0` exactly and `H_s(1/2)>0` certified; `H_s` increasing on `[0,1/2]`.
- **Integral enclosure:** choose rational `r0=554958/1000000 < u1 < r1=554959/1000000`.
  Partition `[r1,3/5]` into `N=64` panels for the lower bound and `[r0,3/5]`
  into `N=64` panels for the upper bound. Since `x_beta` is decreasing, on
  panel `[s_i,s_{i+1}]`:
  `x_beta(s)>=x_beta(s_{i+1})`, so
  `I_beta >= sum_i x_lo(s_{i+1}) * ln_lo(s_{i+1}/s_i)` (over `[r1,3/5]` subset
  of `[u1,3/5]`); and
  `x_beta(s)<=x_beta(s_i)`, so
  `I_beta <= sum_i x_hi(s_i) * ln_hi(s_{i+1}/s_i)` (over `[r0,3/5]` superset).
  All sums use outward-rounded rational bounds; monotonicity check passed for
  every beta (`monotone_ok=True` in the JSON).
- **Theta bracket:** exact rational bisection on the algebraic equation
  `u^3-2u^2-u+1=0` (`u=u1`) gives a rational bracket of width `2.05e-56`;
  `theta=7/(1+2u)` is decreasing in `u`, giving `theta_lo<theta<theta_hi`.
- **Exponential bounds:** for rational `I_low>0`, `e^{-I_low}` is enclosed by
  alternating Taylor partial sums through `N=14` (`N` even; partial `N` upper,
  `N+1` lower), giving rational `Theta_upper=theta_hi*exp_upper(-I_low)` and
  `Theta_lower=theta_lo*exp_lower(-I_upper)`. Since `I_beta>=I_low`,
  `Theta<=theta_hi exp(-I_beta)<=Theta_upper<theta_hi`, and the reported
  `Theta_upper` is a rigorous conditional upper bound.
- Output JSON stores rational theta bracket strings, beta values, `I_lower`,
  `I_upper`, and decimal strings/float bounds; no trapezoid-only numerics are
  used in the certification.

### 2.2 Results

The table in §0 gives the rigorous brackets (float display; exact rationals are
in `outputs/rigorous_conditional_integration.json`). Check for each beta:
`I_low <= I_beta <= I_high` and `Theta_upper < theta_hi`; all `True`.
The narrow `I` brackets (width `<=1e-6`) come from the 64-panel monotone-step
bounds; increasing `N` shrinks them further without changing the conclusion.

**Conditional statements only:** e.g. *if* TRMI(1/16) holds for all global
minimisers on `[u1,3/5]`, then `Theta(C7) <= 3.3141480544 < vartheta`; *if*
TRMI(.005) holds, `Theta(C7) <= 3.3174837906 < vartheta`. Neither hypothesis is
proved.

---

## 3. Known ratio table and candidate beta comparison

Artifacts: `outputs/known_ratio_table.json`, `scripts/known_ratio_table.py`.

| point | n | s | class | TRMI ratio `Delta/(I_q/n)` |
|---|---:|---:|---|---:|
| **u1 hyperplane H, p=1/49 on H** | 3 | u1 | **global (certified)** | **0.093411091947** |
| H deformation | 3 | .6 | boundary KKT/SOSC | 0.1169449480 |
| S62 | 3 | .6 | exact strict-local KKT/SOSC | 0.1272978422 |
| S65 | 3 | .6 | exact strict-local KKT/SOSC | 0.1371898634 |
| p* candidate | 3 | .6 | global candidate | 0.1452883295 |
| n=2 S20 | 2 | .6 | KKT + K1 bracket | 0.1636008143 |
| p1⊗p2 | 3 | u1 | global at u1 | 0.2402626942 |
| p2 | 2 | u1 | global at u1 | 0.2064559783 |
| p1 | 1 | u1 | global at u1 | 0.3093795621 |
| uniform stationary | 3 | .6 | exact stationary | 0.8971766629 |
| n=2 crystal | 2 | .7 | certified global outside window | 0.0614716040 |
| n=1 crystal | 1 | 1 | global outside window | 0 |

Candidates: `1/16=.0625`, `1/32=.03125`, `.05`, `.09`, `.081732`, `.005` are
all `< .0934110919` and hence not contradicted by any known window point;
TRMI(1/8=.125) is refuted by the u1 hyperplane (`ratio .09341109<.125`) and
by H deformation at `s=.6` (`.11694495<.125`). The maximum beta not ruled out
by known window global data is `.0934110919` (closed window); the KKT-class
cap on `(u1,3/5]` is `.11694495` (from H at s=.6). On the strictly open interval
`(u1,3/5]` global minimisers, no counterexample is known.

---

## 4. Weak-TRMI proof attempt: entropy floor `H(p)>=(2/3)n ln7`

Artifacts: `outputs/entropy_floor_candidate.json`,
`scripts/entropy_floor_candidate.py`.

Suppose every global minimiser on `[u1,3/5]` satisfies
`H(p) >= (2/3) n ln 7`. Since `L_n=-ln m_n(s) <= n ln vartheta` (DNN/global
minimum floor `m_n>=theta^{-n}`), we get
`Delta_n=(H(p)-L_n)/n >= (2/3)ln7-ln vartheta = delta0 = .0980115451`.
Also `I_q/n = L_n/n - Lambda_n ln(1/s) <= ln vartheta`. Therefore
`Delta_n >= delta0 >= beta0 (I_q/n)` with
`beta0 = delta0/ln vartheta = .0817265571` (the brief's `.081732` rounded),
i.e. **TRMI(beta0)** holds; then the rigorous integration with beta≈.0817
gives the conditional `Theta` upper `<=3.31278` (see table, beta `.081732`).
The bound is sharp at the certified-global u1 hyperplane:
`H=ln49=(2/3)*3ln7`; equality also at the H deformation at s=.6.
Data (H vs (2/3)n ln7): holds for p1 (1.52764>=1.29727), p2 (2.84653>=2.59455),
p1⊗p2 (4.37417>=3.89182), H at u1 and s=.6 (equality 3.89182), S62
(3.96863>=3.89182), S65 (3.99857), p* (4.04840), n2 S20 (2.73547>=2.59455),
n1 Branch A at .6 (1.51166>=1.29727). It **fails** at outside-window crystals:
n=2 crystal s=.7 H=2.48173<2.59455, s=.8 H=2.46758<2.59455; so any proof must
use the window/global structure. No proof was obtained; the lead's
polynomial-method result only covers linear subspaces K with `dim K<=n/3`
(entropy `k ln7 <= (n/3)ln7`), leaving general `p in ker R_n cap Delta` open.

---

## 5. Missing lemma / status

**Proved (this phase):** conditional implication chain and rigorous interval
enclosures for all listed betas. **Unproved:** TRMI(beta) for any chosen
`0<beta<=.0934110919` on the closed window `[u1,3/5]` (global minimisers), or
on `(u1,3/5]` for global minimisers (counterexample at u1 only). Equivalently,
a weak entropy/overlap floor such as `H(p)>=(2/3)n ln7` (would give
`beta0=.08172656`) remains open. The certificate does **not** prove any
unconditional Theta bound; EOH out of scope.

---

## 6. Reproduction

From `runs/phase7/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-7 scripts:
- `rigorous_conditional_integration.py` -> `outputs/rigorous_conditional_integration.json`
- `known_ratio_table.py` -> `outputs/known_ratio_table.json`
- `entropy_floor_candidate.py` -> `outputs/entropy_floor_candidate.json`
Copied Phase-0..6 scripts/outputs remain in this directory; no pycache,
network, installs, or git; writes only this member directory.

---

## 7. Handoff to lead

- **Positive Phase-7:** rigorous conditional integration for
  `beta=1/16,1/32,.05,.09,.081732,.005`; exact theta/algebraic bracket and
  outward-rounded root/integral/exp bounds; conditional upper values
  `3.3141480544, 3.3161364819, 3.3149817923, 3.3121615592, 3.3127793430,
  3.3174837906`; known-ratio table with minimum `.0934110919` at u1 hyperplane;
  weak-TRMI sufficient route `H>=(2/3)n ln7` with `beta0=.08172656`.
- **Negative:** TRMI(beta) still unproved for every beta>0; entropy floor
  `H>=(2/3)n ln7` unproved (and fails outside window); beta=1/8 refuted.
- **Ledger suggestion:** conditional Theta bounds are valid **conditional on
  TRMI(beta)**; no unconditional bound; missing lemma `TRMI(beta0)` or
  `H(p)>=(2/3)n ln7` for global minimisers on the window.
