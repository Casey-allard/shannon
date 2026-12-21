# c7-e-w1 — Phase 1: TRMI(1/8) proof attempt, exact corrections, and sharpened constants

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 1 (`task-53`) |
| Target | **TRMI(1/8):** `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`, `s in [u1,3/5]`, all **global** minimisers `p` of `m_n(s)` |
| Status | **candidate, still unproved all-n**; exact local/global corrections; certified-global **outside-window** counterexample; sharpened constants/intervals; one missing all-n lemma |
| Corridor | unchanged (`3.2588407547461085 <= Theta(C7) <= vartheta = 3.3176672073940954`); **no Theta(C7) bound is claimed** |

Definitions and the full Phase-0 definition sheet are in
[README_phase0.md](README_phase0.md) (copied read-only reference). This file is the
Phase-1 report. All logs are natural. Short notation reminder:
`W_s=I+sA(C7)`, `m_n(s)=min_{p in Delta} p^T W_s^{tensor n}p`,
`q(x,y)=p_xp_y(W_s^{tensor n})_{xy}/m_n(s)`, `a=#{i:x_i~y_i}`,
`H(p)=-sum p_x ln p_x`, `Delta_n(s;p)=(H(p)+ln m_n(s))/n`,
`Lambda_n(s;p)=E_q[a]/n`, `I_q(X;Y)=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n ln s - ln m_n(s)`,
`H(Y|X)=n(Delta_n+Lambda_n ln(1/s))`, `u1=1/(2cos(pi/7))=0.5549581320873712`,
`vartheta=3.3176672073940954`, `L0:=ln(vartheta u1)=0.6103992818183785`.
`Delta_n<=F_s(Lambda_n)=h2(Lambda_n)+Lambda_n ln(2s)` is the proved reverse
entropy-slope bound. An interval entropy floor on `[s1,s2] subset (u1,1)` gives
`Theta(C7) <= vartheta exp(-F_{s2}^{-1}(c) ln(s2/s1)) < vartheta` by R30-1; TRMI(1/8)
on `[u1,3/5]` would give the conditional `Theta(C7)<=3.3140073572` (unproved).

---

## 0. Outcome in one screen

1. **No all-`n` proof of TRMI(1/8) was obtained.** The single missing lemma is
   unchanged: TRMI(1/8) for all `n>=1`, all `s in [u1,3/5]`, all global minimisers.
   No counterexample at `n=3` or `n=4` inside `[u1,3/5]` was found (and no finite
   data is a Theta bound).
2. **Phase-0 correction (important, verified).** The Phase-0 synthesis sentence
   “TRMI and EOH both fail at S62/S65” is **wrong for TRMI**. At the exact strict
   local KKT points `S62` (`C1<0`) and `S65` (`C1>0, Theta<0`) of W6_C1 at
   `n=3,s=3/5`:
   - S62: `Delta=.1396787698`, `I_q=3.2917785753`, `Delta/(I_q/3)=0.1272978422`,
     `G=H+ln m-(1/8)I_q=+0.00756399 > 0` → **TRMI(1/8) holds**;
   - S65: `Delta=.1499984543`, `I_q=3.2800919230`, ratio `0.1371898634`,
     `G=+0.03998387 > 0` → **TRMI(1/8) holds**.
   Only EOH fails at S62/S65. Exact artifact: `outputs/s62_s65_trmi_check.json`.
   Consequently S62/S65 do **not** refute an all-KKT strengthening of TRMI; a
   proof of TRMI might in principle stop at KKT + second-order conditions. (This
   does not make TRMI a theorem; see §3–§4.)
3. **Certified-GLOBAL outside-window counterexample (lead's discovery, recomputed
   exactly).** At the Stage-30 certified-global `n=2` crystal phase
   `s=7/10,3/4,4/5,17/20,9/10,19/20`: exact rational `m`, exact `E_q[a]` from
   our Q-solve, `G=H+ln m-(1/8)I_q<0` certified by rational log bounds. TRMI ratio
   `0.06147, 0.06163, 0.06161, 0.06143, 0.06112, 0.06071`, all far below `1/8`.
   **TRMI(1/8) is false on any interval containing `s>=0.70`**; the declared window
   `<=3/5` is essential. Artifact: `outputs/crystal_global_trmi.json`.
4. **Sharpened constants (window data).**
   - Minimum TRMI ratio among computed window global candidates:
     `n=1: .3093795621 (s=u1)`, `n=2: .1636008143 (s=3/5)`,
     `n=3: .1452883295 (s=3/5, p*)`, `n=4 product: .1636008143 (s=3/5)`.
     Thus the current window data support `beta` up to `0.1452883295`; `beta=1/7`
     still holds on the window data. Our stated target remains `beta=1/8`.
   - The simpler sufficient bound `H(p)>=(9/8)(-ln m_n(s))` (which implies TRMI
     because `I_q <= -ln m_n`) has window global minimum ratio
     `Delta_n/(-ln m_n/n)=0.1371816251` (n=3,p*), but **fails at S62**
     (`H/(-ln m)=1.118052<1.125`). So it cannot be a KKT-only lemma.
   - `n=3` p*-branch continuation crosses `1/8` between `s=0.615` (ratio .125807)
     and `0.6175` (.121128); `n=2` non-crystal branch crosses between `s=0.65`
     (.130362) and `0.66` (.124678). Data suggest a data-sharp upper boundary
     near `.615` (`n=3`) and `.655` (`n=2`), but only the `s>=0.70` crystal points
     carry a certified-global failure. The declared `3/5` bound is conservative
     and safe.
   - `n=4`: w4's deeper search (`n4_deeper.json`) finds the product `p2 tensor p2`
     as lowest-`m` candidate at `s=.56,.60`; our independent review gives TRMI
     ratios `.16360` (`s=.60`) and `.19765` (`s=.56`), all passing; no `n=4`
     window counterexample. Global optimality at `n=4` is open.
5. **Proof attempts (both positive and negative steps, §4).**
   - Reduction to `H(p)>=(1+beta)(-ln m_n(s))`: true on window global candidates,
     fails S62 → cannot close via that strengthening.
   - Conditional-entropy route: proved lower bound
     `H(Y|X)>=sum_x p_x h2(p_x/m_n)` from `K_xx=p_x/m_n`; sharpened water-filling
     bound using `K_xy<=s p_y/m_n` for admissible `y!=x`; sufficient at
     `n=1,2,p*` but **short at S62** by `0.00419` (`.612154<.616343`). So this
     route does not close at the KKT level.
   - Entropy-slope reverse envelope `Delta<=F_s(Lambda)` gives an upper bound in
     the wrong direction (slack `.2465` at p*); no lower bound follows.
   - Symmetry averaging is invalid: `D7 wr S2` averaging of `p2(3/5)` raises the
     energy from `.0932570702` to `.0987755102` (factor 1.05917) because
     `W_s^{tensor n}` is indefinite for `s>u1`.
   - Tensorisation holds on product minimisers but product induction already
     fails at `n=2`: `m_1(3/5)^2=.0942064503 > m_2(3/5)=.0932570702`; at `n=3`,
     `m_3=.0284379907 < m_1m_2=.0286234572`. Non-product minimisers are generic.
   - A stochastic single-swap local-KKT search and 50 perturbations around S62
     found no local-KKT violation of TRMI(1/8); all returned S62. Local KKT
     counterexample search is thus negative for TRMI (positive for its
     robustness at KKT level).

---

## 1. Exact Phase-1 corrections and new certified-global facts

### 1.1 TRMI at S62/S65 (phase-0 synthesis correction)

`scripts/verify_s62_trmi.py` solves the 62-state and 65-state KKT systems in float
and reproduces w4's exact `m,H,Delta,Lambda` to `3.6e-16` relative in `m`.

| point | support | `m` | `H` | `Delta` | `Lambda` | `I_q` | `I_q/3` | `TRMI ratio` | `G=H+ln m-(1/8)I_q` | TRMI(1/8)? | `H/(-ln m)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| S62 local KKT | 62 | .028736215630 | 3.968633393 | .139678770 | .168236476 | 3.291778575 | 1.097259525 | .127297842 | +.007563988 | **holds** | 1.118052 |
| S65 local KKT | 65 | .028765472533 | 3.998574844 | .149998454 | .175198441 | 3.280091923 | 1.093363974 | .137189863 | +.039983873 | **holds** | 1.126810 |

`I_q = 3 Lambda ln(3/5) - ln m`. Neither is global (`m > m*`). The sufficient
stronger inequality `H >= (9/8)(-ln m)` fails at S62 and holds at S65; hence
that route needs global minimality (or fails outright). `outputs/s62_s65_trmi_check.json`.

### 1.2 Certified-global n=2 crystal counterexample outside the window

`scripts/crystal_global_trmi.py` reads
`runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n2_crystal_exact.json`
(Stage-30 certified global at `s=0.70..0.95` via Parrilo-K1 + KKT-MILP), re-solves
the 13-state KKT system over Q, computes `E_q[a]` exactly and certifies
`G=H+ln m-(1/8)I_q<0` with rational log bounds:

| `s` | support | `m` | `E_q[a]` | `Delta/(I_q/2)` | `G` sign |
|---:|---:|---:|---:|---:|---|
| `7/10` | 13 | `289/3001` | `5600/51017` | 0.0614716040 | `<0` |
| `3/4` | 13 | `49/505` | `384/3535` | 0.0616310934 | `<0` |
| `4/5` | 13 | `81/829` | `800/7461` | 0.0616054583 | `<0` |
| `17/20` | 13 | `1369/13921` | `54400/515077` | 0.0614258907 | `<0` |
| `9/10` | 13 | `361/3649` | `7200/69331` | 0.0611186327 | `<0` |
| `19/20` | 13 | `1521/15289` | `60800/596271` | 0.0607057882 | `<0` |

Certified `G` intervals (float endpoints; rational bounds in the JSON) lie
between `-0.14584` and `-0.14804`. Thus TRMI(1/8) — and any beta-form with
`beta > ~0.0616` — **fails at certified-global n=2 points in `[.70,.95]`**.
Any claimed interval enlargement must stop below `.70`. (Also `s=1` exact
max-code crystals give `Delta=0`, `I_q=ln alpha_n>0`, failure for all beta>0; see
`outputs/exact_ineq.json` in the Phase-0 baseline.)

---

## 2. Sharpened constants and intervals

Artifacts: `outputs/sharp_constants.json`, `outputs/n3_continuation.json`,
`outputs/n4_trmi_review.json`, `outputs/crystal_global_trmi.json`.

### 2.1 Window minima

| `n` | window minimiser | min `Delta/(I_q/n)` | at `s` | min `Delta/(-ln m/n)` | at `s` |
|---:|---|---:|---:|---:|---:|
| 1 | exact Branch A/B global phase | 0.3093795621 | `u1` | 0.2738150029 | `u1` |
| 2 | S20/S21 KKT candidate with bracket | 0.1636008143 | `3/5` | 0.1530395632 | `3/5` |
| 3 | `p*` (support 87) | 0.1452883295 | `3/5` | 0.1371816251 | `3/5` |
| 4 | product `p2 tensor p2` (w4 candidates) | 0.1636008143 | `3/5` | — | — |

- The largest beta supported by all computed window global candidates is
  `0.1452883295` (at `p*`), so `beta=1/8` has a 16.2% margin and `beta=1/7`
  also holds on data. The target remains `beta=1/8`; raising the stated beta
  without a proof is not warranted.
- The simpler sufficient `H >= (1+beta)(-ln m_n)` route would allow beta only
  up to `0.1371816251` on window data, and fails at S62 (`.118052`).

### 2.2 Upper boundary data

- `n=2` non-crystal branch (`n2_branches_exact.json`, w4): ratios
  `.152958 (.61), .140621 (.62), .138094 (.63), .134741 (.64), .130362 (.65),
  .124678 (.66), .094336 (.67)`; crosses `1/8` between `.65` and `.66`.
  These points are strict local KKT; only `.70+` crystal points are certified
  global.
- `n=3` continuation of the `p*` branch (`scripts/n3_continuation.py`):
  ratios `.145288 (.600), .142560 (.6025), .139673 (.605), .136603 (.6075),
  .133315 (.610), .129753 (.6125), .125807 (.615), .121128 (.6175), .108224
  (.620; support switches 87→57)`. Crosses `1/8` between `.615` and `.6175`.
- Therefore: data boundary for TRMI(1/8) is near `.615` (n=3) / `.655` (n=2);
  **certified-global** failure is established for `s>=.70` (n=2 crystal). The
  interval `[u1,3/5]` is safely inside both.

### 2.3 n=4 review (no window counterexample)

From w4's `outputs/n4_deeper.json` (independent search; lowest-m candidates) our
`outputs/n4_trmi_review.json` records: `s=.56`: support 441 ratio `.197646`,
support 535 `.244593`; `s=.60`: support 400 (`p2⊗p2`) ratio `.163601`,
support 435 `.185060`, support 340 `.196461`, large support 1195 ratio `1.034`.
Product check: `m(p2⊗p2)=m_2^2=.00869688113625`, `H=2H_2`,
`Delta(p2⊗p2)=Delta_2=.1815351781`, `I_q(p2⊗p2)=2I_q(p2)=4.4384908200`,
`I_q/4=1.1096227050`, TRMI ratio `.1636008143`. No n=4 counterexample in the
window; global optimality at n=4 is open.

---

## 3. Proof attempts: positive and negative steps

Artifacts: `outputs/proof_attempts.json`, `outputs/local_kkt_trmi_scan.json`,
`outputs/local_trmi_search.json`.

### 3.1 Purely algebraic starting point

`I_q = n Lambda ln s - ln m = -ln m - E_q[a] ln(1/s)` (since `s<=1` and `a>=0`,
`I_q<= -ln m`). Thus TRMI(1/8) is equivalent to

```
H(p)+ln m >= (1/8)(2H(p)-H(q))  <=>  7H(p)+H(Y|X)+8 ln m >=0
<=>  H(p) >= (9/8)(-ln m) - (1/8) E_q[a] ln(1/s).
```

The last term is the only place `I_q` differs from `-ln m`. The stronger
sufficient inequality `H(p) >= (9/8)(-ln m)` was tested: holds on all computed
window global candidates (min `H/(-ln m)=1.1371816251` at p*), **fails at exact
local KKT S62** (`1.118052<1.125`). So any proof must either exploit the
`E_q[a] ln(1/s)` correction or prove the stronger inequality only for global
minimisers (which would already imply TRMI, hence an entropy floor).

### 3.2 Conditional-entropy / atom-cap route (proved bound, but insufficient)

Since `K_xx=q(x,x)/p_x=p_x/m_n` and the remaining mass `1-p_x/m_n` is supported
on at most `3^n-1` admissible neighbours, concavity of entropy gives the exact
lower bound

```
H(Y|X) = sum_x p_x H(K_x) >= sum_x p_x h2(p_x/m_n).
```

TRMI needs `H(Y|X) >= -7H(p)-8 ln m` (equivalently `B_req`). We also sharpened
the bound by water-filling the off-diagonal upper bounds
`K_xy = p_y s^{a}/m <= s p_y/m` for admissible `y!=x`. Values:

| point | `H(Y|X)` actual | `B_h2 = sum p h2(p/m)` | `B_waterfill` | `B_req=-7H-8 ln m` | waterfill sufficient? |
|---|---:|---:|---:|---:|---|
| n=1,3/5 global | .4479994879 | .3677461416 | .4479994879 | -1.1325823161 | yes |
| n=2,3/5 KKT+bracket | .5162203501 | .4026164514 | .5147121441 | -.1690970898 | yes |
| n=3,p* | .6870108262 | .3997415079 | .6316097331 | .1414350666 | yes |
| S62 local KKT | .6768548173 | .5056546255 | .6121541823 | .6163429164 | **no** (short .0041887) |

So the conditional-entropy/atom-cap route closes on global candidates at n=1,2,3
but **fails at S62**; it cannot prove TRMI for all KKT points, and proving a
global-minimality-based sharpening is not available. (The exact bound is valid
for all n; the failure is that it is numerically insufficient at S62.)

### 3.3 Reverse envelope / entropy identities

The proved bound `Delta_n(s;p) <= F_s(Lambda_n(s;p))` is an **upper**
bound on `Delta` in terms of `Lambda`. At p*: `F_s(Lambda)=.409297` vs
`Delta=.162790` (slack `.246507`); it yields no lower bound on `Delta`.
The identities `C1=Theta+2Gamma`, `Phi-C1>=0`, `Vara=2Vh+Varr-2Kuu` are exact
but involve variances and curvature, not `H`; no inequality among them was found
that bounds `H+ln m` from below by a positive multiple of `I_q`.

### 3.4 Second-order conditions, symmetry, and outside-support copositivity

- **KKT/second-order:** TRMI(1/8) holds at all sampled strict local KKT minima:
  random scans at `n=2` (97/99/99 local KKT at s=.56/.58/.60) and `n=3`
  (50/50/50 at s=.56/.58/.60) give minimum ratios `.197646,.179102,.163601`
  and `.214898,.186171,.161465`, all `>1/8`. S62 gives the closest approach
  `.127298`; S65 `.137190`. A 50-perturbation basin search around S62 returned
  only S62. No local-KKT counterexample to TRMI(1/8) was found. This is
  consistent with TRMI being a KKT/second-order consequence, but no proof was
  obtained.
- **Symmetry averaging:** `D7 wr S2` averaging of the n=2, s=3/5 minimizer raises
  the energy from `.0932570702` to `.0987755102` (ratio 1.0591745); `W_s` is
  indefinite for `s>u1`, so one cannot restrict to invariant laws or average a
  minimizer. Negative step.
- **Outside-support copositivity:** global minimality adds conditions beyond
  KKT, but we could not turn them into an entropy lower bound; no quantitative
  consequence obtained. Negative step.

### 3.5 Induction / tensorization / conditioning

- Product minimisers: `Delta(p1⊗p2)` is the weighted average of `Delta`'s and
  `I_q` is additive, so TRMI(beta) tensorises on products. But products are not
  global already at `n=2,s=3/5`: `m(p1⊗p1)=.0942064503 > m_2=.0932570702`;
  at `n=3`: `m_3=.0284379907 < m_1m_2=.0286234572`. So an induction from n=1
  fails at n=2.
- Marginal/conditioning bounds (W6_SP): `||p_A||_2^2 <= m_n/m_{n-k}` give only
  weak Renyi entropy bounds (`Delta>=0` at k=n); no quantitative TRMI bound.

**Conclusion of proof attempts:** no all-`n` proof; the honest missing lemma is
TRMI(1/8) itself (or a global-minimality strengthening of the conditional-entropy
bound sufficient to beat `B_req` for all n). The S62 local point shows the simple
`H>=9/8(-ln m)` and conditional-entropy/water-filling routes cannot close as
KKT-only statements, but does not refute TRMI.

---

## 4. Global counterexample search (n=3, n=4)

- **n=3 inside `[u1,3/5]`:** no violation. All computed strict-local KKT/global
  candidates pass: `s=.56` ratio `.234327`, `.57` `.192130`, `.58` `.164061`,
  `.59` `.154905`, `.60` `.145288` (p*). The minimum over window n<=3 is p*.
  S62/S65 are not global and pass TRMI anyway. `p*` global optimality remains
  open; if `p*` is global it satisfies TRMI with margin `G=.068197`.
- **n=3 above window:** p*-branch continuation gives ratio `.125807` at `.615`
  and `.121128` at `.6175`, `.108224` at `.620` (support 57). These are strict
  local KKT/global candidates, not certified global; they show the window cannot
  be enlarged to `.6175+` **without proof**, and would be counterexamples if
  proven global.
- **n=4 inside window:** no violation; w4 deep search and our product review
  give everything `>=.1636` at `s=.60` and `>=.1976` at `.56`. Global status
  open.
- **Certified-global counterexample:** only outside window at n=2 crystal
  `s=.70..95` (`Delta/(I_q/2)≈.061`, exact certified `G<0`) and at `s=1`
  crystals (`Delta=0`, `I_q=ln alpha_n`). No certified-global counterexample
  inside `[u1,3/5]` exists in our data; no n=3/n=4 global certificate exists to
  settle the question there.

---

## 5. Exactly one missing all-`n` lemma / falsifier

**Missing lemma (M-TRMI(1/8)):** for every `n>=1`, every `s in [u1,3/5]`, every
`p in Argmin_{p in Delta} p^T W_s^{tensor n}p`,

```
(H(p)+ln m_n(s))/n  >=  (1/8) I_q(X;Y)/n
<=> H(p)+ln m_n(s)  >=  (1/8)(2H(p)-H(q)).
```

Proved conditional consequence if M holds: `I_q/n>=L0=ln(vartheta u1)=.61039928`
(all n, s∈[u1,1]), so `D_n(s)>=(1/8)L0=.07629991` on `[u1,3/5]`; interval
entropy floor gives `Theta(C7)<vartheta` by R30-1, conditional numerical
`Theta<=3.3140073572` (not proved).

**Concrete falsifiers / obstructions:**
1. Any global minimizer at some `s in [u1,3/5]` with
   `H(p)+ln m_n(s) < (1/8) I_q` would refute M. None found; `p*` (n=3,s=3/5)
   is closest computed global candidate with ratio `.145288`.
2. Enlarging the interval to include `s>=.70` is refuted exactly by certified
   global n=2 crystal points (ratios ~.061) and `s=1` crystals.
3. The KKT-only stronger bounds fail at exact strict-local S62: `H>=9/8(-ln m)`
   and water-filling conditional-entropy bound short by `.00419`; this does not
   refute M but blocks the simple proof routes.

---

## 6. Claims status ledger

| # | Claim | Status | Evidence |
|---:|---|---|---|
| 1 | TRMI(1/8) holds at exact local KKT S62/S65 (`G>0`), correcting phase-0 synthesis; only EOH fails there | numeric match to w4 exact `H,m,Lambda` (`m` rel diff 3.6e-16); TRMI margin G=.00756/.03998 | `scripts/verify_s62_trmi.py`, `outputs/s62_s65_trmi_check.json` |
| 2 | `H>=(9/8)(-ln m)` implies TRMI but fails at S62 | exact algebra + direct evaluation | `outputs/proof_attempts.json` |
| 3 | n=2 crystal points s=.70,.75,.80,.85,.90,.95 are certified global and violate TRMI(1/8), ratios .0607-.0616 | exact Q KKT + exact E + rational log bounds, using w4/Stage-30 global certification | `scripts/crystal_global_trmi.py`, `outputs/crystal_global_trmi.json` |
| 4 | TRMI(1/8) window min ratio `.1452883295` at n=3 p*, s=3/5; `beta=1/7` also holds window data | numeric on computed global candidates; exact/interval n=1; exact rational at n=2 rational s and p* | `outputs/sharp_constants.json`, baseline `exact_ineq.json` |
| 5 | Stronger `Delta>=0.13718(-ln m/n)` holds computed window candidates; exact max constant data-supported `.137182` | numeric on window candidates; S62 fails at .11805 | `outputs/sharp_constants.json`, `proof_attempts.json` |
| 6 | n=3 p*-branch crosses 1/8 between s=.615 and .6175; n=2 non-crystal branch between .65 and .66 | numeric continuation / w4 exact KKT rows; local/bracket unless certified | `outputs/n3_continuation.json`, `sharp_constants.json` |
| 7 | n=4 candidates from w4 deep search all pass TRMI (`>=.1636` at s=.60); no n=4 window counterexample | numeric; product identities exact algebra | `outputs/n4_trmi_review.json` |
| 8 | Local KKT scans n=2,3 across s=.56,.58,.60 all pass TRMI; min S62 ratio .127298; no local-KKT violation found | numeric random scans/perturbations | `outputs/local_kkt_trmi_scan.json`, `local_trmi_search.json` |
| 9 | Conditional-entropy atom-cap bound `H(Y|X)>=sum p h2(p/m)` water-filling bound; sufficient n=1,2,p*, insufficient at S62 | derived/proved lower bound; numeric evaluation | `outputs/proof_attempts.json`, §3.2 |
| 10 | Symmetry averaging invalid (raises energy 1.059×); product induction fails at n=2 (`m1^2>m2`) | numeric exact values | `outputs/proof_attempts.json` |
| 11 | All-n TRMI(1/8) remains OPEN; missing lemma M; no global counterexample inside window | proof attempt report | this README; `submission.json` |
| 12 | Conditional on all-n TRMI(1/8): `Theta<=3.3140073572` (NOT proved) | Phase-0 baseline | `conditional_bound.json`, `exact_ineq.json` |

---

## 7. Reproduction

From `runs/phase1/pod_e_entropy/members/c7-e-w1`:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```

Phase-1 scripts (depend on `entropy_lib.py`, `opt_lib.py`, baseline JSONs in
`outputs/`):

- `scripts/verify_s62_trmi.py` -> `outputs/s62_s65_trmi_check.json`
- `scripts/crystal_global_trmi.py` -> `outputs/crystal_global_trmi.json`
  (reads w4 phase-1 `n2_crystal_exact.json` read-only)
- `scripts/n3_continuation.py` -> `outputs/n3_continuation.json`
- `scripts/n4_review.py` -> `outputs/n4_trmi_review.json`
- `scripts/sharp_constants.py` -> `outputs/sharp_constants.json`
- `scripts/proof_attempts.py` -> `outputs/proof_attempts.json`
- `scripts/local_kkt_trmi_scan.py` -> `outputs/local_kkt_trmi_scan.json`
- `scripts/search_local_trmi.py` -> `outputs/local_trmi_search.json`

Baseline Phase-0 scripts and outputs are copied in `scripts/` and `outputs/`
(`n1_exact.py`, `n2_minimizers.py`, `n3_minimizers.py`, `exact_ineq_check.py`,
`inequality_analysis.py`, `local_kkt_scan.py`, `conditional_bound.py`) and are
runnable from this Phase-1 member directory; `entropy_lib.py` now resolves
`OUT` to this Phase-1 member directory. No writes outside this member directory;
no pycache/net/install/git.

---

## 8. Handoff to lead

- **Positive:** exact correction TRMI holds at S62/S65 (so phase-0 synthesis
  should not say both TRMI and EOH fail there); certified-global n=2 crystal
  counterexample outside window; sharpened beta/interval data; n=4 review; exact
  rational certificate for all crystal failures; conditional-entropy lower bound
  and its obstruction.
- **Negative:** no all-n proof; simple stronger bounds fail at S62; symmetry
  averaging invalid; product induction fails at n=2; no local-KKT counterexample
  found; no inside-window global counterexample found.
- **Put in BLOCKER:** M-TRMI(1/8) unchanged; interval cannot be enlarged to
  `s>=.70` (certified global crystal); S62/S65 are not TRMI falsifiers.
- **Put in LEDGER:** status candidate/unproved; exact counterexample outside
  window; sharp constants `.145288` beta-data and interval data-boundary `.615`
  (n=3 local) / certified-global `.70` failure.
