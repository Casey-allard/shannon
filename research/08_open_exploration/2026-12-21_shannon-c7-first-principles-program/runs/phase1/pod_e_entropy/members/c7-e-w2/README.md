# c7-e-w2 — Phase 1: adversarial verification and global counterexample search for TRMI(1/8) and EOH(9/20,1/2)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-53`) |
| Phase-1 target | Adversarial independent verification of TRMI(1/8)/EOH(9/20,1/2) at n=1,2,3 and global counterexample search at n>=3/4 (NOT local KKT) |
| Status | **partial** — independent exact verification completed; **one correction to the phase-0 summary**; no global counterexample found at n=3 or n=4; global certification at n=2/n=3 remains open with a precise DNN/spectral/Lasserre gap |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; **no finite-only Theta claim** |
| Artifacts | `scripts/01_independent_verification.py`, `02_n3_window_rationals.py`, `03_n4_products_and_search.py`, `04_global_lower_bounds.py`, `05_n3_multistart.py`, `verification_lib.py`; `outputs/01`–`05` |

Natural logarithms throughout. All claims below are finite-n laboratory data or exact
finite-n KKT certificates unless explicitly marked **proved**; none is a `Theta(C7)` bound.

---

## 0. Outcome in one screen

1. **Independent reproduction (fresh implementation, exact `Fraction` KKT + 70-digit
   `Decimal` logs).**
   - `n=1`: exhaustive enumeration of all 127 supports at `s=14/25,29/50,3/5` finds the
     global minimizer on support `{0,1,2,3,5}` with
     `m_1(3/5)=31/101`, `m_1(14/25)=779/2579`, `m_1(29/50)=3109/10209`.
   - `n=2`: exact positive KKT solutions on supports at `s=14/25,29/50,3/5,5/8,13/20`;
     at `s=3/5`, `m_2=143104/1534511`, support 20, exact on-support residual 0,
     positive off-support slack. Values match phase 0.
   - `n=3`: raw checkpoint `p*` (support 87, `m*=2218112/77998197`) re-verified against
     a freshly built neighbour list: exact on-support residual 0, exact min off-support
     slack `1833619/1949954925 > 0`, `Delta=0.162790202898392`,
     `Lambda=0.129620368977172`, `I_q=3.36138910993560`, `H=4.04839993613740`,
     `C1=0.39591772`, `Theta=0.27638849`; second-order tangent curvature
     `lam_min(W_SS|_T)=0.00840075>0`, `lam_min(K_T)=0.00123126>0`.
   - Exact `n=3` rational KKT candidates at `s=14/25` (support 105,
     `m=0.0275362448804993`) and `s=29/50` (support 90, `m=0.0280413001708615`) are
     positive strict local KKT points (off-slack and tangent curvature >0; global
     optimality **open**).
2. **IMPORTANT CORRECTION to the phase-0/phase-1 summary sentence.** At the exact
   strict local KKT witnesses `S62` and `S65` (`n=3,s=3/5`), **EOH(9/20,1/2) fails**
   but **TRMI(1/8) holds**:
   `S62: Delta/sqrt(Lambda)=0.340541716 < 0.45`, `n Delta/I_q=0.127297842 > 0.125`;
   `S65: Delta/sqrt(Lambda)=0.358361764 < 0.45`, `n Delta/I_q=0.137189863 > 0.125`.
   So `S62/S65` show that EOH is not a consequence of local KKT, while TRMI is not
   refuted by them. This agrees with the phase-0 w1 `local_kkt_scan`: 0 TRMI(1/8)
   violations among all 60 sampled local KKT minima at `n=3,s=3/5`. TRMI(1/8) is
   instead refuted at `s=1` crystals and at local KKT candidates outside the window
   (`s=0.62,0.625,0.70` in phase 0). Only the assertion that *both* fail at S62/S65
   was inaccurate.
3. **TRMI and EOH hold at every verified global-minimizer candidate in the window.**
   Minimum TRMI ratio among verified window candidates: `0.14528833` (`n=3 p*`,
   `s=3/5`), margin `+0.020288` over `1/8`. Minimum EOH ratio: `0.45215948` (`n=3 p*`),
   margin `+0.002159` over `9/20`. At `n=2, s=5/8` and `13/20` (outside the declared
   EOH window) EOH ratios are `0.432829, 0.428895 < 0.45`; TRMI still holds there.
4. **n=4 products are exact KKT points and satisfy both inequalities; no non-product
   candidate beating them was found.** Products tested at `s=3/5`:
   `p2⊗p2` has the lowest energy `0.00869688113625` (support 400, exact KKT,
   `lam_min(W_SS|_T)=0.00926686>0`, TRMI ratio `0.16360081`, EOH ratio `0.46887129`);
   `p1⊗p3` `0.00872849219150`; `p1⊗p1⊗p2` `0.00878541755035`; `p1^⊗4`
   `0.00887485528717`. A fresh FISTA + active-set search (8 starts: 4 random
   Dirichlet, 2 sparse random, perturbed `p2⊗p2`/`p1⊗p3`) found no point below
   `p2⊗p2`; random/sparse FISTA energies were `0.0088359`–`0.0088712` (1.6–2.0%
   above `p2⊗p2`), and perturbed products returned to the products. This is lab
   evidence, not a global proof at `n=4`.
5. **Global lower-bound certification attempts fail with precise gaps.**
   - Symmetry-reduced DNN relaxation (primal + dual SDP, `n_orbits=C(n+3,3)`):
     `n=2` dual/global lower `0.090851970684` vs candidate `0.093257070168`, absolute
     gap `0.002405099484` (**2.579%** of candidate);
     `n=3` dual/global lower `0.027384293422` vs candidate `0.028437990688`, absolute
     gap `0.001053697267` (**3.705%** of candidate).
     Both dual values equal `vartheta^{-n}` within solver tolerance
     (`n=2`: `0.090851972282`; `n=3`: `0.027384293422`). In fact the exact dual
     floor `DNN >= vartheta^{-n}` is proved: for `s>=u1`,
     `W_s^{⊗n}-vartheta^{-n}J = (W_{u1}^{⊗n}-vartheta^{-n}J) + (W_s^{⊗n}-W_{u1}^{⊗n})`
     is a PSD-plus-entrywise-nonnegative decomposition (using the recorded
     `W_{u1}^{⊗n}-vartheta^{-n}J >= 0`), i.e. `t=vartheta^{-n}` is dual feasible.
   - Spectral PSD certificate `W_s^{⊗n}-mJ >= 0` is impossible at `s=3/5`:
     `W_s` has eigenvalue `1+2s cos(6pi/7) = -0.0811626415 < 0` (eigenvector
     orthogonal to the all-ones vector), so `W_s^{⊗n}` has negative eigenvalue
     `-0.1785578113` at `n=2`.
   - Recorded Lasserre-2 value `0.02751686` (phase 0; not recomputed) is still below
     `m_3=0.028437990688` by `0.000921130688` (**3.239%** of candidate).
   - Therefore no candidate is proved global at `n=2` or `n=3` by these methods; the
     precise open gap is DNN/Lasserre-2 below the candidate and no witnessed feasible
     point below the candidate (nor an SOS/branch-and-bound certificate closing it).
6. **`n=3` adversarial multi-start check**: 36 fresh starts (20 random Dirichlet,
   15 random sparse, uniform) all polished to KKT; none had energy below `m*`;
   best found was `0.028648320751` (support 74). This supports, not proves,
   `p*`'s global candidacy.

---

## 1. Independent verification method

All scripts are fresh (no import of phase 0 code):

- `verification_lib.py` builds states in base-7 lexicographic order and neighbour lists
  of `W_s^{⊗n}` directly (`3^n` neighbours per state, weight `s^a` where `a` is the
  number of adjacent coordinates). Exact KKT systems over `Q` are solved by Gaussian
  elimination with `fractions.Fraction` (support weights, `m`, on-support residual,
  off-support slack).
- Entropies use 70-digit `Decimal` logs of exact rationals; exact rational moments
  `E, E2, VarA, Vh, Vr, C1, Theta` are computed with `Fraction`; all cross-identities
  (`I_q = n Lambda ln s - ln m = 2H(p)-H(q)`, `E_q a = n Lambda`, etc.) are checked.
   `I_q` direct-vs-identity discrepancy is `<1e-67`.

---

## 2. Exact reproduction table

### 2.1 `n=1` exhaustive global minimizers (`outputs/01_independent_verification.json`)

All 127 nonempty supports enumerated; KKT candidates with positive weights and
nonnegative off-slack; global = lowest-energy KKT candidate (the quadratic is not
convex at `s>u1`, but every global minimizer is a KKT point and exhaustive support
enumeration at `n=1` is complete).

| `s` | support | `m_1(s)` exact | `Delta_1` | `Lambda_1` | `I_q` | TRMI ratio | EOH ratio |
| ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `14/25` | `{0,1,2,3,5}` | `779/2579 = 0.3020550601` | 0.3288120266 | 0.2337931381 | 1.0615883745 | 0.3097358963 | 0.6800358584 |
| `29/50` | `{0,1,2,3,5}` | `3109/10209 = 0.3045352140` | 0.3300641617 | 0.2321660631 | 1.0625013893 | 0.3106482166 | 0.6850132984 |
| `3/5` | `{0,1,2,3,5}` | `31/101 = 0.3069306931` | 0.3305308041 | 0.2299584797 | 1.0636646285 | 0.3107471991 | 0.6892665864 |

Both inequalities hold with large margins.

### 2.2 `n=2` exact KKT on candidate supports (`outputs/01_independent_verification.json`)

| `s` | support | `m_2(s)` | off-slack | TRMI ratio | EOH ratio | TRMI(1/8) | EOH(.45) |
| ---: | ---: | :--- | ---: | ---: | ---: | :--- | :--- |
| `14/25` | 21 | `13190812676266797/144694809804295625 = 0.09116299813` | exact>0 | 0.1976461300 | 0.5036330241 | holds | holds |
| `29/50` | 20 | `60526034141811/655999347571844 = 0.09226538771` | exact>0 | 0.1791018247 | 0.4862804974 | holds | holds |
| `3/5` | 20 | `143104/1534511 = 0.09325707017` | exact>0 | 0.1636008143 | 0.4688712877 | holds | holds |
| `5/8` | 16 | `3431/36376 = 0.09432043105` | exact>0 | 0.1394500925 | 0.4328288150 | holds | fails (outside EOH window) |
| `13/20` | 16 | `123899/1300872 = 0.09524303698` | exact>0 | 0.1303616256 | 0.4288949612 | holds | fails (outside EOH window) |

Supports at these rational `s` are the phase-0 w1 candidate supports (read-only);
weights/`m` are re-solved exactly here. Global optimality at `s>u1` is not certified.

### 2.3 `n=3` exact `p*` at `s=3/5` (`outputs/01_independent_verification.json`)

Parsed raw checkpoint `S87/N87`, `D=623985576`; re-verified with fresh neighbour lists.
`support=87`, `m*=2218112/77998197 = 0.0284379906884258`,
`on-support max residual = 0`, `min off-support slack = 1833619/1949954925 =
0.000940339172199 > 0`.

| quantity | value |
| :--- | ---: |
| `H(p*)` | 4.04839993613740 |
| `Delta_3` | 0.162790202898392 |
| `Lambda_3` | 0.129620368977172 |
| `I_q` | 3.36138910993560 |
| `I_q` direct `2H-H(q)` diff | `<1e-67` |
| TRMI ratio `3 Delta/I` | 0.145288329534 |
| TRMI margin over `1/8` | +0.020288329534 |
| EOH ratio `Delta/sqrt(Lambda)` | 0.452159476939 |
| EOH margin over `9/20` | +0.002159476939 |
| `C1` | 0.395917719565 |
| `Theta_3` | 0.276388485169 |
| `Vh, VarA, Vr` | 0.1671534248, 0.4467794713, 0.3272502369 |
| `lam_min(W_SS|_T)` | 0.008400749827 |
| `lam_min(K_T)` | 0.001231255662 |

`p*` is a strict local KKT minimizer (second-order positive), not proved global.

### 2.4 `n=3` exact rational points at `s=14/25,29/50` (`outputs/02_n3_window_rationals.json`)

| `s` | support | `m_3(s)` | min off-slack | `lam_min(W_SS|_T)` | TRMI ratio | EOH ratio |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| `14/25` | 105 | `10275643074811834863/373167914485278416875 = 0.0275362448804993` | 0.00011473231 | 0.01166921228 | 0.2343268017 | 0.5663226069 |
| `29/50` | 90 | `7675844290248643371927217033146467643426250/273733537442205704624544818776146809499314843 = 0.0280413001708615` | 0.00015942768 | 0.01335841893 | 0.1640611610 | 0.4764517828 |

Positive weights and positive off-support slack (exact strict local KKT); global
optimality open. Both inequalities hold.

### 2.5 Exact local KKT witnesses `S62/S65` (`outputs/01_independent_verification.json`)

Supports parsed from `W6_C1.md`; exact KKT re-solved here.

| witness | support | `m` | `Delta` | `Lambda` | `I_q` | TRMI ratio | EOH ratio | TRMI | EOH |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `S62` | 62 | 0.028736215629590 | 0.139678769841 | 0.168236475589 | 3.291778575329 | **0.1272978422** | **0.3405417164** | **holds** | **fails** |
| `S65` | 65 | 0.028765472533237 | 0.149998454309 | 0.175198440832 | 3.280091922971 | **0.1371898634** | **0.3583617637** | **holds** | **fails** |

`C1(S62)=-0.002049039813`, `Theta(S62)=-0.0920115578`;
`C1(S65)=+0.019933877009`, `Theta(S65)=-0.0768085151`. Both have
`m > m*=0.028437990688`, so neither is global: `p*` is a better feasible point.
This confirms the KKT-vs-global distinction for EOH only; for TRMI it corrects the
sentence that both fail at S62/S65.

---

## 3. Positive and negative steps ledger

**Positive (verification / support).**

- Fresh exact reproduction of `n=1` global, `n=2` exact KKT, `n=3 p*` exact KKT,
  `n=3` rational window candidates, and `S62/S65` exact KKT; all identities match
  phase 0 (m, Δ, Λ, I, C1, Θ, tangent curvatures).
- TRMI/EOH hold at all verified window candidates: min TRMI ratio `0.14528833` at
  `n=3 p*`; min EOH ratio `0.45215948` at `n=3 p*` (very small EOH margin `0.00216`).
- Product minimizers are exact KKT points with positive off-support slack (from factor
  KKT); `p2⊗p2` is the best of four tested products at `n=4`.
- Both inequalities are product-stable on product minimizers: TRMI is additive;
  EOH follows by Jensen/concavity of `sqrt` (weighted average `sqrt(Lambda_i) >=
  sqrt(weighted average Lambda_i)`), so products cannot produce a violation from
  satisfied factors. This is a short **proof** (for product minimizers).
- Independent `n=3` multistart (36 starts) and `n=4` FISTA (8 starts) found no
  energy below the best products.

**Negative (no proof / gaps).**

- No global certification of `m_2(3/5)` or `m_3(3/5)` candidates:
  DNN lower bounds are `vartheta^{-n}`, with gaps `2.579%` (`n=2`) and `3.705%`
  (`n=3`) of the candidate values; recorded Lasserre-2 gap is `3.239%` at `n=3`.
- Spectral PSD bound is impossible at `s=3/5` (`W_s` has a negative eigenvalue
  `-0.0811626`), and the same obstruction persists for `W_s^{⊗n}` for all `n`.
- No rigorous branch-and-bound/SOS level-2 certificate was obtained (not attempted in
  full beyond the DNN SDP and the recorded Lasserre-2 value); the precise remaining
  task is a certified lower bound closing the `>=0.0010537` absolute gap at `n=3`.
- No global counterexample to TRMI or EOH was found at `n=3` or `n=4`.
- EOH fails at exact local KKT `S62/S65` (`0.34054/0.35836 < 0.45`) and at `n=2`
  candidates outside its interval (`s=5/8: 0.43283`, `s=13/20: 0.428895 < 0.45`).
  TRMI fails only outside the claimed window / at crystals per phase 0, not at S62/S65.

---

## 4. Isolated missing lemma / open gap

**Global minimality at `n=3,s=3/5` (and `n=2,s=3/5`) is the single blocking gap for
certifying any finite candidate as a global counterexample base.** Equivalently, the
all-`n` statements TRMI(1/8) on `[u1,3/5]` and EOH(9/20,1/2) on `[14/25,3/5]` remain
unproved; a global minimizer violating either would be a global counterexample. The
best rigorous finite lower bounds we obtain give no violation and stop at the gaps
above. No finite-level number here is a Theta bound.

---

## 5. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_independent_verification.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_n3_window_rationals.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_n4_products_and_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_global_lower_bounds.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_n3_multistart.py
```

| file | purpose |
| :--- | :--- |
| `scripts/verification_lib.py` | fresh exact Fraction KKT / Decimal entropy helpers |
| `scripts/01_independent_verification.py` | n=1 exhaustive global; n=2 exact KKT; n=3 p* and S62/S65 exact KKT + inequalities; writes `outputs/01_independent_verification.json` |
| `scripts/02_n3_window_rationals.py` | n=3 exact rational KKT at `s=14/25,29/50`; writes `outputs/02_n3_window_rationals.json` |
| `scripts/03_n4_products_and_search.py` | n=4 exact products + FISTA/polish non-product search; writes `outputs/03_n4_products_and_search.json` |
| `scripts/04_global_lower_bounds.py` | symmetry-reduced DNN at n=1,2,3 (primal/dual), spectral PSD obstruction, recorded Lasserre-2; writes `outputs/04_global_lower_bounds.json` |
| `scripts/05_n3_multistart.py` | independent n=3 multi-start check; writes `outputs/05_n3_multistart.json` |

CPU only; no installs/network/git; writes only this member directory; no pycache.

---

## 6. Handoff to `c7-pod-e`

- **Correction for PHASE1_BRIEF / ledger:** at `S62` and `S65` (`n=3,s=3/5`) **EOH
  fails but TRMI(1/8) holds**. Only EOH is refuted by those local KKT witnesses.
  Do not list S62/S65 as TRMI failures; list them as EOH-only failures.
- **Exact verification:** all phase-0 n=1, n=2, n=3 `p*` values reproduced
  independently; `n=3` rational strict local KKT at `s=14/25,29/50` found and exact.
- **No global counterexample:** at n=3/n=4 no candidate beats the best product or
  violates TRMI/EOH; `p2⊗p2` is the best tested n=4 product
  (`m=0.00869688113625`), with both inequalities holding.
- **Global certification gap:** symmetry-reduced DNN gives exactly `vartheta^{-n}`
  numerically and a proved dual floor `>= vartheta^{-n}`; gaps to candidates
  `0.00240510` (n=2, 2.579%) and `0.00105370` (n=3, 3.705%); Lasserre-2 recorded
  gap `0.00092113` (3.239%). Spectral PSD certificate blocked by negative eigenvalue
  `-0.08116264` of `W_{3/5}`.
- **Status:** `partial`; no finite-only Theta claim; corridor unchanged.
