# Move 121 — Nonlinear `Var(phi) + 5 Var(Z_0) = 8m/5`, Exhaustive $C_5^{\boxtimes 4}$ Census & Sub-Maximum Phase Transitions

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Resolve Conjecture 120.3 on $C_5^{\boxtimes 2k}$ via exact nonlinear conservation laws, complete zero-truncation census of ALL `25,144` `25`-ISs of $C_5^{\boxtimes 4}$, finite-$\eta$ higher-cumulant audit on `[4,2]_5`/`[6,3]_5`, and sub-maximum phase transitions under `exp(eta * phi)` and exact $Q_t$-supporting Marton dual weights $u^*(t)$ |
| Builds on | [`move120`](../2027-01-01_move120-c5-qt-smooth-peak-vs-kink/README.md), [`move94`](../2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/README.md) (`p1_nonfib_sols=0`, `864` fibered orbits, `2,330` switched `25`-ISs) |
| Assumption it breaks | Removes the **linearity** restriction of Theorem 120.2 by deriving the exact Galois conservation law $\operatorname{Var}_S(\phi) + 5\operatorname{Var}_S(Z_0) = \frac{8}{5}m$ for ALL (arbitrarily nonlinear) $5^k$-ISs in $C_5^{\boxtimes 2k}$, and tests both higher cumulants and sub-maximum codes. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 121 theorems & exact census ([`THEOREM_NOTE_M121_NONLINEAR_C5.md`](THEOREM_NOTE_M121_NONLINEAR_C5.md)):**
  - **Theorem 121.1 (`proved (written)`):** For **every** $k \ge 1$ and **every** (linear or nonlinear) $5^k$-IS $S \subseteq C_5^{\boxtimes 2k}$ ($m = 2k$), $\operatorname{Var}_S(\phi) + 5\operatorname{Var}_S(Z_0) = \frac{8}{5}m$ and $\operatorname{Var}_S(Z_0) > 0$ strictly (so $\operatorname{Var}_S(\phi) < \frac{8}{5}m$ strictly!). Conjecture 120.3 is **equivalent** to the linear-in-$m$ zero-count anti-concentration law $\operatorname{Var}_S(Z_0) \ge c_0 m$.
  - **Theorem 121.2 (`proved (written)`):** Duplicate-column sub-rate barrier for shifted linear $[m, r]_5$ codes whenever $\eta \le \frac{\log 5}{2} = 0.804718956$.
  - **Theorem 121.3 (`computer-assisted (exact arithmetic)`):** Complete zero-truncation C99 `bits625` census of **all `25,144` `25`-ISs** of $C_5^{\boxtimes 4}$ (`864` fibered slice-0 orbits × `625` shifts, `1.61s`, `truncated = 0`, `switched = 2,330`): global max $\operatorname{Var}(\phi) = 4.000000$ ($\operatorname{Var}(Z_0) = 0.480000$, `count S2 > 100 = 0`) and zero code beats $I_1 \times I_4$ at $\eta \in \{0.05, 0.10, 0.20, 0.50\}$.
- **Next single theorem-first step (`Move 122`):** Prove a **non-trivial linear lower bound $\operatorname{Var}_S(Z_0) \ge c_0 m$** for all $k$ from the exact $y$-shifted integer identity $\sum_{x \in S} M_5^{\otimes m}(y, x) = 1$ (notice even the fixed-face $C_5^2$ SDP already gives $\operatorname{Var}(Z_0) \ge 0.240000$!), AND test whether sub-maximum $Q_t$-codes at $m = 4, 6$ or asymmetric shift-tilting can beat $I_1 \times I_4$ on $Q_t$.

### Independent question

Can we prove $\operatorname{Var}_S(Z_0) \ge c_0 m$ for some absolute $c_0 > 0$ across all $k \ge 1$ and all (possibly nonlinear) $5^k$-independent sets $S \subseteq C_5^{\boxtimes 2k}$ using the exact identity $\sum_{x \in S \cap (y + \{0,1,4\}^m)} (\varphi - 1)^{d_H(x, y)} = 1$ (for every $y \in \mathbb{Z}_5^m$) and its Galois conjugate?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `THEOREM_NOTE_M121_NONLINEAR_C5.md` | Complete written proofs of Theorems 121.1–121.2, Theorem 121.3, and Parts 2C/3/4 tables | yes |
| `checks/check_m121_c5_nonlinear.py` | Standalone single-threaded verifier (`PASS`, `exit 0` under `-W error`, `88.87s`) | yes |

## Evidence

1. **Theorem 121.1 exact verification (`checks/check_m121_c5_nonlinear.py` Part 1, `PASS`):** Verified `R_m z = 2^m`, `Q_m z = 0`, $\operatorname{Var}(\phi) + 5\operatorname{Var}(Z_0) = \frac{8}{5}m$, and the exact `y = 0` identity on all `10` max `5`-ISs of $C_5^2$ (`(0.0, 0.64)` and `(2.0, 0.24)`), `I_1 × I_4` (`(4.0, 0.48)`), and nonlinear keyed-flat `s=a^2, r=a^3` (`(1.2, 1.04)`).
2. **Exhaustive C99 census of all `25,144` `25`-ISs of $C_5^{\boxtimes 4}$ (`Part 2A/2B`, `PASS`):** `14,224` canonical $C_5^{\boxtimes 3}$ orbits $\to$ `864` fibered orbits (`35.63s`); C99 `bits625` DFS (`1.61s`, `31,164,799` nodes, `truncated = 0`) found `25,144` `25`-ISs (`2,330` switched). Global max over all `15,715,000` shifted codes: `S2 = 100` (`Var(phi) = 4.000000`, `Var(Z_0) = 0.480000`, `count S2 > 100 = 0`, `is_affine = True`); MGF matches $I_1 \times I_4$ at all $\eta \in \{0.05, 0.10, 0.20, 0.50\}$ (`diff <= +1.11e-16`).
3. **Fixed-face $\mathrm{TH}(C_5^m)$ calibration (`Part 2C`, `PASS`):** `m = 1`: $\mathbb{E}_U[\phi_1^2] = 0.8$ vs. $\frac{d^2}{d\eta^2}\log\vartheta_w(C_5; e^{\eta\phi_1}) = 2.219683$; `m = 2`: `TH(C_5^2) ∩ {sum d = 5}` (`CLARABEL`, `tol = 1e-7`, `optimal`) gives max $\mathbb{E}_d[\phi^2] = 2.30416902$ (`1.152085/coord < 1.6`) and min $\mathbb{E}_d[(Z_0 - 0.4)^2] = 0.23999692$ (exact $I_1$ value `0.24`).
4. **Finite-$\eta$ higher-cumulant audit (`Part 3`, `PASS`):** All `88 × 625` shifted `[4,2]_5` ISs (`line counts: [(2, 8), (3, 80)]`; all `3,200` `Var=4` shifts have `n_lines=2`, `E[phi^3]=0`, `kappa_4=-10.4`; `n_lines=3` strictly worse for all $\eta \in [0.05..1.0]$). Sampled `81` `[6,3]_5` (`80` non-product): max non-product `Var = 5.6 < 6.0`, strictly worse than $I_1^{\times 3}$ across all $\eta \in [0.05..0.50]$.
5. **Sub-maximum & $Q_t$-dual transitions (`Part 4`, `PASS`):** Exact `{1,4}^m` crossover at `eta_c = 0.118581228`; exact $Q_t$-supporting Marton dual weights $u^*(t)$ show `|S*|=5` (`m=2`) for $t \le 0.40$ switching to `|S*|=4` at $t = 0.60$, while `m=3` holds `|S*|=10` at $t = 0.60$ (`0.733717 > 0.732802`) before switching to `|S*|=8` at $t = 0.80$.
6. **Theorem 121.2 (`Part 5`, `PASS`):** Duplicate-column barrier verified on `B_1..B_50` ($\eta \le \frac{\log 5}{2} = 0.804718956$).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M121.1` (Theorem 121.1: $\operatorname{Var}_S(\phi) + 5\operatorname{Var}_S(Z_0) = \frac{8}{5}m$, $\operatorname{Var}_S(Z_0) > 0$ for ALL $5^k$-ISs)** | `proved (written)` | `THEOREM_NOTE_M121_NONLINEAR_C5.md` §1 | `checks/check_m121_c5_nonlinear.py` Part 1 | `10` $C_5^2$ ISs, `I_1×I_4`, nonlinear KF |
| **`M121.2` (Theorem 121.2: Duplicate-Column Sub-Rate Barrier for $\eta \le \frac{\log 5}{2}$)** | `proved (written)` | `THEOREM_NOTE_M121_NONLINEAR_C5.md` §2 | `checks/check_m121_c5_nonlinear.py` Part 5 | `B_1..B_50` |
| **`M121.3` (Theorem 121.3: Global Max $\operatorname{Var}(\phi)=4.0$, $\operatorname{Var}(Z_0)=0.48$ Across All `25,144 × 625` Shifted $C_5^{\boxtimes 4}$ `25`-ISs)** | `computer-assisted (exact arithmetic)` | `THEOREM_NOTE_M121_NONLINEAR_C5.md` §3 | `checks/check_m121_c5_nonlinear.py` Part 2 | `25,144` `25`-ISs (`2,330` switched), `truncated=0` |
| **`M121.4` (`C_5^2` Fixed-Face Lovász SDP `max E[phi^2] = 2.304169`, `min E[(Z_0-0.4)^2] = 0.24`)** | `numerical` | `THEOREM_NOTE_M121_NONLINEAR_C5.md` §4.1 | `checks/check_m121_c5_nonlinear.py` Part 2C | `CLARABEL` `tol=1e-7`, `optimal` |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move121-c5-nonlinear-var-zero-conservation/checks/check_m121_c5_nonlinear.py
```

## Closing summary

*(Active — awaiting Move 122 linear lower bound on $\operatorname{Var}_S(Z_0)$ and $m = 4, 6$ $Q_t$-dual checks.)*
