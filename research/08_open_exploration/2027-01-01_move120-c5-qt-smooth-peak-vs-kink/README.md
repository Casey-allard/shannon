# Move 120 — Exact $\sigma$-Invariant Law & `8/5` Curvature Gap on $C(C_5, Q_t)$

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Single theorem-first question: smooth $O(t^2)$ peak vs. linear $O(|t|)$ kink of $C(C_5, Q_t)$ on the $\sigma$-antisymmetric line $Q_t = \frac{1}{5}(1, 1+t, 1-t, 1-t, 1+t)$ and exact $\sigma$-invariant law $C(C_5, P_a) = \lambda(C_5, P_a) = \frac{1}{2}H(P_a)$ |
| Builds on | [`move119`](../2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/README.md), Marton (1993), Tuncel–Nayak–Koulgi–Rose (2009), Charpenay–Le Treust–Roumy (2023/2025) |
| Assumption it breaks | Stops multi-track sprint clutter, `Ocean` `10^{-14}` polishing, and tautological `iff` restatements of $\Theta(C_7) < \vartheta(C_7)$. Targets the simplest unsolved zero-error problem sharing the exact same Lovász-tightness wall: fixed-type capacity $C(C_5, P)$ on the 5-cycle. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Breakthrough in `Move 120`:** Proved two clean, self-contained theorems on $C(C_5, P)$ ([`THEOREM_NOTE_C5_QT_KINK.md`](THEOREM_NOTE_C5_QT_KINK.md)):
  - **Theorem 120.1:** Exact $\sigma$-invariant family law $C(C_5, P_a) = \lambda(C_5, P_a) = \frac{1}{2}H(P_a)$ for all $a \in [0, 1]$ (extending the uniform case $a = 1/5$).
  - **Theorem 120.2:** Universal parallel-column exclusion ($c_j \neq \pm c_i$) and exact **`8/5 = 1.6×` curvature gap** $c_{\mathrm{code}}(S + s) \ge \frac{8}{25} = 0.320000 > \frac{1}{5} = 0.200000 = c_\lambda(C_5, Q_t)$ for **every** shifted linear $[2k, k]_5$ independent set $S \subseteq C_5^{\boxtimes 2k}$ of size $5^k$.
- **Next single theorem-first step (`Move 121`):** Attack **Conjecture 120.3** — test and prove (or refute!) whether any **nonlinear** $5^k$-IS $S \subseteq C_5^{\boxtimes 2k}$ (e.g., switched chiral / keyed-flat `25`-ISs of $C_5^4$ and beyond) can exceed $\operatorname{Var}(\phi)/(2k) = 1$, AND analyze whether sub-rate $O(t^2)$-loss codes containing a small fraction of parallel $(1, 1)$ pairs can close the gap from $c_{\mathrm{code}} = 8/25$ toward $c_\lambda = 1/5$.

### Independent question

Does there exist $\varepsilon > 0$ such that every (possibly nonlinear) $5^k$-independent set $S \subseteq C_5^{\boxtimes 2k}$ satisfies $\operatorname{Var}_{x \sim \mathrm{Unif}(S)}(\phi(x)) \le (\frac{8}{5} - \varepsilon)\cdot 2k$ (sharp candidate: $1 \cdot 2k$)? Refuting it produces a nonlinear $C_5$ coding engine strictly beating every linear $[2k, k]_5$ code; proving it (plus controlling sub-rate $O(t^2)$-loss parallel-pair codes) is a concrete path toward the first strict gap $C(C_5, Q_t) < \lambda(C_5, Q_t)$ on the 5-cycle.

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `THEOREM_NOTE_C5_QT_KINK.md` | Complete self-contained written proofs of Theorems 120.1 & 120.2 and Conjecture 120.3 | yes |
| `checks/check_c5_qt.py` | Standalone single-threaded verifier (`PASS`, `exit 0` under `-W error`) | yes |

## Evidence

1. **Theorem 120.1 — Exact $\sigma$-Invariant Family Law (`checks/check_c5_qt.py`, `PASS`):** Verified $\lambda(C_5, P_a) = \frac{1}{2}H(P_a)$ to `< 1e-7` across 10 values of $a \in [0, 1]$ (`CLARABEL`). Verified the diagonal-$I_5$ linear system $\frac{1}{2}(p + \sigma_* p) = P$ has rank `4` with left null vector $(0, 1, -1, -1, 1)$, so feasibility holds iff $P_1 + P_4 = P_2 + P_3$.
2. **Exact Marton Splitting & Curvature $c_\lambda = 1/5$ on $Q_t$ (`checks/check_c5_qt.py`, `PASS`):** Verified $\lambda(Q_t) + \lambda(Q_{-t}) = H(Q_t)$ to `< 1e-6` for `t in {0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0}`, converging to $c_\lambda = 0.200000$ (`t=0.005: c_eff=0.199654`, `(lp-ln)/t^3=+0.138624`) and endpoints $\lambda(Q_{+1}) = \frac{4}{5}\ln 2 = 0.55451774$, $\lambda(Q_{-1}) = h_2(1/5) = 0.50040242$.
3. **Theorem 120.2 — Parallel-Column Exclusion & Universal `8/5` Curvature Gap (`checks/check_c5_qt.py`, `PASS`):**
   - All `10` max `5`-ISs of $C_5^2$: max $\operatorname{Var}(\phi) = 2.000000$ (`Var/m = 1.000000`).
   - Projective-line multiplier variances: $V(1) = 0.8$, $V(1, 2) = V(1, -2) = 2.0$, forbidden $V(1, 1) = 3.2$.
   - All `88` linear $[4, 2]_5$ ISs $\times$ `625` shifts: max $\operatorname{Var}(\phi) = 4.000000$ (`Var/m = 1.000000`).
   - Exact tilted $I_1 \times I_4 \subset C_5^{\boxtimes 4}$ (`25` words) strictly beats linear time-sharing for all small $t \neq 0$ (`t=0.010`: `I1xI4=0.80468696 (c=0.32001) > ts=0.80221694 | lam=0.80469903 (c=0.19931) | c_code/c_lam=1.6056`).
   - Weighted $C_5[10, 11, 9, 9, 11]$ (`t = 0.1`): best shifted $I_5 = 501$ vs $\vartheta_w^2 = 509.7073$ (`ratio = 0.99142177`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M120.1` (Theorem 120.1: $C(C_5, P_a) = \lambda(C_5, P_a) = \frac{1}{2}H(P_a)$ for all $a \in [0, 1]$)** | `proved (written)` | `THEOREM_NOTE_C5_QT_KINK.md` §1 | `checks/check_c5_qt.py` | 10 points $a \in [0, 1]$, `< 1e-7` |
| **`M120.2` (Theorem 120.2: Parallel-Column Exclusion & $c_{\mathrm{code}} \ge \frac{8}{25} > \frac{1}{5}$ for All Shifted Linear $[2k, k]_5$ Codes)** | `proved (written)` | `THEOREM_NOTE_C5_QT_KINK.md` §4 | `checks/check_c5_qt.py` | `10` $C_5^2$ ISs, `88×625` $[4,2]_5$ ISs, $I_1 \times I_4$, $C_5[10,11,9,9,11]$ |
| **`M120.3` (Conjecture 120.3: Nonlinear $5^k$-IS Variance Cap $\operatorname{Var}(\phi) \le (\frac{8}{5}-\varepsilon)\cdot 2k$)** | `conjecture` | `THEOREM_NOTE_C5_QT_KINK.md` §5 | Open (Move 121 target) | Sharp candidate `1.0 * 2k` |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move120-c5-qt-smooth-peak-vs-kink/checks/check_c5_qt.py
```

## Closing summary

*(Active — awaiting Move 121 extension to nonlinear $5^k$-ISs and sub-rate $O(t^2)$-loss parallel-pair codes.)*
