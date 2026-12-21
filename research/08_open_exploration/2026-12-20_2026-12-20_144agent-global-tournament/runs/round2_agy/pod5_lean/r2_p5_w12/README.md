# `r2_p5_w12` — Lean 4.32.2 Refutation of `P2-W22-MS-QUAD-47` (`q(P_6) = 61/201`)

Standalone pure-kernel Lean 4.32.2 (`Init`-only) formalization verifying in exact `Int` / rational `Q` arithmetic that `P2-W22-MS-QUAD-47` ($M_G = I + \frac{4}{7} A_G$, $q(G) = \min_{x \in \Delta} x^T M_G x$, $\phi(G) = 1/q(G)$) attains $q(P_6) = 61/201$ with exact KKT optimality and global uniqueness, hence $\phi(P_6) = 201/61 = 3 + 18/61 > 3 = \phi(\overline{K_3})$, refuting co-homomorphism monotonicity on $P_6 \Leftrightarrow \overline{K_3}$.

## Artifacts
- Lean module: [RefuteP2W22.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/RefuteP2W22.lean) (`1321` lines, `61944` bytes, `Init`-only, zero imports)
- Verifier script: [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/script.py)
- Outputs: [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/output.json), [compile.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/compile.log), [axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/axioms.log), [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/submission.json)

## Epistemic Breakdown

### Proved (Pure-Kernel Lean 4.32.2, `exit_code = 0`, `0` warnings, `0` errors)
- **Forbidden-token screen:** `sorry=0`, `admit=0`, `native_decide=0`, `axiom=0`, `partial_def=0`, `unsafe=0`, `implemented_by=0`, `extern=0`, `import=0`.
- **Axioms (`25/25` `#print axioms` checks):** only `propext` and `Quot.sound` (zero `Classical.choice`, zero custom axioms; `lhsForm_eq_rhsForm` uses no axioms).
- **Co-homomorphisms:** `P6_le_Kbar3` (`[0,0,1,1,2,2]` and alt `[0,0,2,2,1,1]`), `Kbar3_le_P6` (`[0,2,4]`), `P6_le_C7` (`[0,0,2,2,4,4]`), forcing $\phi(P_6) = \phi(\overline{K_3})$ for every monotone functional (`spectral_forces_phi_P6_eq_Kbar3`).
- **Exact $\overline{K_3}$ optimum:** $3(x_0^2+x_1^2+x_2^2) - (x_0+x_1+x_2)^2 = (x_0-x_1)^2+(x_1-x_2)^2+(x_2-x_0)^2 \ge 0$, attained at $(1/3,1/3,1/3)$, so $q(\overline{K_3}) = 1/3$ and $\phi(\overline{K_3}) = 3$ globally (`qKbar3_ge_one_third`).
- **Exact $P_6$ witness & KKT optimality:**
  - $x^* = (61, 0, 49, 21, 21, 49)/201 \in \Delta_6$ attains $q(P_6, x^*) = 61/201$ (`quadP6Int = 85827 = 61 * 201 * 7`).
  - Gradient $M_{P_6} x^* = (61/201,\; 440/1407,\; 61/201,\; 61/201,\; 61/201,\; 61/201)$, cleared `7*201*g = [427, 440, 427, 427, 427, 427]`.
  - Support coordinates $\{0,2,3,4,5\}$ match $61/201$ exactly; off-support coordinate $\{1\}$ exceeds $61/201$ by $13/1407 > 0$.
  - Dual feasibility (`kkt_xStar_dual_feas`), support equality (`kkt_xStar_support_eq`), complementary slackness (`kkt_xStar_comp_slack`), and first-order variational inequality $\sum_i n_i (7 \cdot 201 g_i - 427) = 13 n_1 \ge 0$ (`variational_ineq_xStar_int`).
  - Mirror witness $y^* = (49, 21, 21, 49, 0, 61)/201 \in \Delta_6$ verified identically (off-support index `4`, gap $13/1407 > 0$).
- **Global optimality & uniqueness on all of rational $\Delta_6$:**
  - Since $M_{P_6}(4/7)$ is not globally PSD, global optimality is proved via an exact rank-4 centrosymmetric SOS + nonnegative cross-term identity (denominator `118188 = 84 * 1407`):
    $$16884 (7 \sum x_i^2 + 8 \sum_{i=0}^4 x_i x_{i+1}) - 35868 (\sum x_i)^2 = 5 p_1^2 + 469 p_2^2 + 1206 m_1^2 + 2814 m_2^2 + 20904 x_1 x_4$$
    where $p_1 = -7x_0 + 60x_1 - 7x_2 - 7x_3 + 60x_4 - 7x_5$, $p_2 = 7x_0 - 11x_2 - 11x_3 + 7x_5$, $m_1 = 7x_0 + 4x_1 - 4x_4 - 7x_5$, $m_2 = 4x_1 + 3x_2 - 3x_3 - 4x_4$ (`lhsForm_eq_rhsForm`, `p6_global_sos_identity`, `qP6_global_lb_simplex`).
  - Uniqueness: equality on rational $\Delta_6$ holds iff $x \approx x^*$ or $x \approx y^*$ (`p6_global_eq_iff_int`, `qP6_global_unique_simplex`).
- **Master refutation (`refute_P2W22_master`):** $q(P_6) = 61/201 < 1/3 = q(\overline{K_3})$, hence $\phi(P_6) = 201/61 = 3 + 18/61 > 3 = \phi(\overline{K_3})$.

### Exact Arithmetic Cross-Check (`script.py`, Python 3.15 `fractions.Fraction`)
- Independently verifies `x_star`, `y_star`, all 6 KKT gradient entries, dual feasibility, complementary slackness, all 21 quadratic monomial coefficients of the `D = 118188` SOS identity, and all 3 co-homomorphism maps (`all_checks_passed: true`).

### Numerical
- Float reference only: $201/61 \approx 3.2950819672131146$, $49/15 \approx 3.2666666666666666$ (uniform $C_7$).

### Killed
- `P2-W22-MS-QUAD-47` is **killed / refuted** as a Vrana spectral point (validity $\phi \ge \alpha$ holds, co-homomorphism monotonicity fails on $P_6 \le \overline{K_3}$ by exact gap $18/61$).

## Verification Command
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w12/script.py
```
Compile time: `27.8252s`, `exit_code: 0`, `0` warnings/errors.
