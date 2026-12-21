# `p3_w22` — Optimal-Face Booleanity / `Psi_d` / `E_edge` Species 1 Packaging & Audit

**Verdict:** **KILLED as a gate-passing Species 1 candidate** (`is_candidate: false`, `gate_passed: false`, `verify_candidate.py` exit code `2`).

We packaged the strongest genuinely certified, non-auto-rejected, all-$7^d$-coordinate lower bound on the optimal-face Booleanity defect over $P_d(\vartheta)$ and audited all competing relaxations (`Phi_d`, `Psi_d`, `E_edge`, RLT-2+PSD+`C x C`+`edge=0`, coupled `(x,g,y)` Fourier-moment LP, `A_0^+`/`A_0^-` sign-flip split past `d=5`, and all 5 staged record codes). None certifies a margin strictly beating `(3/7)^d` at `d = 5, 6, 7`.

## Files
- [`evaluate.py`](evaluate.py) — fast (0.06 s) Species 1 evaluator computing the certified all-$7^d$-coordinate envelope with 100-digit `Decimal` arithmetic.
- [`manifest.json`](manifest.json) — tournament manifest referencing Buckets 20, 21, 22, 25, 26, 27.
- [`output.json`](output.json) — exact stdout captured from `evaluate.py`.
- [`gate_result.json`](gate_result.json) — output of `checks/verify_candidate.py` (`passed: false`; fails `species1.beats_local_decay.d5..d7`).
- [`script.py`](script.py) — complete reproducible audit (15 s, exit `0`, zero warnings under `-W error`).
- [`full_audit.json`](full_audit.json) — full numerical output from `script.py`.
- [`submission.json`](submission.json) — structured submission record matching `templates/SUBMISSION_TEMPLATE.json`.

## 1. What Is Proved (Exact / All-$7^d$-Coordinate)
For $x \in P_d(\vartheta) = \{x \in [0,1]^{\mathbb{Z}_7^d} : \sum x = \vartheta^d,\; \hat{x}(\chi)=0\ \forall \chi \in B_0\setminus\{0\},\; \sum_{v\in a+\{0,1\}^d} x_v \le 1\}$, let $y = \mathbf{1}_{\{0,1\}^d}*x$, $\Phi_d(x) = \|x\|_2^2/\vartheta^d$, $\Psi_d(x) = \|y\|_2^2/(2\vartheta)^d$, and $E_{\text{edge}}(x) = \Psi_d(x) - \Phi_d(x) \ge 0$.

1. **Defect dominance identity:** $1 - \Phi_d(x) = (1 - \Psi_d(x)) + E_{\text{edge}}(x) \ge \max(1 - \Psi_d(x), E_{\text{edge}}(x))$, so $1 - \Phi_d$ dominates both $\Psi_d$ and $E_{\text{edge}}$ defects.
2. **Certified all-$7^d$-coordinate envelope** (with $r_d = \{\vartheta^d\} = \vartheta^d - \lfloor \vartheta^d \rfloor$):
   $$\text{margin}_d := \max\!\left(\frac{r_d(1-r_d)}{\vartheta^d},\; \frac{r_d}{2\vartheta^d}\right) \le 1 - \Phi_d(x).$$
   - First term: concavity of $\sum x_v(1-x_v)$ on $[0,1]^N \cap \{\sum = \vartheta^d\}$ (also gives the analogous $\Psi_d$ concavity defect for $(2\vartheta)^d$).
   - Second term: $S := \{v : x_v > 1/2\}$ is an exact independent set (every edge lies in a $2^d$-clique with sum $\le 1$), so $|S| \le \alpha(C_7^{\boxtimes d}) \le \lfloor\vartheta^d\rfloor$, and $1-x_v \le 2x_v(1-x_v)$ on $S$, $x_v \le 2x_v(1-x_v)$ off $S$ yields $1-\Phi_d(x) \ge (\vartheta^d - |S|)/(2\vartheta^d) \ge r_d/(2\vartheta^d)$.
3. **$C_5$ soundness:** For $C_5^{\boxtimes 2}, C_5^{\boxtimes 4}, C_5^{\boxtimes 6}$, $\vartheta(C_5)^d = 5^{d/2} \in \mathbb{Z}$, so $r_d = 0$ and `margin_d = 0.0`. Verified directly on both the linear 5-code in $C_5^{\boxtimes 2}$ and `c5_nonlinear_keyed_flat_4d()` in $C_5^{\boxtimes 4}$ (`Phi = 1, Psi = 1, E_edge = 0, B0 = 0`).
4. **Exact `B_0` floor for any independent set of size $M$:** $Q(\mathbf{1}_I) = M$ implies $\sum_{B_0\setminus\{0\}} \hat{K}_{\mathrm{Lov}}^{\otimes d}(\chi)|\widehat{\mathbf{1}_I}(\chi)|^2 = (7/\vartheta)^d M(\vartheta^d - M)$, hence $f_{B_0}(I) \ge (\vartheta^d - M)/(7^d - M)$ (which is `0` on $P_d(\vartheta)$).
5. **Exact $A_0^+ / A_0^-$ sign-flip threshold (`exp121`):** $\max_{\chi \in A_0} w(\chi)/2^d = 4^{d-1}\cdot 4\cos^2(3\pi/7)/2^d$ crosses `1` between $d=4$ (`0.7922`, `|A0+| = 0/1776`) and $d=5$ (`1.5845`, `|A0+| = 330/13682 = 2.41%`), growing to `3.1690` (`3.92%`) at $d=6$ and `6.3380` (`6.12%`) at $d=7$.

## 2. Certified Margin vs `(3/7)^d` Gate (`evaluate.py` / `gate_result.json`)

| $d$ | Concavity $r_d(1-r_d)/\vartheta^d$ | Rounding $r_d/(2\vartheta^d)$ | $\Psi_d$ concavity | **Certified envelope** | $(3/7)^d$ baseline | Gate |
|---:|---:|---:|---:|---:|---:|:---:|
| 1 | `6.533e-2` | `4.788e-2` | `3.492e-2` | `6.533348e-2` | `4.285714e-1` | fail |
| 2 | `6.240e-4` | `3.142e-4` | `6.109e-4` | `6.239597e-4` | `1.836735e-1` | fail |
| 3 | `6.838e-3` | `7.083e-3` | `4.079e-4` | `7.082718e-3` | `7.871720e-2` | fail |
| 4 | `1.065e-3` | `6.281e-4` | `1.268e-4` | `1.065028e-3` | `3.373594e-2` | advisory fail |
| 5 | `1.345e-4` | `1.173e-3` | `1.072e-5` | `1.172628e-3` | `1.445826e-2` | **FAIL (12.3x short)** |
| 6 | `1.874e-4` | `1.920e-4` | `2.097e-6` | `1.919658e-4` | `6.196398e-3` | **FAIL (32.3x short)** |
| 7 | `2.865e-5` | `1.683e-5` | `1.098e-7` | `2.865398e-5` | `2.655599e-3` | **FAIL (92.7x short)** |

*(Even plugging in exact $\alpha(C_7^d) = 3, 10, 33$ at $d=1,2,3$ gives rounding defects `0.04788, 0.04574, 0.04816`, still below `(3/7)^d`.)*

## 3. What Is Numerical & Killed (Do Not Submit as Species 1 Passes)

1. **Symmetry-reduced RLT-2+Shor/PSD (`+ C x C`, `+ edge=0`) — auto-rejected degree-2 family (Buckets 20, 25, 26):**
   - `C_5` calibration (`+ C x C`): `max_Phi = 0.527864` ($d=1$), `1.000000` ($d=2, 3$); `max_Psi = 0.909830` ($d=1$), `1.000000` ($d=2, 3$).
   - `C_7` (`+ C x C`, dual stationarity $\le 1.21\times 10^{-13}$, gap $\le 2.89\times 10^{-15}$ for $d\le 3$):
     - $d=1$: `1-max_Phi = 0.493959`, `1-max_Psi = 0.048917`, `min_E_edge = 0.445042`, `edge=0` infeasible.
     - $d=2$: `1-max_Phi = 0.328904`, `1-max_Psi = 0.061918`, `min_E_edge = 0.266986`, `edge=0` infeasible.
     - $d=3$: `1-max_Phi = 0.060644` (already $< (3/7)^3 = 0.078717$), `1-max_Psi = 0.016292`, `min_E_edge = 0.044352`, `edge=0` infeasible.
     - $d=4, 5, 6, 7$: **all three collapse to `0.000000`** even with `edge=0` imposed.
   - Explicit `a_0 = c` conditional witnesses $p = a/c \in P_d(\vartheta)$ ($p_0 = 1$, $p|_{N(0)} = 0$, $\hat{p} \ge 0$) exist for all $d=4..7$, with maximum through-origin subcube sums strictly below $(3, 10, 33)$ (`k1 <= 2.608`, `k2 <= 7.440`, `k3 <= 22.451`).
2. **Coupled `(x, g, y)` Fourier-moment LP (Bucket 21/22):**
   - Imposing all 5 global Parseval/positivity inequalities (`A`, `C`, `D`, `||x+g||^2`, `<x, y-x> >= 0`) gives `max_Phi = 1.000000`, `max_Psi = 1.000000`, `min_E_edge = 0.000000` for **all** $d = 1..7$ (up to $10^{-15}$ roundoff).
3. **Empirical staged record codes — NOT certified all-$7^d$-coordinate bounds:**
   - All 5 staged witnesses verify exact zero-conflict independence, `Phi = 1`, `Psi = 1`, `E_edge = 0`, and `E_B0 / RHS = 1.0000` (since $Q(\mathbf{1}_I) = M$ identically).
   - Their empirical $B_0$ fractions exceed `(3/7)^d`, but these are measurements on 5 specific codes with $M < \vartheta^d$, **not** bounds over all $7^d$-coordinate points (and the exact certified $B_0$ floor given $M$ is strictly below `(3/7)^d` at every $d$):

| Witness | $d$ | $M$ | $\Phi / \Psi / E_{\text{edge}}$ | Empirical $B_0$ | Certified $B_0$ floor given $M$ | $(3/7)^d$ | $A_0^+$ share |
|:---|---:|---:|:---:|---:|---:|---:|---:|
| `d4_108` | 4 | 108 | `1 / 1 / 0` | `0.07250` | `0.005736` | `0.033736` | `0.0000` |
| `d5_367` | 5 | 367 | `1 / 1 / 0` | `0.06058` | `0.002125` | `0.014458` | `0.0175` |
| `d6_1109` | 6 | 1109 | `1 / 1 / 0` | `0.04435` | `0.001926` | `0.006196` | `0.0680` |
| `d7_3670` | 7 | 3670 | `1 / 1 / 0` | `0.01749` | `0.000920` | `0.002656` | `0.0829` |
| `d7_3686` | 7 | 3686 | `1 / 1 / 0` | `0.02046` | `0.000900` | `0.002656` | `0.0882` |

## 4. Reproduce
```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w22"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/evaluate.py" > "$DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/script.py"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py \
  --manifest "$DIR/manifest.json" --json-out "$DIR/gate_result.json"
```
