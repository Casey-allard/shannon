# r2_p3_w26 — Global Integer-$M$ Entropy-Defect $\Delta_d$ Lower Dual (`d=4..7`)

## Verdict: **KILLED / Negative Result** (`is_candidate: false`, `gate_passed: false`)

Replacing $|I| = \vartheta^d$ with integer $M = \lceil \vartheta^d \rceil$ does **not** give a non-trivial (beating $(3/7)^d$ at `d=5,6,7`), $C_5$-null-separated (`<= 1e-9` at `d=4..7`) lower bound on the optimal-face entropy defect
$$\Delta_d(p) = \frac{H(p) - d \log \vartheta}{d}$$
at `d=4..7`.

**Structural obstruction (exact arithmetic):** $\vartheta(C_7)$ satisfies the monic cubic $t^3 + 7t^2 - 49t + 49 = 0$ (verified to `1.75e-135`), while $\vartheta(C_5)^d = 5^{d/2}$ is an exact integer at even `d` (`d=4: 25`, `d=6: 125`) but **irrational at odd `d`** (`d=5: 25√5 ≈ 55.9017`, `d=7: 125√5 ≈ 279.5085`). Any rounding effect driven solely by $M = \lceil \vartheta^d \rceil > \vartheta^d$ (or by rationality at odd `d`) therefore fires even **more strongly** on $C_5$ at `d=5, 7` (because $\vartheta(C_5)^{-d} \gg \vartheta(C_7)^{-d}$), violating Gate v8's `c5_control` (`<= 1e-9`).

---

## Summary Table (`d = 4..7`, nats/coord)

| `d` | `(3/7)^d` target | A: `ceil` / atom-cap (`C7` / `C5`) | B: support-size (`C7` / `C5`) | C: `P_d(ceil)` `Delta_inf` (`C7` / `C5`) | D: Galois LP `R_d` rational-only (`C7` / `C5`) | E: `floor` gap `eta_d` (`C7` / `C5`) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | `3.373594e-2` | `1.743374e-3` / `0` | `5.912390e-4` / `0` | `5.146306e-3` / `-1.11e-16` | `1.324643e-1` / `0` | `3.142512e-4` / `0` |
| 5 | `1.445826e-2` | `2.853014e-5` / **`3.513819e-4`** | `2.769804e-5` / **`3.338091e-4`** | `7.022244e-5` / **`5.379990e-4`** | `3.557865e-2` / **`3.252319e-3`** | `4.696021e-4` / **`3.252319e-3`** |
| 6 | `6.196398e-3` | `6.098350e-5` / `0` | `4.283876e-5` / `0` | `1.311419e-4` / `0` | `3.672408e-2` / `0` | `6.400088e-5` / `0` |
| 7 | `2.655599e-3` | `2.747777e-5` / **`2.509871e-4`** | `9.158486e-6` / **`1.757649e-4`** | `5.304171e-5` / **`3.247052e-4`** | `1.465341e-2` / **`3.389262e-4`** | `4.809980e-6` / **`2.601302e-4`** |

---

## Classification of Results

### Proved (written proof + exact/high-precision verification)
- **Formulation A (uniform / atom-cap $p \le 1/M$ on $F_d$):** $\Delta_d^{\mathrm{ceil}} = \frac{1}{d}\log(\lceil\vartheta^d\rceil / \vartheta^d)$. Exact Rényi-$\infty$ tightness attained by $p_\varepsilon = (1-\varepsilon)p_1^{\otimes d} + \varepsilon U_d \in F_d \cap \{p \le 1/M\}$ (`p_eps(0) = 1/M`). Fails `(3/7)^d` by `19.4x–506.8x` on $C_7$ and fails $C_5$ null-separation at `d=5, 7`.
- **Formulation B (support size $|\operatorname{supp}(p)| \ge M$, $\|p\|_\infty \le \vartheta^{-d}$):** $\Delta_d^{\mathrm{supp}} = \frac{\{\vartheta^d\}\log(1/\{\vartheta^d\})}{d\vartheta^d}$. Fails `(3/7)^d` by `57.1x–521.9x` on $C_7$ and fails $C_5$ null-separation at `d=5, 7`.
- **Formulation D reduction lemma:** On $F_d$, $\|p\|_\infty \le \vartheta^{-d}$, and $\lceil\vartheta^d\rceil/\vartheta^d < 2$ for all $d \ge 1$ on both $C_5$ and $C_7$. Therefore every $p \in F_d^{(M)} := F_d \cap \frac{1}{M}\mathbb{Z}_{\ge 0}^{q^d}$ with $M = \lceil\vartheta^d\rceil$ satisfies $Mp_x \in \{0,1\}$, so $p = \frac{1}{M}\mathbf{1}_S$ ($|S| = M$) and $p$ is rational, hence Galois-closed ($p \in P_{0,\mathrm{Gal}}(C_q^{\boxtimes d})$).

### Computer-assisted (140-digit Decimal arithmetic, primal & dual feasibility checked)
- **Formulation D emptiness on $C_7$ for `d=1..40`:** Exact 140-digit 3-eq Galois LP (`min_primal > 0`, `min_dual_slack >= -1e-141`) gives $M_{\mathrm{Gal}}(d) = 1/C_0^{\mathrm{LP}}(d) > \lceil\vartheta(C_7)^d\rceil$ at **every** $d = 1..40$ (e.g., `d=4..7`: `205.8000 > 122`, `480.2000 > 402`, `1662.2308 > 1334`, `4902.0417 > 4425`), proving $F_d^{(\lceil\vartheta^d\rceil)} = \emptyset$ for all $d = 1..40$.
- **Why Galois LP `R_d` itself is killed:** (1) invalid for irrational $p \in F_d$ (e.g. $p_1^{\otimes d}$, $p_H \otimes p_1$), (2) fails $C_5$ null-separation at odd `d=5, 7` (`R_5 = 3.252319e-3`, `R_7 = 3.389262e-4`), (3) decays to `0` (`d=40`: `R_40 = 2.996759e-8`), and (4) actual $0$-$1$ independent sets $I$ have $p_I \notin F_d$ (nonzero $B_0^d\setminus\{0\}$ energy excess).
- **Minimal polynomial of $\vartheta(C_7)$:** $t^3 + 7t^2 - 49t + 49 = 0$ (`max_root_residual = 1.75e-135`; conjugates `3.317667`, `1.274127`, `-11.591794`).

### Numerical (float64 LP with independent primal/dual residuals)
- **Formulation C ($B_d$-symmetric $P_d(M^{1/d})$, $x \in [0,1]$, $\sum x = M$, $B_0 = 0$, $y \le 1$):** Valid certified all-coord bound $\Delta_\infty = -\log(\max p_0)/d - \log\vartheta$ (`eq_res <= 4.55e-13`, `ub_viol <= 4.44e-16`, `min_dual_slack >= -1.47e-12`, `duality_gap <= 6.93e-14`; matches full dense LP at $C_7$ `d=1..3` and $C_5$ `d=1..4` to `<= 1.79e-15`). Empty at `d=1`; beats `(3/7)^d` at $C_7$ `d=2` (`0.417379 > 0.183673`, volume squeeze); fails `(3/7)^d` by `6.6x–205.9x` at `d=4..7` and fails $C_5$ null-separation at `d=5, 7`.

### Killed
- Replacing $|I| = \vartheta^d$ with integer $M = \lceil\vartheta^d\rceil$ does not rescue the all-$F_d$ entropy-defect lower dual. Closest prior buckets: `9, 10, 12, 20, 21, 25, 27`.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
```

Runtime: `~0.51s` on CPU.
