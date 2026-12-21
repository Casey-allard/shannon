# `r2_p1g4_w5` — Continuous-Torus `(R/3.5Z)^d` Exact Rational Slack, Rigidity & Signed-Energy Test

**Pod:** `pod1_transplant` / **Subteam:** `g4_hyperbolic_and_torus`  
**Status:** `computer-assisted (exact arithmetic)` (not an upper-bound candidate: `is_candidate: false`, `gate_passed: false`).  
**Closest closed buckets:** `1, 10, 12, 21, 33` (volume/packing, Cohn–Elkies/Schrijver $\vartheta'$, additive energy, `g`-Parseval, continuous-torus rearrangement).

---

## Core Verdict

Continuous off-grid packing freedom in $T_{3.5}^d = (\mathbb{R}/3.5\mathbb{Z})^d$ **is abundant at $d=4$ and $d=6$** (and near-rigid at $d=5$), and **signed density/energy functionals sharply distinguish off-grid packings from their on-grid half-lattice twins** (`E_K5_prod` and `E_K7_prod` drop strictly below `0`, Brillouin-zone unit-cube Parseval share drops on all 5 witnesses, Nyquist aliasing at `k=7` collapses). **However, continuous off-grid freedom cannot beat $\vartheta(C_7)^d$ or separate continuous vs discrete asymptotic packing limits:**
1. **Exact cardinality lock (Theorem 1):** $\alpha_{\text{cont}}(T_{3.5}^d) = \alpha(C_7^{\boxtimes d})$ for all $d \ge 1$.
2. **Exact continuous Cohn–Elkies floor (Theorem 2):** $\mathrm{CE}_{\text{cont}}(T_{3.5}^d) \ge \vartheta(C_7)^d$ for all $d \ge 1$, with exact equality at $d=1$ (degree $K=5$ alias-split) and strictly looser finite-$K$ bounds at $d=2$ (`11.013948` at $K=8$ vs $\vartheta(C_7)^2 = 11.006916$).

---

## 1. Proved (`proved (written proof)`)

- **T1 (Cardinality equivalence):** For every $d \ge 1$ and $\alpha \in \mathbb{R}^d$, $u_\alpha(x) = \lfloor 2x + \alpha \rfloor \bmod 7$ maps any valid continuous packing ($d_\infty \ge 1$) in $T_{3.5}^d$ injectively into a discrete independent set of $C_7^{\boxtimes d}$ of the same size (since $\|2x_j - 2y_j\|_{T_7} \ge 2$ and fractional-part differences lie in $(-1,1)$).
- **T2 (Discrete-restriction floor for continuous CE):** Any Bochner-positive continuous Cohn–Elkies function $f$ on $T_{3.5}^d$ ($f(0)=1$, $\hat f(k)\ge 0$, $f(x)\le 0$ for $\|x\|_\infty \ge 1$) restricts via $g(u)=f(u/2)$ to a valid discrete CE function on $\mathbb{Z}_7^d$ with $\hat g(r) = \sum_{k\equiv r\pmod 7}\hat f(k)\ge 0$ and $\hat g(0)\ge \hat f(0)$, hence $\mathrm{CE}_{\text{cont}}(T_{3.5}^d) \ge \vartheta'(C_7^{\boxtimes d}) = \vartheta(C_7)^d$.
- **T3 (First-order linear rigidity):** Around $x_i^{(0)}=u_i/2$, every pair with a unique distance-2 separating coordinate $a$ ($u_{j,a}-u_{i,a}\equiv +2\pmod 7$) forces $\delta_{j,a}-\delta_{i,a}\ge 0$. Thus every SCC of the unique-coordinate $+2$ contact graph shifts rigidly, and any directed cycle of length $L$ and winding $w = 2L/7 > 0$ certifies zero local cube expansion ($\Delta=0$) and zero period compression ($\eta=0$).
- **T4 (Unit-cube alias collapse):** $\sum_{m\in\mathbb{Z}}\operatorname{sinc}^2(2(r+7m)/7) = \cos^2(\pi r/7)$, identifying the Bucket-21 discrete $g$-Parseval weight $w(r)=4\cos^2(\pi r/7)$ as the exact alias-collapsed projection of the continuous unit-cube occupancy $y = 1_{(-1/2,1/2)^d} * \mu_S$ on $T_{3.5}^d$.

---

## 2. Exact Arithmetic (`computer-assisted (exact arithmetic)`)

All five staged benchmarks verified at `0` discrete conflicts; all chosen off-grid packings verified over **100% of pairs** via exact scaled-integer arithmetic (equivalent to exact `fractions.Fraction`, with independent `Fraction` spot-checks):

| Witness | `M` | `d` | SCC Counts per Axis | Chosen Exact Off-Grid Config | Off-Grid Vertices | `tight (d=1)` Before→After | Distinct `d_∞` | `denom` | Distinct Valid `floor(2x+α)` IS | Jamming Cycles (len, w) |
|---|---:|---:|---|---|---:|---|---:|---:|---:|---|
| `d4_108` | 108 | 4 | `[1, 108, 1, 108]` | `multi_axis_dag` `[1,3]` | `108/108` | `1512 → 705` | `69` | `31536` | `5` (`all 0-cf`) | ax 0,2: `(14,4)` |
| `d5_367` | 367 | 5 | `[1, 1, 1, 2, 1]` | `sink_slide_1_4` `[3]` | `1/367` | `12552 → 12539` | `4` | `2` | `2` (`all 0-cf`) | ax 0–4: `(14,4)` |
| `d6_1109` | 1109 | 6 | `[1, 1, 1, 1, 958, 1]` | `best_axis_dag` `[4]` | `1109/1109` | `84813 → 56946` | `32` | `44` | `4` (`all 0-cf`) | ax 0–5: `(7,2)` |
| `d6_1118_c1` | 1118 | 6 | `[1013, 2, 2, 12, 4, 11]` | `best_axis_dag` `[0]` | `1118/1118` | `84496 → 65137` | `113` | `152` | `5` (`all 0-cf`) | ax 0,1,3,5: `(14,4)`; ax 2,4: `(7,2)` |
| `d6_1118_c2` | 1118 | 6 | `[1006, 2, 2, 11, 1, 1]` | `best_axis_dag` `[0]` | `1118/1118` | `84421 → 64924` | `155` | `212` | `5` (`all 0-cf`) | ax 0,1,2,5: `(14,4)`; ax 3,4: `(7,2)` |

*New $d=6$ finding:* Unlike near-rigid `d5_367` (SCC `[1,1,1,2,1]`), all three $d=6$ records admit **all-vertex (`100%`) off-grid condensation-DAG shifts**! On `d6_1118_c1`, axis 0 splits into `1013` SCCs (`[72, 19, 17, 1, ...]`); on `d6_1118_c2`, axis 0 splits into `1006` SCCs (`[100, 14, 1, ...]`); on `d6_1109`, axis 4 splits into `958` SCCs (`[152, 1, ...]`). Shifting the best axis releases unique-tight edges on that axis (`2768→234`, `1916→127`, `1887→134`) while transferring contact load to other axes (raising their unique-tight counts and locking e.g. `d6_1118_c1` axis 1 `sccs: 2→1`).

---

## 3. Numerical (`numerical`)

### Continuous vs Discrete Cohn–Elkies on $T_{3.5}^d$
- **`d = 1`:** Discrete optimal `f_7` (`modes 0,1,2`) exceeds `0` on `[1, 1.75]` (`f_7(1.75) = +0.033131`). Without alias modes, `K = 3` gives `3.384042943` (`+0.066376` above $\vartheta(C_7)$). Alias-splitting `c_2` between `k=2` and `k=5` (`t_2 = 0.10757434232607611`) produces an exact **$K = 5$ continuous optimal function** hitting $\vartheta(C_7) = 3.317667207394$ (`max_[1,1.75] = 0.0`, `min = -0.047982`, interior double root at `1.5`, `f_5(1.75) = -0.013158`). (By contrast, $C_5$ on $T_{2.5}$ already satisfies $f_5 \le 0$ on `[1, 1.25]` at $K = 1$.)
- **`d = 2`:** Because $f_5(1.25)^2 = +0.001412 > 0$, `f_5^{⊗2}` is not valid on $T_{3.5}^2$. Cutting-plane LPs stay **strictly above** $\vartheta(C_7)^2 = 11.006915699$:
  - `K=3`: `11.614703` (`1.055219×`)
  - `K=5`: `11.088125` (`1.007378×`)
  - `K=6`: `11.015969` (`1.000823×`)
  - `K=8`: `11.013948` (`1.000639×`)

### Signed Density / Energy Comparison (On-Grid $S_0$ vs Off-Grid $S_{\text{off}}$)

| Witness | `E_K5_prod` (on→off) | `E_K7_prod` (on→off) | `(1+E_K5)ϑ^d` vs `ϑ^d` | `E_gap_tent` (on→off) | `E_ov_0.60` (on→off) | `Brill_sinc_frac` (on→off) | `B0_raw_share` (on→off) | `Nyq k=7` (on→off) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | `0 → -0.027954` | `0 → -0.033568` | `117.77` vs `121.15` | `3.0613 → 3.0658` | `2.2739 → 2.1028` | `0.8507 → 0.8395` | `0.00782 → 0.00599` | `1.000 → 0.7463` |
| `d5_367` | `0 → -0.000194` | `0 → -0.000091` | `401.86` vs `401.94` | `4.7996 → 4.7997` | `3.7740 → 3.7724` | `0.81972 → 0.81970` | `0.01244 → 0.01246` | `1.000 → 0.9946` |
| `d6_1109` | `0 → -0.030632` | `0 → -0.034866` | `1292.66` vs `1333.51` | `6.7275 → 6.7652` | `5.5553 → 5.2761` | `0.7670 → 0.7563` | `0.01447 → 0.01799` | `1.000 → 0.6826` |
| `d6_1118_c1` | `0 → -0.016694` | `0 → -0.019802` | `1311.25` vs `1333.51` | `6.7441 → 6.7477` | `5.5910 → 5.3827` | `0.7683 → 0.7622` | `0.00634 → 0.00607` | `1.000 → 0.6479` |
| `d6_1118_c2` | `0 → -0.012436` | `0 → -0.014793` | `1316.93` vs `1333.51` | `6.7412 → 6.7445` | `5.5898 → 5.4416` | `0.7684 → 0.7639` | `0.00621 → 0.00592` | `1.000 → 0.8006` |

- `E_K5_prod` decreases **monotonically** with `shift_fraction` across `[0, 0.1, 0.25, 0.5, 0.75, 1.0]` on every witness.
- Because `K_5^{⊗d}` is PD, `E_K5_prod < 0` gives a *configuration-specific* upper bound $M \le (1+E_{K5})\vartheta(C_7)^d$ (strictly tighter than $\vartheta^d$ on $S_{\text{off}}$), **not** a universal bound on $\alpha(C_7^{\boxtimes d})$ (every $S_{\text{off}}$ has an on-grid twin $S_0$ with `E_K5_prod = 0`).
- `E_overlap_r=0.50` stays `0` (`<= 2e-17`) on all on-grid and off-grid packings (disjoint unit cubes).
- `Brill_sinc_frac` drops on all 5 witnesses (off-grid shifts always leak unit-cube Parseval mass from $|k_j|\le 3$ into alias shells $\max|k_j|\ge 4$); `B0_raw_share` moves **up** on `d6_1109` (`0.01447→0.01799`) and **down** on `d4_108`, `d6_1118_c1`, `d6_1118_c2`.

---

## 4. Killed / Refuted

- **Naive simultaneous multi-axis condensation-DAG shifting at $d=6$:** `all_movable_axes_dag` fails exact verification on `d6_1118_c1` (`9` violations, `min d_∞ = 19/20`) and `d6_1118_c2` (`13` violations, `min d_∞ = 13/14`), because shifting axis 0 transfers load onto multi-separated pairs on axes `1..5`.
- **Continuous off-grid packing as a route to break $\vartheta(C_7)^d$ or separate continuous vs discrete packing capacity:** Killed by T1 (exact floor-snap cardinality lock) and T2 ($\mathrm{CE}_{\text{cont}}(T_{3.5}^d) \ge \vartheta(C_7)^d$, with $d=2$ finite-$K$ bounds strictly above $\vartheta(C_7)^2$).
- **Local cube expansion ($\Delta > 0$) and torus period compression ($\eta > 0$) at $d=4, 5, 6$:** Killed locally on every giant SCC via exact verified directed `+2` cycles of length `7` (`w=2`) or `14` (`w=4`).

---

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod1_transplant/subteams/g4_hyperbolic_and_torus/r2_p1g4_w5/script.py
```
Outputs written to [`output.json`](output.json).
