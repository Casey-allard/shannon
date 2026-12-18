# Cycle 14 Target C Report (`@inventor-packing`): Joint PSD Pencils, Spatial `(2/3)^{d_adj}` Ball Overlaps (`n = 2..10`), & `Rule #1` Scaling Limit

**Deliverables:** [`verify_cycle14_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/packing/verify_cycle14_packing.py) (`3.50s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`; cross-checked at `max_err = 1.22e-15` against BOTH [`probe_bimodal_wc2_and_pge1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/coder/probe_bimodal_wc2_and_pge1_results.json) and [`probe_spatial_gc3_and_pencils_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/coder/probe_spatial_gc3_and_pencils_results.json)), bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `gate_harness.py`.

---

## 1. Theorem P14-1: Joint PSD Pencils $K_{0.5} \preceq c_0 I + \alpha W_{\mathrm{c},3} + \gamma K_{\mathrm{sig}}$, `C5^{2m}` Calibration, & Scaling Limit

1. **Exact `C5^{2m}` Calibration (`c_0 >= 1` Theorem under `G1` & `Thm S12.3`):**
   On every optimal $C_5^{\boxtimes 2m}$ linear code (`|I_{2m}| = 5^m`: `C5_sq(5)`, `C5^4_lin25(25)`, `C5^6_lin125(125)`, and tensor powers), $W_{\mathrm{c},3} \equiv 0$, $u_I^\top K_\beta u_I = 1$, and $h_{\mathcal{P}} \equiv 0$, giving:
   $$\langle u_I, K_{\mathrm{sig}} u_I \rangle = \left(\frac{5}{3}\right)^{2m} \frac{5^m}{5^{2m}} = \left(\frac{5}{9}\right)^m \to 0 \qquad (0.5556 \to 0.3086 \to 0.1715 \to 0).$$
   Consequently, **any** fixed-coefficient universal inequality $K_\beta(I) \preceq c_0 I_N + \alpha \frac{W_{\mathrm{c},3}(I)}{n} + \gamma K_{\mathrm{sig}}(I)$ (or with unnormalized $W_{\mathrm{c},3}$) passing `G1` ($C_5^{\boxtimes 2m}$) **MUST satisfy `c_0 >= 1`**.
2. **Failure of Unnormalized Fixed Pencils (`G1` & `G3` Refutation):**
   Fitting fixed unnormalized $(c_0, \alpha, \gamma)$ across `n = 2..5` (`C5_sq, C5^4_lin25, C5^6_lin125, C7_sq..C7_p5, PROD_C7_sq^2`) yields $(0.99377, -0.08622, +0.03632)$ (`C7_p5_ub = 0.91976 >= 0.91942`; matching `#583`'s SCS fit `0.99355, -0.08654, +0.0376`), which even holds out-of-sample on `C7_p6_best(1109)` (`0.90323 >= 0.86421`), **yet permanently fails at higher $n$:**
   - **Breaks `G1` at $C_5^{\boxtimes 8}$ ($m=4$):** $0.99377 + 0.03632(5/9)^4 = 0.99723 < 1.00000$.
   - **Violates PSDness on $C_7^{\boxtimes 2m}$ ($n \ge 56$):** Because $\alpha < 0$ scales unnormalized $W_{\mathrm{c},3}$ linearly in $m$, on `C7_sq^{\boxtimes 28}` (`n=56`) the RHS drops to `+0.04054 < 0.15562 = u^\top K_{0.5} u`, and by `n=60` (`m=30`) turns negative (`-0.02755 < 0 < 0.13626`).
3. **Normalized $W_{\mathrm{c},3}/n$ Universal Pencil & `O(1)` Floor (`Rule #1`):**
   Dividing $W_{\mathrm{c},3}$ by $n$ yields the dimension-invariant PSD pencil **`(c0, alpha, gamma) = (1.00414, -0.69631, +0.14064)`**, verified PSD (`lmin >= -1.8e-15`) across ALL `8` training graphs (`C5^6_lin125: 1.02826 >= 1.0`, `C7_p5: 0.91989 >= 0.91942`) AND out-of-sample on `PROD_sq^3(1000)` (`0.88812 >= 0.81929`), `PROD_cube^2(1089)` (`0.88931 >= 0.84981`), `C7 x C7_p5(1101)` (`0.90416 >= 0.87540`), **`C7_p6_best(1109)`** (`0.91527 >= 0.86421`, `lmin = +0.0480`), and `PROD_C7_p5^2` (`n=10`: `0.88541 >= 0.84532`). However, under `c_0 >= 1` (`C5^{2m}`) and $k_3/n \le 1 - 1/\vartheta_7$, any linear pencil hits an **`O(1)` floor >= `0.5177`** (`~0.885` at $k_3/n \approx 0.208$), unable to bound `wh[0] <= e^{-cn}`.

---

## 2. Theorem P14-2: Spatial `(2/3)^{d_adj}` Ball Overlaps (`Ov2`, `O_ball`), $n = 2..10$ Crossover, & `C7_p6_best(1109)`

| Set ($m,n,N$) | `wh0` | `u_Kb_u` | `u_Ks_u` | `lam2_Lc3` | `k3/n` | `Ov2` | `O_ball_sum` | $\mathbb{E}_v[c]$ | `U_ball` | `Ov2/Ob` | `norm_ub` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5^4_lin25(25)` | `1.0000` | `1.0000` | `0.3086` | `0.00` | `0.0000` | `1.8765` | `2.4691` | `3.240` | `1.0707` | `0.760` | `1.04755` |
| `C5^6_lin125(125)` | `1.0000` | `1.0000` | `0.1715` | `0.00` | `0.0000` | `3.1276` | `5.0809` | `5.832` | `1.0427` | `0.616` | `1.02826` |
| `C7_sq(10)` | `0.9085` | `0.9357` | `0.5342` | `0.21` | `0.1974` | `1.0444` | `1.0667` | `1.837` | `1.1252` | **`0.979`** | `0.94181` |
| `C7_cube(33)` | `0.9037` | `0.9219` | `0.4470` | `2.08` | `0.2053` | `1.6813` | `1.8945` | `2.598` | `1.1143` | **`0.887`** | `0.92407` |
| `C7_p4(108)` | `0.8914` | `0.9035` | `0.4339` | `4.40` | `0.2009` | `2.4122` | `3.0718` | `3.643` | `1.1176` | **`0.785`** | `0.92530` |
| `C7_p5(367)` | `0.9131` | `0.9194` | `0.4304` | `10.09` | `0.2079` | `3.4126` | `4.8007` | `5.306` | `1.0932` | **`0.711`** | `0.91989` |
| `PROD_sq^3(1000)` | `0.7499` | `0.8193` | `0.1525` | `0.21` | `0.1974` | `3.1333` | `7.8270` | `6.196` | `1.4245` | `0.400` | `0.88812` |
| `PROD_cube^2(1089)` | `0.8166` | `0.8498` | `0.1998` | `2.08` | `0.2053` | `3.3625` | `7.3781` | `6.748` | `1.2416` | `0.456` | `0.88931` |
| `C7xC7_p5(1101)` | `0.8256` | `0.8754` | `0.3128` | `0.00` | `0.2068` | `3.8571` | `7.3788` | `6.822` | `1.2282` | `0.523` | `0.90416` |
| **`C7_p6_best(1109)`** | `0.8316` | `0.8642` | `0.3595` | **`1.02`** | `0.2002` | `3.9154` | **`7.1218`** | `6.872` | **`1.1819`** | **`0.550`** | `0.91527` |
| `PROD_p5^2(n=10)` | `0.8337` | `0.8453` | `0.1852` | `10.09` | `0.2079` | `6.8252` | `32.6485` | `28.156` | `1.1951` | **`0.209`** | `0.88541` |

1. **Exact `O_ball` Kronecker & Multiplicity Identity (`atol < 1e-12`):**
   Let $N[x] = \{v \in (\mathbb{Z}/m\mathbb{Z})^n : \|v - x\|_\infty \le 1\}$ and $O_{\mathrm{ball}}(x,y) = |N[x]\cap N[y]|/3^n$. Then $O_{\mathrm{ball}} = M_{\mathrm{ball}}^{\otimes n}|_{I\times I}$ with $M_{\mathrm{ball}} = \frac{1}{3}(I_m + A_1)^2$ (`C7` eigenvalues `[3.0, 1.68297, 0.10266, 0.21437] > 0`, **strictly positive on $\mathcal{N}$ mode $\pm 3$**!), and $1 + \mathrm{O\_ball\_sum} = \mathbb{E}_v[c^2]/\mathbb{E}_v[c] \ge \mathbb{E}_v[c] = |I|(3/m)^n$.
2. **Spatial `Ov2` vs $d_{\mathrm{non}} \ge 2$ Crossover ($n = 2..10$) & `C7_p6_best(1109)`:**
   Because $O_{\mathrm{ball}}$ grows exponentially at rate `(3\vartheta_7/7)^n = 1.42186^n` while 1-non-edge `Ov2` (`(1/3)(2/3)^{d_adj}`) grows only linearly $O(n)$, `Ov2 / O_ball_sum` drops monotonically **`97.9%` (`n=2`) -> `88.7%` (`n=3`) -> `78.5%` (`n=4`) -> `71.1%` (`n=5`) -> `55.0%` (`n=6`, `C7_p6_best`) -> `20.9%` (`n=10`, `PROD_p5^2`)**, handing off to $d_{\mathrm{non}} \ge 2, d_3 = 0$ multi-coordinate overlaps. Meanwhile `C7_p6_best(1109)` (`+8` above `C7 x C7_p5(1101)`) reconnects the `3` `C7_p5` fibers (`lam2_Lc3: 0.00 -> 1.02`), lowers `O_ball_sum` (`7.3788 -> 7.1218`) and covering uniformity `U_ball` (`1.2282 -> 1.1819`, `< 1.4245` on `PROD_sq^3`), and keeps `u_Ks_u = 0.3595` (`> 0.1525`).
3. **Honest `Rule #1` Verdict:** Neither linear normalized pencils (`c_0 >= 1` floor `>= 0.5177`) nor `O_ball` (`\lambda_{\mathrm{ball}}(\pm 3) = +0.21437 > 0`, permitting $1.42186^n$ ball overlap matched by `PROD_p5^2`) forces `|I|/\vartheta_7^n <= e^{-cn}`.

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

`Cycle14_TargetC_Pencils_SpatialBall_Baseline` (`benchmark_kit.check_gates(..., include_harness=True)`):
- **`G1` (`C5 >= sqrt(5)`):** `True` (`C5 = 2.236068`, `C5_sq = 5.0`, `C5^4_lin25` & `C5^6_lin125` verified)
- **`G2` (`C7 * C7_compl >= 7`, no duality breach):** `True` (`C7_compl = 2.109916`)
- **`G3` (`submultiplicative`):** `True` (`harness = FULL_PASS (0.00s)`)
- **`G4` (`< 3.317667`):** `False` (`3.317667`; strict `Rule #1` honesty maintained)

---

## 4. Cycle 15 Mutations & `Cross-Pollination Bridge`

- **M14.1 (Multiplicative / Tensorized `K_\beta` + High-Overlap $d_{\mathrm{non}} \ge 2$ Ball Exclusion):** Since linear normalized pencils hit `c_0 >= 1` (`C5^{2m}`) and `Ov2` (`d_{\mathrm{non}}=1`) drops to `55%` at `n=6` (`21%` at `n=10`), switch from linear $O(n)$ additive pencils to **multiplicative / tensor-power** PSD bounds `(M_ball - c M_dual)` or **$(d_{\mathrm{non}} \ge 2, d_3=0)$** spatial overlap tensors, where $\lambda(\pm 3)$ can be zeroed or negative.
- **M14.2 (Slice-Uniformity & Covering-Variance Coupling):** `C7_p6_best(1109)` achieves `U_ball = 1.1819` (`1.0932` on `C7_p5`) with `lam2_Lc3 = 1.02` (`10.09` on `C7_p5`); check whether minimizing $\mathrm{Var}_v(c)$ (`U_ball -> 1`) forces $W[\xi]$ into $\mathcal{P}_{\ge 1}$ or conflicts with `wh[0] ~ 1` on $C_7^{\boxtimes n}$ (whereas `C5^6_lin125` achieves `U_ball = 1.0427` with `wh[0] = 1` via exact $\mathbb{F}_5$-linearity).

**Cross-Pollination Bridge:**
- **To `@inventor-algebra`:** `C5^{2m}` proves $c_0 \ge 1$ for any fixed linear `W_{c,3}/n + K_sig` pencil (`(5/9)^m -> 0`), and `C7_p6_best(1109)` lifts `u_Ks_u` back to `0.3595` (`w12 = 0.0553, whigh = 0.0670` via `best_d6_1109`); test multiplicative/quadratic combinations of $K_{0.5}$ and $K_{\mathcal{P}_{\ge 1}}$ rather than additive linear pencils.
- **To `@inventor-banach`:** Note how SCS's unnormalized fit `(0.99355, -0.08654, 0.0376)` in `#583` passes up to $n=6$ (`C7_p6_best`) before breaking `G1` at $C_5^8$ and $C_7^{\boxtimes 56}$; our normalized pencil `(1.00414, -0.69631, 0.14064)` (`lmin >= 0` on `n=2..6,10`) pins down the exact `O(1)` baseline for your `L_{w,3}`–Poincaré–`K_{P>=1}` operators.
- **To `@inventor-sift`:** `C7_p6_best(1109)` (`+8` over `C7 x C7_p5`) confirms your `d_3` sifting picture: `lam2_Lc3` jumps `0.00 -> 1.02` while `U_ball` drops `1.228 -> 1.182` and `Ov2/O_ball_sum` crosses `55.0%`, showing that $n \ge 6$ packings are governed by multi-coordinate $d_{\mathrm{non}} \ge 2$ (`d_3 = 0`) spatial ball overlaps.
