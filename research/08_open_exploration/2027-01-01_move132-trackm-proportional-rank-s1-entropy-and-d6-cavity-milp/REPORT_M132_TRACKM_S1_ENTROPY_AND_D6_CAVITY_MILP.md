# Move 132 Report — Seam `S6` Track M (`d = 6`, Proportional Rank `θ = 1/2`), Seam `S1` Entropy Floor $\Delta_n(s)$, Cubic-Unit $\mathbb{Z}[2\cos\frac{2\pi}{7}]$ Phason Tori, & Exact `2^6`-Clique Cavity-MILP LNS

_Verified 2027-01-01 UTC. All scripts run single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Prior-art citations (diagnostic, explicit credit):**
  - [`trackm_simplex.py`](../2026-12-19_psd-signrank-and-trackm-nondnn/checks/trackm_simplex.py) & `trackm_simplex_results.json` (`d <= 5` Track M baselines).
  - [`06_A2_conv9_blueprint.md`](../2026-12-24_convocation9-post-move37-review-board-and-blackboard/memos/06_A2_conv9_blueprint.md) (Paradox 2 / `Conj T2-M3`: Move 37B suboptimal local minima vs Fekete `(1,0) × (5,3)` and `Unif × I_33`).
  - [`PROOF_NOTE_M91.md`](../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md) (exact $\mathbb{Q}(c)$ $u_1$-face bridge & continuum $s_0$ Parrilo $\mathcal{K}_1$ collapse).
  - [`W6_SP.md`](../../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SP.md) (`S1` interval entropy floor $\Delta_n(s) = (H(p^*) + \log m_n(s))/n$).
- **Verification artifacts:**
  - Track 1 (`51.96s PASS`, zero warnings): [`check_track1_trackm_d6_and_s1_entropy_floor.py`](checks/check_track1_trackm_d6_and_s1_entropy_floor.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`42.91s PASS`, zero warnings): [`check_track2_cubic_phason_and_d6_cavity_milp.py`](checks/check_track2_cubic_phason_and_d6_cavity_milp.py) · [`track2_results.json`](data/track2_results.json)

---

## 1. Theorem 132.1 — Seam `S6` Track M Proportional-Rank `θ = 1/2` Frontier & Complete `d = 6` Curve

Using separable tensor contractions only (`M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_p}^{\otimes k}`, zero dense matrices), **exact `C_5` calibration** verifies $\Psi_{2,1}(C_5) = 5.0$, $\Psi_{4,2}(C_5) = 25.0$, and $\Psi_{6,3}(C_5) = 125.0$ (`kkt <= 1.0e-13`).

### Complete `d = 6` Track M Curve (`k = 0..6`)

| $k$ | $\theta = k/6$ | $\Psi_{6,k}$ lower | Root $\Psi_{6,k}^{1/6}$ | $\log \Psi_{6,k}$ | Best Fekete LB | Gain vs Fekete | Best source | `kkt` | Support |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 0 | `0.000` | `1333.511977` | `3.317667` | `7.195571` | — | — | exact $\vartheta_7^6$ | `0` | — |
| 1 | `0.167` | `1276.420790` | `3.293560` | `7.151815` | `1276.420790` | `+5.3e-08` | `fek(1,0)x(5,1)` | `1.0e-10` | `11,956` |
| 2 | `0.333` | `1237.321265` | `3.276527` | `7.120704` | `1237.321265` | `+7.1e-10` | `fek(1,0)x(5,2)` | `2.8e-12` | `3,346` |
| 3 | `0.500` | **`1227.873077`** | **`3.272344`** | `7.113039` | `1227.873077` | `0.0` (`-4.1e-12`) | `fek(1,0)x(5,3)` | `2.8e-14` | `2,835` |
| 4 | `0.667` | `1221.590781` | `3.269547` | `7.107909` | `1221.590781` | `0.0` (`-4.1e-12`) | `fek(1,0)x(5,4)` | `2.9e-14` | `2,611` |
| 5 | `0.833` | `1217.583865` | `3.267757` | `7.104624` | `1217.583865` | `+8.4e-12` | `fek(1,0)x(5,5)` | `0` | `2,569` |
| 6 | `1.000` | `1120.000000` | `3.222575` | `7.021084` | — | — | `d6_M1120` | — | `1,120` |

- **Second differences of $\log \Psi_{6,k}$ (`k = 1..5`):** `[+0.012645, +0.023446, +0.002536, +0.001844, -0.080254]` — strictly **convex** across `k = 0..5`; the sole negative dip at `k = 5 -> 6` reflects `d6_M1120` sitting well below `1,200+`.
- **Proportional-rank `θ = 1/2` sequence (`Conj T2-M3`):**

| $(d, k)$ | $\Psi_{d,k}$ | Root | $\alpha_m \vartheta_7^m$ | Ratio $\Psi / (\alpha_m \vartheta_7^m)$ | $d$-th root | Gain vs Fekete | `C23` chord |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(2, 1)` | `10.317667` | `3.212113` | `9.9530` | `1.036639` | `1.018155` | `+0.364666` | `10.8117` |
| `(4, 2)` | `111.540304` | `3.249810` | `110.0692` | `1.013366` | `1.003325` | `+1.003372` | `116.8939` |
| `(6, 3)` | `1227.873077` | `3.272344` | `1205.0703` | **`1.018922`** | **`1.003129`** | `0.0` | `1263.8277` |

- **Takeaway on Track M:** Every single mixed `d = 6` optimum (`k = 1..5`) in our 9–13-start sweep locks to the **trivial `(1, 0) × (5, k)` Fekete product** (zero new `6`-way synergy beyond `d = 5`; e.g., `(6, 3)` locks to `vt_7 * 370.101339 = 1,227.873077`, `35.95` below the `C23` chord `1,263.83`). Also note `(3, 1)` improved slightly over `trackm_simplex_results.json` (`34.788180` vs `34.724871`, `+0.0633`). Honest caveat: `Psi` values are certified **lower bounds** on `1 / min_p p^T M p` (non-convex simplex QP), so locking to Fekete does not prove global optimality at `d = 6`.

---

## 2. Theorem 132.2 — Seam `S1` Global-Minimizer Entropy Floor $\Delta_n(s)$ (`n = 1..5`, `s ∈ (u_1, 1]`)

Exact **`C_5` calibration** across `n = 2, 4` and `s = 0.65, 0.80, 1.0` gives $1/m_n(s) = 5^{n/2}$ and $\Delta_n(s) = 0.0$ (`<= 1.1e-16`) everywhere.

### `C_7` Scaling Table — $\Delta_n(s) := \frac{1}{n}\big(H(p^*) + \log m_n(s)\big)$ (Root $m_n(s)^{-1/n}$ & Support Size)

| $s$ | $n = 1$ | $n = 2$ | $n = 3$ | $n = 4$ | $n = 5$ | Regime |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`0.56`** | `0.3288` (`3.3107`, s=`5`) | `0.2157` (`3.3120`, s=`21`) | `0.2534` (`3.3116`, s=`105`) | `0.2157` (`3.3120`, s=`441`) | **`0.2383`** (`3.3117`, s=`2205`) | Fluid product `21^2 × 5` |
| **`0.58`** | `0.3301` (`3.2837`, s=`5`) | `0.1973` (`3.2922`, s=`20`) | `0.2416` (`3.2893`, s=`100`) | `0.1973` (`3.2922`, s=`400`) | **`0.2239`** (`3.2905`, s=`2000`) | Fluid product `20^2 × 5` |
| **`0.60`** | `0.3305` (`3.2581`, s=`5`) | `0.1815` (`3.2746`, s=`20`) | `0.2312` (`3.2691`, s=`100`) | `0.1815` (`3.2746`, s=`400`) | **`0.0450`** (`3.2767`, s=`664`) | **Crossover at `n = 5` (`blur_IS`)!** |
| **`0.65`** | `0.1890` (`3.2121`, s=`4`) | `0.1467` (`3.2403`, s=`16`) | `0.0965` (`3.2351`, s=`52`) | `0.0641` (`3.2418`, s=`175`) | `0.0135` (`3.2667`, s=`441`) | Discrete-dominated (`-> 0`) |
| **`0.75`** | `0.2035` (`3.1429`, s=`4`) | `0.0622` (`3.2071`, s=`12`) | `0.0221` (`3.2169`, s=`37`) | `0.0094` (`3.2291`, s=`118`) | `0.0032` (`3.2612`, s=`383`) | Discrete-dominated (`-> 0`) |
| **`1.00`** | `0.0000` (`3.0000`, s=`3`) | `0.0000` (`3.1623`, s=`10`) | `0.0000` (`3.2075`, s=`33`) | `0.0000` (`3.2237`, s=`108`) | `0.0000` (`3.2579`, s=`367`) | Pure IS (`0` identically) |

- **Sharp `n = 5` phase transition pinned to $s \in (0.58, 0.60]$:**
  - At **`s = 0.60`**, `n = 5` breaks away from the `20^2 × 5` fluid product: root jumps `3.2746 -> 3.2767`, support drops `2,000 -> 664`, and **$\Delta_5$ plunges `0.1815 -> 0.0450`**!
  - At **`s = 0.56`** and **`s = 0.58`** (inside the `M91` fluid window `s ∈ (u_1 = 0.554958, 0.60)`), even blurred `I_367` cannot beat the `n = 2` fluid tensor products (`3.3120` and `3.2922`), leaving `Delta_5 = 0.2383` and `0.2239` (with `n = 2, 4` flat at `0.2157, 0.1973`).
  - Honest scope: this localizes the entire live `S1` window sharply to **$s \in (0.554958, 0.60)$**; note that proving $\liminf_n \Delta_n(s) > 0$ at $s = 0.58$ still requires ruling out higher-$n$ codes with rate $\ge 3.2922$. (Cross-check against `M91` `K_1` exact upper bounds at `n = 2, s = 0.58`: our primal `10.8383` vs `M91` `K_1` `10.8770` — a tight `0.36%` primal-dual bracket!)

---

## 3. Theorem 132.3 — 3D Cubic-Unit $\mathcal{O}_K = \mathbb{Z}[2\cos\frac{2\pi}{7}]$ Minkowski Phason Tori

Using exact integer multiplication matrices and exact integer adjugates in $\mathbb{Z}[x]/(x^3 + x^2 - 2x - 1)$ (zero floating-point inverses):

| $d$ | Moduli Tested | Pairs Screened | Best $(\alpha, M, \gamma)$ | Edges (0 → opt) | MIS (0 → opt) | Exact? | `+aug` IS | Benchmark |
| ---: | ---: | ---: | :--- | :---: | :---: | :---: | ---: | :--- |
| 3 | `172` (`M ∈ [33, 48]`) | `172` | `-6-2r+5r^2`, `M = 41` | `15 -> 13` | `29 -> 29` | yes | `29` | `alpha = 33` |
| 6 | `20` (`M ∈ [1050, 1380]`) | `1,600` | `-11-4r-r^2`, `M = 1163`, `g = 3` | `295 -> 295` | `973 -> 973` | polish | **`988`** | `d6_M1120 = 1120` |

- With just `20` cubic moduli (and **zero** shift improvement!), $\mathcal{O}_K$ immediately reaches **`988`** at `d = 6` — nearly tying Move 131's shifted `Z[i]` best of `993`, confirming the cubic-unit Minkowski ring is genuinely competitive with Gaussian `Z[i]` and well ahead of Kleinian `Z[omega]` (`911`).

---

## 4. Theorem 132.4 — Exact `HiGHS` `2^6`-Clique Cavity-MILP LNS Across 4 Independent `d = 6` Basins

Building **only** the `2^6`-clique constraints hitting $\ge 2$ free compatible vertices (`O(64 · |free|)`), with tiny tie-breaking jitter `|eps_i| < 1e-4` (`sum |eps_i| < 0.09 < 1`, mathematically preserving exact integer cardinality optimality) across 4 cavity types (2-axis slab, slice + band, Lee $L_1$ ball, max-slice targeting), `9s` per basin:

| Basin | `init_M` | `best_M` | $\Delta M$ | Solved / Iters | Plateau Drifts (`cur`) | Strict Imp. | `E_I` (`init -> best`) | `ax0_span` (`max`) |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | :---: | :---: |
| **`Z[i]_993`** | `993` | **`1,014`** | **`+21`** | `25 / 25` | `10` | **`10`** | `2.265 -> 2.196` | `5->10` (`8->14`) |
| **`I33xI33_1089`** | `1,089` | `1,089` | `0` | `24 / 46` | `17` | `0` | `1.518` | `33` (`132`) |
| **`I367xI3_1101`** | `1,101` | `1,101` | `0` | `49 / 50` | `49` | `0` | `1.647` | `12` (`367`) |
| **`d6_M1120`** | `1,120` | `1,120` | `0` | **`67 / 67`** | **`67`** | `0` | `1.804` | `129` (`129`) |

*(Honest note: `final_stats` in `track2_results.json` records the `best` witness rather than the plateau-drifted `cur`, so on the three `ΔM = 0` basins `final_stats == init_stats` by construction.)*

- **`Z[i]_993` jumped `+21` (`993 -> 1,014`) in just `25` cavities** while remaining remarkably unpolarized (`axis0_slices = [143, 148, 143, 146, 139, 149, 146]`, `max_axis_span = 14`), proving the exact `2^6`-clique cavity-MILP kernel works smoothly on non-polarized seeds.
- **`d6_M1120` survived `67 / 67` exact `55–130`-vertex cavity MILPs with `0` improvements** — upgrading Move 129's heuristic swap-rigidity audit to exact `HiGHS` cavity local optimality across all 4 cavity geometries!
- Every witness passed independent pairwise $C_7^{\boxtimes 6}$ verification (`overall_best_M = 1,120`, no new witness file written).

---

## 5. What Changes Next

- **Upper (`S1`):** Narrow all future entropy-floor / interval-bridge work squarely to **$s \in (u_1 = 0.554958, 0.60)$** (`s = 0.58` holds `Delta_5 = 0.2239` vs `s = 0.60` collapsing to `0.0450`!).
- **Upper (`S6` Track M):** At `d = 6`, every mixed point `k = 1..5` snaps to the trivial `(1, 0) × (5, k)` Fekete product (`Psi_{6,3} = 1227.873077`), showing no new 6-way Track M contraction at `d = 6` beyond `d = 5`.
- **Lower (`S4`):** Larger-window shifted cubic-unit $\mathcal{O}_K$ phason tori (`988` unshifted from just `20` moduli!) + longer multi-core `wick` `2^6`-clique cavity-MILP LNS starting from unpolarized `Z[i]_1014` and `O_K` seeds (when `r4` releases `wick` CPU) is the cleanest untested path to escape `d6_M1120`'s exact-cavity-locked basin toward `1,198`.
