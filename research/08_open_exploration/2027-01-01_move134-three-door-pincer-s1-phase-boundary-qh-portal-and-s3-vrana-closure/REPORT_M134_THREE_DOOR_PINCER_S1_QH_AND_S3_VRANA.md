# Move 134 Report — Three-Door Pincer: `S1` Critical Phase Boundary & Galois-Silent `C_9` Control · `S4` `Q_H` Portal Hybrid BLS + Exact Cavity-MILP · `S3` Exact Vrana Corner Poset Closure

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`20.69s PASS`, `0` warnings): [`check_track1_s1_phase_boundary_slope_and_c9.py`](checks/check_track1_s1_phase_boundary_slope_and_c9.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`52.16s PASS`, `0` warnings): [`check_track2_s4_qh_portal_and_cavity_milp.py`](checks/check_track2_s4_qh_portal_and_cavity_milp.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`1.72s PASS`, `0` warnings): [`check_track3_s3_vrana_corner_closure_and_nonconic.py`](checks/check_track3_s3_vrana_corner_closure_and_nonconic.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 (`Door 1` — Seam `S1` Phase Boundary $s_c(n)$, Envelope Slope $f_n'(s)$, & Galois-Silent $C_9$ Control)

### 1.1 Exact Envelope Slope Identity & `C_5` Zero-Slope Control (`computer-assisted (exact)` / `numerical`)
For $K_s = (I + s A_{C_p})^{\otimes d}$, the normalized envelope slope is $f_d'(s) := \frac{1}{d}\frac{p^\top (\partial_s K_s) p}{p^\top K_s p}$.
- **`C_5^2` exact control (`s ∈ {0.65, 0.70, 0.80}`):** `Psi = 5.000000`, `Delta = 0.000000`, `max |slope| = 0.00e+00`.
- **`C_7^2` central finite-difference check (`s = 0.570`, `h = 1e-5`):** `|analytic - fd| = 3.00e-11`.
- **Fundamental Theorem of Calculus (`s ∈ [0.556, 0.580]`):** trapezoidal integral of $f_n'(s)$ matches $\frac{1}{n}\ln(m_n(0.580)/m_n(0.556))$ within `1.16e-5` (`n=2`), `5.33e-6` (`n=3`), `8.14e-6` (`n=4`), and `6.24e-6` (`n=5`).

### 1.2 Sharpened `n = 5` Phase Boundary `s_c(5) ∈ (0.590, 0.595]` & `n = 6` Persistence (`numerical`)

| $n$ | $s$ | $\Psi_n(s)^{1/n}$ | $\Delta_n(s)$ | $f_n'(s)$ | Winner | `crystal_psi` | `prod_lb` | `gain` | Fourier `#_3(k)` (`r=0,1,2`) |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: | :--- |
| `5` | `0.556` | `3.31641` | `0.24384` | `0.36054` | `prod_1x4` | `400.457` | `401.184` | `+0.00024` | `[1.003, -0.003, 0.000]` |
| `5` | `0.570` | `3.30082` | `0.22839` | `0.32130` | `prod_1x4` | `388.075` | `391.841` | `+0.00000` | `[1.048, -0.048, 0.001]` |
| `5` | `0.580` | `3.29046` | `0.22389` | `0.30721` | `prod_1x4` | `383.171` | `385.731` | `+0.00000` | `[1.082, -0.084, 0.002]` |
| `5` | `0.590` | `3.28061` | `0.21830` | `0.29232` | `prod_2x3` | `379.902` | `379.992` | `+0.00000` | `[1.118, -0.123, 0.004]` |
| `5` | **`0.595`** | **`3.27853`** | **`0.05562`** | **`0.11202`** | **`I_n_blur10`** | **`378.673`** | `377.261` | **`+1.52450`** | `[1.172, -0.174, 0.003]` |
| `5` | `0.600` | `3.27687` | `0.04414` | `0.09087` | `I_n_blur10` | `377.714` | `374.624` | `+3.20266` | `[1.199, -0.203, 0.004]` |
| `6` | `0.570` | `3.30178` | `0.20310` | `0.29941` | `prod_2x4` | `1273.079` | `1295.645` | `+0.00000` | `[1.060, -0.061, 0.001]` |
| `6` | `0.585` | `3.28755` | `0.19399` | `0.27583` | `prod_2x2x2` | `1240.926` | `1262.515` | `-0.00000` | `[1.126, -0.131, 0.005]` |
| `6` | `0.595` | `3.27877` | `0.18614` | `0.25880` | `prod_2x4` | `1226.069` | `1242.420` | `+0.00000` | `[1.175, -0.184, 0.010]` |

- **Exact phase transition:** On $C_7^{\boxtimes 5}$, the blurred `I_367` crystal overtakes the fluid product between `s = 0.590` and `0.595`, dropping $\Delta_5$ by `4x` (`0.21830 -> 0.05562`) and $f_5'$ by `2.6x` (`0.29232 -> 0.11202`). At `n = 2`, the `20`-vertex fluid support stabilizes for all `s ∈ [0.565, 0.600]` (`supp = 24, 23, 20, 20, ...`).
- **Fourier energy concentration:** Throughout `s ∈ [0.556, 0.590]`, orders `r = 0` and `r = 1` of `#_3(k)` account for `> 99%` of the quadratic energy (`r >= 2` is `<= 0.010`), confirming that the fluid-phase slope is governed by a negative `1`-mode correction canceling the DC term.
- **No non-product minimizer broke `s ∈ (u_1, 0.590]`** at any `n ∈ {3, 4, 5, 6}`.

### 1.3 Galois-Silent `C_9` vs `C_7` vs `C_5` Litmus Control (`proved (written)` + `computer-assisted (exact)`)
Exact independent sets: `C9_1 = 4`, `C9_2 = 18` (`HiGHS` exact `2^2`-clique MILP), `C9_3 = 76` (neutral BLS).

| Code | $M$ | $E_{u_1}$ | $1 - M/\vartheta^d$ | $\min_{w\notin I}\vert m_{u_1}-1\vert$ | Exact `m_{u_1} = 1` zeros |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `C5_2` | `5` | `0.00000` | `0.00000` | **`0.00000`** | **`20 / 20`** |
| `C7_I10` | `10` | `0.04084` | `0.09148` | `0.10992` | `0 / 39` |
| `C7_I33` | `33` | `0.03499` | `0.09632` | `0.00836` | `0 / 310` |
| `C9_1` | `4` | `0.05003` | `0.08259` | `0.06418` | `0 / 5` |
| `C9_2` | `18` | `0.01778` | `0.05315` | `0.06418` | `0 / 63` |
| **`C9_3`** | `76` | `0.02545` | `0.08309` | **`0.00000`** | **`62 / 653`** |

- **Exact algebraic explanation (new `u_1`-tiling identity on `C_9`):**
  - `C_5`: $u_1^2 + u_1 - 1 = 0 \implies u_1 + u_1^2 = 1$ (exact zeros at **`d = 2`**).
  - **`C_9`:** From $t^3 - 3t - 1 = 0$ ($t = 2\cos(\pi/9)$), $u_1 = 1/t$ satisfies $u_1^3 + 3u_1^2 - 1 = 0 \implies$ **`3 u_1^2 + u_1^3 = 1`** (all Galois conjugates `< 1`: `+0.532089, -2.879385, -0.652704`), enabling exact `m_{u_1}(w) = 1` hits starting at **`d = 3`** (`62 / 653` zeros on `C9_3`!).
  - **`C_7`:** $u_1^3 - 2u_1^2 - u_1 + 1 = 0$ has positive Galois conjugate $u_2 = +2.246980 > 1$, forbidding **all** nonnegative integer solutions $\sum_{r=1}^d c_r u_1^r = 1$ for every $d \ge 1$ (`0` hits through `d = 6`).
- **Matched relative-noise `S1` control (`rho = s/u_1(C_p)`):**
  - At `rho = 1.01`: `C5^2: D=0.0000` · `C7^2: D=0.2153` · `C9^2: D=0.3392` · `C9^3: D=0.2942`.
  - At `rho = 1.05`: `C5^2: D=0.0000` · `C7^2: D=0.1956` · `C7^3: D=0.1967` · **`C9^2` drops sharply `0.3311 -> 0.1618`**, `C9^3: 0.1836`.
  - **Key takeaway:** Positive `Delta` at `s -> u_1^+` is **not** exclusive to Galois-obstructed cycles — Galois-silent `C_9` also exhibits large fluid-phase `Delta` near `rho = 1.01..1.03`, confirming that proving an `S1` interval floor on `C_7` requires distinguishing `C_7`'s non-tiling discrete structure (such as its zero-free `u_1` law) from `C_5` and `C_9` at growing `n`.

---

## 2. Track 2 (`Door 2` — Seam `S4` `Q_H` Portal: `C_7^2 ⊠ Q_H`, `Q_H^3`, & Exact `L_{Q_H}` Audit)

- **Exact `Q_H = C_7^3 / <(1,2,3)>` (Move 38C projection `(d1-2d0, d2-3d0) mod 7`):** `49` vertices, `deg = 26`, `vt_sdp = 5.21675476` (exact `5.21675475`), **exact Bron–Kerbosch maximal cliques = `1,379` (`{7: 1330, 8: 49}`)**, linear order-`6` stabilizer generator `[[0,5],[1,4]] mod 7`.
- **Attack 2A — `C_7^2 ⊠ Q_H` (`2,401`v; Move 38C witness `48`, lift `336` verified):**
  - Warm from `48`: **`90,989` neutral BLS swaps + `4,814 / 4,814` exact `HiGHS` cavity-MILPs -> `48` (`0` improvements)**!
  - Cold starts (`3` seeds, `4s` each): `[48, 46, 46]`.
  - Exact symmetry-quotient MILPs (`HiGHS`): `Z7_diag_1_2` (`343` orbits, optimal `28`), `C6_QH_stab` (`147` orbits, optimal `30`), `Z7_coupled_1_2_1_1` (`343` orbits, `status=1`, best `42`).
  - Best verified: **`48` (exact `C_7^5` lift `336`)** — target `>= 53` remains unreached.
- **Attack 2B — `Q_H^3` (`117,649`v; Move 38C witness `84 = 21 × 4` verified):**
  - Vectorized `(49, 49, 49)` `int16` blocked tensor (`235 KB`) + exact `HiGHS` induced-conflict cavity-MILP:
  - Warm from `84`: **`24,421` swaps + `976 / 976` exact `HiGHS` cavity-MILPs -> `84` (`0` improvements)**; cold start -> `74`.
  - Best verified: **`84` (`rate = 4.37952`, vs `vt(Q_H) = 5.21675`)** — both `48` and `84` are deeply basin-locked against single-swap + local cavity-MILP moves.
- **Attack 2C — Exact quotient Lovász kernel `L_{Q_H}(s)` (`diag_err = 0.0`, `nonedge_err = 0.0`, `rowsum_err = 5.3e-15`, `min_eig = -1.8e-15`):**
  - **`u_1`-multiplicity (all satisfy `E_{u_1} <= 1 - M/vt`, `0` exact zeros):**
    - `QH_1` (`M=4`): `E_u1 = 0.10381 <= 0.23324`, `min|m-1| = 0.03385`
    - `QH_2` (`M=21`): `E_u1 = 0.06995 <= 0.22835`, **`min|m-1| = 0.00206`**
    - `C7sq_x_QH` (`M=48`): `E_u1 = 0.04772 <= 0.16406`, **`min|m-1| = 0.00206`**
  - **`S1` on `Q_H` and `Q_H^2` (`L_{Q_H}(s)` indefinite for `s > u_1`, `min_eig = -0.0327, -0.1680, -0.3122`):**
    - `s = 0.56`: `Psi_1 = 5.1754` (`D_1 = 0.96193`, `supp = 49`), **`Psi_2 = 26.8090` (`rt = 5.17774`, `D_2 = 0.89287`, `gain = +0.02456` over `Psi_1^2`, `supp = 717`)**.
    - `s = 0.58`: `Psi_1 = 5.0530` (`D_1 = 0.80791`), `Psi_2 = 25.5325` (`gain = +0.00001`).
    - `s = 0.60`: `Psi_1 = 4.9519` (`D_1 = 0.65974`), `Psi_2 = 24.5213` (`gain = +0.00000`).

---

## 3. Track 3 (`Door 3` — Seam `S3` Exact Vrana Corner Poset Closure & Non-Conic Gauge Audit)

- **Calibration Poset (`29` verified exact co-homomorphisms):** Confirmed `P6 <= H8c`, `H8c <= P6` (`P6 == H8c`), `H8 <= C7`, `P6 <= C7`, `P6c <= C7c`, and `C7 </= H8`. All Lovász $\vartheta$ values verified via `CLARABEL` (`K2=1, P6=3, P6c=2, C5=2.23606798, C7=3.31766721, C7c=2.10991627, H8=3.30169438, H8c=3.0, G27=9.00000009`).
- **Baseline `C_7 x C_7c` Vrana calibration:** `lam_TH(C_7) = 0.47395244` (`f_TH(C_7c) = 2.10991632`), `max (a otimes 1)(I) = 2.10991629` (`binding_IS_diag = True`, `size = 7`).
- **Asymmetric seed closure (`a_x = (1/x) 1_7` injected into `C(C_7)`):**

| $x$ | `C_7c` `y_min` (`= 7/x`) | Diag cut? | `STAB(C_7)` survives (`max`) | `H_8c` `y_min` | `STAB(H_8)` survives (`max`) | `phi*(a_x)` max on `I(H_8)` | `C_7 x C_5` max |
| ---: | ---: | :---: | :---: | ---: | :---: | ---: | ---: |
| `3.310000` | `2.114804` | `True` | `True (0.9063)` | `3.000000` | `True (0.9063)` | `0.906344` | `0.9458` |
| `3.301694` | `2.120124` | `True` | `True (0.9086)` | `3.000000` | `True (0.9086)` | `0.908624` | `0.9481` |
| `3.290000` | `2.127660` | `True` | `True (0.9119)` | `3.000000` | `True (0.9119)` | `0.911854` | `0.9515` |
| `3.260000` | `2.147239` | `True` | `True (0.9202)` | `3.000000` | `True (0.9202)` | `0.920245` | `0.9603` |

  - Non-uniform `a_asym` (`sum = 7/3.29 = 2.1277`): `y_min = 2.127660`, `STAB(C_7)` survives tightly (`1.0000`).
  - **Honest verdict:** No contradiction exists on the finite `{K2, P6, P6c, C5, C7, C7c, H8, H8c}` Vrana corner poset down to `x = 3.260` (even coupling `H_8 <= C_7` and `H_8c == P_6`!).
- **Non-conic gauge audit (`S3-B`):**
  - `ell_r` TH-uniform gauge `vt^r / n^{r-1}` **fails calibration** at every `r != 1` (`r = 0.90`: `C_7 = 3.5749, G_27 = 10.0451`; `r = 1.05`: `C_5 = 2.1479 < sqrt(5), prod = 6.3510 < 7`; `r = 1.15`: `C_5 = 1.9818, prod = 5.2280`).
  - `K_s = I + s A` dual envelope (`s ∈ {0.56, 0.58, 0.60}`) is PSD only on `C_5` (`2.3585, 2.3148, 2.2727`) and **non-PSD** on `C_7` and `G_27` — confirming it belongs strictly to the non-convex/copositive `S1` regime.

---

## 4. What Changes Next

- **`Door 1` (`S1` — sharpest open route):** Exact `n = 5` phase boundary pinned to `s_c(5) ∈ (0.590, 0.595]`, `n = 6` stays fluid through `s = 0.595`, and `C_9` (`3u_1^2 + u_1^3 = 1`, `62/653` exact `u_1`-zeros at `d = 3`) separates Galois-silent cycles cleanly from `C_7` while showing that large `Delta` near `rho = 1.01` is generic before discrete resonances kick in. Any all-$n$ proof of $\Delta_n(s) \ge c > 0$ must exploit **`C_7`'s zero-free `u_1` / `r = 0,1` Fourier structure** (not just finite-$d$ `Delta > 0`).
- **`Door 2` (`S4` `Q_H`):** Both `C_7^2 ⊠ Q_H = 48` (`90,989` swaps + `4,814` exact cavity-MILPs) and `Q_H^3 = 84` (`24,421` swaps + `976` exact cavity-MILPs) are deeply locked local basins; escaping them requires global/non-local algebraic or multi-block constructions (not 1-1 swaps or local cavity re-optimization).
- **`Door 3` (`S3`):** Finite `{K2, P6, P6c, C5, C7, C7c, H8, H8c}` Vrana corner consistency holds all the way to `x = 3.260`; any `S3` impossibility or new upper bound must reach higher strong products (beyond single-copy `P_6`/`H_8` poset arrows) or invent a genuinely non-conic `boxtimes`-submultiplicative functional escaping `B16 + B38 + B39`.
