# Move 146 Report — `Q5a` Exact $R = 4.90$ $I_{10}$ Realization, DFZ Subspace-Meet LP & Non-Circulant $\mathbb{F}_2/\mathbb{F}_3$ Search + `Q2` Coprime 2D Abelian Beatty Fast-BLS (`1,083`)

**Campaign:** `research/08_open_exploration/2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls/`  
**Certified corridor (UNCHANGED):**
$$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## Executive Summary

1. **Track 1 (`Q5a`, `check_track1_q5a_dfz_meet_lp_and_ff_noncirc.py`, `160.37s PASS`, [`data/track1_results.json`](data/track1_results.json)):**
   - **Exact $R = 49/10 = 4.900000$ `0/1` realization $U_{49}$ (`[Proved + Exhaustively Verified]`):** Using all `49` $\mathbb{Z}_7^2$-translates of the exact `10`-element independent set $I_{10} = \{(0,1),(0,3),(1,6),(2,4),(3,2),(3,6),(4,4),(5,0),(5,2),(6,5)\} \subset C_7^{\boxtimes 2}$, the `490 × 49` `0/1` matrix $U_{49}$ satisfies **`49/49` diagonal `10 × 10` blocks `== I_{10}`**, **`392/392` adjacent off-diagonal `10 × 10` blocks `== 0`**, and `rank == 49` over every field and division ring $D$. This tightens the exact all-field window for $\overline{C_7}^{*2}$ by **`30%`** (width `1/3 -> 7/30`):
     $$\frac{14}{3} = 4.666667 \;\le\; \mathcal{H}_f^D(\overline{C_7}^{*2}) \;\le\; \frac{49}{10} = 4.900000 \qquad \forall D.$$
     (The `r=19` target threshold $19/4 = 4.750000$ sits inside this window.)
   - **`14/3` primal anatomy & DFZ 5-atom subspace-meet LP (`[Exact LP, max_viol <= 3.11e-15]`):** Calibrated `C_5^{*2}` = `5.000000` (`max_viol = 0.0`). On $\overline{C_7}^{*2}$, adding $I_{10}$ / $\mathbb{Z}_7^2$ / $\mathbb{Z}_7^2 \setminus K_4$ orbits (`269` orbits, `37,299` rows) shows `211/320` tight Galois pairs, with the largest gap orbit being the `I_{10}` clique (`opt = 1.0000` vs. `R=5.0: 4.0714`, `R=4.90: 4.0000`, gap `+3.0000`). Adding `12` virtual subspace-meet pairs $Z_k = W_{B_1^{(k)}} \cap W_{B_2^{(k)}}$ (`42,994` rows: `1,392` meet + `3,768` DFZ-Ingleton rows) verified `max_viol <= 3.11e-15` on **both** `R = 5.0` and `R = 4.90` and remained locked at **`14/3 = 4.666667`**.
   - **Discrete C99 `K`-pivot hard-`diag != 0` row-level WalkSAT over $\mathbb{F}_2$ vs. $\mathbb{F}_3$ (`ff_noncirc_minrk.c`, `10/10` calibrations passed to exact verified rank):**
     - Calibrations: `G_27 F_2/F_3 r=7` SAT (`ver_rk=7`) vs. `r=6` fail (`E=42`); `G_min F_2 r=6` SAT (`ver_rk=6`) vs. `F_3 r=6` fail (`E=2`) — exact parity split; `Cbar_7^{*2} F_2/F_3 r=5` SAT (`ver_rk=5`) vs. `r=4` fail (`E=20`).
     - Live `5 seeds × 2.0s` sweeps on $\overline{C_7}^{*2}[\overline{K_3}]$ (`147`v) and $\overline{C_7}^{*2}[\overline{K_4}]$ (`196`v) show a monotone **`+20`-error-per-rank staircase with NO $\mathbb{F}_2/\mathbb{F}_3$ parity split** (`K_3 F_2: 10/30/50` vs. `F_3: 6/32/48`; `K_4 F_2: 16/36/54` vs. `F_3: 14/34/58`). No solution was found at `r=14` or `r=19`.

2. **Track 2 (`Q2`, `check_track2_q2_d6_coprime_2d_fast_bls.py`, `180.78s PASS`, [`data/track2_results.json`](data/track2_results.json)):**
   - **Fast `1-1` C99 BLS (`d6_fast_bls_and_coprime.c`):** Gating `2-3` augmenting strictly behind `cur_m < 1,020` restored throughput to **`252k–333k steps/s`** (`~10×` faster than Move 145).
   - **12-pair coprime 2D Abelian Beatty sweep near $\vartheta_7^6 = 1,333.6$:** `7 × 191` (`N = 1,337`) achieved the lowest conflict edge count (`1,315` vs. `2,525` on Move 144's `13 × 103`, exact `HiGHS` MIS = `742 kOptimal`). Six distinct coprime pairs cleared `1,020–1,065` in `4.0s`.
   - **4 deep `30s` trajectories (`7.56M–9.87M` steps each):** **`2D_7x191_SA` hit a new best unpolarized `d = 6` witness of `1,083`** (`rate = 3.204582`, **`+7`** over Move 144's `1,076`, **`+12`** over Move 145's `1,071`, **`+82–83`** over cold random), reaching `1,083` at `t = 10.0s` (`2.77M` steps) with `max_span = 26`, `V_6 = 0.231313`, `R2_mult_Ic = 0.063378`, `E_I = 1.83454`, `wt/d = 0.70934`. By contrast, `2D_13x101_SA` polarized to `span = 90` and fell to `1,032`.
   - **`15/15` anisotropic 3D/4D tubular slab-cavity `HiGHS` MILPs** (`mean_k_rem = 44.6`, `max_free_verts = 327`, all `kOptimal`): **`0` gains** (`final M = 1,083`, still `< 1,120` `d6_M1120` and `< 1,198` `Ocean^6`). Witness JSON was not saved (`1,083 <= 1,120`).

---

## Track 1 Details (`Q5a`)

### 1.1 Exact $U_{49}$ Realization (`R = 49/10 = 4.900000`)
- $I_{10} = [(0,1),(0,3),(1,6),(2,4),(3,2),(3,6),(4,4),(5,0),(5,2),(6,5)]$ (`10`-element independent set of $C_7^{\boxtimes 2}$).
- Assign the `10` clones of each vertex $v \in \mathbb{Z}_7^2$ to the `10` distinct translates $S_t = I_{10} + t$ containing $v$.
- Matrix $M = U_{49} U_{49}^\top \in \{0,1\}^{490 \times 490}$: `49/49` diagonal `10 × 10` blocks equal $I_{10}$; `392/392` adjacent off-diagonal blocks equal $0$; $\operatorname{rank}_D(M) \le 49$ over every field/division ring $D$.

### 1.2 DFZ 5-Atom Subspace-Meet LP Results
| LP Configuration | Orbits | Meet Pairs | Rows | `R=5.0` max viol | `R=4.90` max viol | Lower Bound | Status |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `C_5^{*2}` calib (DFZ-meet) | — | `4` | `28,627` | `0.0` | — | **`5.000000`** | `kOptimal` |
| `Cbar_7^{*2}` Base + `I_10` | `269` | `0` | `37,299` | `3.11e-15` | `8.88e-16` | **`4.666667`** (`14/3`) | `kOptimal` |
| `Cbar_7^{*2}` DFZ-meet | `269` | `12` | `42,994` | `3.11e-15` | `2.22e-15` | **`4.666667`** (`14/3`) | `kOptimal` |

Top-5 largest gap orbits (`avg(R=4.90) - avg(opt)`):
1. `size = 10` ($I_{10}$ clique): `opt = 1.0000` vs. `R=5.0: 4.0714`, `R=4.90: 4.0000` (`+3.0000`).
2. `size = 4`: `opt = 2.0000` vs. `R=5.0: 3.5918`, `R=4.90: 3.6500` (`+1.6500`).
3. `size = 5`: `opt = 2.4936` vs. `R=5.0: 3.8776`, `R=4.90: 3.8250` (`+1.3314`).
4. `size = 4`: `opt = 2.0256` vs. `R=5.0: 3.3673`, `R=4.90: 3.3500` (`+1.3244`).
5. `size = 6`: `opt = 3.2885` vs. `R=5.0: 4.5714`, `R=4.90: 4.5000` (`+1.2115`).

### 1.3 Discrete Non-Circulant $\mathbb{F}_2$ vs. $\mathbb{F}_3$ Search (`ff_noncirc_minrk.c`)
- **Algorithm:** Exact $K$-pivot gauge clamping (`U[K[c]] = W[K[c]] = e_c`, zero-clamped `free_mask[i]`) + hard `diag != 0` row-level WalkSAT across `5` restart modes (`signed-sym` sparse/dense, `asym` sparse/dense, `1-hot` sparse coloring).
- **Mandatory calibrations (`10/10 PASS`):**
  - `G_27` (`27`v, `k=6`): `F_2 r=7` SAT (`ver_rk=7`), `r=6` `E=42`; `F_3 r=7` SAT (`ver_rk=7`), `r=6` `E=42`.
  - `G_min` (`15`v, `k=6`): `F_2 r=6` SAT (`ver_rk=6`), `F_3 r=6` `E=2` (exact parity separation).
  - `Cbar_7^{*2}` (`49`v, `k=4`): `F_2 r=5` SAT (`ver_rk=5`), `r=4` `E=20`; `F_3 r=5` SAT (`ver_rk=5`), `r=4` `E=20`.
- **Live sweeps (`5 seeds × 2.0s` each):**

| Graph | $N$ | $k_{\mathrm{piv}}$ | $r$ | $\mathbb{F}_2$ `best_E` | $\mathbb{F}_3$ `best_E` | SAT? |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| $\overline{C_7}^{*2}[\overline{K_3}]$ | `147` | `12` | `15` | `10` | `6` | `False` |
| $\overline{C_7}^{*2}[\overline{K_3}]$ | `147` | `12` | `14` | `30` | `32` | `False` |
| $\overline{C_7}^{*2}[\overline{K_3}]$ | `147` | `12` | `13` | `50` | `48` | `False` |
| $\overline{C_7}^{*2}[\overline{K_4}]$ | `196` | `16` | `20` | `16` | `14` | `False` |
| $\overline{C_7}^{*2}[\overline{K_4}]$ | `196` | `16` | `19` | `36` | `34` | `False` |
| $\overline{C_7}^{*2}[\overline{K_4}]$ | `196` | `16` | `18` | `54` | `58` | `False` |

---

## Track 2 Details (`Q2`)

### 2.1 Coprime 2D Abelian Beatty Sweep (`N_1 N_2 ∈ [1313, 1349]`)
Best `SA` pair: **`2D_7x191_SA`** (`N = 1,337`, `edges = 1,315`, `mis = 742 kOptimal`, `a = [6, 3, 6, 4, 4, 3]`, `b = [0, 114, 68, 92, 153, 132]`, `phi = [0.571429, 0.571429, 0.428571, 0.071429, 0.571429, 0.071429]`).
Top `4.0s` `fast_bls` screens: `13x103_M144: 1,065` (`333k/s`), `13x101_SA: 1,048` (`313k/s`), `7x191_SA: 1,048` (`305k/s`), `14x95_SA: 1,043` (`267k/s`), `15x89_SA: 1,034` (`289k/s`), `19x71_SA: 1,031` (`318k/s`), `10x133_SA: 1,020` (`308k/s`).

### 2.2 Four Deep `30s` `fast_bls` Trajectories & Gap Anatomy
| Seed | Init | Best `M` | Steps (`steps/s`) | `max_span` | `V_6` | `R2_mult_Ic` | `wt/d` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`2D_7x191_SA`** | `742` | **`1,083`** | `8.78M` (`293k/s`) | **`26`** | **`0.23131`** | `0.06338` | `0.7093` |
| `2D_13x103_M144_seedA` | `715` | `1,072` | `9.87M` (`329k/s`) | `31` | `0.24395` | `0.06175` | `0.7412` |
| `2D_13x103_M144_seedB` | `715` | `1,069` | `9.62M` (`321k/s`) | `36` | `0.24744` | `0.06632` | `0.7309` |
| `2D_13x101_SA` | `777` | `1,032` | `7.56M` (`252k/s`) | `90` | `0.29216` | `0.07456` | `0.7129` |

`2D_7x191_SA` trajectory: `5s: 1,070 -> 10s: 1,083 -> 15–30s: 1,083` (`cur_m = 1,058..1,080`). `ax_spans = [9, 26, 14, 12, 16, 17]`.

### 2.3 Anisotropic 3D/4D Tubular Slab-Cavity `HiGHS` MILPs
- `15/15` solved to `kOptimal` (`mean_k_rem = 44.6`, `max_free_verts = 327`, `time_limit = 2.0s`, `threads = 1`): **`0` gains** (`final M = 1,083`, `rate = 3.204582`).

---

## What Changes Next

- **`Q5a`:** Exact all-field window is now `[14/3, 49/10] = [4.666667, 4.900000]` (target `19/4 = 4.750000`). Both 4-atom Ingleton and 12-pair virtual subspace-meet DFZ LPs stay at `14/3`, and discrete non-circulant `F_2`/`F_3` WalkSAT sees no parity split (`+20`/rank staircase). Closing `r = 19` needs either **char-specific algebraic certificates** (`Nullstellensatz` / exact `SAT` on `K_3 r=14` or `K_4 r=19` using `wick` once authorized) or **non-polymatroid rank constraints** (e.g., `B`-sum / Frobenius / `I_{10}` clique-aware gluing).
- **`Q2`:** Coprime 2D Abelian Beatty seeds (`7 × 191 -> 1,083` unpolarized, `span = 26`) continue to climb cleanly above `13 × 103` (`1,076`) and `+82` above random (`1,001`). Next lever is scaling `7 × 191`-style low-edge coprime 2D Beatty SA + multi-seed parallel/longer `fast_bls` (and checking `2D` pairs of form `7 × p` near `1,334`, plus non-Euclidean `base-ω` / Kleinian seeds) to test whether unpolarized basins cross `1,120` toward `1,198`.
