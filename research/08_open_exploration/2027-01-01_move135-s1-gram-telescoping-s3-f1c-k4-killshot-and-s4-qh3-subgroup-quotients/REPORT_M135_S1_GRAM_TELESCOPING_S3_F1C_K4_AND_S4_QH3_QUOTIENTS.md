# Move 135 Report — `S1` KKT Instability & $S_n$-Averaged $L_{u_1}$-Gram Telescoping · `S3` `k = 4` `F1c` Kill Shot · `S4` `Q_H^2`/`Q_H^3` Subgroup Quotients

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`2.44s PASS`, `0` warnings): [`check_track1_s1_kkt_instability_and_gram_telescoping.py`](checks/check_track1_s1_kkt_instability_and_gram_telescoping.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`64.67s PASS`, `0` warnings): [`check_track2_s3_f1c_k4_killshot.py`](checks/check_track2_s3_f1c_k4_killshot.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`17.57s PASS`, `0` warnings): [`check_track3_s4_qh3_subgroup_quotients.py`](checks/check_track3_s4_qh3_subgroup_quotients.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 (`Door 1` — Seam `S1` Exact KKT Instability & $S_n$-Averaged $L_{u_1}$-Gram Telescoping)

### 1.1 Exact `m_s(w)` KKT Instability & Deep-`s` Blur Curve (`computer-assisted (exact)` / `numerical`)
- On all three `C_5` exact-capacity codes (`C5_2`, `C5_4_lin`, `C5_4_kf`), `m=1` count is **`0`** and under-covered fraction `|V_<(I; s)| / (5^d - M)` is identically **`0`** for all `s >= u_1(C_5) = 0.618034` (`s_KKT = u_1`).
- On every `C_7` code (`I_3..d6_M1120`), `m=1` count is strictly positive (`2, 4, 4, 6, 7, 238`), forcing `min_{w not in I} m_s(w) <= s < 1` for **every** `s < 1` (`s_KKT = 1.0`: no pure discrete code `p_I` is ever locally optimal for `S1` at any `s < 1`). Under-covered fractions at `s = 0.60` span `0.131` (`I_367`) to `0.718` (`I_10`).
- On `C_9`: `C9_1` (`M=4`, `m1=2`), `C9_2` (`M=18`, `m1=0`), `C9_3` (`M=76`, `m1=6`).
- Deep-`s` blur polish on `C7_I367`:

| $s$ | $\Psi_{\mathrm{blur}}/M$ | $\Delta_{\mathrm{blur}}$ | $f'_{\mathrm{blur}}$ | Support |
| ---: | ---: | ---: | ---: | ---: |
| `0.60` | `1.02894` | `0.04474` | `0.09089` | `987` |
| `0.65` | `1.01444` | `0.01363` | `0.03281` | `456` |
| `0.70` | `1.00758` | `0.00632` | `0.01500` | `402` |
| `0.80` | `1.00341` | `0.00213` | `0.00467` | `375` |
| `0.90` | `1.00114` | `0.00181` | `0.00240` | `372` |

### 1.2 Exact $S_n$-Averaged `p × p` Slice-Gram Telescoping $R_n(p) = \prod_{j=1}^n \Lambda_j(p)$
Caching $E(S) = p_S^\top L_{u_1}^{\otimes |S|} p_S$ for all $2^d \le 64$ subsets $S \subseteq [d]$ gives exact $S_d$-averages over all $d! \le 720$ permutations (`prod_j Lambda_j == R_n(p)` verified to `< 1e-10`).

| Code / Dist | $R_{\mathrm{full}}$ | $\ln R$ | $g_n$ | Dense (`p^j <= M`) | Sparse (`p^j > M`) | Step shares (`j = 1..d`) | Final-step `forb_frac` |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| `C5_2`, `C5_4_lin`, `C5_4_kf` | `1.00000` | `0.00000` | `0.00000` | `0.000` | `0.000` | all `0.0` | `0.0000` |
| `C7_I3` | `1.10589` | `0.10065` | `0.10065` | `0.000` | `1.000` | `[1.0]` | `0.1585` |
| `C7_I10` | `1.10069` | `0.09594` | `0.04797` | `0.099` | `0.901` | `[0.099, 0.901]` | `0.1356` |
| `C7_I33` | `1.10658` | `0.10128` | `0.03376` | `0.028` | `0.972` | `[0.028, 0.124, 0.848]` | `0.1294` |
| `C7_I108` | `1.12178` | `0.11492` | `0.02873` | `0.021` | `0.979` | `[0.001, 0.020, 0.161, 0.818]` | `0.1328` |
| `C7_I367` | `1.09521` | `0.09095` | `0.01819` | `0.036` | `0.964` | `[0.003, 0.007, 0.026, 0.150, 0.814]` | `0.1279` |
| `C7_d6_M1120` | `1.19064` | `0.17449` | `0.02908` | `0.027` | `0.973` | `[0.005, 0.007, 0.015, 0.051, 0.199, 0.722]` | `0.1847` |
| `C9_1` | `1.09002` | `0.08620` | `0.08620` | `0.000` | `1.000` | `[1.0]` | `0.1709` |
| `C9_2` | `1.05613` | `0.05461` | `0.02731` | `0.000` | `1.000` | `[0.0, 1.0]` | `0.1410` |
| `C9_3` | `1.09062` | `0.08674` | `0.02891` | `0.003` | `0.997` | `[0.003, 0.071, 0.926]` | `0.1417` |
| `S1_p5_fluid_0.58` | `1.00268` | `0.00268` | `0.00054` | `0.000` | `1.000` | `[0.042, 0.121, 0.200, 0.279, 0.358]` | `0.0006` |

- **Key structural law:** On every tested `C_7` code, **`90.1%–97.9%`** of the entire log-gap $n g_n$ sits in the sparse suffix (`7^j > M`), and **`72.2%–84.8%`** sits in the **single final step `j = d`**, with final-step forbidden-mode `{±1, ±2}` leakage steadily at **`12.8%–18.5%`** (vs `0.0000` on `C_5` and `0.0006` on `S1_p5_fluid_0.58`). Notice why telescoping alone cannot bound $g_n = \frac{1}{n}\ln R_n$ below by a constant: if $\ln \Lambda_j$ only activates at `O(1)` final steps with bounded magnitude `~0.08–0.13`, then `ln R_n = O(1)` gives `g_n = O(1/n) -> 0` unless an **extensive** suffix of $\Omega(n)$ steps (`j ∈ [0.616 n, n]`) stays bounded away from `0`!

---

## 2. Track 2 (`Door 3` — Seam `S3` Direct `k = 4` `F1c` Kill Shot at `r_0 = 1/3.2588407547461085`)

Exact `CLARABEL` verification reproduces Chunk 5 baselines (`CB7_71: h = 33.62734, r_0^3 h = 0.971635`; `C5_69: h = 33.52763, r_0^3 h = 0.968754`).

| Graph | Run | $M$ | $h_{\mathrm{F1c}}$ | $r_0^3 h$ | Slice counts $m$ | Stats / Status | Kills `F1c`? |
| :--- | :--- | ---: | ---: | ---: | :--- | :--- | :---: |
| `C_7^3 ⊠ Cbar_7` | `warm_71_unif` | `71` | `33.62734` | `0.971635` | `[9, 8, 9, 8, 9, 14, 14]` | `184,161` swaps + `3,683/3,683` MILPs | `False` |
| `C_7^3 ⊠ Cbar_7` | `warm_71_asym2` | `71` | `33.32957` | `0.963031` | `[9, 9, 9, 9, 9, 13, 13]` | `191,366` swaps + `3,827/3,827` MILPs (`3` BLS) | `False` |
| `C_7^3 ⊠ Cbar_7` | `cold_unif` | `68` | `32.34385` | `0.934550` | `[9, 15, 13, 7, 7, 9, 8]` | cold start (`5s`) | `False` |
| `C_7^3 ⊠ Cbar_7` | `cold_asym2` | `67` | `33.25884` | `0.960987` | `[1, 1, 1, 1, 1, 31, 31]` | cold start (`5s`) | `False` |
| `C_7^3 ⊠ Cbar_7` | `z2_milp_unif/asym2` | `2 / 3` | `2.00000` | `0.057788` | trivial | `1,134` orbits, `1,198` rows, `status=1` (`8s` timeout) | `False` |
| `C_7^3 ⊠ C_5` | `warm_73_unif` | `73` | `32.69242` | `0.944621` | `[16, 14, 14, 15, 14]` | `134,027` swaps + `3,865/3,865` MILPs | `False` |
| `C_7^3 ⊠ C_5` | `warm_69_asym` | `69` | `33.52763` | `0.968754` | `[3, 3, 30, 3, 30]` | `208,971` swaps + `4,216/4,216` MILPs | `False` |
| `C_7^3 ⊠ C_5` | `z2_milp_asym` | `3` | `2.00000` | `0.057788` | `[0, 0, 1, 1, 1]` | `818` orbits, `856` rows, `status=1` (`6s` timeout) | `False` |

- **Honest verdict:** No `k = 4` `F1c` kill found (`ANY_F1C_KILL = False`; `max r_0^3 h = 0.971635` unchanged). The `Z_2` MILPs timed out at `6–8s` with trivial incumbents (`status=1`, NOT an optimality bound).

---

## 3. Track 3 (`Door 2` — Seam `S4` Non-Local Subgroup Quotients on `Q_H^2` & `Q_H^3`)

- **`Q_H^2 / H_7` (`343` cosets, `64` screened, `min_deg = 312`, `v = [0, 1, 5, 6]`):** **EXACT `3 × 7 = 21 = alpha(Q_H^2)`** achieved cleanly by a single `Z_7` subgroup!
- **`Q_H^3 / H_49` (`2,401` cosets):** Out of `2,500` random 3-block pairs, `14` passed full `48`-element independence against `S_forb`, and all `14` gave `2,401 / 2,401` forbidden cosets (`0` hits `< 2,401`).
- **`Q_H^3 / H_7` (`16,807` cosets, `400` screened, `deg ∈ [11226, 14130]`):** All three lowest-degree quotients (`deg = 11,226`, `v = [1,0,2,1,0,1]`, `[1,4,4,0,3,0]`, `[1,5,1,4,3,0]`) hit **`12` cosets (`84`) + `0` unrestricted topup = `84`**.

---

## 4. What Changes Next

- **`S1`:** Move 135 pinpoints the exact telescoping signature of real `C_7` codes (`96.4%–97.9%` of $\ln R_n$ in `7^j > M`, `72.2%–84.8%` at `j = d`, `12.8%–18.5%` `{±1, ±2}` leakage). Any proof that $g_n = \frac{1}{n}\ln R_n \not\to 0$ must force **$\Omega(n)$** steps in the sparse suffix (`j ∈ [0.616 n, n]`) to carry $\Omega(1)$ log-multiplier each (or prove `S1` `Delta_n(s) >= c > 0` uniformly on `s ∈ (u_1, 0.590]`).
- **`S3` (`F1c` `k = 4`):** Both `C_7^3 ⊠ Cbar_7 = 71` and `C_7^3 ⊠ C_5 = 69/73` are deeply locked under weighted 1-1 BLS + local cavity-MILPs; testing `73+` on `C_7^3 ⊠ Cbar_7` requires an algebraic/global solver (not `6–8s` `HiGHS` on `1,134` orbits).
- **`S4` (`Q_H^3`):** `Q_H^2` optimal `21` IS `Z_7`-coset realizable (`v = [0,1,5,6]`), while `Q_H^3 / H_7` reproduced `84` across all top 3 lowest-degree quotients; breaking `84` algebraically requires either **exact/structured `H_49` search** (beyond 14 random pairs) or a non-coset/multi-block product construction.
