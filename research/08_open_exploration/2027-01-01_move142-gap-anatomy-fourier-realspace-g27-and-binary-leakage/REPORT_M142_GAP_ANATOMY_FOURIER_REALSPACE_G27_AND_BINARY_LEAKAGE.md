# Move 142 — Deep Gap Anatomy & Cross-Pollination (`V_d = \vartheta^d/\alpha - 1`): Fourier Modes, `I^c` Multiplicity, `G_27` vs `C_9` vs `C_7`, and Pure `{0,1}` Leakage

**Date:** 2027-01-01  
**Status:** active (all three tracks PASS, single-threaded `-W error`, zero warnings; exact Parseval & variance-split identities verified `< 1e-10` on every witness)  
**Certified $\Theta(C_7)$ corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`

---

## Executive Summary (4 Lenses Cross-Pollinated)

Studying **the gap itself** — $V_d(I) := e^{d g_d} - 1 = \frac{\vartheta^d}{M} - 1 = \frac{\mathrm{Var}_u(\Psi_I)}{\mu^2}$ — across four orthogonal lenses separates $C_7$ cleanly from both draining graphs ($C_5, C_9$) and the proven exponential-gap SRG ($G_{27}$):

1. **Local blocking multiplicity `m(u)` is a mirage (`Track 1`, `0.50s`):**
   - On `C_7`, `R^2_mult` (fraction of `Within I^c` variance explained by exact blocking count $m(u) = |I \cap N(u)|$) collapses **`1.000 (d=1) → 0.585 (d=2) → 0.273 (d=3) → 0.140 (d=4) → 0.086 (d=5, I_367) → 0.065 (d=6, M1120)`**.
   - By `d = 5`, **`91.4%`** of `Within I^c` (`93.5%` at `d = 6`) is **long-range `±2 / ±3` signed interference at fixed `m(u)`**. Meanwhile `m = 1` near-holes collapse from `50.0% → 0.7%`, and negative pockets ($\Psi_I < 0$) grow **`0.0% → 3.8% (d=4) → 9.6% (d=5) → 11.3% (d=6)`**.
2. **The `0.10` residual lives in diffuse, bulk high-weight `±2`-mixed Fourier modes (`Track 1`):**
   - On `I_367` (`d = 5`), `mean_wt / d = 0.821`, **`90.9%`** of `V_5` resides in modes with at least one `±2` coordinate (`n_2 >= 1`), and **`N_eff = 421.6` (`13.5%` of all `3,124` active modes)**.
   - Product codes collapse completely onto sparse low-weight modes (`I_367 × I_3`: `wt/d = 0.433, N_eff = 15.8 = 0.1%`). Notably, `d6_M1120` has `wt/d = 0.740` (vs `I_367`'s `0.821`), proving it still carries low-weight slice waves.
   - `Z_exc` (zero-cone Parseval capture above random) on `I_367` (`+0.1260`) nearly matches zero-gap `C_5^4` (`+0.1282`).
3. **Three distinct graph regimes (`Track 2`, `28.96s`, zero dense `N > 500` matrices):**
   - **Draining / Crystalline (`C_5`, Galois-silent `C_9`):** `C_9` drains **`V_d: 0.090 → 0.056 → 0.023`**, and its exact linear `81`-IS at `d = 3` hits **`R^2_mult = 1.000`** and **`N_eff_frac = 0.006`** (crystalline, zero interference).
   - **Diffuse / Galois-Obstructed (`C_7`, `C_11`):** `C_11` (`M = 5, 27, 143`) mirrors `C_7` almost identically — flat `V_d` (`0.077 → 0.075 → 0.093`), collapsing `R^2_mult` (`0.986 → 0.575 → 0.190`), high `wt/d = 0.908`, and diffuse **`N_eff_frac = 0.322`**.
   - **Proven Exponential-Gap (`Haemers G_27`):** `V_d` explodes **`0.500 → 1.250 → 2.375` (`1.5^d - 1`)** with `R^2_mult = 1.000` (SRG rigidity).
   - **Weighted pentagons (`P*, P_R`, `k = 1..4`):** `V_k` grows sub-linearly (`P*: 0.00160 → 0.00273 → 0.00391 → 0.00471`; `P_R: 0.00176 → 0.00296 → 0.00422 → 0.00503`, bending down at `k = 4`).
4. **Pure `{0,1}` Fourier leakage `V_d^{free}(floor(vt^d))` (`Track 3`, `31.56s`, warm-started from `I_max`):**
   - **Critical caveat:** Heuristic SA values are **upper bounds** on the true minimum `V_d^{free}(M)` (at `C_7 d = 3, M = 36`, an earlier cold run hit `0.09142`, slightly below the warm-started run's `0.09533`).
   - **On `C_7` (`d = 2..5`):** Extending `I_max` by `floor(vt^d) - alpha_d` soft-edge vertices *always lowers* `V` below `V_IS` (`d=2: 0.0567 vs 0.1007`, `d=3: 0.0914 vs 0.1066`, `d=4: 0.1151 vs 0.1218`, **`d=5: 0.0902 vs 0.0952`**, `M = 401` with `124` internal edges!).
   - **On `C_9` (`d = 3`, `M = 82`):** `I_81` (`0.02330`) is already so flat that adding even 1 vertex *raises* `V_free` to `0.03463` (`ratio = 1.486`).
   - **On `G_27` (`d = 1, 2`):** `V_free` (`0.1778 → 0.2380`) grows gently even with `221` internal edges, far below `V_IS` (`0.500 → 1.250`, `ratio = 0.356 → 0.190`).

---

## 1. Track 1 — `C_5` & `C_7^{\boxtimes 1..6}` Spectral and Real-Space Anatomy

Script: [`check_track1_c7_gap_spectral_and_realspace_anatomy.py`](checks/check_track1_c7_gap_spectral_and_realspace_anatomy.py) · Data: [`track1_results.json`](data/track1_results.json)

| Witness | `V_d` | `Within I^c` | `R^2_mult` | `m=1` | `m>=6` | `Psi<0` | `wt/d` | `n_2>=1` | `N_eff` (`frac`) | `Z_exc` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5_I5` (`d=2`) | `0.00000` | `0.0%` | `0.000` | `0.000` | `0.000` | `0.000` | — | — | `0` | `+0.3333` |
| `C5_25_lin/kf` (`d=4`) | `0.00000` | `0.0%` | `0.000` | `0.000` | `0.000` | `0.000` | — | — | `0` | `+0.1282` |
| `C7_I3` (`d=1`) | `0.10589` | `81.1%` | `1.000` | `0.500` | `0.000` | `0.000` | `1.000` | `0.482` | `4.0` (`0.999`) | `+0.5082` |
| `C7_I10` (`d=2`) | `0.10069` | `90.5%` | `0.585` | `0.318` | `0.000` | `0.000` | `0.905` | `0.727` | `15.1` (`0.629`) | `+0.4152` |
| `C7_I33` (`d=3`) | `0.10658` | `93.3%` | `0.273` | `0.055` | `0.012` | `0.000` | `0.854` | `0.769` | `53.2` (`0.429`) | `+0.3024` |
| `C7_I108` (`d=4`) | `0.12178` | `94.0%` | `0.140` | `0.015` | `0.079` | `0.038` | `0.827` | `0.823` | `106.8` (`0.171`) | `+0.1907` |
| **`C7_I367` (`d=5`)** | **`0.09521`** | **`95.2%`** | **`0.086`** | **`0.007`** | `0.386` | **`0.096`** | **`0.821`** | **`0.909`** | **`421.6` (`0.135`)** | **`+0.1260`** |
| `C7_I33xI33` (`d=6`) | `0.22453` | `98.7%` | `0.171` | `0.005` | `0.636` | `0.000` | `0.449` | `0.778` | `118.0` (`0.008`) | `+0.1192` |
| `C7_I367xI3` (`d=6`) | `0.21118` | `98.0%` | `0.157` | `0.004` | `0.590` | `0.043` | `0.433` | `0.697` | `15.8` (`0.001`) | `+0.1001` |
| `C7_d6_M1120` (`d=6`) | `0.19064` | `96.4%` | `0.065` | `0.010` | `0.595` | `0.113` | `0.740` | `0.880` | `1886.1` (`0.121`) | `+0.0875` |

---

## 2. Track 2 — Cross-Regime Gap Fingerprint (`C_5, C_9, C_11, C_13, G_27, P*/P_R`)

Script: [`check_track2_cross_regime_gap_fingerprint.py`](checks/check_track2_cross_regime_gap_fingerprint.py) · Data: [`track2_results.json`](data/track2_results.json)

| Regime | Witness | `M` | `V_d` | `Within I^c` | `R^2_mult` | `wt/d` | `N_eff_frac` | `Z_exc` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Draining | `C9_d1 / d2 / d3` | `4 / 18 / 81` | **`0.090 / 0.056 / 0.023`** | `78.9 / 87.6 / 75.0%` | `0.993 / 0.762 / 1.000` | `1.000` | `0.998 / 0.083 / 0.006` | `+0.58 / +0.44 / +0.22` |
| Obstructed | `C11_d1 / d2 / d3` | `5 / 27 / 143` | **`0.077 / 0.075 / 0.093`** | `78.1 / 86.1 / 86.3%` | **`0.986 / 0.575 / 0.190`** | `1.00 / 0.96 / 0.91` | **`0.998 / 0.280 / 0.322`** | `+0.62 / +0.50 / +0.39` |
| Odd cycle | `C13_d1 / d2 / d3` | `6 / 39 / 234` | `0.067 / 0.052 / 0.122` | `77.8 / 80.3 / 89.7%` | `0.980 / 0.594 / 0.254` | `1.00 / 1.00 / 0.49` | `0.998 / 0.066 / 0.014` | `+0.65 / +0.53 / +0.49` |
| Exp-gap | **`G27_d1 / d2 / d3`** | `6 / 36 / 216` | **`0.500 / 1.250 / 2.375`** | `64.3 / 79.8 / 89.5%` | `1.000 / 1.000 / 1.000` | `1.00 / 0.60 / 0.47` | `0.348 / 0.049 / 0.005` | `+0.41 / +0.39 / +0.36` |
| Weighted `C_5` | `P*` (`k=1..4`) | — | `0.0016 / 0.0027 / 0.0039 / 0.0047` | — | — | — | — | — |
| Weighted `C_5` | `P_R` (`k=1..4`) | — | `0.0018 / 0.0030 / 0.0042 / 0.0050` | — | — | — | — | — |

---

## 3. Track 3 — Pure `{0,1}` Leakage Floor `V_d^{free}(floor(vt^d))` & Cross-Pollination

Script: [`check_track3_binary_leakage_floor_and_cross_pollination.py`](checks/check_track3_binary_leakage_floor_and_cross_pollination.py) · Data: [`track3_results.json`](data/track3_results.json)

| Graph | `d` | `M = floor(vt^d)` | `V_IS` | `V_free` (best upper bnd) | `ratio` | `round + edge` | Internal edges | `wt/d` (`IS` vs `free`) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: | :--- |
| `C_7` | 1 | `3` | `0.10589` | `0.10589` | `1.000` | `0.1059 + 0.0000` | `0` | `1.000` vs `1.000` |
| `C_7` | 2 | `11` | `0.10069` | **`0.05666`** | **`0.563`** | `0.0006 + 0.0560` | `1` | `0.905` vs `0.861` |
| `C_7` | 3 | `36` | `0.10658` | `0.09533`\* | `0.894` | `0.0144 + 0.0810` | `6` | `0.854` vs `0.833` |
| `C_7` | 4 | `121` | `0.12178` | **`0.11514`** | **`0.945`** | `0.0013 + 0.1139` | `34` | `0.827` vs `0.775` |
| `C_7` | 5 | `401` | `0.09521` | **`0.09020`** | **`0.947`** | `0.0024 + 0.0879` | `124` | `0.821` vs `0.791` |
| `C_9` | 1 | `4` | `0.09002` | `0.09002` | `1.000` | `0.0900 + 0.0000` | `0` | `1.000` vs `1.000` |
| `C_9` | 2 | `19` | `0.05613` | `0.06018` | `1.072` | `0.0006 + 0.0596` | `2` | `1.000` vs `0.884` |
| `C_9` | 3 | `82` | **`0.02330`** | `0.03463` | **`1.486`** | `0.0108 + 0.0238` | `3` | `1.000` vs `0.923` |
| `G_27` | 1 | `9` | `0.50000` | `0.17778` | `0.356` | `0.0000 + 0.1778` | `4` | `1.000` vs `1.000` |
| `G_27` | 2 | `81` | `1.25000` | `0.23802` | `0.190` | `0.0000 + 0.2380` | `221` | `0.600` vs `0.985` |

_\*An earlier cold SA run on `C_7 d = 3, M = 36` reached `V_free = 0.09142` (`8` edges, `ratio = 0.858`), proving the warm-started value `0.09533` is strictly an upper bound on the true minimum._

---

## Cross-Pollinated Synthesis & What Changes Next

1. **Corridor unchanged** (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`).
2. **Why past `C_7` heuristics stalled (single root cause):** By `d = 5`, **`91.4%`** of the gap variance on `I^c` is **invisible to local blocking multiplicity `m(u)`** (`R^2_mult = 0.086`), and lives in **`~0.13 * 5^d` diffuse, bulk high-weight (`wt/d = 0.82`) `±2`-mixed Fourier modes** (`90.9%` have `n_2 >= 1`). Any algorithm guided by `m(u)`, `m = 1` holes (`0.7%`), or low-weight slices is blind to >90% of the gap.
3. **Fresh structural hypothesis for Move 143 (direct bridge from gap anatomy to `d = 6`):**
   - At `d = 5`, extending `I_367 → S_401` (`M = floor(vt^5)`) creates only `124` internal edges and **drops** `V` from `0.0952 → 0.0902`. **Lift `S_401` (not `I_367`) to `d = 6`** (assigning safe `C_7` shifts in coordinate 6 to break the `124` edges while exploiting `S_401`'s flatter `Psi` field!) AND simultaneously run **FFT-based `Psi`-variance descent directly on `C_7^6`** targeting high-`wt/d` (`>= 0.82`) diffuse spectra instead of `d6_M1120`'s low-weight slice-wave basin (`wt/d = 0.740`).
   - Also check the **analytic side**: test whether the **`n_2 >= 1` (`90.9%`) diffuse bulk modes** obey a **Galois-conjugate uncertainty floor** separating `C_7` and `C_11` from Galois-silent `C_9` (`R^2_mult = 1.000, N_eff_frac = 0.006`).
