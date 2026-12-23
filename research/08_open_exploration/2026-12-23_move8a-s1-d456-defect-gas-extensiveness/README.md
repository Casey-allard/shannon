# Move 8a — Matrix-Free `d = 2..6` (`I_10, I_33, I_108, I_367, I_1120`) `S_lt1` Defect-Gas Extensiveness (`S1`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`114/114` checks, `worst_err = 1.60e-16`); `PROMOTE` rule NOT met (`5*g_5 = 0.0272 < 3*g_3 = 0.0567`, `L_5(0.60) = 0.0124..0.0128 >= 0.010`); `L_n(0.60)` stays flat at `0.0124..0.0149` across `d = 2..6` (still `< 0.01789`)** |
| Date | 2026-12-23 |
| Seam | **`S1`** (direct matrix-free follow-up to Move 7a) |
| Question | Does the Move 7a 1-layer `S_lt1` defect-gas log-drop `n*g_n(s)` grow linearly with `d` across $C_7^{\boxtimes d}$ (`d=2..6`: `I_10, I_33, I_108, I_367, I_1120`), or does `L_n(s) = (1/n)ln(vartheta^n m_n(s))` swallow the gap on `I_367` (`d=5`)? |
| Closed assumptions tested | Move 7a's hypothesis that `S_lt1` around optimal `I_n` drives a linearly growing total log-drop `n*g_n(0.60)`. |
| Scripts & data | [`move8a_extensiveness.py`](move8a_extensiveness.py) (`67.80 s`, single-threaded, 100% matrix-free Kronecker matvec + `3^d` sparse-column FW) · [`move8a_results.json`](move8a_results.json) (`1,128.4 KB`) |
| Verifier | [`checks/verify_move8a.py`](checks/verify_move8a.py) — **`OVERALL: PASS | failed=[]`** (`114/114` zero-shared-code checks, `worst_err = 1.60e-16`). |

## Headline Verdict (vs. Pre-Committed Promote / Kill Rule)

1. **`S_lt1` defect-gas `PROMOTE` rule FAILED on `I_367` (`d = 5`) at `s = 0.60`:**
   - Pre-committed `PROMOTE` required `n*g_n(0.60)` growing across `d = 3 -> 4 -> 5`, `g_5(0.60) >= 0.008`, and `L_5(0.60) < 0.010`.
   - Observed on all three `I_367` crystals (`seed`, `min_deg1` pool #117, `max_deg1` pool #0): **`5*g_5 = 0.02719..0.02783` (1L) / `0.02906..0.02912` (unc)** — **HALF** of `3*g_3 = 0.05668` and `4*g_4 = 0.05654`! `g_5 = 0.00544..0.00582 < 0.008`, `L_5 = 0.01262..0.01275 (1L) / 0.01237..0.01238 (unc) >= 0.010`, and `Lam_5(0.60) = 0.0529..0.0543` (`2.8×` below `Lam_3 = 0.1502`).
2. **Exact identity `L_n(s) + g_n(s) = ln(vartheta) - (1/n)ln|I_n|` explains the entire `d = 2..6` table:**
   - `L_n(0.60)` is **nearly flat across `d = 2..6`: `0.0124 .. 0.0149`** — regardless of `|I_n|`!
   - `n*g_n(0.60)` collapsed on `I_367` (`0.0272`) and spiked on `I_1120` (`0.0858` 1L / `0.0894` unc) **purely because** `I_367` (`delta_tot = 0.01819`) is already much closer to `vartheta` than `I_108` (`0.02873`) or `I_1120` (`0.02908`).
   - All three `I_367` witnesses (`deg1 = 7, 8, 15`) converge to identical `L_5(0.60) = 0.01237..0.01238` (and `0.00887..0.00888` at `r = 1.04`).
3. **Near-borderline nuance (why `L_n(s)` is NOT dead above `0.013`):**
   - Pre-committed `KILL` threshold was `L_n(0.60) >= 0.013` AND `g_5 < 0.004` (or `5*g_5 <= 3*g_3`). `5*g_5 <= 3*g_3` triggered clearly, while `L_5(0.60) = 0.01237` (unc) sits strictly between `0.010` and `0.013` (and `< 0.01789` `C23` gap); at `r = 1.04` (`s = 0.57716`), `L_5 = 0.00887 < 0.010` (`5*g_5 = 0.04657`, `g_5 = 0.00931`).
   - **Also confirmed on `I_108_a` (`d=4`):** random non-`I_108` multi-starts (`Unif + 3 Dirichlet`) are **strictly worse** than the `I_108`-anchored basin at every `r` (`0.0085618` vs `0.0085425` at `1.04`; `0.0088287` vs `0.0087491` at `0.60`; `0.0090514` vs `0.0088978` at `1.12`).
4. **126-crystal `I_367` pool shadow spectrum (`c2_highport_367_pool.json`, 126/126 valid):**
   - **`deg1` min/med/max = `8 / 11.0 / 15` (`0/126` have `deg1 = 0`)**; `|S_lt1(0.60)|` min/med/max = `2,089 / 2,137 / 2,164`; `min_h(0.60)` min/med/max = `0.12960 / 0.14256 / 0.29376`.
   - Picked extremes: `pool #117` (`deg1 = 8, deg2 = 235, |S_lt1| = 2,140, min_h = 0.29376`) and `pool #0` (`deg1 = 15, deg2 = 228, |S_lt1| = 2,145, min_h = 0.12960`).

## 1. Unified `d = 2..6` Scaling at `s = 0.60` (`r = 1.081163`)

| Witness | `d` | `|I|` | `delta_tot` | `deg1` | `|S_lt1|/|I|` | `1L m` | `1L g_n` | `1L n*g_n` | `1L L_n` | `1L Lam_n` | `1L supp` | `mass(I)` | `unc L_n` | `unc n*g_n` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `I_10` | 2 | 10 | `0.04797` | 5 | `2.70x` | `0.0932571` | `0.03491` | `0.06981` | `0.01306` | `0.1499` | 20 | `0.724` | `0.01306` | `0.06981` |
| `I_33_orb467` | 3 | 33 | `0.03376` | 0 | `4.00x` | `0.0287572` | `0.01745` | `0.05236` | `0.01631` | `0.1539` | 69 | `0.803` | `0.01631` | `0.05236` |
| `I_33_orb928` | 3 | 33 | `0.03376` | 0 | `4.36x` | `0.0286843` | `0.01830` | `0.05490` | `0.01546` | `0.1643` | 65 | `0.669` | `0.01512` | `0.05590` |
| `I_33_orb503` | 3 | 33 | `0.03376` | 9 | `4.15x` | `0.0286333` | `0.01889` | `0.05668` | `0.01487` | `0.1502` | 71 | `0.788` | `0.01487` | `0.05668` |
| `I_108_a` | 4 | 108 | `0.02873` | 6 | `8.05x` | `0.0087503` | `0.01414` | `0.05654` | `0.01459` | `0.1297` | 237 | `0.720` | `0.01456` | `0.05667` |
| `I_108_b` | 4 | 108 | `0.02873` | 4 | `8.06x` | `0.0087510` | `0.01411` | `0.05645` | `0.01462` | `0.1339` | 218 | `0.722` | `0.01455` | `0.05673` |
| `I_367_seed` | 5 | 367 | `0.01819` | 7 | `5.88x` | `0.0026517` | `0.00544` | **`0.02719`** | `0.01275` | **`0.0543`** | 632 | `0.887` | **`0.01237`** | `0.02912` |
| `I_367_min_deg1` (#117) | 5 | 367 | `0.01819` | 8 | `5.83x` | `0.0026517` | `0.00544` | **`0.02719`** | `0.01275` | **`0.0543`** | 633 | `0.887` | **`0.01237`** | `0.02912` |
| `I_367_max_deg1` (#0) | 5 | 367 | `0.01819` | 15 | `5.84x` | `0.0026500` | `0.00557` | `0.02783` | `0.01262` | `0.0529` | 615 | `0.886` | `0.01238` | `0.02906` |
| `I_1120` | 6 | 1120 | `0.02908` | 238 | `33.18x` | `0.0008195` | `0.01430` | `0.08579` | `0.01478` | `0.0969` | 2944 | `0.709` | `0.01418` | `0.08940` |

## 2. `L_n(s)` Across `r = s/u_1 in {1.04, 1.0812, 1.12}` (Unconstrained)

| Witness (`d`) | `r=1.04` (`s=0.5772`) `L_n` | `r=1.0812` (`s=0.6000`) `L_n` | `r=1.12` (`s=0.6216`) `L_n` |
|---|---:|---:|---:|
| `I_10` (`2`) | `0.00690` | `0.01306` | `0.02256` |
| `I_33_orb503` (`3`) | `0.00830` | `0.01487` | `0.01962` |
| `I_108_a` (`4`) | `0.00859` | `0.01456` | `0.01878` |
| `I_367_min_deg1` (`5`) | **`0.00887`** | **`0.01237`** | **`0.01379`** |
| `I_1120` (`6`) | `0.00963` | `0.01418` | `0.01672` |

*(Full `kkt_dom`, `kkt_full`, `Lambda_n`, sparse supports, and `I_108_a` multi-starts in [`move8a_results.json`](move8a_results.json). Note: `I_367` `r=1.04` stopped at `kkt_full = 1.9e-6..2.9e-6` and `I_1120` stopped at `9.3e-6..1.3e-5` after `max_iter`.)*

## 3. Next Steps

- **Do NOT chase `S_lt1` around `I_n` as an all-`n` extensive proof** — `I_367` already cuts `n*g_n(0.60)` in half (`0.0567 -> 0.0272`) and `Lam_5(0.60)` by `2.8×` (`0.150 -> 0.054`), while `L_n(s)` is flat (`0.0124..0.0149` at `0.60`, `0.0069..0.0096` at `0.5772`) and shrinks toward `s = u_1^+`.
- Remaining Convocation 3 local moves: **Move 7b** (`d=6` `3+3` packing comparing `orb 467/928` vs `orb 0/503`, record `1,120`) and **Move 7c** (coordinated half-grid twists `{0, 0.5}^2` on `I_10 × I_10`).
- **Open `S1` follow-up (if revisited):** Check `L_n(s)` on `d = 7` `I_3686` (`3686^{1/7} = 3.235`) and `d = 5` `r = 1.01, 1.02` (does `L_5(s) <= L_4(s)` hold near `u_1^+` as `s -> u_1^+`?).
