# `r2_p4_w09` — `d=6` `M >= 1,118` Flatness & Anti-Bohr Push (New `M = 1,119` Record)

**Scope:** Explicit finite lower-bound independent-set witnesses in `C_7^{boxtimes 6}` (`N = 7^6 = 117,649`, `vartheta(C_7)^6 = 1333.511977389578`). **Not** an upper bound on `Theta(C_7)` (`is_candidate: false`, `gate_passed: false`).

---

## 1. Classification of Results

- **Computer-assisted (exact arithmetic):**
  - **3 staged baselines + 35 curated witnesses** (`M = 1,109..1,119`) all passed **both** independent zero-conflict verifiers in [`script.py`](script.py):
    - Method A: exact Python big-int coordinate bitmasks (`B[j][c]`).
    - Method B: exact vectorized NumPy base-7 uniqueness + chunked all-pairs cyclic `L_inf >= 2`.
    - Exact `Z_7^6` maximality census (`uncovered_in_Z7_6`) and exact `trans_stab_size`, `slice_counts`, `pure_function_axes`, `hole_count_U`, and pairwise overlaps.
  - **NEW `d = 6` record `M = 1,119`** (`rate = 1119^(1/6) = 3.222095050286`, `+1` above `stage25`'s `1,118`, `+10` above `stage22`'s `1,109`): **6 distinct, maximal, zero-conflict `M = 1,119` witnesses** in [`witnesses/`](witnesses/), discovered via two independent routes:
    1. `d6_M1119_raw.txt` — found in 15s by `opt_d6_v2.c` (`1-2` upgrade + spatial-cavity LNS, T6) starting from `data_d6_stage25_1118` (`ov1118 = 757`, `ov1118c2 = 726`), then flatness-polished into `d6_M1119_min_max.txt`, `d6_M1119_min_L4.txt`, `d6_M1119_joint.txt`, and `d6_M1119_min_b1.txt`.
    2. `d6_M1119_low_b1.txt` — exact `+1` extension of `d6_M1118_min_b1.txt` by adding its single uncovered vertex `(0, 3, 3, 3, 1, 1)` (`inter(M1119_raw, M1119_low_b1) = 792`, `union = 1446`).
- **Numerical (float64 6D FFT profiles, validated by `parseval_rel_err <= 1.2e-16` and `E_add_int_err <= 8e-9`):**
  - Full 6D FFT profiles (`max|xhat|/M`, `L4`, `b1_share`, `beta0`, `b123_share`, `E_add_over_rand`, `eff_ndc`, `eff_b1`, heavy `b=1` counts and `F_7` ranks) computed identically to Pod 4's `p4_lead/script.py` convention (`b(chi) = #{j : chi_j in {3, 4}}`).
- **Negative / local-rigidity observations (not proofs of non-existence):**
  - Starting from `staged_d6_1109` (Basin 2, pure function graph on axis 5), neither `opt_d6.c` (`lift`, 10s, 6.25M iters / 2.25M swaps) nor `opt_d6_v2.c` (`lift_cavity`, 20s, 2.81M iters / 1.02M swaps / 10,968 cavity kicks) reached `M >= 1,110` (consistent with `p4_w06`'s exhaustive 3-optimality census).
  - Starting from `d6_M1119_raw.txt` (`lift_cavity`, 45s, 6.10M iters / 1.41M swaps / 23,816 cavity kicks) and `data_d6_stage25_1118_cycle2` (`lift_cavity`, 25s, 2.55M iters / 9,944 kicks), no `M >= 1,120` witness was found.
- **Proved / killed:** No all-`d` `Theta(C_7)` bound claimed or killed.

---

## 2. Exact Staged Baselines (`output.json`)

| Baseline | `M` | `rate` | `max\|xhat\|/M` | `L4` | `b1_share` | `beta0` | `E_add/rand` | `eff_ndc` | `h50/rk` | `h30/rk` | `uncov` | `pfa` | `slice` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `staged_d6_1109` | 1109 | `3.217278013254` | `0.527448` | `1.905422` | `0.386619` | `0.044355` | `2.4390` | `0.074823` | `0/0` | `30/6` | 0 | `[5]` | `[21,320]` |
| `data_d6_stage25_1118` | 1118 | `3.221614964573` | `0.643811` | `3.172360` | `0.372068` | `0.045896` | `3.5116` | `0.077440` | `12/4` | `40/6` | 0 | `[]` | `[95,202]` |
| `data_d6_stage25_1118_cycle2` | 1118 | `3.221614964573` | `0.651090` | `3.232722` | `0.373690` | `0.045985` | `3.5624` | `0.077765` | `12/4` | `42/6` | 0 | `[]` | `[82,212]` |

---

## 3. Verified Curated Pareto Frontier (`M = 1,109..1,119`)

| `M` | `rate` | Best `max\|xhat\|/M` (`file`) | Best `L4` (`file`) | Best `b1_share` (`file`) |
|---:|---:|---|---|---|
| **1119** | **`3.222095050286`** | **`0.646278`** (`d6_M1119_min_max.txt`) | **`3.148196`** (`d6_M1119_min_L4.txt`) | **`0.359979`** (`d6_M1119_low_b1.txt`) |
| 1118 | `3.221614964573` | **`0.637290`** (`d6_M1118_min_max.txt`) | **`3.090318`** (`d6_M1118_min_L4.txt`) | **`0.359767`** (`d6_M1118_min_b1.txt`, `uncov=1`) |
| 1117 | `3.221134521` | `0.643373` (`d6_M1117_min_L4.txt`) | `3.119822` (`d6_M1117_min_L4.txt`) | `0.362391` (`d6_M1117_min_b1.txt`, `uncov=1`) |
| 1116 | `3.220653719` | `0.638268` (`d6_M1116_min_max.txt`) | `3.063328` (`d6_M1116_min_L4.txt`, `uncov=1`) | `0.363199` (`d6_M1116_min_b1.txt`, `uncov=1`) |
| 1115 | `3.220172557` | `0.637705` (`d6_M1115_min_max.txt`, `uncov=1`) | `3.075664` (`d6_M1115_min_L4.txt`, `uncov=2`) | `0.360571` (`d6_M1115_min_b1.txt`, `uncov=1`) |
| 1114 | `3.219691036` | `0.641912` (`d6_M1114_min_max.txt`) | `3.079685` (`d6_M1114_min_L4.txt`, `uncov=4`) | `0.360298` (`d6_M1114_min_b1.txt`, `uncov=1`) |
| 1113 | `3.219209155` | `0.642204` (`d6_M1113_min_max.txt`, `uncov=3`) | `3.086503` (`d6_M1113_min_L4.txt`, `uncov=3`) | `0.358948` (`d6_M1113_min_b1.txt`, `uncov=2`) |
| 1112 | `3.218726912` | `0.643295` (`d6_M1112_min_L4.txt`, `uncov=1`) | **`3.033956`** (`d6_M1112_min_L4.txt`, `uncov=1`) | `0.358114` (`d6_M1112_min_b1.txt`, `uncov=1`) |
| 1110 | `3.217761342` | `0.636932` (`d6_M1110_min_max.txt`, `uncov=2`) | `3.071669` (`d6_M1110_min_L4.txt`, `uncov=4`) | **`0.357981`** (`d6_M1110_min_b1.txt`, `uncov=3`) |
| 1109 | `3.217278013` | **`0.523933`** (`d6_M1109_min_max.txt`, Basin 2) | **`1.848350`** (`d6_M1109_min_L4.txt`, Basin 2) | **`0.358839`** (`d6_M1109_min_b1.txt`, `uncov=1`, Basin 1) |

Key structural takeaway: `data_d6_stage25_1118` and all 6 new `M=1,119` witnesses reside in the `x_0`-slabbed Basin 1 (`chi_0=0` top peaks, `12` modes `>= 0.50M` of `F_7`-rank `4`, `b1_share` pushed down to `0.359979`), cleanly separated (`∩ <= 18`) from the flatter function-graph Basin 2 (`staged_d6_1109`, pushed down to `max=0.523933`, `L4=1.848350`, `h50=0`).

## 4. Key Files

- [`script.py`](script.py) — standalone dual-method exact verifier + 6D FFT profiler (`3 baselines + 35 witnesses`, `all_pass=True`).
- [`output.json`](output.json) — complete exact verification & 6D FFT profile ledger.
- [`opt_d6.c`](opt_d6.c), [`opt_d6_v2.c`](opt_d6_v2.c) — C optimizers using exact `E_add` (`r_diff`), exact `K_b1` physical-space convolution kernel (`err <= 4.6e-13` in float64, `~7e-9` in float32), top-`K` conjugate-pair watchlist + exact 6D radix-7 FFT, peak-killer kicks, and spatial-cavity LNS (compiled binaries deleted).
- [`witnesses/`](witnesses/) — 35 verified explicit coordinate files (`d6_M1109..d6_M1119`), including 6 distinct maximal `M=1,119` witnesses.
