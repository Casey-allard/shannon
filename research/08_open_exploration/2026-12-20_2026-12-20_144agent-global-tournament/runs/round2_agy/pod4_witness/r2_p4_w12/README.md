# `r2_p4_w12` — `d = 7`, `M >= 3,500` Maximally Flat Anti-Bohr Frontier Probe

- **Pod:** `pod4_witness`
- **Status:** `numerical` (exact zero-conflict combinatorial verification and exact `Z_7^7` maximality check; float64 7D FFT spectrum metrics cross-checked against Parseval `<= 5.68e-14` and integer `E_add` `<= 1.19e-7`)
- **Candidate:** `false` (`is_candidate: false`, `gate_passed: false`; finite lower-bound/anti-Bohr witness probe, not an all-`d` upper bound on `Theta(C_7)`)
- **Closest Obstruction Buckets:** `12`, `17`, `18`, `22`, `35`

## Verified Table (`script.py` -> `output.json`, 16/16 Exact PASS)

All Fourier spectra are normalized so `xhat(0) = 1`; `L4 = sum_{chi != 0} |xhat(chi)|^4 = (7^7 * E_add / M^4) - 1`. `B0` is the share of non-DC Parseval energy with all coordinates in `{0,1,2,5,6}` (IID random baseline `(5/7)^7 = 0.09490`). `b1` is the share with exactly one coordinate in `{3,4}`. `rk50/30` is exact `GF(7)` rank of modes with `|xhat|/M >= 0.50` / `>= 0.30`; `gt50/30` counts single modes (out of `823,542`) above `0.50` / `0.30`. `free` is the exact count of uncovered vertices in `Z_7^7`.

### Round-1 / Staged Baselines (re-verified here)

| Label | `M` | `M^(1/7)` | `max\|xhat\|/M` | `L4` | `B0` | `b1` | `eff` | `rk50/30` | `gt50/30` | `free` | `sl` | `func` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|:---:|:---:|
| `baseline_staged_3686` | 3686 | 3.232272 | 0.692482 | 7.349088 | 0.0205 | 0.2419 | 6,732 | 7/7 | 16/188 | 0 | [375,734] | `[]` |
| `baseline_staged_3670_func` | 3670 | 3.230264 | 0.711264 | 12.687088 | 0.0175 | 0.1967 | 3,934 | 7/7 | 26/316 | 0 | [367,734] | `[6]` |
| `baseline_p4w05_flat_3686` | 3686 | 3.232272 | 0.526740 | 3.782517 | 0.0262 | 0.2682 | 13,079 | 7/7 | 16/80 | 0 | [395,708] | `[]` |
| `baseline_p4w05_twist_3670` | 3670 | 3.230264 | 0.740581 | 1.696367 | 0.0319 | 0.3069 | 29,420 | 2/2 | 6/10 | 0 | [367,734] | `[]` |
| `baseline_p4w05_flat_3564` | 3564 | 3.216767 | 0.589830 | 1.373900 | 0.0296 | 0.2853 | 38,528 | 3/3 | 6/24 | 0 | [429,648] | `[]` |

### New Pareto-Nondominated `M >= 3,500` Witnesses (`r2_p4_w12`)

| File / Label | `M` | `M^(1/7)` | `max\|xhat\|/M` | `L4` | `B0` | `b1` | `eff` | `rk50/30` | `gt50/30` | `free` | `sl` | `top mode` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|:---:|---|
| `witness_d7_M3500_minL4.txt` | 3500 | 3.208451 | 0.585916 | **1.096032** | 0.0305 | 0.2837 | **50,086** | 2/3 | 4/18 | 0 | [367,636] | `[4,1,6,0,0,0,0]` |
| `witness_d7_M3507_lowmax_L4.txt` | 3507 | 3.209367 | 0.570310 | 1.186738 | 0.0302 | 0.2845 | 46,072 | 3/3 | 6/20 | 0 | [411,636] | `[3,6,1,0,0,0,0]` |
| `witness_d7_M3564_minL4.txt` | 3564 | 3.216767 | 0.597142 | **1.280788** | 0.0307 | 0.2851 | 41,329 | 3/3 | 6/24 | 0 | [430,647] | `[3,6,1,0,0,0,0]` |
| `witness_d7_M3564_minmax.txt` | 3564 | 3.216767 | **0.580716** | 1.366033 | 0.0299 | 0.2851 | 38,750 | 3/3 | 6/26 | 0 | [432,648] | `[6,4,6,0,0,0,0]` |
| `witness_d7_M3581_minmax_all3500.txt` | 3581 | 3.218955 | **0.524354** | 2.492032 | 0.0301 | 0.2811 | 21,039 | 5/5 | 10/72 | 0 | [364,699] | `[3,1,6,6,0,0,0]` |
| `witness_d7_M3648_minmax_3600.txt` | 3648 | 3.227491 | **0.525863** | 2.645972 | 0.0282 | 0.2835 | 19,091 | 5/6 | 12/74 | 0 | [380,704] | `[1,1,0,3,1,0,0]` |
| `witness_d7_M3660_balanced_3650.txt` | 3660 | 3.229005 | 0.526859 | 2.604101 | 0.0278 | 0.2825 | 19,270 | 5/5 | 12/72 | 2 | [382,696] | `[0,4,6,1,1,0,0]` |
| `witness_d7_M3661_minL4_3650.txt` | 3661 | 3.229131 | 0.669896 | **1.238628** | **0.0373** | **0.3092** | 40,491 | 2/2 | 4/8 | 1 | [381,672] | `[6,4,0,0,0,0,0]` |
| `witness_d7_M3670_minL4.txt` | 3670 | 3.230264 | 0.670351 | **1.247231** | 0.0372 | 0.3093 | 40,014 | 2/2 | 4/8 | 0 | [383,673] | `[1,3,0,0,0,0,0]` |
| `witness_d7_M3686_minL4.txt` | 3686 | 3.232272 | 0.527153 | **2.775615** | 0.0267 | 0.2783 | 17,824 | 5/7 | 12/76 | 0 | [397,698] | `[0,3,1,6,6,0,0]` |
| `witness_d7_M3686_minmax.txt` | 3686 | 3.232272 | **0.526740** | **2.926281** | 0.0271 | 0.2813 | 16,906 | 5/7 | 12/78 | 0 | [437,641] | `[0,3,1,6,6,0,0]` |

*Note:* All 11 witnesses have `func_coords = []` (non-function-graph), `0` out-of-range coordinates, `0` duplicates, and `0` conflicts under both exact verification methods. `witness_d7_M3660_balanced_3650.txt` (`free=2`) and `witness_d7_M3661_minL4_3650.txt` (`free=1`) are non-maximal (still extensible); the other 9 are strictly maximal (`free=0`).

### Best Frontier by Size Tier (`M >= T`)

| Tier | Min `max\|xhat\|/M` | Min `L4` | Gain vs. Round-1 Baseline |
|---|---|---|---|
| `M >= 3500` | `M=3581`: **0.524354** (`L4=2.492032`) | `M=3500`: **1.096032** (`max=0.585916`) | `L4`: `-20.2%` vs. `p4w05_flat_3564` (`1.373900`); `max`: `-0.002386` vs. `p4w05_flat_3686` (`0.526740`) |
| `M >= 3564` | `M=3581`: **0.524354** (`L4=2.492032`) | `M=3661`: **1.238628** (`max=0.669896`) | Also at exact `M=3564`: `max=0.580716` (`-0.0091`) and `L4=1.280788` (`-6.8%`) |
| `M >= 3600` | `M=3648`: **0.525863** (`L4=2.645972`) | `M=3661`: **1.238628** (`max=0.669896`) | First witness below `0.526740` at `M >= 3600` |
| `M >= 3650` | `M=3686`: **0.526740** (`L4=2.926281`) | `M=3661`: **1.238628** (`max=0.669896`) | `L4` strictly below `L4(A_10) = 1.303000` |
| `M >= 3670` | `M=3686`: **0.526740** (`L4=2.926281`) | `M=3670`: **1.247231** (`max=0.670351`) | `L4`: `-26.5%` vs. `p4w05_twist_3670` (`1.696367`), `-90.2%` vs. `staged_3670_func` (`12.687088`) |
| `M >= 3686` | `M=3686`: **0.526740** (`L4=2.926281`) | `M=3686`: **2.775615** (`max=0.527153`) | `L4`: `-26.6%` vs. `p4w05_flat_3686` (`3.782517`), `-62.2%` vs. `staged_3686` (`7.349088`) |

## Proved / Exact vs. Numerical vs. Killed / Negative

- **Exact verified (`script.py`):**
  - All 11 new witnesses + 5 Round-1 baselines pass **Method A** (Python big-int coordinate bitmasks) and **Method B** (vectorized NumPy all-pairs Lee distance) with `0` duplicates, `0` out-of-range coordinates, and `0` conflicting pairs.
  - Exact `Z_7^7` maximality (`uncovered_vertices`) and exact `GF(7)` heavy-mode ranks are verified directly.
  - Exact projections confirm shearing beyond pure products: `A_10` alone has `(max=0.740581, L4=1.303000)` and `A_33` alone has `(max=0.686722, L4=1.572093)`, yet `witness_d7_M3670_minL4` lowers `L4` to `1.247231 < 1.303000` (`max=0.670351 < 0.740581`) and `witness_d7_M3500_minL4` lowers `L4` to `1.096032 < 1.572093` (and `witness_d7_M3564_minL4` reaches `1.280788 < 1.303000`).
- **Numerical (float64 7D FFT):**
  - `Parseval` error `<= 5.68e-14`, DC error `<= 1e-12`, and `E_add` distance from nearest integer `<= 1.19e-7` across all 16 witnesses.
- **Negative / Unachieved (not impossibility proofs):**
  - No `M > 3,686` witness was found.
  - No `M >= 3,500` witness achieved `max|xhat|/M < 0.50` or `L4 < 1.00`: the `3686` basin retained a `W_55555_M367`-like 5D signature (`max ~ 0.524..0.527`), the `3670` basin retained a sheared `A_10` 2D signature (`max ~ 0.670`, `gt(.50/.30) = 4/8` with all other `823,534` modes `<= 0.16`), and the `3564` basin retained a sheared `A_33` 3D signature (`max ~ 0.570..0.597`).
  - Large-kick / scramble probes (logs not persisted) stayed below `M = 3,500` within the budget: `kick=800 + scramble=2000` from `3564` reached `M=3441 (max=0.571465, L4=1.154482)`; `kick=1800 + scramble=3000` from `3686` reached `M=3144 (max=0.337104, L4=0.694694)`; pure random-born `SCRATCH` reached `M=2772 (max=0.069425, L4=0.222140)`.

## Method & Reproduction

- Solver source: `flat7.c` (exact `uint8_t` closed-neighborhood counters in `Z_7^7`, exact radix-7 7D DFT refresh with built-in Parseval guard, active top-`K` conjugate-pair tracking for softmax / `L_p` / `L_inf`, `(1,2)` expansion, targeted mode-projection LNS, and optional `kick`/`scramble`; compiled binary deleted before finish).
- Standalone verifier + 7D FFT analyzer: `script.py`.
- Re-verify everything with:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
```
