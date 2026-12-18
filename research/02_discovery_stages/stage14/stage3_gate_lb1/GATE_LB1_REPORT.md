# Stage 14 Gate LB-1 Report — Prime-13 `[13, 8]_7` Single-Shot Screen

**Verdict:** **`PRUNE Chain 1 ([13, 8]_7) & STOP ALL Stage 3 Compute` (Hard Kill-Switch Triggered Cleanly)**  
**Target Bar (`Wave26^{13}`):** $4{,}675{,}409.049$ vertices (**`0.811027`** of $7^8 = 5{,}764{,}801$; vs $7^{8/13} = 3.311771$).  
**Code Directory:** [`research/02_discovery_stages/stage14/stage3_gate_lb1/`](file:///home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/) (`macwilliams_13_8.py`, `gate_lb1_gpu.cu`, `verify_and_switch_lb1.py`, zero changes to `ShannonC7/`).

---

## 1. Exact `189`-Class Integer MacWilliams Verification (`macwilliams_13_8.py`)
- **Algebraic Sanity Self-Test:** Built the exact `189 x 189` Krawtchouk/MacWilliams matrix over $\mathbb{Z}[u]/(u^3+u^2-2u-1)$ ($u = 2\cos(2\pi/7)$, zero float rounding in `K_mat`). Tested on a full-rank $A \in \mathbb{F}_7^{8\times 5}$: exact divisibility `(K0 + K_mat @ n) % (mult * 16807) == 0` held across all `189` classes, brute-force `|B_bad|` matched identically (`52`), and Poisson summation matched to **`2.331e-15`** (`total_time = 149.36 s`).
- **Budget & Solvers:** Dual Lovász budget `0.02339276` fixes **`42`** classes at $n_j = 0$, bounds **`49`** positive-energy classes, and leaves **`98`** zero-energy classes (`max_abs_K_mat = 851,558,400`, `max_abs_row_bound = 2.132e11 << 2^{63}-1`). Both OR-Tools CP-SAT (`45.05s` full + `20.04s` $d_{\min}\ge 8 \to$ `UNKNOWN`) and HiGHS MILP (`45.39s` + `36.91s` $\to$ `Time limit reached`) left integer spectrum existence open at `~2.5 min`.

---

## 2. RTX 4090 Parallel-Tempering + Pivot Search (`gate_lb1_gpu.cu`)
- **Configuration & Self-Check:** `512` shared-memory blocks $\times$ `64` threads covering all `3,280` projective directions in $\{0,\pm 1\}^8\setminus\{0\}$:
  - Blocks `0..127`: Random full-rank `8 x 5` matrices (nonzero rows/cols enforced).
  - Blocks `128..255`: Diagonal `{1..6}^{13}` rescalings & systematic pivots of elliptic `[13, 5, 8]_7` ($y^2 = x^3 + 3$ over $\mathbb{F}_7$).
  - Blocks `256..383`: Modular `{2, 3, 5, 7, 11, 13}` prime-power Vandermonde, Pythagorean/hyperbolic indefinite form, `PSL(2,7)` Möbius, and Legendre cubic-twist seeds.
  - Blocks `384..511`: Verified `[12, 7]_7` (`|B_bad| = 0`) + random nonzero row `r_8` + pivots.
  - Startup check: **`[SELF-CHECK PASS] Block 0 GPU==CPU exact: bad=2 minwt=3 elov=2657660`**.
- **Run Result (`121.073 s`, `11,799,552,000` moves = `11.80G` evals):**
  - Found **`0`** matrices with `|B_bad| == 0`.
  - Found **`0`** non-degenerate matrices with `|B_bad| == 1, min_bad_wt >= 4`.
  - Best non-degenerate plateau across `11.80B` moves locked at **`|B_bad| = 1, min_bad_wt = 3, E_Lov = 0.37321950`** (`c^3 = 0.17091519` RHS term), dumping `32` distinct verified matrices to `gpu_candidates.json`.

---

## 3. Independent Verification, `[10, 6]_7 + [3, 2]_7` Structure & `K >= 4` Switching (`verify_and_switch_lb1.py`)
- **Exact Verification:** All `32 / 32` candidates independently verified (`rank(A) = 5`, `8` nonzero rows, `5` nonzero cols, Poisson err `< 3e-15`), all at `bad = 1, minwt = 3, E_Lov = 0.37321950`.
- **Structural Anatomy (`Cand 0` / `Cand 1`):** Both lowest-`minE` witnesses decompose directly into a `[10, 6]_7` (`|B_bad| = 0`) code on `6+4` coordinates direct-summed with `[3, 2]_7` (`2+4 = 6 = -1 mod 7`, `|B_bad| = 1`), giving **`0` zero-conflict cosets**, minimum nonzero shift conflict **`min_{s!=0} |E(s)| = 4`**, and an **exact rank-`2` quotient** (`N_q = 49` vertices per color!).
- **`K = 2..7` Exact Quotient CP-SAT & Spectral Lovász Bounds (Relative to `7^8`, Target `> 0.811027`):**

| $K$ | Shift Clique `sum_E` | Exact `SwitchedAffine` UB (LB) | Exact `FiberGauge` UB (LB) | FFT Lovász UB (`Switched` / `Fiber`) | Status |
|---:|---:|---:|---:|---:|---|
| `2` | `4` (`min 4`) | `0.632653` (`0.632653`) `OPT` | `0.632653` (`0.632653`) `OPT` | `0.79026` / `0.79002` | **PRUNED** (`< 0.81103`) |
| `3` | `12` (`min 4`) | `0.653061` (`0.653061`) `OPT` | `0.693878` (`0.693878`) `OPT` | `0.99115` / `0.92313` | **PRUNED** (`< 0.81103`) |
| `4` | `24` (`min 4`) | `0.714286` (`0.673469`) | `0.734694` (`0.693878`) | `1.15722` / `1.05785` | **PRUNED** (`< 0.81103`) |
| `5` | `40` (`min 4`) | `0.775510` (`0.693878`) | `0.775510` (`0.693878`) | `1.37708` / `1.19653` | **PRUNED** (`< 0.81103`) |
| `6` | `60` (`min 4`) | `0.775510` (`0.673469`) | `0.775510` (`0.693878`) | `1.57364` / `1.40511` | **PRUNED** (`< 0.81103`) |
| `7` | `84` (`min 4`) | `0.755102` (`0.673469`) | `0.755102` (`0.693878`) | `1.77857` / `1.56240` | **PRUNED** (`< 0.81103`) |

All `K = 2..7` constructions remain **strictly capped at `<= 0.775510` (`38 / 49`) < `0.811027`** on their exact `49`-vertex quotient, cleanly firing the **Hard Kill-Switch (`PRUNE [13, 8]_7 & STOP ALL Stage 3 Compute`)**.
