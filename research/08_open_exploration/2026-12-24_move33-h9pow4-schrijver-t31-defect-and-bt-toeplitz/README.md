# Move 33 — `33A` $H_9^{1..4}$ Schrijver / $F_1$ Limit, `33B` `T3-1` Defect Hunt ($7^{-r/3}$), and `33C` `BT` Toeplitz Towers (`Theta_lin`)

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 42/42`, zero-shared-code `-B -W error`, `WICK CLEAN`) |
| Started / Closed | 2026-12-24 |
| Question | **33A:** Does $k(\vartheta(H_9) - \vartheta'(H_9^k)^{1/k})$ stay bounded or grow across $k = 1..4$, and does `odd-F1` separate from `single-F1`? **33B:** Do exact antipodal-pair `(7^k-1)/2` codes break `Thm T3-1a` threshold $7^{-r/3}$? **33C (`Theta_lin` scope ONLY):** Do `BT` Toeplitz towers `T_m(S41, B_4)` beat the direct-sum floor $1.10521$ at $r = 8$ under `Thm BT-Parseval` ($W_Z(0) = F_0^r$)? |
| Builds on | [`Convocation 7`](../2026-12-24_convocation7-post-move30-review-board-and-blackboard/README.md) (`Thm T3-1a`, `Thm BT-Parseval`) · [`Move 24`](../2026-12-24_move24-routeb-bt-towers-and-s1-p2star-symmetrized-u1face/README.md) · [`Move 29`](../2026-12-24_move29-u1-boundary-energy-mu-floor-and-h9-power-schrijver-anatomy/README.md) |

---

## Summary of Results (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`)

Verified independently locally by [`checks/verify_move33.py`](checks/verify_move33.py) (single-threaded `-B -W error`, zero shared orbit/solver code). Both `wick:/home/callard/shannon/scratch/move32_work/` and `move33_work/` (including `q_tensor_omp.so`) deleted; `wick` git tree clean, `NO_PROCS`.

---

### 1. Track `33A` — $H_9^{1..3}$ Exact (`CLARABEL optimal`), `odd-F1` Separation, and $H_9^4$ Partial Bracket

Recall $\vartheta(H_9) = 3.31353864$ and $H_9^+ = H_9 + \{F_1 = (1, 4)\}$.

| Power $k$ | `n_orbs` (`single`/`odd`) | `schrijver` $\vartheta'(H_9^k)$ (root) | `single-F1` (root) | `odd-F1` (root) | Gap $\vartheta(H_9) - \text{rt}$ | $k \cdot \text{gap}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `16` (`1` / `1`) | `3.30851861` (`3.308519`) | `3.30851854` (`3.308519`) | `3.30851854` (`3.308519`) | `0.005020` | `0.005020` |
| `2` | `343` (`14` / `14`) | `10.94717486` (`3.308652`) | `10.94749607` (`3.308700`) | `10.94749607` (`3.308700`) | `0.004887` | `0.009774` |
| `3` | `5,408` (`133` / `134`) | `36.22432206` (`3.308771`) | `36.22715376` (`3.308858`) | **`36.22713828` (`3.308857`)** | `0.004767` | `0.014302` |
| `4` *(partial)* | `63,091` (`952` / `966`) | `[119.840604, 194.772868]` (`[3.308651, 3.735787]`) | — | — | — | *open* |

- **New exact finding at $k = 3$:** `odd-F1` separates strictly below `single-F1` (`36.22713828 < 36.22715376`, `134` vs `133` zeroed orbits), and $k \cdot (\vartheta(H_9) - \vartheta'(H_9^k)^{1/k})$ grows nearly linearly (`0.00502 -> 0.00977 -> 0.01430`) as the per-letter gap barely shrinks (`-0.00012`/power).
- **Honest $H_9^4$ engineering note:** Using compiled L2-resident C/OpenMP `q_tensor_omp.so` (`0.159s`/transform on `6,561×6,561`, `err = 4.64e-12`, `40.5x` faster than Python `tensordot`) plus direct sector-`eigh` (`[625, 500, 400, 320, 256]`, `H_9^2` check `err = 5.36e-14`), uncontended `TENSOR_ADMM` ran at `0.81 s/iter` (`1,200` iters: `UB_rig: 405.35 -> 194.77`, `rp = 4.4e-3`, `rd = 2.0e-3`, `rho = 16.0`), stopped honestly at `max_iters = 1200` without burning an hour on unaccelerated `O(1/sqrt(it))` ADMM. The outlier-sensitive `max_i / (-max_{off})` dual bound on non-VT `H_9^4` remains open for an Anderson-accelerated / 2nd-order dual solver (with `H_8^4` control and `odd-F1`/`single-F1` at $k = 4$).

---

### 2. Track `33B` — `T3-1` Defect Hunt (Zero Violations of $7^{-r/3}$)

Searched canonical **antipodal pairs** $(7^k - 1)/2$ (`171` for $k = 3$, `1,200` for $k = 4$) with $|v \cdot c|_7 = 3$ (fixing an earlier projective-line $(7^k-1)/6$ omission that missed `2m, 3m` scalings).

| Instance | Required $r_{\text{req}}$ | Threshold $7^{-r/3}$ | Min full-rank $|D|$ | Best ratio vs $7^{-r/3}$ | Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `D2` calibration | `1` | `0.273276` ($r=2$) | — | `1.345445` | Killed by `Thm T3-1a` (`r* = 1`) |
| `D3` calibration | `2` | `0.273276` | — | `0.977927` | Chiral exact (`supp = 4`) |
| `[7, 3]` | `2` | `0.273276` | `2` (`255` hits) | `0.844754` | All passed `Thm T3-1a`; `p_1` |
| **`[6, 3]`** | `3` | `1/7 = 0.142857` | `3` (`231` hits) | **`1.000000`** | Exact `1/7` (`supp = 7`, `b0_err <= 1.3e-15`) |
| `[5, 3]` | `4` | `0.074680` | `10` (`57` hits) | `0.845921` | Matches `p_2*` (`supp = 21`) |
| `[10, 4]` | `2` | `0.273276` | `2` | `0.844754` | Exact `p_1 * 7^{-2/3} = 0.23085101` (`supp = 5`) |
| `[8, 4]` | `4` | `0.074680` | `None` (in 256 SA restarts) | — | `move33b` found `min |D| = 10` |
| `r3_structured` (`5` cases) | `2` | `0.273276` | — | `0.977927` | `breaks_7m_rstar_3 = False` |

**Result:** **ZERO violations** of $7^{-r/3}$ across all tested codes and structured defects.

---

### 3. Track `33C` — `BT` Toeplitz Towers (`Theta_lin(C_7)` Scope ONLY, `8/8` Verified)

All 8 towers use exact `Thm BT-Parseval` normalization ($W_Z(0) = F_0^r$, `E_+* >= (1 + E[Y_-])^2 >= 1`, `EY^2` identity error `<= 2.0e-15` replayed locally on `r=4`). Corrected the initial `move33c` `rt_Dir` display formula to exact Move 24A `((1 + E[h]/t_min)/F_0^r)^{1/r}` and `rt_CS_primal = ((1 + (F_0^r - 1)/sqrt(E_+*))/F_0^r)^{1/r}`.

| Tower ($r$) | `n_Z` | $E_+$ `[LB, UB]` | `gap` | $\log(E_+^*)/r$ | `rt_CS_primal` | `rt_Dir_cert` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `S41_11_ORIG_r4` (`4`) | `260` | `[1.06046, 1.06046]` | `9.83e-7` | `0.01468` | `0.99390` | **`0.98847`** |
| `T2_R2MIN_Bstar_r4` (`4`) | `396` | `[1.12219, 1.12219]` | `9.62e-7` | `0.02882` | `0.98808` | **`0.97990`** |
| `T3_R2MIN_Bstar_r6` (`6`) | `21,486` | `[1.10657, 1.11002]` | `3.45e-3` | `0.01740` | `0.99192` | **`0.98657`** |
| `T2_R3MIN_B3_r6` (`6`) | `30,402` | `[1.13433, 1.15599]` | `2.17e-2` | `0.02416` | `0.98881` | **`0.98236`** |
| `S41_11_ORIG_x2_r8` (`8`) | `1,180,920` | `[1.09684, 1.10521]` | `8.37e-3` | `0.01250` | `0.99394` | **`0.98908`** |
| `T4_R2MIN_Bstar_r8` (`8`) | `1,106,976` | `[1.00891, 1.11102]` | `1.02e-1` | `0.01316` | `0.99362` | **`0.99478`** |
| `T2_S41_B4_dense_r8` (`8`) | `742,562` | `[0.94528, 1.08881]` | `1.44e-1` | `0.01064` | `0.99484` | **`0.99963`** |
| **`T2_S41_B4_diag_r8` (`8`)** | **`743,674`** | **`[0.97414, 1.08072]`** | `1.07e-1` | **`0.00970`** | **`0.99529`** | **`0.99858`** |

- **New `Theta_lin` `r=8` low:** Diagonal coupling `B_4 = diag(1, 5, 1, 5)` on `S41_11_ORIG` pushes `E_+*` to **`1.08072` (`log/r = 0.00970`, `-0.0245` below direct sum `S41_11_ORIG_x2_r8 = 1.10521`)**, and dense coupling pushes it to `1.08881`. Every `r=8` tower achieves certified **`rt_Dir_cert < 1.0`** (resolving Move 24A's 150-iter dual-convergence overhang). Scope remains strictly `Theta_lin(C_7)`.

---

## Artifacts & Verification

- Scripts: [`move33a_h9pow4_schrijver_wick.py`](move33a_h9pow4_schrijver_wick.py) · [`move33a_h9pow4_tensor_admm_wick.py`](move33a_h9pow4_tensor_admm_wick.py) · [`q_tensor_omp.c`](q_tensor_omp.c) · [`move33b_t31_defect_hunt_wick.py`](move33b_t31_defect_hunt_wick.py) · [`move33b2_k4_and_r3_eval_wick.py`](move33b2_k4_and_r3_eval_wick.py) · [`move33c_bt_toeplitz_parseval_wick.py`](move33c_bt_toeplitz_parseval_wick.py) · [`move33c_r8_parallel_wick.py`](move33c_r8_parallel_wick.py)
- Outputs: [`move33a_h9pow4_schrijver_wick_out.json`](move33a_h9pow4_schrijver_wick_out.json) · [`move33b_t31_defect_hunt_wick_out.json`](move33b_t31_defect_hunt_wick_out.json) · [`move33b2_k4_and_r3_eval_wick_out.json`](move33b2_k4_and_r3_eval_wick_out.json) · [`move33b3_k4_smallest_out.json`](move33b3_k4_smallest_out.json) · [`move33c_bt_toeplitz_parseval_wick_out.json`](move33c_bt_toeplitz_parseval_wick_out.json)
- Independent Verifier: [`checks/verify_move33.py`](checks/verify_move33.py) (zero shared code, single-threaded `-B -W error`).
