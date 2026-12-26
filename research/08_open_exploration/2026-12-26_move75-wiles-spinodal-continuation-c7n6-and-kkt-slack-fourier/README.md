# Move 75 — Continuous Spinodal Continuation (`C_7^{3..6}`), Heavy-Core Exclusion (`Thm 75-1`), Entropy–Activity Ceiling (`Thm 75-2`), & Slack–Fourier $k_3$-Parity (`Thm 75-3`)

_Date: 2026-12-26 · Status: `closed` · Hardware: `wick` 32c CPU (`12m26s`, `m75b: 1.03 s`, `CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · Zero-MM AST: **`14,796` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=18 failed=[]`**_

## Headline Results (Full Details in [`PROOF_NOTE_M75.md`](PROOF_NOTE_M75.md))

- **Three Exact Theorems (`0` Violations across `104` Saved Witnesses & `60/60` `np.fft.fftn` Checks):**
  - **`Thm 75-1` (Heavy-Core Exclusion):** $I_{\mathrm{iso}}$ (`0` edges to rest of support) & $C_{\delta_k}$ ($\delta_k = s_0^k/(1+s_0^k)$, `0` $d_H \le k$ edges) hold identically.
  - **`Thm 75-2` (Entropy–Activity Ceiling):** $0 \le R_2/n \le R_\varphi/n \le (H - \ln(1/Z))/n \le h_3(\bar{\mu}) - \bar{\mu}\ln(1/s_0)$ (bypasses `S1` `eta = 0^+` gap, `T4-KILL-1`, `Thm 72-1`).
  - **`Thm 75-3` (Slack–Fourier $k_3$-Parity):** Exact Fourier lock $\hat{\sigma}(\xi) = \lambda_\xi(s_0)\hat{p}(\xi)$ & $k_3$-decomposition of $n\bar{\mu}$.
- **`75-A` (Spinodal Melting & Spontaneous Crystallization):** `C_7^5 code_I367` melts smoothly (`iso: 326 (88%) @0.700 → 112 (30%) @0.600 → 33 (9%) @0.5924 → 2 (1%) @0.580 → 0 @0.560`); **every fluid branch (`C_7^3..C_7^6`) spontaneously crystallizes right at `s_0 = u_1(C_5) = 0.618034`** (`C_7^6 S87^2: iso 1 → 169 (14%)`). Code–fluid crossover moves down with $n$ (`n=4: 0.63–0.65`, `n=5: 0.592–0.600`, `n=6: 0.600–0.618`); **`0`** strict KKT points `<= 0.580` hit `bm < 0.05` or `R_phi <= 0`.
- **`75-B` (`M_{k_3}[1]` Dominance & Globally Flat Slack):** `M_{B_0\setminus\{0\}}` vanishes/flips negative at `0.580` (`-0.0075` `C_7^5`, `+0.0020` `C_7^6`), leaving **`M_{k_3}[1]` as the sole dominant negative stabilizer**; slack $L^2$-concentration stays flat `1.14–1.78` even at `N = 117,649`; `ex/ceil` drops to `0.101` (`C_7^5@0.650`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M75.md`](PROOF_NOTE_M75.md) · [`m75a_kkt_spinodal_continuation_and_c7n6.py`](m75a_kkt_spinodal_continuation_and_c7n6.py) · [`m75b_kkt_slack_fourier_and_rphi_k3_anatomy.py`](m75b_kkt_slack_fourier_and_rphi_k3_anatomy.py) · [`m75a_out.json`](m75a_out.json) · [`m75b_out.json`](m75b_out.json) · [`checks/verify_move75.py`](checks/verify_move75.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-26_move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier/checks/verify_move75.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._
