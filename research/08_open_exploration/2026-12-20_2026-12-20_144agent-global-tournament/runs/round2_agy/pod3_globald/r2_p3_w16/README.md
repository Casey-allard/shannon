# r2_p3_w16 — `d=4` Exact Non-Edge/Edge-Zero Sensitivity & `CLARABEL` Numerical-Stability Audit

- **Pod:** `pod3_globald`
- **Status:** `numerical` (solver-soundness, conditioning, and sensitivity audit; **not** a $\Theta(C_7)$ upper-bound candidate)
- **Closest Obstruction Buckets:** `[25, 27]` (degree-2 RLT-2+Shor/PSD saturation at $d \ge 4$ and fixed-level Terwilliger SDP asymptotic lock to $\vartheta(C_7)$)
- **Environment:** Python `3.15.0` (`-B -W error`), `clarabel 0.11.1`, `scs 3.4.0`, `numpy 2.5.4`

## Files

- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w16/script.py) — self-contained $H_0 = B_d$-reduced Schur–Weyl 3-point Terwilliger SDP (`L1` + full `L0` including `1 - c` row/col) builder, `CLARABEL`/`SCS` dual-eigenvalue auditor, and `d=4` RLT-2+Shor/PSD `edge=0` audit.
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w16/output.json) — full numerical audit record (note: initial `d2_grid` used `include_ie1=False`, superseded by the clean strictly-infeasible `d2_grid_with_ie1` + `d2_grid_note`).
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w16/submission.json) — structured submission record.

## Key Verified Results

### 1. Exact Algebraic Self-Checks & Calibration (Tier 1)

- **Schur–Weyl Young basis exactness** for `(r, m) in {(4,2),(3,2),(4,3),(3,3),(4,4),(3,4)}`: orthogonality error $\le 2.00\times 10^{-15}$, Frobenius relative error $\le 1.08\times 10^{-15}$, eigenvalue match $\le 1.51\times 10^{-14}$.
- **Orbit counts (exact directed-pair sum verified):**
  - `C_7^3`: `n_var=423` (`x=16, t=406`), `10` blocks (max `30x30`), `sum_tri1=1536`, `sum_tri0=1557`.
  - `C_7^4`: `n_var=3161` (`x=30, t=3130`), `19` blocks (max `60x60`, `L0` block 0 is `36x36`), `sum_tri1=10491`, `sum_tri0=10527`, `nnz(A)=824,994` (`44,879 x 3,161`).
- **Bucket-27 calibration (`CLARABEL`, `tol=1e-10`):**
  - `C_5^1 = 2.000000000` (`Solved`, `minZ1=4.01e-11`), `C_5^2 = 5.000000000` (`AlmostSolved`, `minZ1=1.01e-10`).
  - `C_7^1 = 3.000000000` (`Solved`, `minZ1=3.94e-11`), `C_7^2 = 10.259282834` (`AlmostSolved`, `minZ1=8.01e-11`, matches `10.259283` and unreduced `49x49` CVXPY to `6.2e-8`).
  - `C_7^3 = 35.127306316` (`Solved`, `minL1=-1.09e-10`, `minZ1=+2.20e-10`) — **`5.75e-4` tighter** than Bucket 27's printed `35.127881` because full `L0` (`1 - c` row/col) is included.
- **Real `d=4 M=108` witness (`witness_REPAIRED_d4_108_from107_108v.json`) across all 38 PSD blocks (`19 L1 + 19 L0`):**
  `c*N = 108.000000`, `min_eig(L1) = -3.61e-17`, `min_eig(L0) = -1.29e-16`, `ie_viols = (nonneg=7.14e-19, ie1=7.14e-19, ie2=0.0, ie3=0.0)`.

### 2. `CLARABEL` Scaling, Equilibration & `p6_w03` Scale-Disparity Audit (Tier 2)

- **Default `d=3` equilibration & variable rescaling (`no_ie`, `tol=1e-9`):** all 8 configs (`unscaled`, `orbit_var_scale`, `col_equil`, `col+row_equil_lin`, `eq=ON/OFF`) return `status=Solved`, `val = 35.12730631..35.12730658`, `minL1 in [-2.18e-10, -5.50e-11]`, `minZ1 in [+2.20e-10, +1.32e-09]`, `iters = 21..25` (`5.31..8.06 s`; `full` with all IE rows takes `38 iters / 13.17 s`).
  - Backend finding: `CLARABEL` with `chordal_decomposition_enable=True` + `direct_solve_method="faer"` (default) solves `d=3 no_ie` in `11.13 s` (`25 iters`) while `qdldl` exceeded `60 s`.
- **`d=3` block scale disparity (`L1` scaled by `s in {1e-6, 1e-4, 1e-3, 1, 1e3}`):**
  `CLARABEL`'s default Ruiz equilibration clamps scaling to `[1e-4, 1e4]`. For `s <= 1e-3`, **both** `eq=1` and `eq=0` degrade to `AlmostSolved` (`150` iters) with badly corrupted unscaled primal eigenvalues while *appearing* PSD in scaled space:
  - `s=1e-3, eq=1`: `val=35.132117`, `L1_unsc=-2.92e-4` vs `L1_seen=+4.91e-15`.
  - `s=1e-4, eq=1`: `val=35.339974`, `L1_unsc=-3.18e-3` vs `L1_seen=+3.61e-16`.
  - `s=1e-6, eq=1`: `val=36.050423`, `L1_unsc=-5.03e-3` vs `L1_seen=+1.08e-17` (`eq=0`: `36.408813`, `L1_unsc=-1.97e-2`).
  - At `s=1e+3`, primal stays tight (`L1_unsc=-3.14e-12`), but the *dual* block shrinks (`Z1_seen=5.96e-14` vs `Z1_unsc=5.96e-11`).
- **Provably infeasible fixed-`c` stress test (`c = (opt + delta)/N`), reproducing `p6_w03` directly on Terwilliger SDPs:**
  - **`d=2` (48 strictly-infeasible runs with `include_ie1=True`):** **26 / 48** falsely returned `Solved`/`optimal` — `CLARABEL(eq=1)`: **`8/16`**, `CLARABEL(eq=0)`: **`11/16`**, `SCS(eps=1e-8)`: **`7/16`**. Worst false-`Solved`: `CLARABEL(eq=1, delta=1e-3, s=1e-6)` with `L1_unsc=-1.57e-5` (`L1_seen=+2.30e-14`); `CLARABEL(eq=0, delta=1e-3, s=1e-6)` with `L1_unsc=-1.62e-4`; `SCS(delta=1e-3, s=1e-6)` with `L1_unsc=-2.45e-2` (`L1_seen=-2.67e-22`).
  - **`d=3` (6 strictly-infeasible runs, `CLARABEL eq=1`):** **`4/6`** falsely returned `status=Solved` at `s in {1e-4, 1e-6}` (`delta=1e-4, s=1e-4`: `L1_unsc=-6.55e-7`; `delta=1e-4, s=1e-6`: `L1_unsc=-1.29e-5`; `delta=1e-6, s=1e-4`: `L1_unsc=-1.08e-7`; `delta=1e-6, s=1e-6`: `L1_unsc=-1.27e-5`). At `s=1`, `CLARABEL` returned `AlmostSolved` (never `PrimalInfeasible`).

### 3. Non-Edge IE Ablation & Edge-Zero Sensitivity

- **Sharp `d=2` vs `d=3` non-edge IE transition:**
  - At `d=2`, `ie1` ($t_\tau \le x_o$, i.e. $\mathbb{E}[x_0 x_u (1-x_v)] \ge 0$) is **strictly binding**: removing it raises `theta_3(C_7^2)` by **`+0.000999868`** (`10.259282834 -> 10.260282702`, `ie1_viol=6.92e-4`). `ie2` and `ie3` are slack.
  - At `d=3`, **all three IE families are slack** once `L1 + L0 + var_nonneg` hold (`full = 35.127306316`, `no_ie_all = 35.127306352`, diff `3.6e-8`), while dropping `L0` explodes the bound from `35.127` to **`124.834846`**.
- **`d=3` edge-zero sensitivity (`X_adj <= eps`):**
  - Free `theta_3(C_7^3)`: `eps=0` (`35.127307066`) through `eps=1e-2` (`35.127306392`) stay flat (except `AlmostSolved` jitter `+4.5e-5` at `eps=1e-6`), because the optimal `M0` matrix already prefers `X_adj ≈ 0` (`max_e <= 9.99e-7`).
  - Both `P_3(vartheta)` (with `B_0=0`) and `P_3(3.30)` (with Lovász slackness) are certified `PrimalInfeasible` for every `eps in {0, 1e-6, 1e-4, 1e-3, 1e-2}` (`max_e <= 2.53e-14`).

### 4. Exact `d=4` Audit (Tier 3)

- **Conditioning matrix (`44,879 x 3,161`, `nnz=824,994`):**
  - `unscaled_full`: `col_ratio = 76.0`, `row_ratio = 64.9`.
  - `orbit_scaled_full` (`1/sqrt(|O|)`): **worsens** conditioning (`col_ratio = 323.9`, `row_ratio = 943.0`) due to mixing unit coefficients in `ie1/ie2` with orbit-scaled triple variables.
  - `col_equil_full`: `col_ratio = 1.0`, `row_ratio = 352.0`.
  - Artificial `L1` disparity (`s = 1e-3, 1e-4, 1e-6`): `row_ratio = 6.49e+4, 6.49e+5, 6.49e+7` (exceeding `CLARABEL`'s default `[1e-4, 1e4]` Ruiz clamp at `s=1e-6`).
- **`d=4` degree-2 RLT-2+Shor/PSD (`35` vars, `35` clique orbits, `14` `B_0` freq orbits):**
  - Both `P_4(vartheta)` (`B_0=0`) and `P_4(3.30)` (Lovász slackness) saturate at **`Phi_4 = 1.000000000`** for every `edge_eps in {0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, None}` (`max_edge <= 3.09e-10`, `min_feig >= -1.34e-13` on `P_4(vartheta)` and `+1.55e-4..+2.03e-4` on `P_4(3.30)`), matching Bucket 25.
  - Infeasible box stress (`Phi_4 = 1 + delta`, `delta in {1e-4, 1e-6}`): `CLARABEL` (`eq=1` and `eq=0`) returned **`0/16` false `Solved`**, while `SCS(eps=1e-8)` returned **`3/8` false `solved`** at `delta=1e-6` (`sc=1.0, 1e-3, 1e-4`, `min_feig=-3.38e-9` at `sc=1.0`).
- **Full 19-block `d=4` Terwilliger SDP solver wall:**
  - Direct sparse `CLARABEL` (`faer` and `qdldl`, with or without chordal decomposition) stalled `>60 s` per factorization on the `(44,879 x 3,161)` KKT system (and `SCS` direct likewise stalled `>90 s`).
  - `SCS(CPU_INDIRECT, 2000 iters, unscaled)` reached `status = solved (inaccurate - reached max_iters)`, `val = 121.122091` (`rate = 3.317461 < 3.317667`), `pri_res = 1.41e-4`, `dua_res = 2.72e-2`, `gap = 5.12e-4` in `146.5 s`.
  - `SCS(CPU_INDIRECT, 2500 iters, col_equil, no_ie)` dropped `dua_res` by `196x` (`2.72e-2 -> 1.39e-4`) and gave `val = 121.001070` (`rate = 3.316632`), `p_res = 1.37e-4`, `gap = 1.72e-3` in `210.4 s`, **BUT unscaled primal/dual checks refute feasibility:** `primal_L1_min_eig = -2.57e-4` (`rel_viol = 0.77%`), `primal_L0_min_eig = -9.22e-5`, `ie1_viol = 4.77e-5`. **Do NOT treat raw `121.00` or `121.12 < 121.152195` as evidence that $\vartheta_3(C_7^4) < \vartheta(C_7)^4$.**

## Proved / Exact / Numerical / Killed

- **Exact (verified to `<= 1.5e-14`):** Schur–Weyl `B_d` block-diagonalization (`d=1..4`), orbit counts, and `d=4 M=108` 38-block PSD/IE validity (`min_eig >= -1.29e-16`).
- **Numerical:** All `CLARABEL`/`SCS` solver runs, timing/conditioning profiles, `d=2` vs `d=3` IE ablation, `d=3`/`d=4` edge-zero sweeps, and full 19-block `d=4 SCS(CPU_INDIRECT)` residuals.
- **Killed (gate anti-pattern, confirming `p6_w03`):** Trusting `CLARABEL` `status=Solved` or `SCS` `status=solved` (or scaled `s_primal` min-eig) under `1e-3..1e-6` block scale disparity, or treating inaccurate `d=4` `SCS(CPU_INDIRECT)` objectives (`121.00`–`121.12`) as certified upper bounds below $\vartheta(C_7)^4 = 121.152195$. Always reconstruct and audit **unscaled** primal/dual PSD block eigenvalues (both absolute and relative to `max_eig`) plus `p_res_inf`, `d_res_inf`, and `duality_gap`.
