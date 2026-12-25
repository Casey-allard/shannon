# Move 41 — FLT Frey-Object First Strike (`Q_H^+`, Branch A Full-`n`, `Cay(S_7)` CutPlane & `H_9^{2,3}` `Z_2^k`-Graded `odd-F_1`)

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 18/18`, zero-shared-code zero-matmul verifier [`checks/verify_move41.py`](checks/verify_move41.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Question | Execute Convocation 10 Move 41 (`M41-A/B/C`) strictly zero-matmul (`AST: 8 files / 37,648 nodes / 0 violations`; `[EXT-CONIC]` calls labeled): (A) `Q_H^+` exact anatomy, `alpha((Q_H^+)^2)`, `Z_7^4` LP, `Q_{H_5}`, single-copy `B49`; (B) relaxed `RLT-3` `delta_n^min`, exact `T2-Ribet-1` defect, `Rader-7/5` `AltProj` `||p||_2^2` on `P_4, P_5`; (C) `Cay(S_7, S_{30})` cutting-plane dual & `H_9^{2,3}` `Z_2^k`-graded `odd-F_1` scaling. |
| Builds on | [`Convocation 10 Blueprint`](../2026-12-24_convocation10-flt-contradiction-frey-object-review-board/memos/06_A2_conv10_flt_blueprint.md) |

## Track Verdicts & Key Results

### 1. `M41-A` — `Q_H^+` Anatomy, `Z_7^4` LP & `B49` (`WOUND` on `PASS <= 20` gate; exact monotonicity fixed)
- **Exact `Q_H^+` (`49v`, `deg=32`, `16` non-edges):** verified supergraph of `Q_H` (`deg=26`, `22` non-edges), added `[(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)]`, complement `= (Cbar_7^3)[H^perp]`, `alpha = 4`, **`vt = vt' = 5.2167547527`** exact.
- **`(Q_H^+)^2` (`2,401v`, `non0 = 1,312`):** C99/OpenMP ILS found **`alpha >= 17`** (`0` edges independently verified); `661.99M` BnB nodes did not exhaust (`exact=False`, so `17 <= alpha((Q_H^+)^2) <= 21`).
- **`Z_7^4` pure-scalar HiGHS LP:** `vt = vt' = 27.214530` (`= vt(Q_H)^2`) exact for **both** `Q_H^2` and `(Q_H^+)^2`.
- **`C_5` analogue:** `Q_{H_5}` (`deg=20, super=False, alpha=2, vt=vt'=sqrt(5)`) and `Q_{H_5}^+` (`deg=20, alpha=2, vt=vt'=sqrt(5)`).
- **Important solver catch & fix (`m41a_b49_nochordal_out.json`):** `CLARABEL` with default chordal decomposition panicked in Rust (`psd_completion.rs: SVD(4)`) locally and gave false `optimal_inaccurate` (`Q_H^+ 4.0504 > Q_H 4.0000`) on `wick`. With **`chordal_decomposition_enable=False`**, **both `Q_H` and `Q_H^+` are feasible at `4.0` and `infeasible` at `4.001`** (`alpha_qc(Q_H) = alpha_qc(Q_H^+) = 4.000` exact, strict monotonicity `Q_H^+ <= Q_H` restored; `C_7^1 = [3.0, 3.000011]`).

### 2. `M41-B` — Branch A Full-`n` Falsifier (`RLT-3 A2`: `KILLED` · `||p||_2^2 <= 7^{-2n/3}`: `PASS`)
- **Part 1 — Row-relaxed `RLT-3 + edge_zero` (`m41b_rlt3_row_relaxed_out.json`, `highs-ipm`):**
  - `C_5^2`: `delta/x0 = 0.0` (`1/x0 = 5.0`) · `C_5^4`: `delta/x0 = 0.0` (`1/x0 = 25.0`).
  - `C_7^2`: `delta/x0 = 0.007544` (`1/x0 = 11.0069`) · `C_7^3`: `0.000569` (`36.5173`) · **`C_7^4`: `0.000012` (`121.1522`)**.
  - **Verdict: `KILLED`** (exponential `13×–47×/dim` decay kills the uniform linear-defect `A2` hypothesis).
- **Part 2 — Independent exact `T2-Ribet-1` (`verify_move41.py`):**
  - `C5_I5`: `max_res = 5.55e-17` · `C5_4_KF`: `5.55e-17` · `C5_6_I3f`: `8.33e-17` · `C7_I10`: `delta = 0.100692`, `max_res = 2.54e-02`, **`res/bnd = 0.118055`** (strictly `<= 1.0`). *(Note: `m41b_part23_out.json` used unscaled `K_1` sum `1+2u_1`; exact `verify_move41.py` matches `a1_conv10_probes.py` to `5.55e-17`.)*
- **Part 3 — `Rader-7/5` Dykstra `AltProj` `max ||p||_2^2` (`m41b_part23_out.json`):**
  - Controls exact: `C_5^2 = 0.200000 (1.7100×, b0=2.3e-16)`, `C_5^4 = 0.040000 (2.9240×, b0=4.5e-13)`, `C_7^3 = 0.020408 (1.0000×, b0=6.1e-16)`.
  - **`C_7^4`:** `full = 0.6330×` (`H_2/d = 1.4116`), `stat = 0.6701×` (`1.3974`).
  - **`C_7^5` (`16,807v`):** **`full = 0.4328×` (`H_2/d = 1.4648`, `b0=7.7e-8`)**, **`stat = 0.5205×` (`1.4279`, `b0=8.0e-5`)**.
  - **Verdict: `PASS`** (`0` violations of `||p||_2^2 <= 7^{-2n/3}` through `P_5` / `P_5^stat`).

### 3. `M41-C` — `Cay(S_7, S_{30})` CutPlane LP (`KILLED` universality) & `H_9^{2,3}` `Z_2^k`-Graded `odd-F_1` (`PASS`)
- **Part 1 — Exact cutting-plane LP (`m41c_cayley_cutplane_out.json`, `29.0s`, `res=0.0`):**
  - `Cay(S_5, S_{12})` control: **`full = 29.001813` (`3.33%` gap)** vs **`noshift = 30.000000`** (`0.1s`!).
  - **`Cay(S_7, S_{30})`:** **`lp_lb = ub = 629.999979` (`drop=False`, `nz_eb=2/254`)** vs `629.999999` (`drop=True`, `nz_eb=2/255`). Because `lp_lb` is a valid lower bound on `vt'`, **`vt'(Cay(S_7, S_{30})) >= 629.999979`** — **KILLING** universality of `Cay(S_5)`'s `3.33%` cyclic-shift gap!
- **Part 2 — Exact `Z_2^k` Walsh–Hadamard `H_9^k` (`m41c_cayley_s7_and_h9_z2_out.json`, `10×` faster than Move 40C!):**
  - **`H_9^1`:** `vt' = 3.30851852` (`k*(vt - rt) = 0.005020`).
  - **`H_9^2` (`CLARABEL optimal`, `0.7s`):** `odd_F1 = 3.30869933` vs `full = 3.30865128` (**`99.02%` gap**, `k*gap = 0.009775`).
  - **`H_9^3` (`SCS`, `99.4s`):** **`odd_F1 = 3.30885656`** vs **`full = 3.30877007`** (**`98.19%` gap**, **`k*gap = 0.014306`** — strictly rising, NOT collapsing!).
  - **`H_9^4` exact sizing:** `n_diag = 70`, **`n_odd_F1 = 966`**, `n_oth = 62,055`, `sector_dims = [625, 500, 400, 320, 256]`.
  - **Verdict: `PASS`** — drives Move 43B's `H_9^4` `odd-F_1`-only (`966`-var!) test!
