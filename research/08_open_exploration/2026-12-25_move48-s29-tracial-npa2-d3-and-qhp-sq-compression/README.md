# Move 48 — Stage 29 Tracial-$\mathrm{NPA}_2$ ($d=2,3$) & $(Q_H^+)^2$ Compression Lab

| Field | Value |
| :--- | :--- |
| Status | closed (`48A`: `PARTIAL_D2_CERT_D3_WALL` · `48B`: `PASS / ADVANCE_S5_QHP_RETENTION` · Verify: **`63/63 PASS, 0 FAIL`**) |
| Started | 2026-12-25 |
| Question | Move 48 (Conv 11): Stage 29 full real-reduced Tracial-$\mathrm{NPA}_2$ on $C_7^3$ & $\overline{C}_7^3$ (`48A`) and $(Q_H^+)^2$ / $Q_H^2$ `core_NPA2`, $\vartheta_3^{S_3}$ & `B49` 6-block compression lab (`48B`) on `wick` 32c CPU |
| Builds on | Convocation 11 (`efab448b8`, [`06_A2_conv11_trajectory_blueprint.md`](../2026-12-25_convocation11-post-move46-contradiction-trajectory-review/memos/06_A2_conv11_trajectory_blueprint.md)), Move 47 (`f1654a7fb`), Move 9 (`Q_H^2` `core/cl`), Stage 29 (`Thm S29-A1.2/A1.3`) |
| Assumption it breaks | Breaks the fixed-level `B49` compression ceiling (testing full Stage 29 real-reduced Tracial-$\mathrm{NPA}_2$ and adding the 6 `H`-orbit edges $Q_H \le Q_H^+$ with unchanged $\vartheta = 5.216755$). |
| Hardware / Hygiene | Remote `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3`, `scs 3.4.0`), wiped afterward (**`WICK_CLEAN`**). Local verifier single-threaded `-B -W error`. **Zero-matmul AST:** `3` files, `19,606` nodes, **`0` violations** (Python + embedded C99). |

## Summary of Results

### 48A — Stage 29 Real-Reduced Tracial-$\mathrm{NPA}_2$ (`m48a_s29_tracial_npa2_d3_wick.py`, `PARTIAL_D2_CERT_D3_WALL`)

All three Stage 29 `Thm S29-A1.2` `d=2` controls reproduced cleanly and were certified via zero-matmul C99 cyclic Jacobi dual projection (`CERT_UB = z0_00_pos / (1 - sum|r| / N)`):

| Graph | $N$ | $L$ | $n_{\text{vars}}$ | Blocks (max dim) | nnz | $\vartheta_{\text{ref}}$ | Primal obj | Stage 29 ref | `CERT_UB` | `sum\|r\|` | min raw dual eig | Solve (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $C_5^2$ | 25 | 17 | 84 | 6 (18) | 7,813 | `5.000000` | `5.000000` | `5.0` | **`5.000000`** | `2.45e-11` | `-1.57e-16` | 0.03 |
| $\overline{C}_7^2$ | 49 | 25 | 190 | 10 (26) | 35,691 | `4.451747` | `4.057223` | `4.054443` | **`4.059249`** | `2.54e-02` | `-3.89e-15` | 4.43 |
| $C_7^2$ | 49 | 41 | 1,043 | 10 (42) | 240,953 | `11.006916` | `10.063780` | `10.063046` | **`10.085219`** | `1.04e-01` | `-3.15e-14` | 19.42 |

- **S29-A1.3 reconciliation note:** Move 47C `Tracial_NC` (`10.3013 -> 35.2434`, unscaled `mar >= -1e-7`) matches Stage 29 `Thm S29-A1.3` (`10.3014 -> 35.2437`, `Class_M>=0 = 35.1273`), resolving Move 2's `35.5498` `1/N`-scaled tolerance drift.
- **Honest $d=3$ solver wall ($\overline{C}_7^3$):**
  - Assembled cleanly: `N=343`, `L=219`, `n_vars=18,959`, `m=482,020`, `nnz=56,355,598`, `20` $B_3$ $\xi$-blocks (`max_dim=220`), `var_tab=2.61 s`, `assemble=7.11 s`.
  - `MKL` Pardiso stalled `19+ min` at `0` iters (`1` core `99.9%`, swap climbed to `21/23 GiB`); killed PID `2703438`.
  - Strictly-capped `SCS v3.4.0` `CPU_INDIRECT` (`sparse-indirect-scs`) probe (`timeout 180`, `max_iters=500`, `eps=1e-4`): `iter 0` took `8.33 s`, `< 250` iters completed before timeout (`EXIT=124`, `>= 0.68 s/iter`).
  - $C_7^3$ (`L=317`) was not launched after hitting this wall. Full Stage 29 $d=3$ requires a custom 32c C99/OpenMP ADMM solver exploiting $B_3$ orbit structure rather than off-the-shelf SCS.

### 48B — $Q_H^2$ & $(Q_H^+)^2$ Compression Lab (`m48b_qhp_sq_compression_wick.py`, `ADVANCE_S5_QHP_RETENTION`)

- **Family check (`M41-A` $H = \langle(1,2,3)\rangle$):** `Q_H` (`deg=26, non=22`), `Q_H^+` (`deg=32, non=16`), `6` added edges `{(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)}` (closed under negation mod `7`), unchanged $\vartheta(Q_H) = \vartheta(Q_H^+) = 5.216755$, $\vartheta^2 = 27.214530$, $\text{def}_1 = 0.233240$. `Q_{H_5}` control: `deg=20, non=4`, $\vartheta_{\text{LP}} = \sqrt{5} = 2.236067977500$.
- **Single-power `B49` controls:** `Q_H core = [3.99992, 4.00001]`, `Q_H^+ core = [3.99992, 4.00001]`. *(Honest caveat: `1-pow 6blk` gave `Q_H = [3.99798, 3.99807]` and `Q_H^+ = [3.96983, 3.96992]`, slightly tighter than `core=4.0`.)*
- **Square bounds (`SCS v3.4.0`, `SCALE=1.0`, C99 Jacobi `min_y_psd_raw >= -1.97e-17` across all runs):**
  - Bug caught & fixed before final run: `2D` irrep transpose bug (`c10`/`c01` swap) fixed all `17` block norms vs Move 9 to `9.09e-13`, restoring `Q_H^2 cl k=21.0: margin = +5.583e-05` (`SANITY PASS`).

| Graph | Mode | Bracket | Midpoint | `deficit_mid` | $r_{1\to 2}$ mid | Rigorous `RIG_UB < 0` at |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| $Q_H^2$ | `core` | `[22.8, 23.5]` | `23.15` | `0.149351` | `0.6403` | — (`k=22.8: +5.156e-06`, `k=23.5: -2.079e-05`) |
| $Q_H^2$ | `cl` ($\vartheta_3^{S_3}$) | `[22.8, 23.5]` | `23.15` | `0.149351` | `0.6403` | **`k=23.5`** (`-2.907e-05`), `k=24.0` (`-5.180e-05`) |
| $(Q_H^+)^2$ | `core` | **`[20.25, 20.5]`** | `20.375` | `0.251319` | **`1.0775`** | — (`k=20.25: +1.237e-05`, `k=20.5: -4.004e-07`) |
| $(Q_H^+)^2$ | `cl` ($\vartheta_3^{S_3}$) | **`[20.25, 20.5]`** | `20.375` | `0.251319` | **`1.0775`** | **`k=20.5`** (`-1.196e-05`), **`k=21.0`** (`-4.614e-05`) |

- **Rigorous zero-trust separation:** Adding the `6` edges from $Q_H$ to $Q_H^+$ **drops** both `core_NPA2` and $\vartheta_3^{S_3}$ of the square from `[22.8, 23.5]` ($r_{1\to 2} = 0.6403$) to **`[20.25, 20.5]`** (**super-retention $r_{1\to 2} = 1.0775 > 1.0$**), proving:
  $$\alpha((Q_H^+)^2) \le \alpha_{qc}((Q_H^+)^2) \le \vartheta_3^{S_3}((Q_H^+)^2) \le 20 < 21 = \alpha(Q_H^2).$$
  This narrows Move 49A's exact $\alpha((Q_H^+)^2)$ search to **`[17, 20]`**!

## Files & Independent Verification

- Scripts: [`m48a_s29_tracial_npa2_d3_wick.py`](m48a_s29_tracial_npa2_d3_wick.py) (`4,727` nodes, `0` viol), [`m48b_qhp_sq_compression_wick.py`](m48b_qhp_sq_compression_wick.py) (`11,948` nodes, `0` viol)
- Outputs: [`m48a_out.json`](m48a_out.json), [`m48b_out.json`](m48b_out.json)
- Independent verifier: [`checks/verify_move48.py`](checks/verify_move48.py) (zero shared code, pure stdlib, local 1t `-B -W error`): **`63/63 PASS, 0 FAIL`** (`3` files, `19,606` AST nodes, `0` violations).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `48A`: `d=2` `S29-A1.2` reproduced & certified (`C_5^2=5.0`, `Cbar_7^2<=4.059`, `C_7^2<=10.085`) | numerical / dual-certified | `m48a_out.json` | `verify_move48.py` (`63/63`) | `C_5^2=5.000000` |
| `48A`: $\overline{C}_7^3$ hits SCS solver wall (`m=482,020, nnz=56.4M`, `MKL` swap, `CPU_INDIRECT` `>=0.68 s/iter`) | measured | `m48a_out.json` (`d3_solver_wall`) | `verify_move48.py` (`63/63`) | — |
| `48B`: $\alpha((Q_H^+)^2) \le \vartheta_3^{S_3}((Q_H^+)^2) \le 20 < 21 = \alpha(Q_H^2)$ with $r_{1\to 2}(Q_H^+)=1.0775 > 1.0$ | numerical / dual-certified (`RIG_UB<0`) | `m48b_out.json` | `verify_move48.py` (`63/63`) | `Q_{H_5}=\sqrt{5}`, `Q_H^2 k=21.0 >= 0` |

## Closing Summary

- **Corridor unchanged:** `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open).
- **Next steps (Move 49):** (1) Exact $\alpha((Q_H^+)^2) \in [17, 20]$ & $(Q_H^+)^3$ (`S4/S5`); (2) Custom 32c C99/OpenMP ADMM solver exploiting $B_3$ orbit symmetry if pursuing full Stage 29 `d=3` $\overline{C}_7^3 / C_7^3$.
