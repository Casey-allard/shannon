# `r2_p3_w15` — Empirical `d=4` 3-Point Terwilliger Moment Matrices `M^(0)` of Flat `M=95, 100, 103` vs Bohr-Peaked `M=108` Codes

- **Pod:** `pod3_globald`
- **Status:** `numerical` (exact integer moment construction on real finite codes + `float64` `B_4`-isotypic eigenspectra and `CLARABEL` SDP calibration receipts; **not** an upper-bound candidate and **not** a proof of any all-`d` `Θ(C_7)` bound)
- **Is candidate:** `false` (`gate_passed: false`)
- **Command:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`
- **Runtime:** `589.39s` (exit 0, zero warnings)
- **Output:** [`output.json`](output.json)

## 1. Exact vs Numerical Separation

- **Exact (integer-verified, zero drift):**
  - Verification of all 10 `C_7^{boxtimes 4}` independent sets (`0` conflicts, `0` duplicates, `0` uncovered holes) and the unique optimal `C_5^{boxtimes 4}` (`M=25`) control.
  - Exact integer pair counts `P[u] = |I ∩ (I - u)|`, triple matrices `T[u,v] = |I ∩ (I - u) ∩ (I - v)|` on `N̄(0)^2` (`|N̄(0)| = 2320`), Booleanity `diag(T) = P`, edge-zero checks, `S_3` sample invariance, `2^4`-clique sums, `deg-3` clique-hole matrices, subcube occupations, and zero-orbit counts.
  - Exact `B_4 = Z_2^4 ⋊ S_4` (`|B_4| = 384`, 20 conjugacy classes, 20 real irreps) integer character table verified for row orthogonality.
  - Exact algebraic identification of the `z = 9` nullspace on `w01_probe_M104` and `staged_M108` as the universal trivial-irrep vector `(−(M−1), 1, …, 1)^T` plus the 8-element forbidden `{(±3,0,0,0)}` orbit `(4,)|() ⊕ (3,1)|() ⊕ (3,)|(1,)`.
- **Numerical (`float64` / `CLARABEL`):**
  - Full `B_4`-isotypic block-diagonalization of `H_0`-averaged `M̄^(0)` and `M̄^(1) = M̄_2 − M̄^(0)` (`max_cross_leakage ≤ 1.4e-14`, exact `d_α`-fold degeneracy verified).
  - Exact `CLARABEL` receipts for `ϑ(C_7)` (`3.3176672073943982`, `min_dual_eig = 5.89e-13`, `max_eq_residual = 1.67e-18`, `duality_gap = 1.64e-13`) and `d=2` `ϑ(N̄(0))` (`9.747682383231`, `min_dual_eig = 3.51e-11`, `max_eq_residual = 2.52e-12`, `duality_gap = 1.57e-11`).
- **Not claimed / Killed assumptions:**
  - Does **not** break Buckets 1–37 or propose an all-`d` `Θ(C_7)` bound.
  - Shows empirically that `H_0`-reduced 3-point Terwilliger SDP constraints are **deeply slack** on flat `M=95, 100, 103` codes (unlike tight `C_5^{boxtimes 4}`), and that the `z = 9` rank drop on `staged_M108` is a finite `(0,0,0,3)`-avoidance artifact rather than a universal `M=108` obstruction (`w01_M108_min_max` has `z = 1`).

## 2. Codes Evaluated

| Code | Source (read-only) | `M` | `c = M/7^4` | `max|x̂|/M` | `L4_nz` | `b0` / `b1` | `zOrb` | `raw M^(0) rk` | `sym M̄^(0) rk` | `sym M̄^(1) rk` |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `w01_M95_min_max` | `runs/round1/pod4_witness/p4_w01/witnesses.json:M95_min_max` | 95 | 0.03957 | 0.21596 | 0.474 | 0.095 / 0.581 | 0/30 | 95/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w03_M95_min_xhat` | `runs/round1/pod4_witness/p4_w03/witnesses/d4_M95_min_xhat.json` | 95 | 0.03957 | 0.21717 | 0.452 | 0.100 / 0.579 | 0/30 | 95/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w01_M100_min_max` | `runs/round1/pod4_witness/p4_w01/witnesses.json:M100_min_max` | 100 | 0.04165 | 0.22571 | 0.475 | 0.074 / 0.606 | 0/30 | 100/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w01_M100_min_l4` | `runs/round1/pod4_witness/p4_w01/witnesses.json:M100_min_l4` | 100 | 0.04165 | 0.23776 | 0.452 | 0.081 / 0.595 | 0/30 | 100/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w18_chiral_M100` | `runs/round1/pod4_witness/p4_w18/witnesses/d4_aperiodic_chiral_100.json` | 100 | 0.04165 | 0.36201 | 0.590 | 0.079 / 0.598 | 0/30 | 100/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w01_M103_min_max` | `runs/round1/pod4_witness/p4_w01/witnesses.json:M103_min_max` | 103 | 0.04290 | 0.26895 | 0.514 | 0.072 / 0.611 | 0/30 | 103/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w12_flat_M103` | `runs/round1/pod4_witness/p4-w12/witnesses/flat_d4_M103.txt` | 103 | 0.04290 | 0.34790 | 0.560 | 0.068 / 0.607 | 0/30 | 103/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `w01_probe_M104` | `runs/round1/pod4_witness/p4_w01/probe_m103_106_witnesses.json:M104_probe_min_max` | 104 | 0.04332 | 0.42366 | 0.865 | 0.068 / 0.638 | **1/30** | 104/2321 | **2312/2321 (`z=9`)** | 2321/2321 (`z=0`) |
| `w01_M108_min_max` | `runs/round1/pod4_witness/p4_w01/witnesses.json:M108_min_max` | 108 | 0.04498 | 0.67050 | 3.591 | 0.077 / 0.634 | 0/30 | 108/2321 | 2320/2321 (`z=1`) | 2321/2321 (`z=0`) |
| `staged_M108` | `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` | 108 | 0.04498 | 0.68241 | 3.536 | 0.072 / 0.637 | **1/30** | 108/2321 | **2312/2321 (`z=9`)** | 2321/2321 (`z=0`) |
| `C5_pow4_tight_M25` | Constructed linear `((a,2a,b,2b))` control in `C_5^{boxtimes 4}` | 25 | 0.04000 | 1.00000 | 24.000 | — | **8/10** | **1/545** | **11/545 (`z=534`)** | **144/545 (`z=401`)** |

## 3. Tight vs Slack SDP Constraints

### `H_0`-Symmetrized (Terwilliger SDP) Constraints

| Code | `p̄_u = 0` | `t̄_{uv} = 0` (non-edge) | `p̄_u − t̄_{uv} = 0` | `x_0-clq min` | `x_0 x_u-clq = 0` | `2^4 c` (slack) | `M̄^(0) spos (4,)\|()` | `M̄^(1) lmin` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `w01_M95_min_max` | 0.0000 | 0.00021 | 0.0000 | 9.98e-3 | 0.0000 | 0.6331 (0.3669) | 5.04e-5 | 4.44e-5 |
| `w03_M95_min_xhat` | 0.0000 | 0.00013 | 0.0000 | 1.01e-2 | 0.0000 | 0.6331 (0.3669) | 2.46e-5 | 2.55e-5 |
| `w01_M100_min_max` | 0.0000 | 0.00042 | 0.0000 | 8.62e-3 | 0.0000 | 0.6664 (0.3336) | 2.66e-5 | 2.09e-5 |
| `w01_M100_min_l4` | 0.0000 | 0.00011 | 0.0000 | 8.75e-3 | 0.0000 | 0.6664 (0.3336) | 2.16e-5 | 2.08e-5 |
| `w18_chiral_M100` | 0.0000 | 0.00018 | 0.0000 | 8.93e-3 | 0.0000 | 0.6664 (0.3336) | 5.46e-5 | 2.85e-5 |
| `w01_M103_min_max` | 0.0000 | 0.00225 | 0.0000 | 8.14e-3 | 0.0000 | 0.6864 (0.3136) | 3.06e-5 | 2.15e-5 |
| `w12_flat_M103` | 0.0000 | 0.00071 | 0.0000 | 7.73e-3 | 0.0000 | 0.6864 (0.3136) | 3.99e-5 | 2.92e-5 |
| `w01_probe_M104` | 0.00345 | 0.01049 | 0.00345 | 7.80e-3 | 0.00345 | 0.6930 (0.3070) | 4.14e-5 | 2.15e-5 |
| `w01_M108_min_max` | 0.0000 | 0.00668 | 0.0000 | 6.96e-3 | 0.00010 | 0.7197 (0.2803) | 3.20e-6 | 4.49e-6 |
| `staged_M108` | 0.00345 | 0.01318 | 0.00345 | 6.99e-3 | 0.00345 | 0.7197 (0.2803) | 4.30e-6 | 4.30e-6 |
| `C5_pow4_tight_M25` | **0.7353** | **0.97582** | **0.7364** | **0.0000** | **0.8692** | 0.6400 (0.3600) | 0.00 | 0.00 |

### Raw (Translation-Averaged, Unsymmetrized) Contrast

Across `M = 95 → 103 → 108`, raw zeros sharpen dramatically at the flat→Bohr transition (`M=103→108`):
- `raw p_u = 0`: `0.52%–0.86%` (`M=95`), `0.78%–2.84%` (`M=100`), `1.90%–2.24%` (`M=103`), `5.43%` (`w01_probe_M104`), **`46.47%–49.14%` (`M=108`)**.
- `raw rlt3_x0_xu_1mxv = 0`: `0.74%–1.13%` (`M=95`), `1.06%–3.22%` (`M=100`), `2.14%–2.59%` (`M=103`), `5.99%` (`M=104`), **`47.14%–49.66%` (`M=108`)**.
- `raw t_{uv} = 0`: `81.82%–85.03%` (`M=95..103`), `83.37%` (`M=104`), **`92.48%–92.68%` (`M=108`)**.
- `raw deg3_clq_x_clq offdiag = 0`: `0.00%–0.03%` (`M=95..103`), `0.18%` (`M=104`), **`15.47%–16.30%` (`M=108`)**.
- `raw x_0-clq = 0`: `0.00%` (`M=95..104`) → **`1.40%–1.96%` (`M=108`)**.

## 4. Key Takeaways for `d=4` Terwilliger SDP Feasibility

1. **Flat codes (`M=95, 100, 103`) are strictly interior points of the `H_0`-reduced 3-point Terwilliger SDP.** Only the deterministic trivial-irrep equality `∑_{u∈N̄(0)} x_u = M − 1` is tight (`M̄^(0)` rank `2320/2321`, `M̄^(1)` rank `2321/2321`). All 19 non-trivial `B_4` irreps are strictly PD with `smallest_pos = 2.16e-5 .. 5.46e-5`, an order of magnitude looser than `M=108` (`3.20e-6 .. 4.30e-6`).
2. **Exact explanation of `z = 9` on `w01_probe_M104` and `staged_M108`:** both avoid the 8-element `{(±3,0,0,0)}` pair orbit (`(0,0,0,3)` count = `0`, vs `8` at `M=95`, `6` at `M=100`, `2` at `w01_M103_min_max` and `w01_M108_min_max`). That zeroes out the 8 rows/cols carrying `B_4` decomposition `(4,)|() ⊕ (3,1)|() ⊕ (3,)|(1,)` (`1 + 3 + 4 = 8`), plus the universal trivial-irrep nullvector.
3. **Why entrywise/clique cuts alone stay far from tight on flat codes:** after `H_0`-symmetrization, `t̄_{uv} = 0` drops from `82–85%` (raw) to `0.01%–0.23%` (sym), `x_0 x_u`-clique tight fraction drops from `21.5–25.5%` (raw) to `0.00%` (sym), and all subcube `α`-cuts remain strictly slack in expectation (`1D ≤ 1.20/3`, `2D ≤ 2.78/10`, `3D ≤ 15.44/33`).
4. **Calibration vs `1 + ϑ(N̄(0))`:** `ϑ(C_7)^4 = 121.152193`, induced Lovász lower bound `1 + ϑ(N̄(0)) ≥ 118.115956` (strictly above the VT bound `118.065010`); at `d=2`, exact `1 + ϑ(N̄(0)) = 10.747682` (Bucket 27 full `ϑ_3(C_7^2) = 10.259283`).
