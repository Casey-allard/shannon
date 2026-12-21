# r2_p4_w13 — `d=8` High-Density Non-Product Flatness & `b=1` Migration Probe (`M >= 12,000`)

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` for independence, maximality, non-productness (`0/127` bipartitions), and stabilizer checks; `numerical` (float64 `7^8` FFT, `parseval_err <= 1.1e-13`) for Fourier spectra.  
**Candidate:** `false` (`is_candidate: false`, `gate_passed: false`) — finite `d=8` lower-bound/diagnostic probe, not an all-`d` upper-bound bound or Species-1/2 candidate.  
**Closest obstruction-map buckets:** **18** (Multi-Mode Bohr-Set Dichotomy), **12** (Low-Order $U^2$ Additive Energy), **22** (Macroscopic $B_0$-Leakage). Does not touch Buckets 1–37 or the 3 Round-2 exclusions as an upper-bound claim.

---

## Main Finding: Does `b=1` Migration Continue Smoothly at `d=8` (`< 15%`)?

**YES in the coherent high-density record family — and we break `< 15%` cleanly on three strictly non-product `M >= 12,000` witnesses down to `12.9109%` (`-8.77%` below the random $\mathbb{Z}_7^8$ baseline `21.6833%`).**  
**NO as a monotonic function of Fourier flattening (`max|xhat|/M`) or fiber decoherence:** flattening `M=12,143` pushes `b1_34` **UP** (`15.51% -> 16.30%`), flattening `M=12,000` pushes `b1_34` **UP** (`15.51% -> 16.73%`), and `D_14^5 ⋊ S_5` fiber-twisting `33 × 367` (`M=12,111`) drops `L4` by **`9.4×`** (`12.1427 -> 1.2885`) while rebounding `b1_34` from `13.21%` to **`23.05%–23.11%`** (above random `21.68%`).

Thus low `b1_34 < 15%` at `d=8` reflects **cross-fiber phase coherence** in 3D+5D lifts (where `b_A` mass concentrates on `b=1` and `b_B` on `b=1,2`, pushing `b_A + b_B` into `b=2,3`), not density `M >= 12,000` alone.

### Cross-Dimension Canonical `b_{3,4}=1` Migration (`output.json`)

| Record | `d` | `M` | `b1_34` (non-prin) | Random $\mathbb{Z}_7^d$ | $\Delta$ vs random | `max|xhat|/M` | `L4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 4 | 108 | `0.634240` | `0.416667` | `+0.217573` | `0.684613` | `3.4117` |
| `d5_367` | 5 | 367 | `0.535650` | `0.371891` | `+0.163759` | `0.674063` | `5.1834` |
| `d6_1109` / `d6_1118` | 6 | 1109 / 1118 | `0.353363` / `0.372068` | `0.318747` | `+0.034616` / `+0.053321` | `0.679184` / `0.643811` | `3.2865` / `3.1724` |
| `d7_3686` / `d7_3670` | 7 | 3686 / 3670 | `0.241865` / `0.209053` | `0.265621` | `-0.023756` / `-0.056568` | `0.692482` / `0.774094` | `7.3491` / `14.1570` |
| `d8_12143` (baseline) | 8 | 12143 | `0.155073` | `0.216833` | `-0.061760` | `0.607904` | `9.0890` |
| `d8_12119` (baseline) | 8 | 12119 | `0.151356` | `0.216833` | `-0.065477` | `0.701608` | `13.6011` |
| `d8_12111_prod` (`1/127` prod) | 8 | 12111 | `0.132094` | `0.216833` | `-0.084739` | `0.672183` | `12.1427` |
| `d8_11631_w14` (Bohr shell) | 8 | 11631 | `0.186761` | `0.216833` | `-0.030072` | `0.716671` | `15.4781` |

---

## Verified New `d=8`, `M >= 12,000` Non-Product Witnesses (`11/11` Dual-Exact Pass)

Every witness below passed **both** Method A (exact Python big-int coordinate bitmasks) and Method B (NumPy closed-neighborhood dilation over all `5,764,801` vertices) with `0` duplicates, `0` conflicts, `0` out-of-range coordinates, `0/127` product bipartitions, `stab = 1`, and float64 Parseval residual `<= 1.1e-13`.

| Witness File | `M` (`rate`) | `max|xhat|/M` | `b1_34` | `b0_34` | `L4` | `eff_modes` | `free` | `rk@0.50` | Closest Split | SHA-256 (12) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| **`w_12000_minmax_deep.txt`** | 12000 (`3.235174`) | **`0.547959`** | `0.167266` | `0.015511` | `5.9906` | `38364.3` | `0` | `8 (16)` | `7×9847 (5.744)` | `65b71823fe76` |
| **`w_12143_minmax_deep.txt`** | **12143** (`3.239968`) | **`0.559028`** | `0.162996` | `0.014280` | `7.4263` | `30221.4` | `0` | `8 (16)` | `7×9930 (5.724)` | `268a4633cb73` |
| `w_12000_minmax.txt` | 12000 (`3.235174`) | `0.572641` | `0.163106` | `0.014812` | `6.9480` | `33077.9` | `0` | `8 (16)` | `7×9883 (5.765)` | `989028d6e06b` |
| `w_12143_minmax.txt` | 12143 (`3.239968`) | `0.575836` | `0.160253` | `0.013788` | `8.2442` | `27223.0` | `0` | `8 (16)` | `7×9959 (5.741)` | `125c67504041` |
| `w_12000_joint.txt` | 12000 (`3.235174`) | `0.603271` | `0.155445` | `0.012419` | `8.6900` | `26447.1` | `831` | `8 (16)` | `67×710 (3.964)` | `0bfeb4159706` |
| `w_12000_minb1_deep.txt` | 12000 (`3.235174`) | `0.630315` | `0.150706` | `0.012566` | `9.6292` | `23867.5` | `0` | `8 (16)` | `7×9771 (5.700)` | `61a83de05ac5` |
| `w_12119_joint.txt` | 12119 (`3.239167`) | `0.658479` | `0.150430` | `0.013633` | `12.2377` | `18412.3` | `0` | `8 (22)` | `80×744 (4.911)` | `b9cdd1d68736` |
| **`w_12119_minb1_deep.txt`** | 12119 (`3.239167`) | `0.668213` | **`0.148392`** | `0.012782` | `12.4818` | `18052.2` | `0` | `8 (24)` | `73×741 (4.463)` | `88e95c92aa9f` |
| **`w_12111_minb1_deep.txt`** | 12111 (`3.238900`) | `0.671599` | **`0.129631`** | `0.009751` | `11.9074` | `18948.1` | `0` | `6 (22)` | `371×36 (1.103)` | `07a8845f043e` |
| **`w_12000_from12111_minb1.txt`** | 12000 (`3.235174`) | `0.664742` | **`0.129109`** | `0.010067` | `11.2622` | `20406.6` | `32` | `6 (22)` | `508×42 (1.778)` | `9c4520a01351` |
| **`w_12000_twist_minmax.txt`** | 12000 (`3.235174`) | `0.627625` | `0.230500` | `0.022899` | **`1.2885`** | **`178372.1`** | `289` | **`1 (2)`** | `7×11856 (6.916)` | `5cfe856bbfff` |

*(Dominant modes shifted away from `d8_stage21_12143`'s `(1,1,3,0,0,0,0,0)` to `(1,3,6,0,0,0,0,0)` on `w_12143_minmax`, `(0,0,0,1,0,3,1,6)` on `w_12143_minmax_deep`, and `(3,6,6,0,0,0,0,0)` on `w_12000_minmax_deep`.)*

---

## Separable `b=1` Kernel & Twist Ablations (`d8_flat_engine.cpp`)

- **Exact `b=1` swap gradient:** By Parseval on $\mathbb{Z}_7^8$, $\sum_{b_{3,4}(\chi)=1} |\hat{x}(\chi)|^2 = \frac{1}{M(N-M)} \sum_{u,v\in I} K_{b=1}(u-v)$ where $K_{b=1}(z) = (\prod_j h_0(z_j))(\sum_j h_1(z_j)/h_0(z_j))$, $h_1(d)=2\cos(6\pi d/7)$, $h_0(d)=7\delta_{d,0}-h_1(d)$. Verified against full 8D FFT (`phi_b1 sum` rel err `6.25e-9`, single-batch `pred_b1 - real_b1 = 5.59e-10`).
- **Twist ablation on `33 × 367` (`M=12,111`, untwisted `b1_34 = 0.132094`, `L4 = 12.1427`):**
  - `twist=1` (full `D_14^5 ⋊ S_5`): `max=0.630889`, `L4=1.2906`, `b1_34=0.23112`, `b0_34=0.02266`, `n50=4`.
  - `twist=2` (shifts only): `max=0.630889`, `L4=4.4818`, `b1_34=0.23030`, `b0_34=0.02278`.
  - `twist=3` (sign flips only): `max=0.630889`, `L4=1.5930`, `b1_34=0.22413`, `b0_34=0.02216`.
  - `twist=4` (coord perms only): `max=0.630889`, `L4=1.3308`, `b1_34=0.22972`, `b0_34=0.02156`.

---

## Separation: Exact vs Numerical vs Killed

- **Computer-assisted (exact arithmetic):** All `13/13` baselines (`d=4..8`) and `11/11` new `d=8` witnesses verified with `0` conflicts, `0` duplicates, `0` out-of-range coords (`verify_a` + `verify_b`), exact `0/127` non-productness, exact translation stabilizer `1`, and exact maximality (`free=0` on 8/11 new witnesses).
- **Numerical:** Float64 `7^8` FFT profiles (`parseval_err <= 1.1e-13`) and SA/greedy optimization trajectories (`w_12000_minmax_deep` and `w_12143_minmax_deep` were still descending slowly at round 80; `w_12111_minb1_deep` reached a `1↔1` local minimum at `0.129631`).
- **Killed / Negative:**
  - **Flattening `twisted 33 × 367` past `0.627625` via `1↔1` swaps + free-vertex teleports:** stuck strictly at `max=0.627625` (`mode=(0,0,0,0,0,1,1,3)`) for 125 rounds because single-vertex fiber moves leave the rigid `C_7^3(33)` base coordinates unchanged.
  - **Jointly achieving `max < 0.55` AND `b1_34 < 0.15` at `M >= 12,000`:** not reached; strong anti-correlation observed (`w_12143_minmax_deep`: `max=0.559028, b1=0.16300`; `w_12000_minmax_deep`: `max=0.547959, b1=0.16727`).
  - **Pushing `12,143` basin below `15.0%` via `min_b1`:** stalled at `b1_34 = 0.150706` (`M=12,000`, `acc=3/1859`).

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w13/script.py
```
*(No compiled binaries or `__pycache__` retained; `d8_flat_engine.cpp` compiles cleanly with `clang++ -O3 -std=c++17 -Wall -Wextra`.)*
