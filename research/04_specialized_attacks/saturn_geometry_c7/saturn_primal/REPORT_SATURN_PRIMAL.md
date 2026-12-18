# Track 1 Report: Saturn Polygonal V-State & Bi-Flank Horseshoe Primal Engine on $C_7^{\boxtimes d}$

**Workspace:** `/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/saturn_primal/`  
**Hardware:** CPU-only (AMD Ryzen 9 9950X, `OMP_NUM_THREADS=16`, `OPENBLAS_NUM_THREADS=16`, ZERO GPU)  
**Compiler:** `g++ 15.2.0` (`-O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror`, zero warnings)  
**Verification:** 100% zero-sampling exact Python verification on every saved independent set (`0` edges in $C_7^{\boxtimes d}$) and every $(H_7, \mathrm{Letter.sep})$ realization (`0` internal edges, `0` separation violations across all 11 separated pairs). All temporary binaries and scratch files have been deleted.

---

## Executive Summary

1. **Probe S1A (`saturn_vstate_flow.cpp` + `run_saturn_primal.py` -> `probeS1A_out.json`):**
   - **Nonlinear V-State & Symplectic Shear Flow Break Flat Korobov Ceilings at $d = 3, 4$:**
     - At **$d = 3$**: Flat Korobov at $M=33$ jams at `30` (`3` edges), whereas both 1D Harmonic V-State (`m=2`) and 3D Incompressible Euler Shear Flow (`max_div_err = 0.0`, exact Jacobian $= 1$) improve to `31` (`2` edges), and `Z_3` polygonal symmetry + 2-Flank Horseshoe + polish recover the exact record **`33`** (`0` edges).
     - At **$d = 4$ (Headline Nonlinear Flow Result)**: Flat Korobov hits its exact linear ceiling at **`105`** (`0` edges; at $M=108$, flat Korobov drops to `102` with `6` edges). In the $30\text{s}$ strike (`target_M = 109`), **4D Incompressible Euler Shear Flow** (`max_div_err = 0.0`, exact $\langle a_s, k_s \rangle = 0$) **breaks the flat Korobov ceiling `105` by $+2$ to reach `107`** purely from continuous volume-preserving symplectic flow (`2` edges at $M=109$), and **Counter-Propagating 2-Flank Horseshoe Partitioning (`horseshoe1_size`) jumps `107 -> 108`** (the exact known record $\alpha(C_7^4) \ge 108$) *before* discrete conflict polish even starts! No $M = 109$ set was found within $30\text{s}$.
   - **High-Dimensional Scaling ($d = 5, 6, 7, 10$):**
     - Cold-started continuous V-State / Euler Shear / `Z_d` polygonal orbit / 2-Flank Horseshoe / discrete polish hits the classic spin-glass jamming wall at **$d = 5$ (`338` verified, $0$ edges)** (matching the `~342` cold-start wall in `(O4)`), **$d = 6$ (`1,089` verified, $0$ edges, $33 \times 33$ product seed)**, **$d = 7$ (`3,380` verified, $0$ edges, $10 \times 338$ product seed)**, and **$d = 10$ (`114,244` verified, $338^2$ base product, `bonus = 0`)**. No finite-power world records were broken.

2. **Probe S1B (`probeS1B_horseshoe_realization.py` -> `probeS1B_out.json`):**
   - **Exact Benchmark Verification:** Reproduced `baseR5 = [359, 322, 19, 26, 0, 8, 8]` from `ShannonC7/LayeredSubstLower.lean` & `TandonDataLower.lean` via Clarabel SDP: $\vartheta_w(H_6) = 367.81775450$, $\vartheta_w(H_6)^{1/5} = 3.25931652$, and exact `s2aFam` 6-step asymptotic lower bound `3.25880070` (vs `Wave26Lower = 3.258840066218353`).
   - **Native 7D Strict $(H_7, \mathrm{sep})$ Boost Achieved (`d7_saturn_cold`):** Using our 2-flank horseshoe pocket realization on our verified `3,380`-vertex 7D set, we obtained a 100% verified realization `w = [3378, 3364, 8, 8, 2, 2, 2]` (`0` internal edges, `0` separation errors) achieving **$\vartheta_w(H_7) = 3380.149694 > 3380$** ($\vartheta_w^{1/7} = 3.19252057 > 3.19250038$) and strict `s2aFam` asymptotic lift **`3.19250262 > 3.19250038`**.
   - **Structural Obstruction Discovered (Zero-Double-Conflict Law):** None of the localized horseshoe pocket realizations beat `baseR5`'s `3.25931652` or `Wave26Lower`. Comparing `d7_saturn_cold` (`N + A + D = 3364 + 8 + 8 = 3380`, `0` double-conflicts, $\min(A,D) = 8 > H = V = 2$) against `d5_crystal367` (`w = [359, 330, 4, 3, 8, 8, 8]`, `30` double-conflicts) and `d7_septagon_3670` (`w = [3654, 3524, 26, 25, 16, 16, 16]`, `95` double-conflicts) isolates the exact bottleneck: **localized pockets $(H, V)$ induce heavy double-conflicts with counter-propagating automorphisms $S_2 = g(S_1)$**, whereas `baseR5`'s globally distributed `T5`-aligned 8-sets `tPH5, tPV5` achieve `0` double-conflicts (`322 + 19 + 26 = 367`).

---

## Deliverable 1 — Probe S1A Quantitative Results (`probeS1A_out.json`)

### 1.1 Mandatory Calibration Gate ($d = 2, 3, 4, 5$)

| $d$ | `flat_M` | `target_M` | Flat Korobov (`flat_M`) MIS (edges) | Flat Korobov (`target_M`) MIS (edges) | 1D V-State MIS (edges, $m$) | Euler Shear MIS (edges, max div) | $Z_d$ Sym | 2-Flank Horseshoe | Polished (Verified, 0 edges) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 10 | 10 (0) | 10 (0) | 10 (0, $m=2$) | 10 (0, `0.0`) | 9 | 10 | **10** (`3.16227766`) |
| 3 | 33 | 33 | 30 (3) | 30 (3) | 31 (2, $m=2$) | 31 (2, `0.0`) | 33 | 33 | **33** (`3.20753433`) |
| 4 | 105 | 108 | 105 (0) | 102 (6) | 104 (4, $m=5$) | 102 (6, `0.0`) | 101 | 106 | **108** (`3.22370980`) |
| 5 | 343 | 367 | 315 (28) | 304 (82) | 304 (82, $m=10$) | 287 (99, `0.0`) | 328 | 328 | **333** (`3.19513231`) |

### 1.2 Falsifiable Record Strikes ($d = 4, 5, 6, 7, 10$; total wall time `410.552s`)

| $d$ | Target $M$ | Known Record | V-State MIS ($m$, edges) | Euler Shear MIS (edges, div) | $Z_d$ Sym | Prod Seed | Horseshoe 1 | Polish 1 | Final Verified (0 edges) | $|S|^{1/d}$ | Beats Record? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 4 | 109 | 108 | 105 ($m=7$, 4) | **107** (2, `0.0`) | 101 | 0 | **108** | 108 | **108** (`29.50s`) | `3.22370980` | No (ties 108) |
| 5 | 368 | 367 | 276 ($m=5$, 92) | 311 (74, `0.0`) | 333 | 0 | 333 | 336 | **338** (`44.50s`) | `3.20467019` | No |
| 6 | 1110 | 1109 | 1017 ($m=3$, 111) | 740 (628, `0.0`) | 988 | 1089 | 1089 | 1089 | **1089** (`89.50s`) | `3.20753433` | No |
| 7 | 3687 | 3686 | 1956 ($m=2$, 4828) | 1755 (6461, `0.0`) | 2936 | 3380 | 3380 | 3380 | **3380** (`89.52s`) | `3.19250038` | No |
| 10 | $\ge 134922$ | 134753 | — | — | — | 114244 | — | — | **114244** (`bonus=0`) | `3.20467019` | No |

**Saved & 100% Zero-Sampling Verified Witness Files:**
- `witness_d4.json`: `d = 4`, `cardinality = 108`, `edges = 0` (`verify_sec = 0.0003`)
- `witness_d5.json`: `d = 5`, `cardinality = 338`, `edges = 0` (`verify_sec = 0.0025`)
- `witness_d6.json`: `d = 6`, `cardinality = 1089`, `edges = 0` (`verify_sec = 0.0139`)
- `witness_d7.json`: `d = 7`, `cardinality = 3380`, `edges = 0` (`verify_sec = 0.0947`)

---

## Deliverable 2 — Probe S1B Quantitative Results (`probeS1B_out.json`)

Exact Clarabel SDP evaluation of $\vartheta_w(H_7)$ and exact `s2aFam` iterated lower bound (`total_wall_sec = 131.578s`):

| Realization | $d$ | Seed $|S_1|$ | Verified Weights $[B, N, A, D, O, H, V]$ | $\vartheta_w(H_7)$ | $\vartheta_w(H_7)^{1/d}$ | `s2aFam` LB | Int Edges / Sep Errs | Beats `baseR5` / `Wave26`? |
|---|---:|---:|---|---:|---:|---:|:---:|:---:|
| `baseR5` (Benchmark) | 5 | 367 | `[359, 322, 19, 26, 0, 8, 8]` | `367.81775450` | **`3.25931652`** | `3.25880070` | Certified | Benchmark |
| `d5_saturn_cold` | 5 | 338 | `[336, 333, 1, 1, 2, 2, 2]` | `338.00000985` | `3.20467021` | `3.20467019` | `0 / 0` | No / No |
| `d5_crystal367` | 5 | 367 | `[359, 330, 4, 3, 8, 8, 8]` | `367.00001151` | `3.25786599` | `3.25786597` | `0 / 0` | No / No |
| `d6_hexagon` | 6 | 1089 | `[1083, 1043, 8, 14, 6, 6, 5]` | `1089.00002462` | `3.20753434` | `3.20753433` | `0 / 0` | No / No |
| **`d7_saturn_cold`** | **7** | **3380** | **`[3378, 3364, 8, 8, 2, 2, 2]`** | **`3380.14969435`** | **`3.19252057`** | **`3.19250262`** | **`0 / 0`** | No / No *(strict $+0.1497$ boost!)* |
| `d7_septagon_3670` | 7 | 3670 | `[3654, 3524, 26, 25, 16, 16, 16]` | `3670.00006051` | `3.23026395` | `3.23026394` | `0 / 0` | No / No |

---

## Key Geometric Conclusions & Next-Step Diagnostics

1. **Continuous Incompressible Symplectic Flow Works at $d \le 4$:** At $d = 4$, exact divergence-free Euler shear flow ($\langle a_s, k_s \rangle = 0$) cleanly breaks the flat Korobov quantization ceiling (`105 -> 107`) and 2-flank bipartite horseshoe partitioning completes the jump to the exact record `108` without discrete local search.
2. **Continuous-to-Discrete Scaling Barrier at $d \ge 5$:** At $d \ge 5$, smooth low-frequency Fourier shear flows on rank-1 Korobov lattices suffer $O(M^2)$ optimization cost and cannot reach the coherent `(1,3,6)` waveguide crystals (`367` at $d=5$, `1109` at $d=6$, `3686` at $d=7$), jamming at the standard cold-start spin-glass floor (`338` at $d=5$).
3. **Exact Zero-Double-Conflict Criterion for $(H_6 / H_7, \mathrm{sep})$ Realizations:** Probe S1B proves that localized horseshoe pockets $(H, V)$ only yield strict $\vartheta_w(H_7) > |S_1|$ boosts when $S_2$ avoids simultaneous conflicts with $H$ and $V$ (achieved in native 7D by `d7_saturn_cold`: `3364 + 8 + 8 = 3380`, $+0.1497$ boost). Scaling this to beat `baseR5` (`3.25931652`) in $d = 6$ or $d = 7$ requires **globally delocalized, automorphism-aligned $(H, V)$ pairs** carved from high-density coherent crystals (`1109` at $d=6$ or `3686` at $d=7$), rather than localized vortex pockets.
