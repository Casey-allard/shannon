# `r2_p3_w13` — `d=4` vs `d=1,2,3` `Phi_d / Psi_d / E_edge` Terwilliger Scaling Analysis

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Scope:** Finite-level `d=1..4` optimal-face Booleanity and Terwilliger scaling analysis on `C_7^{boxtimes d}`. **No new upper bound on `Theta(C_7)` is claimed.**

---

## 1. Summary of Findings (Strictly Separated by Verification Class)

### A. Proved (Written Algebraic Identities)
1. **Exact Lovász Edge Identity on `P_d(vartheta)`:** Because `K_Lov^{otimes d}` has diagonal `1`, positive edge entries `K_{0,v} = (1 / (2 cos(pi/7)))^{||v||_0}`, zeros on non-edges, and Fourier support inside `B_0`, any translation-invariant pseudo-moment with `sum x = vartheta^d` and `B_0\{0} = 0` obeys
   `m_2(0) + sum_{v ~ 0} K_{0,v} m_2(v) = c := (vartheta / 7)^d`.
2. **Exact Edge-Energy Sandwich on `P_d(vartheta)`:** Since `E_edge = (1/c) sum_{v ~ 0} 2^{-||v||_0} m_2(v)` and `K_{0,v} / 2^{-||v||_0} = sec^{||v||_0}(pi/7)`,
   `cos^d(pi/7) * (1 - Phi_d) <= E_edge <= cos(pi/7) * (1 - Phi_d)`
   where `cos(pi/7) = 0.9009688679`. Verified across all `d=1,2,3` solutions (`0.900969, 0.821400, 0.755295`).
3. **Exact Equivalence at `Phi_d^{3pt}(vartheta) = 1`:** On the continuous 3-point Terwilliger SDP over `P_d(vartheta)` (`M^{(+)}, M^{(-)} >= 0`, `S_3` symmetry, `m_3(0,v) <= m_2(v)`, `B_0\{0}=0`), `Phi_d = 1` forces `m_2(v)=0` on all edges (via identity 1), `m_3(0,v) = m_2(v)` (via `w = e_const - e_0` in `M^{(+)}`), and `m_3(u,v) = 0` on all non-independent triples (via `S_3`). Therefore **`Phi_d^{3pt}(vartheta) = 1` implies a feasible Boolean `theta_3(C_7^{boxtimes d})` pseudo-moment with `rho = (vartheta/7)^d` and `B_0\{0} = 0` (hence `theta_3(C_7^{boxtimes d}) >= vartheta(C_7)^d`).**

### B. Exact / Direct-Clarabel-Certified Numerical Results (`d=1..3` Terwilliger, `d=1..4` RLT-2 & `1+theta(H_d)`)

#### Continuous `P_d(vartheta)` (`rho = 3.31766721`): RLT-2+Shor+C×C vs Full `B_d` 3-Point Terwilliger
| `d` | `Phi_d` (RLT-2) | `Phi_d` (3pt) | `1 - Phi_d` (3pt) | Step ratio vs `3/7=0.4286` | `Psi_d` (3pt) | `min E_edge` (3pt) | `minE/(1-Phi)` | `cos^d(pi/7)` | `Clarabel` gap / `minDeig` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `0.50604081` | **`0.50604079`** | `0.49395921` | — | `0.95108266` | `0.44504186` | `0.900969` | `0.900969` | `1.28e-10 / 6.80e-12` (`optimal`) |
| 2 | `0.67109575` | **`0.65331450`** | `0.34668550` | `x0.7019` | `0.93808210` | `0.28476760` | `0.821400` | `0.811745` | `2.56e-09 / 4.34e-11` (`optimal`) |
| 3 | `0.93935607` | **`0.87817631`** | `0.12182369` | **`x0.3514`** | `0.97227701` | `0.09201283` | `0.755295` | `0.731357` | `6.70e-09 / 3.46e-11` (`optimal`) |
| 4 | `1.00000000` | **unsolved** | — | — | **unsolved** | **unsolved** | — | `0.658930` | see §2 solver limit |

*(Note: at `d=3`, `Phi_3 + minE_3 - Psi_3 = -0.00209`, showing the extremal pseudo-moment for `Psi_3` strictly differs from `Phi_3`. On `d=3` `Psi_3`, Clarabel reported `AlmostSolved` with `gap=3.12e-9, eq=1.74e-6`.)*

#### Continuous `P_d(3.30)` (`rho = 3.30000000`): RLT-2+Shor+C×C vs Full `B_d` 3-Point Terwilliger
| `d` | `Phi_d` (RLT-2) | `Phi_d` (3pt) | `1 - Phi_d` (3pt) | Step ratio vs `3/7=0.4286` | `Psi_d` (3pt) | `min E_edge` (3pt) | `Clarabel` gap / `minDeig` |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `0.53521670` | **`0.53521670`** | `0.46478330` | — | `0.95397198` | `0.41875528` | `1.46e-09 / 1.32e-10` (`optimal`) |
| 2 | `0.79896327` | **`0.79064451`** | `0.20935549` | `x0.4504` | `0.96159391` | `0.17028123` | `6.39e-10 / 9.03e-12` (`optimal`) |
| 3 | `1.00000000` | **`0.96999190`** | `0.03000810` | **`x0.1433`** | `0.99324507` | `0.02201506` | `2.42e-08 / 8.53e-11` (`AlmostSolved`) |
| 4 | `1.00000000` | **unsolved** | — | — | **unsolved** | **unsolved** | see §2 solver limit |

**Key finite-`d` finding:** At `d=3, rho=3.30`, the full 10-block 3-point Terwilliger SDP **breaks RLT-2's `1.000000` saturation wall** (`Phi_3 = 0.96999190 < 1`, `Psi_3 = 0.99324507 < 1`, `minE_3 = 0.02201506 > 0`), and on `P_3(vartheta)` it tightens `Phi_3` by `-0.06117976` (`0.93935607 -> 0.87817631`). **However**, from `d=2 -> d=3` the residual gap `1 - Phi_d` already shrinks **faster** than Bucket 27's `3/7 = 0.428571` (`x0.3514` at `vartheta`, `x0.1433` at `3.30`; `minE_d` shrinks `x0.3231` at `vartheta`, `x0.1293` at `3.30`).

#### Boolean `theta_3(C_n^{boxtimes d})` & 2-Point Neighborhood Bound `1 + vartheta(H_d)` (`H_d = C_7^{boxtimes d}[N_non(0)]`)
Calibration: `C_5^1 = 2.00000000` (`optimal, gap=1.37e-10`), `C_5^2 = 5.00000000` (`optimal, gap=3.72e-10`).

| `d` | `theta_3(C_7^d)` | `theta_3 / theta^d` | `1 - theta_3/theta^d` | `1 + theta(H_d)` | `theta^d` | `1+theta(H_d) - theta^d` | `1 - theta(H_d)/theta^d` | Step ratio | Bucket 27 `(3/7)^d` | `Rayleigh X*|_{H_d}` LB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `3.00000000` | `0.904250` | `0.095750` | `3.00000000` | `3.31766721` | `-0.31766721` | `0.397167` | — | `0.428571` | `1.980386` |
| 2 | `10.25928291` | `0.932076` | `0.067924` (`x0.7094`) | `10.74768238` | `11.00691570` | `-0.25923331` | `0.114404` | `x0.2880` | `0.183673` | `9.060251` |
| 3 | `35.12730689` | `0.961936` | `0.038064` (`x0.5604`) | `36.47345324` | `36.51728327` | `-0.04383004` | `0.028585` | `x0.2499` | `0.078717` | `33.705940` |
| 4 | unsolved | — | — | **`121.15220481`** | **`121.15219321`** | **`+0.00001161`** | `0.008254` | **`x0.2888`** | `0.033736` | `117.115956` |

- **Verified `H_4` exact graph audit:** `|V(H_4)| = 2,320 == SUM(kp * deg)`, `true |E(H_4)| = 90,720 == sum(B_4 orbit sizes)`, `474` edge orbits, Clarabel `gap=1.84e-7, minDeig=-1.88e-10, AlmostSolved` (note `+1.161e-5` exceeds the duality gap by `63x`).
- **Interpretation:** At `d=4`, the 2-point neighborhood conditioning bound `1 + vartheta(H_4)` **already crosses above `vartheta(C_7)^4`** (`121.152205 > 121.152193`), and `1 - theta(H_d)/theta^d` decays at `~0.28^d`, faster than Bucket 27's `(3/7)^d = 0.4286^d`. Bucket 27's `(1 - (3/7)^d) * theta^d` values are `[1.895810, 8.985237, 33.642745, 117.065010]` (matching the §6 E1 erratum).

### C. `d=3` Schur-Weyl Block Ablation & `d=4` All-19-Block Exact System Census
On `d=3, P_3(vartheta)` (`Phi_3`):
- RLT-2+Shor+C×C: `0.93935607`
- `triv` block only: `0.93934910`
- all `w=0` (even) blocks only: `0.93924860`
- `triv + w=1 (2,)(1,)`: `0.93359993`
- full 10 blocks (`w=0..3`): **`0.87817631`** (`90.6%` of the `-0.061180` tightening comes from odd-parity `w>=1` coupling across all 10 blocks).

Exact `d=4` all-19-block `P_4(vartheta)` system built cleanly in `73.37s`:
- `n_2pt_orbits = 35`, `n_3pt_S3xB4_orbits = 3,669` (`3,130` independent triples), `nz = 3,704`
- `n_indep_equalities = 2,389` -> `n_free = 1,315`, `n_nonneg = 3,879`
- `19` Schur-Weyl blocks (`38` PSD cones `M^{(+)}, M^{(-)}`), `max_psd_dim = 44` (`A_0`-projected), `total_svec = 10,778`
- `A.shape = (17046, 3704)`, `nnz = 44,649,718`

---

## 2. Honest Solver Limitations & Negative Checks
- **Why `d=4` full 19-block `(Phi_4, Psi_4, minE_4)` is marked unsolved:** `SCS 3.4.0 CPU_INDIRECT` on `44.6M` nonzeros (`1` thread, CPU-only) did not complete `250` iterations within `340s`, and direct `CLARABEL` (`qdldl`) on `17046 x 3704` with `44.6M` nonzeros exceeds brisk single-worker runtime. We do **not** report extrapolated or uncertified `d=4` 3-point values.
- **Note on SCS svec ordering:** Calibrating `SCS` against `CLARABEL` on `d=3` caught `SCS`'s column-major **lower**-triangle `svec` convention (vs `CLARABEL`'s column-major **upper**-triangle); even after fixing the permutation, `SCS` reached only `0.906588 (inaccurate, dua res 3.79e-2)` at 1500 iters in `36s` vs `CLARABEL`'s `0.87817626 (gap 6.7e-9)` in `10.35s`.
- **Bucket 27 status:** This analysis **confirms** Bucket 27's asymptotic fixed-level kill empirically across `d=1..3` (and `d=4` for `1 + theta(H_4)`): fixed-level Terwilliger conditioning cannot beat `vartheta(C_7)` asymptotically.

---

## 3. Files & Reproduction
- `script.py` — independent RLT-2 (`d=1..4`), Rayleigh `X*|_{H_d}` LB, `H_4` graph/orbit audit, ratio/sandwich verification, and `output.json` writer (`< 2s`).
- `terwilliger_core.py` — rank-1 Schur-Weyl `B_d`-reduced direct-`CLARABEL` solver (`d=1..3` Boolean `theta_3`, `1+theta(N_non0)`, continuous `P_d(theta)` / `P_d(3.30)`). Generates `d123_exact_clarabel.json`.
- `d4_theta_non_nbr0.py` — exact `B_d`-reduced dual `1 + vartheta(H_d)` (`d=1..4`). Generates `d1234_theta_non_nbr0.json`.
- `d4_3pt_scs.py`, `d4_phi_theta_test.py` — exact `d=4` 19-block system builder (`73.37s`) and `SCS CPU_INDIRECT` attempt (did not converge in brisk budget).
- `output.json`, `submission.json`.

Reproduce `output.json`:
```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
