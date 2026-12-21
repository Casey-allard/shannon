# `p4_w19` — Continuous Torus `(R/3.5Z)^d` Perturbations & `C_5^d` Nonlinear Controls

**Pod:** `pod4_witness`  
**Candidate status:** Not an upper-bound candidate (`is_candidate: false`, `gate_passed: false`). Primal witness counterexamples and calibration fixtures only.

## Closest Closed Buckets
- **Bucket 1 (Volume / Nonnegative Packing):** Continuous unit-cube packing in `T_{3.5}^d = (R/3.5Z)^d` (distance `d_inf >= 1`). Exact `floor-snap` (`floor(2x) mod 7`) maps every valid continuous packing bijectively in cardinality to a discrete independent set of `C_7^{boxtimes d}`, so continuous perturbations cannot beat `alpha(C_7^{boxtimes d})` or the volume bound `3.5^d`.
- **Buckets 12 & 18 (Low-Order `U^2` Additive Energy / Multi-Mode Bohr-Set Dichotomy):** The `C_5^4` (`M=25`) and `C_5^6` (`M=125`) nonlinear keyed-flat fixtures serve as exact capacity-attaining calibration controls (`rate = sqrt(5)`) that break affine-subspace assumptions and sharply drop `E_add / |I|^3` while keeping `B_0 = 0` identically.

## What Is Proved / Certified (`computer-assisted (exact arithmetic)`)

1. **Exact All-108-Vertex Off-Grid Packing in `(R/3.5Z)^4` (from `witness_REPAIRED_d4_108_from107_108v.json`):**
   - Discrete witness verified: `M = 108`, `d = 4`, `0` conflicts, `rate = 3.223709795471`, `1512/5778` (`26.17%`) tight pairs (`d_inf = 1`), `4266/5778` strict-slack pairs (`d_inf = 1.5`). Not an `F_7`-affine subspace (`diff_set = 1243`, rank `4`).
   - Directed `+2` contact graph SCC counts across axes `[0,1,2,3]`: **`[1, 108, 1, 108]`**. Both axis 1 and axis 3 are **total DAGs**.
   - Exact rational double-DAG perturbation `x'_i[ax] = u_i[ax]/2 + (2*rank_ax(i) + 1)/(4*108) mod 7/2` for `ax in {1, 3}` verified over **all 5,778 pairs** in exact `Fraction` arithmetic:
     - `0` violations, `min d_inf = 1`, `max d_inf = 7/4`
     - **`108/108` (`100.0%`) vertices** and `216/432` coordinates strictly off `(1/2)Z^4`
     - Tight pairs drop `1512 -> 705`; strict-slack pairs rise `4266 -> 5073`; distinct pairwise distances explode from `2` (`{1, 3/2}`) to **`129`**
     - `floor(2x') mod 7` recovers the exact original `108`-set (`0` conflicts); `ceil(2x') mod 7` yields a **distinct** valid `108`-set (`0` conflicts)
     - Continuous Fourier Nyquist aliasing at `r = 7` and `r = 14` collapses from `1.0` on-grid to machine zero (`1.77e-16` axis 1, `2.21e-16` axis 3).
   - Single-vertex independent 1D box slack: `4/108` vertices (`3.70%`), max interval `[0, 0.5]` at vertex `76 = [1, 6, 4, 2]`, axis 1.
   - **Exact local jamming certificates** on axes 0 & 2: verified directed `+2` cycles of length `14` (winding `w = 4` in `T_{3.5}`):
     - Axis 0: `[0, 29, 30, 14, 105, 107, 92, 76, 63, 47, 31, 33, 16, 17]`
     - Axis 2: `[0, 33, 63, 95, 16, 47, 91, 13, 43, 71, 98, 19, 49, 79]`
     Either cycle proves no small perturbation can achieve uniform cube expansion (`delta > 0`) or period compression below `3.5` (`eta > 0`).

2. **Exact Off-Grid Packing & Local Jamming in `(R/3.5Z)^5` (from `witness_W55555_M367v.json`):**
   - Discrete witness verified: `M = 367`, `d = 5`, `0` conflicts, `rate = 3.257865966784`, `12552/67161` (`18.69%`) tight pairs, `54609/67161` strict-slack pairs (`d_inf = 1.5`). Not an `F_7`-affine subspace (`diff_set = 8875`, rank `5`).
   - Directed `+2` contact graph SCC counts across axes `[0,1,2,3,4]`: **`[1, 1, 1, 2, 1]`** — near-total rigidity! Only sink singleton vertex `95 = [1, 5, 1, 2, 0]` can slide along axis 3 (`[0, 0.5]`).
   - Exact rational off-grid perturbations of vertex `95` along axis 3 (`t = 1/4`, `t = 1/7`, and greedy `t = 1/6`) verified over **all 67,161 pairs** in exact `Fraction` arithmetic: `0` violations, tight pairs drop `12552 -> 12539`, `floor-snap` recovers the original `367`-set, `ceil-snap` yields a distinct valid `367`-set (`sym_diff = 2`).
   - Removing vertex `95` turns the 366-vertex core SCC counts into `[2, 2, 1, 1, 1]` (making axes 0 & 1 newly slidable while closing axis 3 to 1 SCC).
   - **Exact local jamming certificates on all 5 axes:**
     - Axis 4: **length `7`, winding `w = 2`** cycle `[39, 106, 99, 100, 50, 49, 95]`
     - Axes 0, 1, 2, 3: length `14`, winding `w = 4` cycles (listed in [output.json](output.json)).

3. **`C_5^4` (25) & `C_5^6` (125) Linear and Nonlinear Calibration Controls (exact integer & `Fraction` checks):**

| Fixture | `n` | `d` | Valid IS | Affine Subspace | Rank | `|I-I|` | `E_add` | `E_add/n^3` | Nonzero non-DC | `|xhat|=n` | `B_0` share | Axis SCCs |
|---|---:|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C5_d4_M25_linear` | 25 | 4 | true | true | 2 | 25 | 15,625 | 1.00000 | 24 | 24 | 0 | `[5,5,5,5]` |
| `C5_d4_M25_keyed_flat_calibration_suite` | 25 | 4 | true | **false** | 3 | 105 | 5,625 | 0.36000 | 104 | 4 | 0 | `[1,1,5,5]` |
| `C5_d4_M25_nonlin_cycle23` | 25 | 4 | true | **false** | 3 | 65 | 8,125 | 0.52000 | 104 | 4 | 0 | `[1,1,5,5]` |
| `C5_d6_M125_linear` | 125 | 6 | true | true | 3 | 125 | 1,953,125 | 1.00000 | 124 | 124 | 0 | `[25,25,25,25,25,25]` |
| `C5_d6_M125_nonlin_cycle23` | 125 | 6 | true | **false** | 5 | 1,285 | 330,625 | 0.16928 | 2,604 | 4 | 0 | `[1,1,5,5,25,25]` |
| `C5_d6_M125_keyed_flat_algebraic` | 125 | 6 | true | **false** | 5 | 2,205 | 253,125 | 0.12960 | 2,204 | 4 | 0 | `[1,1,5,5,25,25]` |

   All six `C_5` controls have `tight_pair_fraction = 1.0` (no `d_inf = 1.5` slack on `T_{2.5}`), exact `max_delta = 0.0` (locally jammed), yet admit exact off-grid slide families of size `5` (on axes `2,3` for `d=4` and `4,5` for `d=6`) and `25` (on axes `2,3` for `d=6`).

## What Is Only Numerical
- `scipy.optimize.linprog` (HiGHS) local-expansion LP upper bounds (`max_delta = 0.0` corroborated analytically by exact directed cycles on every jammed axis; per-axis DAG bounds `0.002632` and `0.001087` on `C_7^4` axes 1 and 3 are LP box-bounded diagnostics only).
- `CLARABEL` Lovász `vartheta` SDP cross-checks against `scripts/calibration_suite.py` (`C_5`, `C_7`, `Cbar_7`, `G_27` all match to `< 1e-7`; Haemers rank of `I - G_27` is `7`).
- Floating-point DFT Parseval (`0.00e+00`), Lovász complementary slackness (`<= 7.69e-16`), and continuous Nyquist alias-splitting checks.

## What Was Killed / Not Claimed
- No continuous packing in `(R/3.5Z)^d` can exceed `alpha(C_7^{boxtimes d})` by `floor-snap`.
- Local uniform cube expansion (`d_inf >= 1 + delta`, `delta > 0`) and torus period compression (`L < 3.5`) are **killed** locally at both `C_7^4` (`M=108`) and `C_7^5` (`M=367`) via exact directed `+2` contact cycles.
- No all-`d` `Theta(C_7)` upper or lower bound improvement is claimed.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w19/script.py
```
Outputs are written to [output.json](output.json).
