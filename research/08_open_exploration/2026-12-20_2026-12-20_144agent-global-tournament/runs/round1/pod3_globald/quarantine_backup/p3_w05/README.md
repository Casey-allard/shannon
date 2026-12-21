# p3_w05 — Global `d`-Coordinate Shearer / Loomis–Whitney / Bregman + Bohr-Bias

**Pod:** `pod3_globald`  
**Verdict:** **`killed`** (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** **7** (4-var Shannon/ZY/Ingleton LP → `3.5`), **17–18** (Bohr-bias dichotomy), **19** (1D-line parity / hole counting), **21** (`g`-Parseval water-filling / dropping `x ≥ 0`), **27** (`O(1)` Terwilliger conditioning → `O(k(3/7)^d)`).

## What Was Tested
Built a global-in-`d` conditional-entropy chain across **all `d` coordinates simultaneously** (both on `X ~ Unif(I)` and on the cube-cover variable `Z = X + U`, `U ~ Unif({0,1}^d)`), coupled with a full-rank `GF(q)`-basis Bohr filtration `Y_k = chi_k · X mod q` (`k = 1..d`), and evaluated on:
- All 5 staged `C_7^d` record codes (`d=4 M=108`, `d=5 M=367`, `d=6 M=1109`, `d=7 M=3670`, `d=7 M=3686`) plus `C_7^2 M=10`
- `C_5` controls (`C_5^2 M=5`, `C_5^4` linear `M=25`, `C_5^4` nonlinear keyed-flat `M=25`)
- Fractional `P_d(rho)` controls (uniform interior point and `B_0\{0}`-avoiding dual hyperplanes)

## Proved Results (Exact Barriers / Kills)
1. **Pure global-`d` Shearer / Han / Loomis–Whitney / Bregman collapses to `3.5` (fails to break Bucket 7):**
   - For any monotone deficit sequence `0 ≤ s_0 ≤ … ≤ s_{d-1} ≤ log2(7)` with suffix packing lower bounds `sum_{t=d-k}^{d-1} s_t ≥ L_k := k log2(7/2) - log2(alpha(C_7^k))` (`L_1=0.222392`, `L_2=0.292782`, `L_3=0.377671`), the exact HiGHS LP minimum total deficit equals `max_k L_k = 0.377671` for all `d ≥ 3`. The implied per-dim bound climbs `3.207534 (d=3) → 3.278276 (d=4) → 3.321467 (d=5) → 3.350578 (d=6) → 3.371527 (d=7) → 3.490850 (d=100) → 3.5`.
   - **Realizable `K=1` distribution (`Z*` on `Z_7^d`):** Taking `Z_1..Z_{d-1}` i.i.d. `Unif(Z_7)` and `Z_d = (sum Z_j + E) mod 7` (`E ~ Unif({0..5})`) yields an actual discrete probability distribution (automatically obeying ALL Shannon, Zhang–Yeung, Ingleton, and non-Shannon inequalities!). Verified at `d=4` (`support=2058`, every 1D line count `= 6` along all 4 axes, all 3-marginals uniform, `H(Z)=11.007027`, effective size `128.625 = 3.367684^4 > vartheta(C_7)^4`).
2. **Global-`d` cube-cover `s_{d-1}(Z) ≥ log2(7/6)` is NOT submitted as a Species 1 candidate:**
   - Although `s_{d-1}(Z) = log2(7) - (1/d) sum_i H(Z_i | Z_{-i}) ≥ log2(7/6) = 0.2223924256 > (3/7)^d` for all `d ≥ 2` is rigorously certified for every independent set `I` of `C_7^d` (each 1D line carries `0, 2, 4, or 6` covered points), submitting it as a Species 1 beat would be a **false breakthrough**: it is literally Bucket 19 (1D-line parity) in entropy coordinates, gives only `|I| ≤ (6/7)(3.5)^d`, holds even more strongly on `C_5` (`log2(5/4) = 0.321928`), and vanishes (`0.0`) on the uniform interior point of `P_d(rho)`.
3. **Obstructions on fractional `P_d(vartheta - eps)` (fails to break Bucket 27):**
   - **Uniform interior point `x_unif = (rho/7)^d · 1 ∈ P_d(rho)`** has `0.0` coordinate entropy deficit and `0.0` Bohr KL deficit for every `d` and every `rho ≤ vartheta(C_7)`.
   - **Dual-hyperplane near-Boolean `y` (`B_0\{0}` = 0):** For `d=1..7`, a 1D coset profile `y = prof(chi · z)` vanishes identically on `B_0\{0}` (`all multiples m·chi ∈ B_{ge 1}` for `d=4..7`) with tiny entropic Booleanity defect `Delta_ent(y) = 0.00902` (`d=3`, `Psi_3=0.99387`) to `0.05035` (`d=7`, `Psi_7=0.96847`), failing **only** physical positivity `x ≥ 0` (`min x = -0.28275` at `d=2`, `-0.74525` at `d=3`, `-0.74514` at `d=7`). Thus global-`d` entropy + Bohr coupling without non-degree-2 physical positivity cannot beat `vartheta(C_7)`.
4. **Exact `KL / chi^2` reverse-Pinsker minimum constant:** Checked over `Delta_{q-1}`: the point-mass slope `log2(q)/(q-1)` is **not** a global lower bound; the interior minimum is `0.53333333` (`p* ≈ 0.80`) for `q=5` (vs `0.58048202`) and `0.44313643` (`p* ≈ 6/7`) for `q=7` (vs `0.46789249`).

## Empirical Measurements (NOT Certified Bounds over All `7^d` Coordinates)
All staged records verified zero-conflict and Lovász identity residual `≤ 6.7e-16`:

| Code | `M` | `d` | `M^(1/d)` | `LW_X/d` | `s_last_Z` | `max|xhat|` | `bohr_KL` (`% def`) | `TC_bohr` | `box frac` | `lov_f` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_M5` | 5 | 2 | 2.23607 | 1.16096 | 0.32193 | 1.00000 | 2.3219 (100.0%) | 0.0000 | 0.4000 | — |
| `C5_d4_lin_M25` | 25 | 4 | 2.23607 | 0.38699 | 0.32193 | 1.00000 | 4.6439 (100.0%) | 0.0000 | 0.1600 | — |
| `C5_d4_nlkf_M25` | 25 | 4 | 2.23607 | 0.38699 | 0.42193 | 1.00000 | 3.9219 (84.5%) | 0.7219 | 0.2400 | — |
| `C7_d2_M10` | 10 | 2 | 3.16228 | 1.06096 | 0.28089 | 0.71152 | 1.9218 (83.8%) | 0.3710 | 0.8000 | 0.4048 |
| `C7_d4_M108` | 108 | 4 | 3.22371 | 0.53204 | 0.41679 | 0.68241 | 3.3436 (74.7%) | 1.1310 | 0.5926 | 0.0801 |
| `C7_d5_M367` | 367 | 5 | 3.25787 | 0.41863 | 0.44660 | 0.68104 | 4.0890 (74.1%) | 1.4281 | 0.4741 | 0.0599 |
| `C7_d6_M1109` | 1109 | 6 | 3.21728 | 0.31017 | 0.55790 | 0.52745 | 1.9736 (29.3%) | 4.7554 | 0.1244 | 0.0628 |
| `C7_d7_M3670` | 3670 | 7 | 3.23026 | 0.25014 | 0.40015 | 0.71126 | 5.9066 (75.6%) | 1.9033 | 0.3883 | 0.2285 |
| `C7_d7_M3686` | 3686 | 7 | 3.23227 | 0.26385 | 0.45060 | 0.69248 | 3.9631 (50.8%) | 3.8405 | 0.2233 | 0.2177 |

Key empirical finding: Bohr concentration is non-monotone across staged records — in `C7_d6_M1109`, 1D Bohr marginals explain only `29.3%` of the total deficit (`70.7%` sits in the higher-order coupling `TC_bohr = 4.7554` bits), and `full_rank_bohr_box_frac` drops to `0.1244`; meanwhile `C5_d4_nlkf_M25` still has `84.5%` marginal Bohr KL deficit and `max|xhat| = 1.0`.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > /dev/null
```
Produces `output.json` cleanly in a few seconds with zero warnings.
