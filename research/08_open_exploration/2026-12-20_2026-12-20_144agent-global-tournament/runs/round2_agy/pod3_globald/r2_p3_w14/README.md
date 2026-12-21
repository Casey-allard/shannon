# `r2_p3_w14` — `d=4` 3-Point Terwilliger + Bohr-Bias `r`-Mode SDP (`r=1,2,4`)

**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — fixed-level diagnostic, closest closed Buckets `[17, 18, 27]`).

## Question
Does coupling the `d=4` 3-point Terwilliger SDP with full-rank Bohr-bias constraints (`r ∈ {1,2,4}`, `γ ∈ {0.30, 0.50, 0.65}`) break the flat-spectrum region around `M = 95..108`?

## Bottom Line
**No for flat-spectrum and real `M=108` modes; strong synergy only on axis `b=1` modes.**
- **Pure `d=4` 3-point Terwilliger SDP:** `θ₃(C₇^4) = 119.5367` (`3.3066/dim`, `ratio = 0.986666` of `θ(C₇)^4 = 121.1522`, `b=1` Parseval share `80.12%`).
- **Flat-spectrum region (`γ = 0.30`):** `flat_avg_g030` (`ẑ_avg(O) ≤ 0.09 M` on all 34 non-DC orbits) gives **`119.5367` (`+0.00%` drop)** — the optimum of `θ₃(C₇^4)` already satisfies the `γ = 0.30` orbit-averaged flatness bound.
- **Real `M=108` heavy rank-4 `b=1` modes** `[(4,1,1,6), (1,6,3,0), (6,0,6,3), (0,4,6,6)]` (amplitudes `0.6824, 0.6813, 0.6567, 0.6463`): sit in large orbits `(1,1,1,3)` (32 pairs) and `(0,1,1,3)` (48 pairs), giving **`119.4044` (`-0.11%`)** — does **not** break `108` or `95`.
- **Canonical axis `b=1` modes `(0,0,0,3)`:** strong synergy over the 2-point LP (which stays flat at `121.1522`), smashing `d=4` down to **`91.3605 < 95 < 108`** at `r=4, γ=0.65` (`-23.57%`) and **`105.3983 < 108`** at `r=4, γ=0.50` (`-11.83%`). However, real `M=108` places only `0.0208` amplitude on all 8 axis `(0,0,0,3)` modes (and tight `C₅²` code `{(k, 2k mod 5)}` places `0.0` on axis `(0,2)`).

## Exact / Verified vs. Numerical vs. Killed

### Exact / Verified
- **`B_d` Schur–Weyl reduction (`terwilliger_solver.py`):** Sparse modified Gram–Schmidt Young-symmetrizer basis on `V_+^{⊗(d-k)} ⊗ V_-^{⊗k}` restricted to `{0} ∪ N̄(0)` (`d=4`: `n_vorb=31`, `n_triples=3,130`, `n_vars=3,161`, **19 blocks** with mults `[58, 57, 56, 42, 38, 35, 32, 31, 30, 19, 18, 15, 15, 14, 12, 6, 4, 3, 1]`, `total_nnz=167,672`, `tr_err=9.67e-15`, max `sym_err=2.6e-13`, max `inv_err=3.6e-15`).
- **Full-matrix cross-check (`C₇²`):** Exact 10-digit match between Schur–Weyl reduction and un-reduced `41×41` `S₃ × H₀` SDP (`n_vars=43`, `M = 10.2594476462`).
- **`d=3` `full_z` vs. `orbit_avg` identity:** Verified to `0.0000` (4 decimals) across all `b1_r1`, `b1_r2`, `b1_r3` at `γ ∈ {0.30, 0.50, 0.65}` (and `0.0000` / `+0.0120` on `310_r3`).
- **`M=108` witness audit:** `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` has `0` conflicts, `b`-shell Parseval shares `{0: 7.25%, 1: 63.72%, 2: 24.47%, 3: 4.32%, 4: 0.24%}`, and axis `(0,0,0,3)` max/rms/min amplitude `0.0208`.
- **Calibration controls:** `θ₃(C₅¹)=2.000000`, `θ₃(C₅²)=5.000000` (`b1=100%`), `θ₃(C₇¹)=3.000000`, `θ₃(C₇²)=10.259448` (`3.2030/dim`, `b1=90.47%`), `θ₃(C₇³)=35.127507` (`3.2750/dim`, `b1=87.53%`). With exact cardinality equality `Z·1 = Mz`: `C₇² ∈ [10.258629, 10.258630]`, `C₇³ ∈ [35.125970, 35.125978]`.

### Numerical (`Clarabel/faer`, `status = Solved` on all 9 `d=4` solves)

| `d=4` Config | `r` | `γ` | `2-pt LP` | `3-pt + Bohr` | `M^{1/4}` | `Δ vs θ₃` | Synergy | `<108` | `<95` | `b=1 %` | `min_deig` | `max_eq` | `gap` |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|
| `d4_base` (pure) | 0 | 0.00 | 121.1522 | **119.5367** | 3.3066 | +0.00% | 0.0000 | False | False | 80.12% | `6.30e-11` | `3.00e-12` | `4.49e-08` |
| `b1_axis_r4_g065` | 4 | 0.65 | 121.1522 | **91.3605** | 3.0916 | -23.57% | +28.1763 | **True** | **True** | 39.93% | `8.95e-11` | `1.30e-13` | `2.49e-07` |
| `b1_axis_r4_g050` | 4 | 0.50 | 121.1522 | **105.3983** | 3.2041 | -11.83% | +14.1384 | **True** | False | 55.25% | `8.31e-10` | `0.00e+00` | `6.36e-07` |
| `b1_axis_r2_g065` | 2 | 0.65 | 121.1522 | **108.1846** | 3.2251 | -9.50% | +11.3521 | False | False | 60.36% | `1.59e-09` | `0.00e+00` | `8.51e-07` |
| `b1_axis_r1_g065` | 1 | 0.65 | 121.1522 | **114.9460** | 3.2743 | -3.84% | +4.5907 | False | False | 73.35% | `9.28e-10` | `0.00e+00` | `3.05e-07` |
| `b1_axis_r4_g030` | 4 | 0.30 | 121.1522 | **115.8341** | 3.2806 | -3.10% | +3.7026 | False | False | 75.03% | `9.60e-10` | `0.00e+00` | `7.28e-07` |
| `M108_r4_g065` | 4 | 0.65 | 121.1522 | **119.4044** | 3.3056 | -0.11% | +0.1323 | False | False | 79.46% | `7.79e-10` | `0.00e+00` | `4.48e-07` |
| `flat_avg_g030` | 0 | 0.30 | 121.1522 | **119.5367** | 3.3066 | +0.00% | 0.0000 | False | False | 80.12% | `5.86e-10` | `0.00e+00` | `2.43e-07` |
| `b0_axis_r4_g050` | 4 | 0.50 | 38.4350 | **37.4109** | 2.4731 | -68.70% | +1.0242 | True | True | 61.00% | `1.54e-09` | `1.44e-15` | `7.14e-07` |

*Note on `duality_gap`:* `d4_base` used `tol=1e-8` (abs gap `4.49e-08 ≤ 1e-7`); batches A/B used `tol_gap_abs=tol_gap_rel=tol_feas=5e-8`, so relative gap is `≤ 7.9e-09` while absolute gap is `2.43e-07..8.51e-07` (scaling with `M ≈ 91..119`). All 9 solves have strictly positive `min_dual_eig` and `max_eq_residual ≤ 3.00e-12`.

### Cross-Dimension Scaling (`r = d`, `γ = 0.65`, Axis `b=1` Modes)
| `d` | `θ(C₇)^d` | `θ₃(C₇^d)` | `θ₃/θ^d` | `θ₃ + b1_axis (r=d, γ=0.65)` | `Δ vs θ₃` | `M^{1/d}` |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 11.0069 | 10.2594 | 0.9321 | 9.4145 | -8.24% | 3.0683 |
| 3 | 36.5173 | 35.1275 | 0.9620 | 29.2666 | -16.68% | 3.0817 |
| 4 | 121.1522 | 119.5367 | 0.9867 | 91.3605 | -23.57% | 3.0916 |

### Killed / Negative Claims
- Combining `d=4` 3-point Terwilliger PSD with `γ = 0.30` orbit-averaged flatness does **not** break `M = 95..108` (`119.5367`, zero drop).
- Combining `d=4` 3-point Terwilliger PSD with the real `M=108` witness's heaviest rank-4 `b=1` modes (via `H₀`-orbit averaging) does **not** break `M = 108` (`119.4044`, `-0.11%`).
- `C₅²` tight calibration confirms axis `b=1` bias (`(0,2)`) cuts strictly below `M=5` (`4.8338, 4.5642, 4.3052`) because the tight code `{(k,2k)}` puts 100% of its non-DC mass on orbit `(1,2)`.
- Full un-averaged `d=2,3` flat-spectrum tests (`use_full_z=True`): `d=2` kills `g=0.30` (`PrimalInfeasible`) and drops `g=0.40` to `9.6509` (`g=0.50,0.65` slack at `10.2594`); `d=3` already relaxes to `35.0661` at `g=0.30` (`-0.17%`) and `35.1275` at `g=0.40,0.50,0.65`.

## Files
- `terwilliger_solver.py` — reusable exact `B_d` Schur–Weyl 3-point Terwilliger + Bohr-bias solver (`Clarabel/faer`)
- `script.py` — reproducible end-to-end experiment driver
- `output.json` — merged results with full solver receipts
- `preamble_results.json`, `d4_base_verified.json`, `d4_batch_a.json`, `d4_batch_b.json` — raw run artifacts
- `submission.json` — tournament submission metadata
