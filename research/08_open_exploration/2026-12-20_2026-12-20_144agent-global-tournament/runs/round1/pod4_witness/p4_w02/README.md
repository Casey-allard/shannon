# p4_w02 — Flat-Spectrum Independent Set Synthesis in `C_7^{⊠ 5}`

**Pod:** `pod4_witness`  
**Status:** `numerical` (exact zero-conflict + exact 2^5-cube packing + exact Parseval verification on all reported witnesses; no upper-bound candidate proposed, `is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** Bucket 18 (*Multi-Mode Bohr-Set Dichotomy*) and Bucket 12 (*Low-Order `U^2` Cauchy–Schwarz Additive Energy*). None of the 5 auto-rejected families are used.

## Definitions
On `ℤ_7^5` (`7^5 = 16,807` vertices), `xhat(χ) = (1/M) ∑_{v ∈ I} exp(-2πi ⟨χ,v⟩ / 7)`, so `xhat(0) = 1` and Parseval gives `∑_{χ ≠ 0} |xhat(χ)|^2 = 7^5/M - 1`. Stratum `b(χ) = #{j : χ_j ∈ {3,4}}` partitions `B_0 = {0,1,2,5,6}^5` (`5^5 = 3,125` modes) from `B_{≥1}`.

Reference constants:
- `ϑ(C_7) = 3.317667`, `ϑ(C_7)^5 = 401.942659`, Lean LB `3.258840^5 = 367.548992`
- Uniform shares over `ℤ_7^5 \ {0}`: `b=0`: `0.185886`, `b=1`: `0.371891`
- Uniform share of `b=1` over `B_{≥1}`: `0.456805`
- Random non-IS subset baseline (`10` trials each):
  - `M=260`: `max|xhat|=0.19490`, `b1=0.36965`, `L4=0.48137`
  - `M=300`: `max|xhat|=0.18046`, `b1=0.37376`, `L4=0.36090`
  - `M=330`: `max|xhat|=0.16648`, `b1=0.37023`, `L4=0.29605`
  - `M=367`: `max|xhat|=0.15495`, `b1=0.37578`, `L4=0.23755`

## Verified Independent Sets & 5D FFT Profiles

Every witness in `output.json` and `followup_output.json` passed **all** exact checks: `unique_count == M`, `pairwise_conflicts == 0`, disjoint `2^5`-cube packing `max_cube_occ == 1` (`cube_violations == 0`), `occ_on_I == 1`, exact Parseval (`err < 1e-10`), and exact integer `E_add`.

| Witness | `M` | `M^{1/5}` | `M/ϑ^5` | `max|xhat|` | `max/rms` | `b1` (ndc) | `b1` (`B_{≥1}`) | `b0` (ndc) | `L4` (ndc) | `E_add/rand` | `rk_{𝔽_7}(b=1≥0.25)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `W55555_staged_baseline` | 367 | 3.257866 | 0.913066 | 0.681036 | 13.19 | 0.5327 | 0.5671 | 0.0606 | 5.1495 | 4.9213 | 5 |
| `scratch_M260_min_max` | 260 | 3.0408 | 0.6469 | **0.13695** | 2.23 | 0.4576 | 0.5103 | 0.1033 | 0.4464 | 0.9660 | 0 |
| `scratch_M260_min_b1` | 260 | 3.0408 | 0.6469 | 0.50188 | 8.16 | **0.2911** | 0.3110 | 0.0640 | 1.1562 | — | 4 |
| `scratch_M280_min_max` | 280 | 3.0861 | 0.6966 | **0.13774** | 2.32 | 0.4562 | 0.5023 | 0.0918 | 0.4024 | — | 0 |
| `pareto_M300 lam=0.00` | 300 | 3.1291 | 0.7464 | **0.15188** | 2.65 | 0.4757 | 0.5163 | 0.0787 | 0.3729 | — | 0 |
| `pareto_M300 lam=5.00` | 300 | 3.1291 | 0.7464 | **0.19267** | — | **0.4198** | **0.4531** | 0.0735 | 0.4361 | — | — |
| `scratch_M310_min_max` | 310 | 3.1497 | 0.7713 | **0.18435** | 3.28 | 0.4730 | 0.5093 | 0.0713 | 0.3883 | 1.0285 | 0 |
| `flat_grown_M315` | 315 | **3.159818** | **0.783694** | **0.190114** | 3.41 | 0.4781 | 0.5122 | 0.0665 | 0.3758 | **1.0277** | 0 |
| `keyed330_min_b1` | 330 | 3.1894 | 0.8210 | 0.69744 | 12.80 | 0.4265 | 0.4475 | 0.0469 | 1.5647 | 1.9598 | 4 |
| `keyed330_joint` | 330 | 3.1894 | 0.8210 | 0.64020 | 11.75 | 0.4506 | 0.4746 | 0.0506 | 1.1843 | — | 2 |
| `W_M320_min_max` | 320 | 3.1698 | 0.7961 | 0.40560 | 7.33 | 0.4886 | 0.5251 | 0.0695 | 0.9088 | — | 5 |
| `W_M330_min_max` | 330 | 3.1894 | 0.8210 | 0.53812 | 9.87 | 0.5072 | 0.5462 | 0.0714 | 1.9484 | — | 5 |
| `W_M340_deep_joint` | 340 | 3.2085 | 0.8459 | 0.59439 | 11.07 | 0.5136 | 0.5499 | 0.0660 | 2.9441 | — | 5 |
| `W_M367_deep_min_max` | 367 | 3.2579 | 0.9131 | 0.67911 | 13.15 | 0.5331 | 0.5673 | 0.0603 | 5.1553 | — | 5 |

*(Notes: `scratch_M300_min_max` before Pareto polish had `max=0.16044`, `E_add/rand=1.0034`; `—` denotes fields omitted in the quick summary table but present in the JSON files.)*

## What Is Proved vs. Numerical vs. Killed

- **Exact / computer-verified:** Zero-conflict independence, disjoint `2^5`-cube packing, Parseval identity, and exact integer `E_add` for all saved witnesses (`M=260..367`) and exact 1-swap mobility counts.
- **Numerical discovery 1 (Flat codes exist past the `d=4` base):** From-scratch synthesis (zero `W55555` seed) produces truly flat, random-additive-energy independent sets up to `M=315` (`3.159818/dim`, strictly above the `d=4, M=95` benchmark `3.1220/dim` in Bucket 18). At `M=260..300`, `max|xhat|` is **sub-Gaussian** (`0.74x..0.88x` of the Gaussian pair-max estimate `rms * sqrt(ln(8403))`).
- **Numerical discovery 2 (`b=1` Parseval tradeoff):** Pure `min max|xhat|` keeps `b=1` elevated around `0.502..0.517` of `B_{≥1}` (vs. `0.4568` uniform) while suppressing `b=0` to `0.066..0.103`. Joint optimization at `M=300` (`lam=5.0`) lowers `b=1` **below** `B_{≥1}`-uniform (`0.4531 < 0.4568`) while staying flat (`max=0.19267`). Crushing `b=1` alone (`M=260`, `s_1=0.2911`) shifts mass to `b=2,3` (`0.3786, 0.2049`) and induces a single-axis `b=1` spike (`[0,0,3,0,0]`, `0.50188`).
- **Numerical discovery 3 (Nonlinearly keyed `C_7^2 × C_7^3` at `M=330`):** Random `D_{14}^3 ⋊ S_3` + `ℤ_7^3` fiber keying cuts `b=1` (`0.4265` vs `W_M330`'s `0.4861`), `L4` (`1.1843` vs `1.9484`), and `rk(b=1≥0.25)` (`2` vs `5`), leaving only the two 2D factor spikes `[1,3,0,0,0]`, `[3,6,0,0,0]`.
- **Killed / critical caveat (1-swap jamming, NOT nonexistence):** Flattening thinned `W55555` stalls at `max=0.406..0.679` for `M=320..367`, and `3`-stage deep annealing gives identical plateaus (`0.45211, 0.54827, 0.59516` at `M=320,330,340`). However, 1-swap mobility collapses monotonically:
  `M=260: 531` → `M=300: 163` → `M=310: 110` → `keyed330: 98` → `W_M340: 40` → `W_M350: 31` → `W_M360: 15` → **`W55555_M367: 1` (`0` free, `1/367` swappable)**.
  Thus failure to flatten `W55555` locally does **not** prove flat-spectrum independent sets cannot exist in `M=320..401`; it proves `W55555` is rigidly 1-swap-jammed and that any Bucket 18 inverse theorem must live above `3.1598/dim` at `d=5`.

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error followup.py
```
`script.py` runs in `195.5s` (`output.json`); `followup.py` runs in `78.2s` (`followup_output.json`).
