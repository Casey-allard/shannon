# Team `Alpha-Covering-Averaged-Schrijver` — Chunk 15 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/`  
**Primary Deliverables:**
- [`sym_general.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/sym_general.py) — self-contained exact `G_0(u) × Z_2` Artin–Wedderburn + `R`-row Frobenius-isometric BLAS transform supporting arbitrary 2-step anchors `u` (`B_m × S_{k_1} × ... × Z_2`, verified to `rrow_err < 1e-13`, `adj_err < 2e-14`), exact native `CLARABEL` solver, multiplicity-weighted LSE `L-BFGS-B` + active-set `ϑ'` solver, and zero-trust primal/dual witness verifiers
- [`fourier_lp.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/fourier_lp.py) — exact `Z_n^d` Fourier-domain optimal-face LP & fixed-point solver (`scipy.optimize.linprog` / HiGHS) turning the full `B_d`-symmetrized Schrijver 2-point SDP constraint `K ≽ 0, K ≥ 0` into `C(d + ⌊n/2⌋, d)` exact linear inequalities `k̂(ξ) ≥ 0`
- [`part_a_c5_null.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/part_a_c5_null.py), [`part_b_d2_d3.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/part_b_d2_d3.py), [`part_b_d4_all30.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/part_b_d4_all30.py), [`polish_d4.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/polish_d4.py) — runners for Part A, `C_7^2`/`C_7^3` complete atlases + `k = 3`, complete `30/30` `C_7^4` atlas, and warm-started deep continuation polisher
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/script.py) — unified consolidator (`--build-results`) and zero-trust verifier (`--verify-only`, leaves `results.json` SHA-256 unchanged: `80cec2c721e94a2f57d55107f939fe4f5ab031a0e21019b2c7e8360fb2cd88ad`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_averaged_schrijver/results.json) + `59` raw primal/dual witness JSONs (`6` `C_5^4`, `7` `C_7^2`, `16` `C_7^3`, `30` `C_7^4`; `63/63` strict RFC 8259 JSONs)

**Exact Reference Constants:**  
`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940958` · `ϑ(C_7)^2 = 11.006915698874393` · `ϑ(C_7)^3 = 36.51728326825551` · `ϑ(C_7)^4 = 121.15219320863992` · `ϑ(C_7)^4 - 2 = 119.15219320863992` · `ϑ(C_5) = √5 = 2.23606797749979` · `ϑ(C_5)^4 = 25`

---

## Executive Summary

1. **Part A — Exact Zero Null-Separation Certified on BOTH Linear AND Nonlinear Keyed-Flat `C_5^4`:**
   - Every single `k = 1` subset (`25/25` linear + `25/25` keyed-flat → `1` orbit `H_0`, `m = 544`): `24 ≤ ϑ' ≤ ϑ ≤ 24.002850`.
   - Every single `k = 2` subset (`300/300` linear → `2` `B_4` orbits; `300/300` keyed-flat `c5_nonlinear_keyed_flat_4d()` → `6` `B_4` orbits): **all `6/6` orbits** satisfy `23 ≤ ϑ' ≤ ϑ ≤ 23.005327` (`drop = 0.000`, `sch_gap = 0.000`).
   - All tested `k = 3, 4` subsets of both linear (`4` `k=3` pairwise-diff classes, `5` `k=4`) and keyed-flat (`6` `k=3`, `5` `k=4`) satisfy `25 - k ≤ ϑ' ≤ ϑ ≤ 25 - k + 0.0168`.
   - **`C_5^2` (`α = 5 = ϑ^2`):** exact `5 - k` (`< 2e-8`) on all optimal-IS subsets. **`C_5^3` (`α = 10 < 5^{3/2} = 11.180340`):** strictly above `10 - k` (`+0.574` to `+1.180`) with positive `sch_gap = 0.066–0.115` on non-`002` slices.

2. **Part B — Complete `7 + 16 + 30` Orbit Atlas & Exact Optimal-Face Fixed Points `M*(d)`:**
   - **`30 / 30` ALL `B_4` non-adjacent pair orbits of `C_7^4`** (`∑|orb| = 2,320 = 2,401 - 81`) are now rigorously certified **strictly below `ϑ(C_7)^4 - 2 = 119.15219321`**, with drops ranging from **`-0.487234`** (`(0,0,0,3)`) to **`-0.002552`** (`(2,2,2,3)`).
   - **Exact optimal-face averaging (`M ≤ 2 + max_{w ∈ F_d(M)} ∑ (w_u/(M-1)) ϑ'_UB(H_u)`)** strictly beats `ϑ(C_7)^d` at **every** tested dimension `d = 2, 3, 4`, and is **`7.4×` deeper** than the unconstrained max at `d = 4` (`-0.018915` vs `-0.002552`)!
   - **Note on exact Lovász annihilator (`Y_7 = ϑ_7 I + w_1 A_7`, `w_1 = (7 - ϑ_7)/2 = 1.8411663963`):** `λ_ξ(Y_7^{⊗d} - J) = 0` iff `ξ = 0^d` or some coordinate has `|ξ_i| = 3`, so at `M = ϑ(C_7)^d` the Lovász optimal face and the full Schrijver 2-point PSD polytope `F_d(ϑ^d)` yield identical bounds.

| `d` | Orbits | `∑\|orb\|` | `ϑ(C_7)^d` | `(i)` Unconstr. `2+max ϑ'` | `(ii)/(iii)` Opt-face (at `ϑ^d`) | `(iii*)` Fixed pt `M*(ϑ')` | `M*(ϑ') - ϑ^d` | Rel. Gap | `M*(ϑ')^{1/d}` | `p*(has 0)` | `p*(full supp)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`2`** | `7` | `40` | `11.006916` | `10.406051` | `10.298923` | **`10.304820`** | **`-0.702096`** | **`-6.3787%`** | `3.210112` | `11.31%` | `23.96%` |
| **`3`** | `16` | `316` | `36.517283` | `36.086221` | `36.013383` | **`36.014099`** | **`-0.503184`** | **`-1.3779%`** | `3.302358` | `35.28%` | `23.21%` |
| **`4`** | `30` | `2,320` | `121.152193` | `121.149641` | `121.133278` | **`121.133278`** | **`-0.018915`** | **`-0.0156%`** | `3.317538` | `46.54%` | `10.22%` |

   - **Exact `C_7^2` `k = 3` (all `35` `Aut(C_7^2)` orbits):** unconstrained `3 + max ϑ' = 10.299818`; exact pair-marginal `F_2(M*)` averaged fixed point **`M*(3-step) = 10.178399`** (`-0.828517` below `ϑ^2`).
   - **Representative `C_7^3` `k = 3` (`12` triples):** `ϑ'_UB ∈ [32.18829, 32.85638]` (`-0.66090` to `-1.32899` below `ϑ^3 - 3 = 33.517283`).
   - **Note on `C_7^4` `M*(θ)` (without nonnegativity):** initial standard-pass `theta_UB` values for the small-group orbits (`G_0 = 2, 4`) remained unconverged (`122–134`), so only `thetap_UB` (`Y ≥ 0`) was polished through Waves 1–3; `M*(ϑ') ≤ 121.133278` is strictly rigorous and **still tightening** under deeper continuation polish (`Δ(4)` nearly doubled from `0.010310` to `0.018915` in Wave 3 alone).

3. **Asymptotic Verdict:**
   - **What works:** Averaging 2-step Schrijver over the exact Fourier optimal-face polytope `F_d(M)` completely eliminates Chunk 14's non-optimal single-subgroup trap (`c5_d4_k5_2w1`), passes exact null-separation on both linear and nonlinear keyed-flat `C_5^4` (`drop = 0`, `sch_gap = 0`), forces **`p*(has_zero) = 46.54%`** at `d = 4` (preventing pile-up on `3^d` / `{2,3}^d`), and **rigorously separates `C_7^d` below `ϑ(C_7)^d` at all three dimensions `d = 2, 3, 4`** — including the first complete `30/30`-orbit separation at `d = 4` (`121.133278 < 121.152193`, yielding `α(C_7^2) ≤ 10`, `α(C_7^3) ≤ 36`, `α(C_7^4) ≤ 121`).
   - **Why fixed `k = 2` is still asymptotically sub-exponential (honest diagnostic):** Although `p*(has_zero)` rises (`11.3% → 35.3% → 46.5%`), the optimal distribution puts weight on **single-zero mixed orbits** (`(0,1,1,2)`, `(1,2,3,3)`, `(1,1,2,3)`, `(0,2,3,3)`) rather than `(0^{d-1}, 3)` (whose permanent `-0.318` deficit vanishes in weight). Consequently the relative deficit `Δ(d)/ϑ(C_7)^d` shrinks sharply from `6.38%` (`d=2`) → `1.38%` (`d=3`) → `≥ 0.0156%` (`d=4`). Sustaining a constant `(1 - ε)^d` exponent separation as `d → ∞` requires `k = Ω(d)` conditioning or a global sub-multiplicative functional rather than fixed `k = 2`.

---

## 1. Part A — Exact `C_5` Null-Separation Results

### 1.1 `C_5^4` (`k = 1, 2, 3, 4`, Linear vs Nonlinear Keyed-Flat `25`-IS)

- **`k = 1` (all `25` linear + `25` keyed-flat → `H_0`, `m = 544`):** `24 ≤ ϑ' ≤ ϑ ≤ 24.002850` (`drop_UB = +2.85e-3`).
- **`k = 2` (all `300` linear + `300` keyed-flat → `6` exact `B_4` orbits):**

| Orbit `u` | Group | `m` | Linear count | Keyed-flat count | `IS` LB | `ϑ_UB` | `ϑ'_UB` | `drop_UB` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `(0, 0, 1, 2)` | `B2xZ2` | 481 | 100 | 60 | 23 | `23.003368` | `23.003368` | `+3.37e-3` |
| `(0, 1, 1, 2)` | `B1xS2xZ2` | 475 | 0 | 40 | 23 | `23.002956` | `23.002956` | `+2.96e-3` |
| `(0, 1, 2, 2)` | `B1xS2xZ2` | 469 | 0 | 40 | 23 | `23.005327` | `23.005327` | `+5.33e-3` |
| `(1, 1, 1, 2)` | `S3xZ2` | 471 | 0 | 40 | 23 | `23.002618` | `23.002618` | `+2.62e-3` |
| `(1, 1, 2, 2)` | `S2xS2xZ2` | 467 | 200 | 80 | 23 | `23.003046` | `23.003046` | `+3.05e-3` |
| `(1, 2, 2, 2)` | `S3xZ2` | 465 | 0 | 40 | 23 | `23.002736` | `23.002736` | `+2.74e-3` |

- **`k = 3, 4` (canonical/sampled):**
  - Linear `k = 3` (all `4` pairwise-diff classes, `m = 394–436`): `22 ≤ ϑ' ≤ ϑ ∈ [22.004740, 22.009978]`.
  - Keyed-flat `k = 3` (`6` diverse classes, `m = 392–436`): `22 ≤ ϑ' ≤ ϑ ∈ [22.004740, 22.010135]`.
  - Linear `k = 4` (`5` subsets, `m = 325–409`): `21 ≤ ϑ' ≤ ϑ ∈ [21.002459, 21.016843]`.
  - Keyed-flat `k = 4` (`5` subsets, `m = 335–409`): `21 ≤ ϑ' ≤ ϑ ∈ [21.002892, 21.016843]`.

### 1.2 `C_5^2` (`α = 5`) and `C_5^3` (`α = 10 < 5^{3/2} = 11.180340`)

- **`C_5^2`:** optimal-IS subsets `k1_00 → 4.000000`, `k2_12 → 3.000000`, `k3 → 2.000000` (`gap < 2e-8`); non-optimal `k2_02 → 2.236068`, `k2_22 → 2.000000`, `k3_02_20 → 1.000000`.
- **`C_5^3`:** `k1_000 → 10.180340 (+1.180 vs 9)`; `k2_002 → 8.944272`, `k2_022 → 8.644136 (sch=0.0734)`, `k2_222 → 8.841465 (sch=0.1145)`, `k2_120 (IS) → 8.964935 (sch=0.0662)`, `k2_112 (IS) → 8.973715 (sch=0.0666)`; `k3_IS → 7.574151 (sch=0.1064)` & `7.627541 (sch=0.0871)`; non-IS `k3_sym → 7.000000`.

---

## 2. Part B — Complete `C_7^2` (`7`), `C_7^3` (`16`), and `C_7^4` (`30`) 2-Step Orbit Atlases

### 2.1 `C_7^2` (`7/7` Exact `CLARABEL`, `ϑ^2 - 2 = 9.006916`)

| Orbit `u` | `\|orb\|` | Group | `m` | `ϑ_UB` | `ϑ'_UB` | `drop_UB` | `sch_gap` |
|---|---:|---|---:|---:|---:|---:|---:|
| `(0, 2)` | 4 | `B1xZ2` | 34 | `8.367918` | `8.316653` | `-0.690262` | `0.051265` |
| `(0, 3)` | 4 | `B1xZ2` | 31 | `8.060496` | `8.059324` | `-0.947592` | `0.001172` |
| `(1, 2)` | 8 | `1xZ2` | 33 | `8.476126` | `8.398190` | `-0.608725` | `0.077936` |
| `(1, 3)` | 8 | `1xZ2` | 31 | `8.455799` | `8.406051` | `-0.600865` | `0.049748` |
| `(2, 2)` | 4 | `S2xZ2` | 32 | `8.000000` | `8.000000` | `-1.006916` | `0.000000` |
| `(2, 3)` | 8 | `1xZ2` | 31 | `8.092067` | `8.072903` | `-0.934012` | `0.019164` |
| `(3, 3)` | 4 | `S2xZ2` | 31 | `8.000000` | `8.000000` | `-1.006916` | `0.000000` |

*Exact `M*(ϑ') = 10.304820`, `M*(ϑ) = 10.355647`. Complete `k = 3` (`35` orbits): `3 + max = 10.299818`, exact pair-marginal `F_2(M*) = 10.178399`.*

### 2.2 `C_7^3` (`16/16` Orbits, `ϑ^3 - 2 = 34.517283`)

| Orbit `u` | `\|orb\|` | Group | `m` | `ϑ_UB` | `ϑ'_UB` | `drop_UB` | `sch_gap` |
|---|---:|---|---:|---:|---:|---:|---:|
| `(0, 0, 2)` | 6 | `B2xZ2` | 298 | `34.156303` | `33.949602` | `-0.567681` | `0.206700` |
| `(0, 0, 3)` | 6 | `B2xZ2` | 289 | `33.786678` | `33.561833` | `-0.955450` | `0.224845` |
| `(0, 1, 2)` | 24 | `B1xZ2` | 295 | `34.284098` | `34.086221` | `-0.431063` | `0.197877` |
| `(0, 1, 3)` | 24 | `B1xZ2` | 289 | `34.175275` | `33.978487` | `-0.538796` | `0.196788` |
| `(0, 2, 2)` | 12 | `B1xS2xZ2` | 292 | `34.040170` | `33.838441` | `-0.678842` | `0.201729` |
| `(0, 2, 3)` | 24 | `B1xZ2` | 289 | `34.128919` | `33.910013` | `-0.607270` | `0.218906` |
| `(0, 3, 3)` | 12 | `B1xS2xZ2` | 289 | `34.215171` | `34.006290` | `-0.510994` | `0.208882` |
| `(1, 1, 2)` | 24 | `S2xZ2` | 293 | `34.266901` | `34.084090` | `-0.433193` | `0.182810` |
| `(1, 1, 3)` | 24 | `S2xZ2` | 289 | `34.246963` | `34.043962` | `-0.473321` | `0.203001` |
| `(1, 2, 2)` | 24 | `S2xZ2` | 291 | `34.135211` | `33.906016` | `-0.611267` | `0.229195` |
| `(1, 2, 3)` | 48 | `1xZ2` | 289 | `34.166530` | `33.956773` | `-0.560510` | `0.209758` |
| `(1, 3, 3)` | 24 | `S2xZ2` | 289 | `34.189793` | `33.950588` | `-0.566695` | `0.239205` |
| `(2, 2, 2)` | 8 | `S3xZ2` | 290 | `34.222092` | `33.950241` | `-0.567042` | `0.271850` |
| `(2, 2, 3)` | 24 | `S2xZ2` | 289 | `34.239415` | `33.995587` | `-0.521696` | `0.243828` |
| `(2, 3, 3)` | 24 | `S2xZ2` | 289 | `34.238549` | `33.984749` | `-0.532534` | `0.253800` |
| `(3, 3, 3)` | 8 | `S3xZ2` | 289 | `34.221059` | `33.951464` | `-0.565819` | `0.269595` |

*Exact `M*(ϑ') = 36.014099`, `M*(ϑ) = 36.228296`. Note `(0,1,2)` is the maximum (`34.086221`), not `(2,2,2)` or `(3,3,3)`.*

### 2.3 `C_7^4` — COMPLETE `30 / 30` Orbits (`ϑ^4 - 2 = 119.152193`, sorted by `ϑ'_UB`)

| Orbit `u` | `\|orb\|` | Group | `m` | `max_blk` | `ϑ_UB` *(std)* | `ϑ'_UB` *(polished)* | `drop_UB` | `p*(u)` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `(0, 0, 0, 3)` | 8 | `B3xZ2` | 2239 | 111 | `119.030270` | **`118.664959`** | **`-0.487234`** | `0.00000` |
| `(0, 0, 0, 2)` | 8 | `B3xZ2` | 2266 | 111 | `119.378373` | **`118.995415`** | **`-0.156778`** | `0.00000` |
| `(0, 0, 2, 2)` | 24 | `B2xS2xZ2` | 2248 | 180 | `119.615433` | **`119.038203`** | **`-0.113990`** | `0.00000` |
| `(0, 0, 1, 3)` | 48 | `B2xZ2` | 2239 | 282 | `125.814349` | **`119.040946`** | **`-0.111247`** | `0.00000` |
| `(0, 0, 2, 3)` | 48 | `B2xZ2` | 2239 | 282 | `123.570112` | `119.098643` | `-0.053550` | `0.02100` |
| `(0, 0, 3, 3)` | 24 | `B2xS2xZ2` | 2239 | 180 | `120.785694` | `119.106929` | `-0.045265` | `0.03127` |
| `(0, 1, 2, 2)` | 96 | `B1xS2xZ2` | 2245 | 366 | `125.023446` | `119.111774` | `-0.040419` | `0.01257` |
| `(0, 1, 2, 3)` | 192 | `B1xZ2` | 2239 | 634 | `130.281347` | `119.113274` | `-0.038919` | `0.06547` |
| `(0, 1, 1, 3)` | 96 | `B1xS2xZ2` | 2239 | 364 | `131.073166` | `119.114293` | `-0.037900` | `0.03634` |
| `(0, 0, 1, 2)` | 48 | `B2xZ2` | 2257 | 284 | `126.398403` | `119.114747` | `-0.037446` | `0.02523` |
| `(1, 1, 2, 3)` | 192 | `S2xZ2` | 2239 | 634 | `127.805794` | `119.127567` | `-0.024626` | `0.07760` |
| `(0, 2, 2, 2)` | 32 | `B1xS3xZ2` | 2242 | 208 | `119.295914` | `119.128456` | `-0.023737` | `0.02995` |
| `(0, 2, 3, 3)` | 96 | `B1xS2xZ2` | 2239 | 364 | `122.323989` | `119.131163` | `-0.021031` | `0.07071` |
| `(0, 3, 3, 3)` | 32 | `B1xS3xZ2` | 2239 | 208 | `119.335987` | `119.131986` | `-0.020207` | `0.00000` |
| `(0, 2, 2, 3)` | 96 | `B1xS2xZ2` | 2239 | 364 | `123.562391` | `119.132946` | `-0.019247` | `0.01815` |
| `(1, 1, 2, 2)` | 96 | `S2xS2xZ2` | 2243 | 365 | `120.494307` | `119.134039` | `-0.018155` | `0.01354` |
| `(0, 1, 3, 3)` | 96 | `B1xS2xZ2` | 2239 | 364 | `122.718093` | `119.135005` | `-0.017188` | `0.03098` |
| `(1, 3, 3, 3)` | 64 | `S3xZ2` | 2239 | 368 | `119.544693` | `119.136798` | `-0.015396` | `0.02416` |
| `(0, 1, 1, 2)` | 96 | `B1xS2xZ2` | 2251 | 366 | `132.200481` | `119.137231` | `-0.014962` | **`0.12373`** |
| `(1, 1, 1, 2)` | 64 | `S3xZ2` | 2247 | 369 | `120.304547` | `119.140126` | `-0.012068` | `0.00752` |
| `(1, 2, 3, 3)` | 192 | `S2xZ2` | 2239 | 634 | `125.791593` | `119.141538` | `-0.010656` | **`0.11454`** |
| `(1, 2, 2, 3)` | 192 | `S2xZ2` | 2239 | 634 | `134.474545` | `119.141539` | `-0.010654` | `0.06777` |
| `(1, 1, 3, 3)` | 96 | `S2xS2xZ2` | 2239 | 364 | `123.155839` | `119.142494` | `-0.009699` | `0.01216` |
| `(1, 1, 1, 3)` | 64 | `S3xZ2` | 2239 | 368 | `119.692862` | `119.142606` | `-0.009587` | `0.07360` |
| `(3, 3, 3, 3)` | 16 | `S4xZ2` | 2239 | 177 | `119.246925` | `119.143681` | `-0.008513` | `0.00850` |
| `(1, 2, 2, 2)` | 64 | `S3xZ2` | 2241 | 368 | `119.331347` | `119.145938` | `-0.006255` | `0.04157` |
| `(2, 2, 2, 2)` | 16 | `S4xZ2` | 2240 | 177 | `119.304554` | `119.146402` | `-0.005791` | `0.01736` |
| `(2, 2, 3, 3)` | 96 | `S2xS2xZ2` | 2239 | 364 | `119.749286` | `119.148798` | `-0.003395` | `0.04795` |
| `(2, 3, 3, 3)` | 64 | `S3xZ2` | 2239 | 368 | `119.882398` | `119.149057` | `-0.003136` | `0.02121` |
| `(2, 2, 2, 3)` | 64 | `S3xZ2` | 2239 | 368 | `119.815831` | `119.149641` | `-0.002552` | `0.00714` |

*(Sum of `|orb| = 2,320 = 2,401 - 81`. Sum of `p*(u) = 1.00000`, `p*(has_zero) = 0.4654`, `p*(full_support) = 0.1022`. Every single `ϑ'_UB` is strictly `< 119.15219321`.)*

---

## 3. Verification & Hygiene

- `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --verify-only`: **`[VERIFY OK] 59 graphs (118 primal+dual pairs) rebuilt & re-verified from scratch; max_dual_err=7.11e-14 max_primal_err=0.00e+00; results.json SHA-256 unchanged: 80cec2c721e94a2f57d55107f939fe4f5ab031a0e21019b2c7e8360fb2cd88ad (92.9s)`** (`63/63` strict RFC 8259 JSONs, zero `NaN`/`Infinity`, all Fourier LP fixed points `M*(d)` for `d = 2, 3, 4` and `C_7^2 k = 3` pair-marginal LP independently re-verified `< 1e-8`).
- Byte-compilation `py_compile -B -W error` on all `.py` files passes cleanly; `stray_files = 0` (zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`/`*.stdout`, zero iCloud `* 2.*`, zero compiled binaries).
