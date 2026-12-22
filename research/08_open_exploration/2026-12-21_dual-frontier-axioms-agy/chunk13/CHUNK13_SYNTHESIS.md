# Chunk 13 Synthesis — Dual-Frontier First-Principles $\Theta(C_7)$ Program

- **Date:** 2026-12-22
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/`
- **Independent Audit:** **`OVERALL: PASS`** ([`gamma_chunk13_report.json`](gamma_verifier/gamma_chunk13_report.json), zero shared code, `17/17` `py_compile`, `66/66` strict RFC 8259 JSON, `0` hygiene/isolation violations, all 4 verify-only / temp-copy runs clean)
- **Certified Ground-Truth Corridor (unchanged):** `3.258840066218353 ≤ Theta(C_7) ≤ 3.3176672073940954` (`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`, `ϑ(C_7)^5 - 2 = 399.9426585010709232`)

---

## 1. Executive Summary

| Team | Frontier | Verdict | Headline Result |
|---|---|---|---|
| `Beta-F1c-C72xK1-Killshot` | Program Beta (Species 2) | **`PROVED` exact survival at `k = 2`** | Triple-independent exact proof **`α(C_7^2 ⊠ H_1) = 21`** (`HiGHS` MILP zero time limit across all 5 `D_9` classes `P0..P4`) ⇒ **`α(C_7^2 ⊠ K_1) ≤ ⌊9·21/2⌋ = 94 < 95.580388 = 9/r_0^2`**, proving **`u = (1/9)1_81` survives `D_dyn^(2)(K_1)` unconditionally** (`φ_{D_dyn^(2)(K_1)}(K_1) = 9.0` exact). Also proved **`α(C_7^2 ⊠ C_9) = 44`**, **`α(C_7^2 ⊠ C̄_7) ≤ 22`**, and broke `33×2 = 66` on **`C_7^3 ⊠ H_1`** (`67 ≤ α ≤ 73` vs threshold `72`). |
| `Alpha-Schrijver-D5-Cross-399` | Program Alpha (Species 1) | **`PROVED_NUMERICAL` + Exact Theorem** | Exact multiplicity-weighted LSE `L-BFGS-B` + active-set `theta'` dropped all `4/4` `C_7^5` dual UBs by **`14.8–22.5` units** and **shattered `ϑ^5 - 2 = 399.94265850`** on both fixed-support graphs (`00003`: `ϑ ≤ 399.636602`, `ϑ' ≤ 399.631398`, **`-0.311260`**; `00002`: `ϑ ≤ 399.916241`, `ϑ' ≤ 399.913461`, **`-0.029197`**). Exact disjoint-union theorem proves `(0^{d-1}, 3)` keeps the permanent `O(1)` deficit `3 - ϑ(C_7) = -0.3176672` (while full-support `3^d`/`2^d` collapse onto `ϑ^d - 2`). |
| `Alpha-D6-Anew-4Layer-And-Split` | Program Alpha (Species 1) | **`OPEN` (`18/35` `PROVED`) + BUG CAUGHT** | **Caught real asymmetry bug** in read-only `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156` (`E2_01`; local fix `E2_01_sym` hits `≤ 2.8e-16`). Proved **`2,333 / 3,276` (`71.2%`)** of `D_7`-canonical `k=15` profiles and **`2,222 / 4,116` (`54.0%`)** of `k=16` profiles `< τ`. Built/audited exact 4-layer `t4_cond03` (`15D`, `max_viol = 0.0` on `32,198` `pool_v5` vectors; converged `-3.4e-7` at `dv=+0.089840`, `RIG=+0.097062`). |
| `Beta-Asym-Spectrum-From-Total-Chain` | Program Beta (Species 2) | **`PROVED` + `REFUTED` + `OPEN`** | Extended 9-chain poset (`17` exact strong products, incl. **`α(H_8 ⊠ C̄_7) = 6 < 7 = α(C_7 ⊠ C̄_7)`**); `30` extended inequalities leave base-9 envelope unchanged. Proved Rényi-`α` Körner minimax collapse, DSW `ϑ̃ = ϑ̃^+ = ϑ`, singular-value block-swamping barrier, umbrella rank separation (`C_7: r=3`, `H_8: r=4`), and `C_7^4 ⊠ C̄_7` law `|I| = 2K + a, h_D = K + 0.258841 a` (`K ≥ 104` required; `0` `F1c` kills). |

---

## 2. Program Alpha — Detailed Verified Results

### 2.1 `alpha_schrijver_d5/` — Shattering `ϑ^5 - 2` & Exact `d = 2..5` Scaling
- **Method breakthrough:** Replacing ADMM (`414.46–422.11` in Chunk 12) with exact multiplicity-weighted LSE `L-BFGS-B` + active-set `theta'` cut `C_7^5` dual UBs by `14.8–22.5` units (`Gamma` independently reconstructed the `B_4×Z_2` Artin–Wedderburn eigenvalues from scratch; `max_diff ≤ 2.73e-12`):

| Graph (`C_7^5`, `ϑ^5 - 2 = 399.94265850`) | `ϑ` `[LB, UB]` | `ϑ'` `[LB, UB]` | `ϑ'_UB - (ϑ^5 - 2)` | `τ→0` extrap |
|---|---|---|---|---|
| `00003` (`B_4×Z_2`, `16,321`) | `[399.625079, 399.636602]` | `[399.621305, 399.631398]` | **`-0.31126012`** | `-0.316701` |
| `00002` (`B_4×Z_2`, `16,402`) | `[399.625079, 399.916241]` | `[399.621305, 399.913461]` | **`-0.02919726`** | `-0.030839` |
| `33333` (`S_5×Z_2`, `16,321`) | `≤ 399.954241` | `[399.005315, 399.945188]` | `+0.002530` | `+0.000917` |
| `22222` (`S_5×Z_2`, `16,322`) | `≤ 399.953243` | `[398.909598, 399.944628]` | `+0.001970` | `+0.000319` |

- **Exact disjoint-union theorem:** For all `d ≥ 2`, `(0^{d-1}, 5)` is universal in `B` with `0` edges to `A = (C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7`, so `ϑ(H) ≥ ϑ(C_7^{d-1}\N[0])·ϑ(C_7) + 1` (and identically for `ϑ'`). `boundary_lift = ϑ_UB - DU_LB` collapses `0.4252 → 0.4453 → 0.1448 → ≤ 0.0115` (`d = 2..5`), proving **`(0^{d-1}, 3)` keeps a permanent `O(1)` boundary deficit `3 - ϑ(C_7) = -0.3176672`**, while full-support `(3^d)/(2^d)` collapse straight onto `ϑ^d - 2`.
- **`k = 3` `00002_00005` (`16,240` verts):** exact `ϑ = 398.6250791`, direct `16,240`-vert active-set `ϑ' ≤ 398.6298891` (`-0.312769` below `ϑ^5 - 3`).
- **`C_5^5` calibration controls (both zero Schrijver gap):** `00002` (`24√5 = 53.6656315`): `ϑ ∈ [53.664826, 53.666757]`, `ϑ' ∈ [53.664233, 53.676756]`; `22222` (`25√5 - 2 = 53.9016994`): `ϑ ∈ [53.900571, 53.902798]`, `ϑ' ∈ [53.900223, 53.915381]`.
- **Strategic takeaway for Alpha:** Fixed-`(0^{d-1}, a)` and full-support-`(a^d)` 2-step Schrijver drops are now **fully mapped and explained** — the former is a permanent `O(1)` single-copy boundary deficit (`3 - ϑ(C_7)`), and the latter vanishes rapidly (`~0.0003..0.0025` by `d=5`). Any global-in-`d` obstruction must grow super-constantly (e.g. `Θ(d)` simultaneous constraints / `k = c·d` anchors or non-Schrijver global structure).

### 2.2 `alpha_d6_anew_4layer/` — `E2_01` Bug Catch, `k = 15/16` Profile-Splitting, & `t4_cond03`
- **Critical bug caught in read-only `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156`:** Original `E2_01` omitted `(a, b) ↔ (b, a)` averaging when `a ≠ b`, producing `1.5e-3..1.5e-2` error on real witnesses and falsely declaring the valid `0`-edge `k = 15` IS `(0,0,0,0,5,0,10)` infeasible (`Gamma` confirmed `err = 1.09e-2` vs `0.0` for `E2_01_sym`). **Action item:** re-audit `chunk8`–`chunk12` `k = 31` profile closures with `E2_01_sym` in Chunk 14.
- **`k = 15` (`3,276` `D_7`-canonical profiles):** **`2,333 / 3,276` (`71.2%`) `PROVED < τ`** (`2,323` by `E2_01_sym` 40-orbit LP + `6` `n_10 ≥ 1` + `4` 3-layer by exact C++ B&B, `393M` ISs in `17.9 s`); `943` `OPEN` (`≤ +0.091373` from Chunk 12).
- **`k = 16` (`4,116` `D_7`-canonical profiles):** **`2,222 / 4,116` (`54.0%`) `PROVED < τ`** by `E2_01_sym` LP (`1,894` `OPEN`, `max_ub = +0.700367`).
- **4-layer `t4_cond03` (`15D`, targeting `n_2 = (0,0,3)`):** All 4 audits passed (`dp1 = 1.78e-15`, `dp2 = 8.88e-16`, `sym vs nosym = 8.88e-16`, `pool_v5` `32,198` vecs `max_viol = 0.0`). Fired 3 real cuts and converged strictly satisfied (`vt4 = -3.4e-7`) at `dv = +0.089840`, `best_strict_rig = +0.097062` (`AlmostSolved`, `minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0`).

---

## 3. Program Beta — Detailed Verified Results

### 3.1 `beta_f1c_c72xk1/` — Exact `α(C_7^2 ⊠ H_1) = 21` & `k = 2` Survival of `D_dyn^(2)(K_1)`
- **`α(C_7^2 ⊠ H_1) = 21` EXACT (triple-verified):** Python `10`-IS pattern decomposition (`6.05 s`), C++ 4-fiber partition (`0.65 s`), and pure-graph `HiGHS` MILP (zero time limit, `1,199 s` across all 5 `D_9` classes `P0..P4`; Gamma independently verified all 5/5 by `10`-IS decomposition + pure-graph `HiGHS` `P0` Infeasible in `22.7 s`).
- **Exact `k = 2` survival theorem:** `α(C_7^2 ⊠ K_1) ≤ ⌊9·21/2⌋ = 94 < 95.580388 = 9/r_0^2`. Thus `u = (1/9)1_81` (margin `0.016535`) and all `81` `e_v` survive `D_dyn^(2)(K_1)` unconditionally, forcing **`h_{D_dyn^(2)(K_1)}(1_81) = φ_{D_dyn^(2)(K_1)}(K_1) = 9.0` EXACT**.
- **Bonus exact results:**
  - **`α(C_7^2 ⊠ C_9) = 44` exact** (`h_{TH(C̄_9)} = 10.169492`, `r_0^2 h = 0.957575 < 1`).
  - **`α(C_7^2 ⊠ C̄_7) ≤ 22` exact** (`0/20` `D_7` classes beat `F1c`, `max h_D = 10.517682 < 10.620043`).
  - **`C_7^2 ⊠ K_1`**: `90 ≤ α ≤ 94` (`11/11` `0`-edge verified; max `h_{TH(K̄_1)} = 10.200456`, `r_0^2 h = 0.960491 < 1`).
  - **`C_7^3 ⊠ H_1` (`3,087` verts):** broke `33×2 = 66` with **two verified `67`-ISs** (`67 ≤ α ≤ 73`, `free_sa_400k`: `h_{TH(C_9)} = 32.623034`, `r_0^3 h = 0.942616`; **`u_H` kill threshold is `72`!**).

### 3.2 `beta_asym_chain/` — Extended 9-Chain Poset, Candidate Refutations, & `C_7^4 ⊠ C̄_7`
- **Extended poset (`HiGHS`, `0` time limits):** Solved 17 strong products to exact `(α, χ̄)` (incl. **`α(H_8 ⊠ C̄_7) = 6 < 7 = α(C_7 ⊠ C̄_7)`**, `χ̄(C_7 ⊠ C̄_7) = 11`, `χ̄(H_8^2) = 14`, `χ̄(H̄_1^2) = 23`), plus disjoint-union witnesses (`P_6 ⊔ K_2 ≤ H̄_1`, `C_5 ⊔ K_2 ≤ H̄_1`, `C_5 ⊔ H_1 ≤ P_6 ⊔ C̄_7`, `C_7 ⊔ K_2 ≰ H̄_1`, etc.). All 30 extended inequalities leave the base-9 contracting envelope unchanged.
- **Candidate 1 (Körner / Rényi-`α` graph entropy):** Exact minimax collapse `max_P 2^{H_α^STAB} = χ̄_f`, `max_P 2^{H_α^TH} = ϑ` for all `α ∈ (0, ∞)`. Geometric Körner `E_{0.5}(C_7, U) = √10.5 = 3.240370 < Θ_LB(C_23)` violates `⊠`-submultiplicativity on `C_7^2` (`REFUTED`).
- **Candidate 2 (DSW Quantum `ϑ̃`, singular-value barrier, umbrella rank):** DSW `ϑ̃ = ϑ̃^+ = ϑ` across all 14 Gate v9 graphs; universal singular-value block-swamping barrier on `K_n ⊔ K_1` (only `p = 0` Haemers resists); rank-constrained Lovász umbrella separates `C_7` (`r = 3` hits `ϑ`) vs non-VT `H_8` (`r = 3` stays `< ϑ`, hits at `r = 4`).
- **`C_7^4 ⊠ C̄_7` law (`[a×5, b×2]`, `K := 2a + b`):** `|I| = 2K + a`, `h_D = K + (1/r_0 - 3)a = K + 0.258841 a` (`K ≥ 104` required to beat `112.785315`; best `CLARABEL`-certified witnesses unchanged at `|I|=231, h_D=108.988700` and `|I|=232, h_D=108.765223`, `15/15` verified `0` edges; exact `Z_7^2` MILPs re-confirmed `196`/`98`).

---

## 4. Non-Blocking Gamma Audit Notes
1. `alpha_d6_anew_4layer` `t4_cond03.final.solver_status` is `"NumericalError"` (`RIG_UB = +0.101505`); round 9 (`best_strict_rig`) is `"AlmostSolved"` (`RIG_UB = +0.097062`, `minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0`).
2. `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156` `E2_01` bug confirmed real; re-audit `chunk8`–`chunk12` `k = 31` profile runs with `E2_01_sym`.
3. Minor key-count convention difference (`3,267` ordered vs `3,257` reflection-canonicalized `dist_p` keys for `k = 15`); exact `D_7` profile totals `3,276` and `4,116` match identically.

---

## 5. Proposed Chunk 14 Wave
1. **`Beta-F1c-C73xH1-Killshot`**: Attack **`C_7^3 ⊠ H_1`** (`3,087` verts, `67 ≤ α ≤ 73` vs `u_H` threshold **`72`** — AND check `h_{TH(C_9)}(m) > 34.609`!) plus `C_7^3 ⊠ K_1` (`27,783` verts, structured lifts of `67+` ISs along `C_9`)!
2. **`Alpha-D6-Anew-Reaudit-E201-And-K15`**: Re-audit `chunk8`–`chunk12` `k = 31` profiles with the fixed **`E2_01_sym`** constraint, AND batch-run Ruiz-10 `P_3` (+ profile equalities) on the `943` remaining `OPEN` `k = 15` profiles to push `k = 15` toward **`19/35` `PROVED`**!
3. **`Alpha-Schrijver-Global-K-Scaling`**: Now that single-pair 2-step `C_7^5` is solved (permanent `O(1)` boundary deficit for `(0^{d-1}, 3)` and vanishing drop for `(a^d)`), pivot Alpha to **proportional-`k` multi-anchor Schrijver `ϑ'(C_7^d \ ⋃_{i=1}^{k(d)} N[u_i])`** (`k = ⌈c·d⌉` and/or packing-number density `k ≈ α(C_7^d)` / `ϑ(C_7^d)` vs `C_5^d`)!
4. **`Beta-Asym-Spectrum-New-Axiom`**: Synthesize the exact lesson of Chunks 1–13 (no Hilbert/SDP/Rényi/DSW/slice-rank/Haemers-`H_k` satisfies Gate 3 yet): test **multiplicative tensor-network / non-positive-matrix (`Z`-sign / algebraic-norm) and direct `F1c` dual-corner construction on `P_min ∪ {H_1, H̄_1, K_1, H_8}`** aiming to either build a sound `D(G)` generator OR pinpoint a contradiction at `k = 4` (`C_7^3 ⊠ H_1` / `C_7^3 ⊠ C_5`).
