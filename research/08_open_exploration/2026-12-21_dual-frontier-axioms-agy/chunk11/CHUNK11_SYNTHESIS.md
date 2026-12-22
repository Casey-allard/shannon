# Chunk 11 Synthesis — Dual-Frontier First-Principles $\Theta(C_7)$ Program

- **Date:** 2026-12-22
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/`
- **Independent Audit:** **`OVERALL: PASS`** ([`gamma_chunk11_report.json`](gamma_verifier/gamma_chunk11_report.json), `53.474 s`, zero shared code, `failed_sections: []`, `22/22` `py_compile`, `47/47` strict RFC 8259 JSON, `max_diff = 0.0` on all 4 isolated reruns, `0` hygiene or isolation violations)
- **Certified Ground-Truth Corridor (unchanged):** `3.258840066218353 ≤ Theta(C_7) ≤ 3.3176672073940954` (`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`, `ϑ(C_7)^4 = 121.15219320529195`, `ϑ(C_7)^4 - 2 = 119.15219320529195`)

---

## 1. Executive Summary

| Team | Frontier | Verdict | Headline Result |
|---|---|---|---|
| `Alpha-2Step-Schrijver-D4` | Program Alpha (Species 1) | **`PROVED_NUMERICAL`** | **2-step Schrijver `ϑ'(C_7^4 \ (N[0] ∪ N[u]))` stays strictly below `ϑ^4 - 2` on ALL `6/6` tested canonical orbits** (up to `-0.4986602` on `(0,0,0,3)`, `-0.0113114` on `(3,3,3,3)`, `-0.0069736` on `(2,2,2,2)`, vs exact `0` on `C_5^4`). All `11/11` symmetric 3-step `C_7^3` triples show `sch_gap ∈ [0.240, 0.412]` (vs `0` on `C_5^3`). |
| `Alpha-D6-Anew-2Color-Slab` | Program Alpha (Species 1) | **`OPEN` (`18/35` `PROVED`)** | Built & audited exact 2-color 2-layer slabs `tc_a0..a3` + 45D 3-layer `t3_a0` (`max_viol = 0.0` on all 6 real witnesses & `32,198` `pool_v5` vectors). Tightened `k=15` to `dv=+0.089708` / `RIG=+0.094164..+0.095900` (vs `τ=+0.022992`), `k=16` to `dv=+0.312386`, and `k=31` `open_rank1/2/5`. |
| `Beta-Beyond-Matrix-Corners` | Program Beta (Species 2) | **`PROVED` separations & refutations** | Proved `minrk_F(H_k) = 3`, `H_f^F(C̄_{2m+1}) = (2m+1)/m`, `α(C_7 ⊠ K_1) = 27`, and an explicit **induced `C̄_7` in `K_1`** defeating ALL `324` `D_9 × D_9` `C̄_7`-pullback cuts on `F1c` for every `r_0 ∈ (0.301417, 0.306858]`. Refuted Tao slice rank `SR_3^{F_2}(C_7) = 4` and Strassen 3-tensor `SL_n^3` scaling capacity (`≥ 4.0`). |
| `Beta-F1c-K5-Or-Unconstrained-C5` | Program Beta (Species 2) | **`OPEN_NO_WITNESS_FOUND` (`Z_7^2` `PROVED` closed)** | No `F1c` kill witness on unconstrained `C_7^3 ⊠ C_5` (best `|I|=73`, `h_D=33.348632 < 34.609029`; proved exact structural theorem for `[a,a,33-a,a,33-a]`). Proved `100%` of ALL `138,768` `Z_7^2`-invariant ISs of `C_7^4 ⊠ C̄_7` satisfy `|I| ≤ 196`, `h_D ≤ 98.0 < 112.785315`; full-graph best `|I|=231`, `h_D=108.000005`. |

---

## 2. Program Alpha — Detailed Verified Results

### 2.1 `alpha_2step_schrijver_d4/` — 2-Step `C_7^4` & 3-Step `C_7^3` Schrijver Bounds
Unlike 1-step `ϑ'(C_7^4 \ N[0]) = ϑ(C_7)^4 - 1` (Chunk 10), 2-step Schrijver **does NOT collapse** at `d = 4` on any tested orbit:

| Anchor `u` in `C_7^4` | Symmetry (`|V|`, orbs) | `ϑ` `[LB, UB]` | `ϑ'` `[LB, UB]` | `RIG sch_gap` | `ϑ'_UB - (ϑ^4 - 2)` |
|---|---|---|---|---|---|
| `(0,0,0,3)` | `B_3×Z_2` (`2,239`, `31,347`) | `[118.7959730, 118.8592395]` | `[118.5769750, 118.6535330]` | `≥ +0.1424400` | `≤ -0.4986602` |
| `(0,0,0,2)` | `B_3×Z_2` (`2,266`, `32,124`) | `[119.0826352, 119.1513096]` | `[118.9261616, 118.9851454]` | `≥ +0.0974897` | `≤ -0.1670478` |
| `(0,0,2,2)` | `B_2×S_2×Z_2` (`2,248`, `88,548`) | `[119.0829234, 119.1902441]` | `[110.8719038, 119.0375433]` | `≥ +0.0453801` | `≤ -0.1146499` |
| `(0,0,3,3)` | `B_2×S_2×Z_2` (`2,239`, `87,835`) | `[119.1181910, 119.2541354]` | `[115.3904723, 119.1003736]` | `≥ +0.0178174` | `≤ -0.0518196` |
| `(3,3,3,3)` | `S_4×Z_2` (`2,239`, `58,107`) | `[119.1492537, 119.2354954]` | `[119.1144371, 119.1408818]` | `≥ +0.0083719` | `≤ -0.0113114` |
| `(2,2,2,2)` | `S_4×Z_2` (`2,240`, `58,193`) | `[119.1494097, 119.2361344]` | `[119.1200401, 119.1452196]` | `≥ +0.0041901` | `≤ -0.0069736` |

- **`C_5^4` 2-step calibration control:** `(0,0,0,2) → 22.76393205 = 25 - √5` (`sch_gap = 0`); `(0,0,2,2)/(0,2,2,2)/(2,2,2,2) → 23.000000` (`sch_gap = 0`, independently certified on `(2,2,2,2)` via exact closed-form Lovász umbrella dual `M = 23I - 23PP^T` to `1.4e-14` and saved DRS primal `LB = 22.9999725`).
- **`C_7^3` 3-step (`11/11` canonical symmetric triples):** ALL satisfy `sch_gap ∈ [0.240, 0.412]` and sit `-0.956` to `-1.637` below `ϑ^3 - 3 = 33.517283`. Peak `{0,(2,2,2),(5,5,5)}` (and isomorphic `{0,(2,2,2),(4,4,4)}`): `ϑ = 32.721398`, `ϑ' = 32.320508`, `sch_gap = 0.400890` (Gamma independent `S_3×Z_2` `CLARABEL` matched to `≤ 3.5e-6`).
- **`C_5^3` contrast:** 2-step shows a positive gap (`{0,(2,2,2)}: 0.114529`) before collapsing to `0` at both `C_5^4` 2-step (`23.0`) and all valid symmetric `C_5^3` 3-step anchors (`7.0`).
- **Key question opened for Chunk 12:** On `u = (3,3,3,3)` and `(2,2,2,2)`, the 2-step drop shrinks from `0.276` (`d=3`) to `0.007–0.011` (`d=4`), while `u = (0,0,0,3)` stays huge (`≥ 0.499`). Determine the asymptotic decay rate vs `d` for both **fixed-support** `u = (0^{d-r}, a^r)` and **full-support** `u = (a^d)` anchors, and test **3-step `C_7^4`** (`k=3` vs `k=2`).

### 2.2 `alpha_d6_anew_2color/` — 2-Color 2-Layer & 3-Layer Slab Cuts on `a_new`
- Built exact 2-color 2-layer slab polytopes `tc_a0..tc_a3` (`35D, 38D, 41D, 24D`, `75,904` / `353,779` canonical layers, 8-thread C99 exact B&B MWIS oracle) and 45D forward 3-layer slab `t3_a0`.
- **Mandatory Audit Gate (`PASS`):** `nosym max_diff = 0.0`, `32,198` `pool_v5` vectors `max_viol = 0.0`, all 6 real `C_7^3` witnesses `max_viol ≤ 0.0` (`map_err ≤ 1.67e-15`; Gamma independently checked `3,912` axiom instances with `0` failures).
- All `38` residual blocks in `results.json` carry all 10 required finite fields (`minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0` on all `best_strict_rig` and `final` entries).
- **Tightened Bounds (target `τ = +0.022992203`):**
  - `k=15 [pure]`: `dv +0.099681 → +0.089935`, `RIG +0.103783 → +0.095900` (`+0.089708 / +0.095732` with `t3_a0`; best `RIG_UB = +0.094164` in `test_t3_c0_k15.py`); `[w3w5]`: `dv +0.098273`, `RIG +0.103289`.
  - `k=16 [pure]`: `dv +0.323339 → +0.312386`, `RIG +0.328634 → +0.317227` (`[w3w5]`: `+0.320798 / +0.324597`).
  - `k=17..20 [pure]`: `k=17` `RIG +0.530607`, `k=18` `+0.726233`, `k=20` `+1.116449`.
  - `k=31` 5 lowest `OPEN` profiles: `open_rank1` `+1.7813 → +1.7726`, `open_rank2` `+1.8228 → +1.8091`, `open_rank5` `+2.1210 → +2.1131` (`0/5` pruned `< τ`).
- **Remaining gap diagnosis:** `k=15` macro layer sizes `[3.775, 1.966, 2.357, 1.290]` nearly match the best `pool_v5` `k=15` set (`a_pure = -0.209944`, `[3.933, 1.956, 2.356, 1.222]`). The residual gap sits in shifting mass into `n_1 = 14.20` (`(0,0,2)`, `+0.332`) and out of `n_2 = 9.94` (`(0,0,3)`, `-0.192`) — directly targeting **exact `M = {(0,0)}` bilinear `(L, R)` pricing for centered 3-layer slab `t3_c0_dx2`** (linking `e_{-1,1}[0..2]` for `(0,0,2), (0,1,2), (1,1,2)`).

---

## 3. Program Beta — Detailed Verified Results

### 3.1 `beta_beyond_matrix/` — Haemers Rank, `C_7 ⊠ K_1` Pullback Defeat, & Non-Matrix Screen
- **Part A — Haemers Rank vs Lovász Spectrum (`PROVED`):**
  - `minrk_F(H_k) = 3` for all `k ≥ 1` and all fields `F`; `H_f^F(C̄_{2m+1}) = (2m+1)/m = chibar_f` (Grassmann subspace intersection), so `9/4 ≤ H_f^F(H_k) ≤ (7k+2)/(3k+1) → 7/3 > ϑ(H_k) → 2.109916`.
  - `minrk_F(H̄_k) ≥ 3k+2` (`H̄_1 = 5`, `H̄_2 = 8` via `I+A_8` over `GF(2,3,5,7)`, `H̄_3 ∈ [11,12]`, `H̄_4 ∈ [14,15]`, `H̄_5 ∈ [17,19]`).
  - `minrk_{F_2}(C_5^2) ≥ 6 > 5` (exhaustive `11,525`-node backtrack).
  - Rank divergence: `rank_R(M_lov(H_k)) = k+2`, `rank_R(M_lov(H̄_k)) = 6k+1`, `rank_R(M_lov(K_k)) = O(k^2)` vs `minrk_F(H_k) = 3 = O(1)` and `minrk_F(K_k) ≤ 3⌈(7k+2)/2⌉ = O(k)`.
- **Part B — `F1c` vs `H_k, H̄_k, K_1` (`PROVED`):**
  - **`α(C_7 ⊠ K_1) = 27` exact** (and `α(C_7 ⊠ K_k) = 3(7k+2)` for `k=1..5`); explicit `27`-IS verified `0` edges on `567` verts.
  - **`max_{I ∈ IS(C_7 ⊠ H_k)} h_{TH(H̄_k)}(m(I)) = 3.0`** exact for `k=1..5`.
  - **Exact pullback-defeating proof:** `K_1 = C̄_9 ⊠ C_9` contains an exact induced `C̄_7` (`emb = [0,9,18,27,36,46,80]`, `21/21` pairs verified). Extending to `I_8 = I_7(emb) ∪ {(0,(0,2))}` with `y_t = (1-t)y_emb + t e_{(0,2)} ∈ TH(K̄_1)` clears ALL `324` `D_9 × D_9` `C̄_7`-pullback cuts and `1^T y_t ≤ 9`, **yet violates `r_0 m(I_8)^T y_t = 1 + r_0 t > 1` for every `r_0 ∈ (0.301417, 0.306858]`** (`1.00544097` at `0.306858`). Thus `F1c` **cannot** be defined by pairwise pullbacks alone — it requires full dynamic product-level shrinking (under which `K_1` remains consistent so far).
- **Part C — Two Genuinely Non-Matrix Functionals:**
  - Tao 3-tensor slice rank `SR_3^{F_2}`: `C_5=3`, `C̄_7=3`, `C̄_9=H_1=3`, **`C_7=4`** — **`REFUTED`** (fails Gate 1 & universal `⊗`-submultiplicativity).
  - Strassen 3-tensor `SL_n^3` scaling capacity `F_{(1/3,1/3,1/3)}(T_G)`: uniform clique-3 tensors semistable at `n`; binary cubic `F_{1/3}(K_2) = 2^{h(1/3)} = 1.889882`; diagonal slice locks flattening ranks `≥ minrk_F(G) = 4` — **`NO WITNESS < 4.0 ON C_7`**.

### 3.2 `beta_f1c_k5_unc5/` — Unconstrained `C_7^3 ⊠ C_5` & First `k=5` Probe (`C_7^4 ⊠ C̄_7`)
- **Goal A — Unconstrained `C_7^3 ⊠ C_5` (`1,715` verts): `OPEN_NO_WITNESS_FOUND`**
  - Target `m = [9,9,24,9,24]`: `h_D = 34.70450851` (`lhs_at_r0 = 1.00275880`, `max_r0 = 0.30657592`).
  - Proved exact unconstrained structural theorem for any `[a,a,33-a,a,33-a]` IS (`F_0 ⊆ R(F_1)`, `F_4 ⊆ R(F_3)`, 9 non-`(2,4)` pairwise intersections empty, `|F_2 ∩ F_4| ≤ 33 - 2a`, exact Kőnig perfect matchings `F_1 ↔ F_3` and `F_0 ↔ F_3`).
  - Unconstrained C++ plateau + `y*`-guided LS (`15/15` verified `0` edges): best `|I| = 73` (`h_D = 33.003742`), best `h_D = 33.348632` (`[2,2,31,2,31]`, `lhs = 0.963582`). Honest flag: C++ `check_complete_c5` draft over-constrained `F_0 ⊆ R(F_1 ∪ F_3)` (caught by `m=[3,3,30,3,30]` PC), so unconstrained `[9,9,24,9,24]` stays open.
- **Goal B — First `k=5` Probe on `C_7^4 ⊠ C̄_7` (`16,807` verts): `Z_7^2` `100%` `PROVED` CLOSED**
  - Thresholds (`r_0^{-4} = 112.785315`): balanced crosses at `|I| = 242` (`h_D = 112.799786`); skewed `[20,20,20,20,20,68,68]` crosses at just **`|I| = 236`** (`h_D = 113.176815`, only `+5` above `231 = 33 × 7`!).
  - **`PROVED`:** ALL `138,768` `Z_7^2`-translation-invariant ISs of `C_7^4 ⊠ C̄_7` satisfy **`|I| ≤ 196`** and **`h_D ≤ 98.000004 < 112.785315`** (Case 1: all `105` valid `{0,49,98}^7` profiles; Case 2: all `2,744` canonical RREF quotients, exact `max α = 4`, `|I|=196`, `h_D=91.247541`, cross-checked `5/5` with `HiGHS` MILP & `20/20` lifted witnesses `0`-edge verified by Gamma).
  - Full-graph / `Z_7` / `Z_2` / `y*`-guided LS (`21/21` verified `0` edges): max `|I| = 231` (`[33]*7`, `h_D = 107.541745`), max `h_D = 108.000005` (`|I|=216`, `[34,36,39,34,35,18,20]`). **No `F1c` kill witness found.**

---

## 4. Non-Blocking Gamma Audit Notes
1. `alpha_2step_schrijver_d4`: 3 DRS `theta_LB` summary JSONs store scalar summaries rather than full raw `Z_tilde` arrays (all 6 `d4_*_drs*.json` and `d4_*_deep.json` save full raw primal/dual witnesses, independently verified).
2. `alpha_2step_schrijver_d4`: 4 `C_5^4` `CLARABEL` rows hit `NumericalError` on their last cut-addition round (retaining the prior `Solved` round); exact `ϑ = 23.0` on `(2,2,2,2)` was independently certified by Gamma via closed-form Lovász umbrella dual (`1e-14`).

---

## 5. Proposed Chunk 12 Wave
1. **`Alpha-Schrijver-Scaling-Law`** — Measure 2-step `C_7^d` scaling at `d = 5` (fixed-support `(0^{d-1}, 3)` vs full-support `(2^d)/(3^d)`) and 3-step `C_7^4` (`k=3` vs `k=2`) to distinguish genuine non-decaying gap from `(3/7)^d`/polynomial decay.
2. **`Alpha-D6-Anew-T3C0-Bilinear`** — Implement exact `M={(0,0)}` bilinear `(L, R)` pricing for centered 3-layer slab `t3_c0_dx2` (linking `e_{-1,1}[0..2]` for `(0,0,2),(0,1,2),(1,1,2)`) to push `k=15` toward `τ = +0.022992` (`19/35`).
3. **`Beta-F1c-Dynamic-Shrinking-And-Unc5`** — Fix the `F_0 ⊆ R(F_1 ∪ F_3)` over-constraint in `unconstrained_c5_33is.cpp` to unconditionally prove or refute `[9,9,24,9,24]`; push skewed `C_7^4 ⊠ C̄_7` (`[20,20,20,20,20,68,68]`, threshold `236`) and test whether dynamic product-level shrinking of `F1c` closes `C_7 ⊠ K_1` (`I_8`) without collapsing `r_0 → 1/ϑ(C_7)`.
4. **`Beta-NonMatrix-Asymmetric-Functional`** — Pivot away from `SR_3^{F_2}` and `SL_n^3` diagonal-slice rank; test genuinely asymmetric `E`-vs-`Ē` asymptotic-spectrum candidates (e.g., weighted quantum/non-signaling hypergraph or fractional Haemers / submodular-free co-homomorphism corners) directly against `K_1`, `H_1`, `C_7`, `C̄_7`, `C_5^2`.
