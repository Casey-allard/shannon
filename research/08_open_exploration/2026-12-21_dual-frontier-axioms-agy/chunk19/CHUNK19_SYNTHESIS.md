# Chunk 19 Synthesis — Linear-Radius Hamming Delsarte Dichotomy & `H_8`–`C_7`–`C̄_7` Non-`TH` / Char-7 Audit (Verified)

- **Date:** 2026-12-23
- **Campaign:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`
- **Independent Audit:** `gamma_verifier/verify_chunk19.py` (`Gamma-Chunk19-Lightweight-SingleThread`) — **`OVERALL: PASS`** (`failed_sections: []`, `elapsed_s: 1.968`, `0` warnings under `-W error`, `0` stray files, `0` isolation violations, zero shared code, both `--verify-only` SHA-256 digests unchanged).
- **Host-Safety Mode:** Strictly sequential, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1`, `CUDA_VISIBLE_DEVICES=""`), zero multiprocessing, zero dense `N > 500` `float64` matrices (`< 35 MB` peak RAM).
- **Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954` (`d=700` LB vs. `ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7))`).

---

## 1. Verified Team Outcomes & SHA-256 Receipts

| Team Folder | Program | Verdict | Key Verified Findings | `results.json` SHA-256 |
|---|---|---|---|---|
| `alpha_linear_radius_dH/` | Alpha | `min_Pi = 3.583869`, `min_CW = 1.000000` (linear-radius Delsarte saturates) | `5.178 s`, `< 35 MB` RAM. **Part A (11 real codes, exact `uint8` histograms):** `C_7^{2..7}` mean relative distance `E[d_H]/d` tracks uniform `6/7 = 0.8571` (`0.9333 → 0.8530`, well above `s_1^{⊗d}`'s `0.6986`), with `a_1/a_1^{Lov} = 0.010..0.054` (`d≥4`), `a_2/a_2^{Lov} = 0.047..0.077` (`d≥5`), and `F(0.5) = 0.0193` at `d=7` (`< 2%` of pairs within `d/2`). **Part B (`D_q ≀ S_d` Delsarte LP, `C_7` `d=2..10`, `C_5` `d=2..8`):** `C_7` critical linear radius `δ_crit(d) ∈ [0.3333, 0.5000]` (`d=10: r_crit=4, δ=0.4000`) sits strictly below `C_5` (`d=8: r_crit=5, δ=0.6250`). Even powers at `r = d/2` hit exact `(7/ϑ^2)^{d/2}` (`d=2: 7`, `d=4: 49`, `d=6: 343`, `d=8: 2401`). However, `min Π(d, r) = 3.583869 >> 1` and minimax `min Φ_CW(d, r) / ϑ^d = 1.000000` (`d=4, r=3`). | `3e16e7d47bb8cd6f463ffe47f64b1a1f7262397d09f3a24e8a848cc7a9758a25` |
| `beta_non_th_base_axioms/` | Beta | `any_char7_breakthrough = False`, `any_candidate_passes_all_3_gates = False` | `2.948 s`, `< 35 MB` RAM. **Part A (`H_8`–`C_7`–`C̄_7` non-`TH` `STAB°`):** unique (mod `D_7`) co-homomorphism `f = [0,3,1,4,6,2,2,5]` (`H̄_8 → C̄_7`); exact product `α` = `{C_7^2: 10, C_7⊠C̄_7: 7, H_8⊠C̄_7: 6, H_8⊠H̄_8: 9, H_8^2: 10}`. On every symmetric ray `r = 1/φ` (`φ ∈ [3.258841, 3.317667]`), `C_7 ⊠ C̄_7` binds at `1.00000`, strictly dominating `H_8^2` (`0.90852..0.94162`), `H_8 ⊠ H̄_8` (`0.90425..0.92057`, with `H̄_8` locked at `3.0`), and `H_8 ⊠ C̄_7` (`0.85714`). **Part B (char-`p` circulant & `𝔽_7` oblique-idempotent audit):** over `𝔽_7`, `(x-1)^7 = x^7 - 1` produces unipotent-Jordan drops on `C_7` (`5` vs `6`), `C̄_7` sym (`3` vs `6`), `C_7^2` `(I+aA_1+bA_2)` (`25` vs `36`), and `C̄_7^{*2}` `I+aA` (`36` vs `48/49`), yet **all stay strictly above `ϑ(C_7)` / `ϑ(C̄_7)`** (`√25 = 5`, `√36 = 6`, `7/3 = 2.3333 = χ̄_f(C̄_7)`). Only the trivial identity matrix is an `𝔽_7` oblique idempotent (`C_7: 1/49`, `C̄_7: 1/2,401`). | `626d236600271d7de97fec7606644a0ebaad84f36bc11ad0e4f9af7a5047cf7c` |

---

## 2. Independent Gamma-Verifier Receipt (`gamma_verifier/gamma_chunk19_report.json`)

- **Overall:** **`PASS`** (`failed_sections: []`, `elapsed_s: 1.968`, zero shared code).
- **Hygiene:** `3` `.py` files compiled into a `TemporaryDirectory` (zero `__pycache__`), `2` strict RFC 8259 `.json` files, `0` AST violations, `0` stray files, `0` tracked isolation violations.
- **Alpha independent checks:** pure pairwise Hamming histograms on `C_5^4_quad_kf`, `C_7^2_opt_10`, `C_7^3_M33`, `C_7^4_M108` matched to **`0.0` exact**; Delsarte spot checks `d=2 r=1 (7.0)`, `d=3 r=1 (35.922800)`, `d=3 r=2 (7.0)`, `d=4 r=2 (49.0)` matched to `≤ 2.84e-14`.
- **Beta independent checks:** `H̄_8 → C̄_7` co-homomorphism verified; exhaustive `𝔽_7` circulant sweeps matched `minrk(C_7)=5`, `minrk(C̄_7)=3`, `idemp(C_7)=1`, `idemp(C̄_7)=1`; `G_27` `rank_{𝔽_2}(I+G_27)=7`.

---

## 3. Plan Adjustments Caught During Execution

- The initial `alpha_linear_radius_dH/script.py` draft included `d = 12` (`455 × 455`) with `18`-step minimax bisections and ran past `45 s`. Slicing `K_scaled` to active free columns, folding `a_0 = 1` into `b_ub`, and trimming to `C_7` `d = 2..10` (`C_5` `d = 2..8`, `minimax_dims = [4, 6, 8]`, `12` steps) brought runtime down to **`5.178 s`**.

---

## 4. Proposed Lightweight Single-Threaded Chunk 20 Next Wave

Both frontiers now have razor-sharp negative-and-structural clarity. Chunk 20 pushes the two sharpest remaining lightweight probes:
1. **`chunk20/alpha_near_max_dH_ball/`**: Chunk 19 showed `C_7^{2..7}` codes live sharply near `d_H / d ≈ 6/7 = 0.8571` (`F(0.5) < 2%` at `d = 7`). Test the **high-Hamming-distance upper tail** (`d_H = d`, exact `H = d` antipodal/all-differing graph `G_d^{(<d)}`) and the **exact Plotkin/Elias–Bassalygo / `C_7` `a_k`-weighted linear functional** separating `E[d_H]/d → 6/7` (`C_7` real codes) from `s_1^{⊗d}` (`0.6986`) under the exact `D_7 ≀ S_d` Delsarte + `G_d^{(≤r)}` duality!
2. **`chunk20/beta_f7_noncirculant_or2/`**: Chunk 19 spotted `p = 7` dropping `C_7` circulant minrank to `5` (`C_7^2: 25`), `C̄_7` sym circulant to **`3`**, and `C̄_7^{*2}` `I+aA` to **`36`** (vs `48/49` for `p=3,5`)! Test **non-circulant** / `𝔽_7` **block-Jordan** and **general `ℤ_7`-twisted `𝔽_7` OR-product `C̄_7^{*2}`** (`49 × 49`, checking `I + a A_1 + b A_2 + c A_3` across all `7^3 = 343` combos in `𝔽_7` and checking whether `𝔽_7` `C̄_7^{*2}` admits ANY `μ^{(7)}(C̄_7)` shift vs `p = 2, 3, 5`!) plus `G_27` `p = 11` (`rank = 26` anomaly spotted in Chunk 19!).
3. **`chunk20/gamma_verifier/verify_chunk20.py`**: Independent single-threaded zero-shared-code verifier.
