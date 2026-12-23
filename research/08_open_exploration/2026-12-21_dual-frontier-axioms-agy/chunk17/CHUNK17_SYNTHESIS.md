# Chunk 17 Synthesis — Non-Subgroup Entropy All-Cuts & Bitwise/`ℤ/256ℤ` Modular-Tensor Functors (Verified)

- **Date:** 2026-12-23
- **Campaign:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`
- **Independent Audit:** `gamma_verifier/verify_chunk17.py` (`Gamma-Chunk17-Lightweight-SingleThread`) — **`OVERALL: PASS`** (`failed_sections: []`, `elapsed_s: 2.014`, `0` warnings under `-W error`, `0` stray files, `0` isolation violations, zero shared code, both `--verify-only` SHA-256 digests unchanged).
- **Host-Safety Mode:** Strictly sequential, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1`, `CUDA_VISIBLE_DEVICES=""`), zero multiprocessing, zero dense `N > 500` `float64` matrices (`< 50 MB` peak RAM).
- **Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954` (`d=700` LB vs. `ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7))`).

---

## 1. Verified Team Outcomes & SHA-256 Receipts

| Team Folder | Program | Verdict | Key Verified Findings | `results.json` SHA-256 |
|---|---|---|---|---|
| `alpha_entropy_allcuts/` | Alpha | `SUBMODULAR_YES_NOT_MONOTONE_HU_LP_SATURATES_FOR_D_GE_4` | `4.086 s`, `< 25 MB` RAM. All `12/12` codes verified zero-conflict & submodular (`H_X` and `H_U`). Exact `C_5` fiber theorem: `max \|Δ_X[d]\| = 0.000e+00` across all 5 linear/keyed-flat codes. On `C_7^{2..7}`, `Δ_X[d]` stays strictly positive (`0.600000, 0.242424, 0.125000, 0.022888, 0.120751, 0.109449`), reaching **`41.214×`** `(3/7)^7` at `d=7`. Non-subgroup `g_X(S) = I(X_S; X_{S^c})` repairs submodularity but is **not code-size monotone** (`C_5^4` line-cut `g_X`: lin `4.643856`, quad_kf `6.165784`, cubic_kf `6.965784`, asym_kf `5.221399`; `C_7^2` `subgroup_7` `2.807355` > `opt_10` `2.121928`). Empirically refuted unproved `Λ` concavity (`d=5,6,7`) and `Δ_U[k] ≤ Δ_X[k] + 1`. Provably-sound joint `(h, u)` polymatroid LP hits `3.162278` (`d=2`) and `3.207534` (`d=3`) from plugged-in `α(C_7^{2,3}) = {10, 33}`, then **saturates at `ϑ(C_7) = 3.317667` for all `d ≥ 4`** (`d=4,5,6,7,8,10,12`; `C_5` control hits `2.154435` at `d=3` and saturates at `√5` for `d=2,4,5,6`). | `ef8df1598c2a491bae4445f36e27b5856f2b23769d71df76a76183443bcfa505` |
| `beta_mod256_tensor_functor/` | Beta | `any_candidate_passes_all_3_gates = False` | `~0.5 s`, `< 50 MB` RAM, max `n = 49`. Exact bitwise 2-bitplane strong product verified on `C_5^2, C_7^2, C_7 ⊠ C̄_7`. **Part A:** exact 2-adic / `ℤ/256ℤ` Haemers collapse (`k ≥ minrk_{𝔽_2}(G)`, exhaustive `C_5=3, C_7=4`, `rank_{𝔽_2}(I+G_{27})=7`, `240/240` odd det checks). **Part B:** `K̄_3` `q=1` counterexample (`‖J_3 + 2G‖_op = 2.0 < 3`, Gate 1 fail); `q=8` (`mod 256`) Frobenius barrier locks `G = 0` for all 12 graphs (`n ≤ 49`), collapsing to `ϑ(G)`; `Theorem 1.1` `(α, β)` budget on `B_*(C_7)` achieves `1 - α - β = 0.732336` (feasible, though `B_*` is not a shared-index product `Y` and has zero strict gap). **Part C:** (F1) bitwise popcount Gram `K_G = (I+A)^2` is exact `⊗` (`S_1/c_min` fails Gate 1 on `P_3 = 1.914214 < α = 2` and `P_6 = 4.048917 > 3`, and gives `3.402584 > ϑ(C_7)`; `tr/λ_max = 2.333 < 3`; XOR-popcount `D_G` fails exact `⊗` on all 3 products); (F2) `uint8` ternary 3-tensor `c = 1..255` sweep hits full rank `n` on `C_5, C_7, C̄_7` over both `𝔽_2` and `𝔽_3`; (F3) zero `ℤ/256ℤ` parity checks on all 6 codes and zero `𝔽_7` parity checks on `C_7^2_opt_10`. | `5e5085dac88ea9c1b8f3d85ddfd893ddb83ac1556fda985d9812d8aa860a9073` |

---

## 2. Independent Gamma-Verifier Receipt (`gamma_verifier/gamma_chunk17_report.json`)

- **Overall:** **`PASS`** (`failed_sections: []`, `elapsed_s: 2.014`, zero shared code).
- **Hygiene:** `3` `.py` files compiled into a `TemporaryDirectory` (zero `__pycache__` residue), `2` strict RFC 8259 `.json` files, `0` AST violations (`allow_nan=True`, `time_limit`, `multiprocessing`), `0` stray files, `0` tracked isolation violations.
- **Alpha independent Counter recomputation:** `C_5^2_lin`, `C_5^4_lin`, `C_5^4_quad_kf`, `C_7^2_opt_10` matched to `0.0` exact; `C_7^3_M33` and `C_7^5_M367` matched to `≤ 3.55e-15`; `lp_saturates_d_ge_4: true`.
- **Beta independent checks:** `kbar3_q1_opnorm = 2.0`, `det_mod2_all_odd = true`, `c7_sq_edges = 196`, `K_c7sq_eq_kron = true`, `p3_S1_over_cmin = 1.914213562373095`, `g27_rank_f2 = 7`, `f1_s1_marked_gate1_fail = true`.

---

## 3. Issues Caught & Fixed During Chunk 17 Execution

1. `alpha_entropy_allcuts/script.py`: fixed `None` formatting in `write_report()` for infeasible `C_5` `d=3` LP row and clarified verdict flag (`joint_hu_lp_beats_vartheta_C7_d_ge_4: false`, `summary: SUBMODULAR_YES_NOT_MONOTONE_HU_LP_SATURATES_FOR_D_GE_4`).
2. `beta_mod256_tensor_functor/script.py`: fixed Lovász dual SDP constraint sign (`M_ii = 1, M_nonedge = 1`, no redundant `M >> 0`) and corrected `PartC_F1_Popcount_Gram_S1_over_cmin` from `Gate 1: True` to `Gate 1: False` after catching `G_27 = 6.818182 < 9` and proving explicit `P_3 = 1.914214 < 2` and `P_6 = 4.048917 > 3` failures.
3. `gamma_verifier/verify_chunk17.py`: compiled into a `TemporaryDirectory` (avoiding `__pycache__` pollution) and properly indented the AST audit across all `.py` files.

---

## 4. Proposed Lightweight Single-Threaded Chunk 18 Next Wave

All commands pinned single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1`, `CUDA_VISIBLE_DEVICES=""`, `< 50 MB` RAM, zero dense `N > 500` `float64` matrices, sequential execution):
1. **`chunk18/alpha_fiber_zero_obstruction/`**: Test the sharp dichotomy revealed by Chunk 17 — optimal `C_5^d` codes have `Δ_X[d] == 0` identically while real `C_7^{2..7}` codes have `Δ_X[d] > 0` climbing to `41.214× (3/7)^7`. Test exact/MILP bounds on `α(G_d^{(1)})` (where `G_d^{(1)} = C_7^d ∪ E_{H=1}` kills all `H=1` fibers, forcing `Δ_X[d] = 0`) and characterize whether a `Δ_X[d]`-small vs `Δ_X[d]`-large dichotomy holds on `C_7^d` (`d = 2..5`).
2. **`chunk18/beta_nonlinear_poly_corner/`**: Probe the tightest known Vrana corner seam (`H_8 = 3.301694` vs `C_7 = 3.317667`, `0.015973` window above `Θ_LB = 3.258841`) against all Gate v8/v9 graphs (`K_2, H_1, C̄_7, C_5, P_6, H_8, C_7, H̄_1, C_9, C̄_9, C_{13}, Pet, Pet̄, G_{27}`).
3. **`chunk18/gamma_verifier/verify_chunk18.py`**: Independent single-threaded zero-shared-code verifier.
