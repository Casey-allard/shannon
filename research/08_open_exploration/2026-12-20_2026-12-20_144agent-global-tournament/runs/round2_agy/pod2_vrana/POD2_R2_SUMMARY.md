# Pod 2 (`pod2_vrana`) — Round-2 AGY Lead Audit & Synthesis

**Lead:** `r2_p2_lead` | **Round:** `round2_agy` | **Date:** 2026-12-20 | **Gate:** `2026-12-20-v8` (Python 3.15.0)  
**Workers audited:** `15/15` (`r2_p2_w01`–`r2_p2_w15`) | **Candidates:** `0` | **Valid Gate v8 survivors:** `0` | **Corridor move:** **NONE**  
**Certified corridor (unchanged):** `3.258840066218353 ≤ Θ(C_7) ≤ 3.3176672073940954`  
**Lead verification script & output:** [script.py](r2_p2_lead/script.py) (`1.61 s`, zero warnings under `-W error`), [output.json](r2_p2_lead/output.json), [w13_blindspot_gate_rerun.json](r2_p2_lead/w13_blindspot_gate_rerun.json).

---

## 1. Executive Verdict

- **15/15 complete, 0 candidates, 0 valid Gate v8 survivors:** Every worker `r2_p2_w01`–`r2_p2_w15` delivered valid `README.md`, `script.py`, `output.json`, and `submission.json`, valid `closest_buckets` in `1..37`, and `0` `__pycache__` directories. Status counts: `3` `proved (written proof)` (`w02, w05, w06`), `6` `computer-assisted (exact arithmetic)` (`w04, w07, w09, w12, w14, w15`), `3` `numerical` (`w01, w10, w11`), `3` `killed` (`w03, w08, w13`). *(Note: `w15` scanned while `w13` and `w14` were still running; this report reflects the final `15/15` completed state.)*
- **Single manifest (diagnostic trap, NOT a candidate):** `r2_p2_w13/blindspot_manifest.json` (`R2-P2-W13-H3-BLINDSPOT-KILLED`) passes live Gate v8 (`55/55` checks, `passed: true`, exit `0`; `w13` prose wrote `"59/59"`), proving a concrete Gate v8 blind spot for `STAB^o`-clipped local-topology leaky SDPs (`H3(0.005, 0.70)`) that are killed outside Gate v8 by `C_7^3`, `C_13^2`, `C_25`, unclipped `P_6`, and Axiom 3 pullback `C_7 <= C_9`.
- **Major Round-2 Pod 2 results (all verified independently by `r2_p2_lead`):**
  1. **`Paley(17)` supersedes Bucket 37's `Petbar` runner-up (`w04`, `w10`, `w15`, verified by `r2_p2_lead`):** The vertex-critical 8-vertex induced subgraph `H_8 = comp(Paley(17))[S_8]` (`S_8 = {0,1,3,4,5,8,13,16}`, `12` edges, `H_8 <= C_7`, embedded via `Aut(Paley(17))` `x -> 8x+15, 9x+13 mod 17` into `w10`'s 10-vertex `H_10`, `24` edges) achieves unweighted `vartheta(H_8) = 3.301694342465` (`dual = 3.301694342438`, `gap = 2.79e-11`, explicit `min_dual_eig = -6.45e-11`, `SCS diff = 4.81e-11`), beating Lean `Theta_LB(C_7) = 3.258840066218353` by **`+0.0428542762`** and `Petbar` (`1+sqrt(5) = 3.236067977500`) by **`+0.0656263649`** (`72.85%` of the open corridor whenever `TH(comp(Paley(17))) ⊆ C(Paley(17))`, without induced `C_7` or `Cbar_7`). **Does not move the global `Θ(C_7)` corridor.**
  2. **Universal Positive-Map Factorization Theorem (`w06`, proof audited airtight):** Extending Bucket 29, for ANY finite family `P` of positive linear maps `Φ_j: M_k -> M_k` (even non-unital, non-CP, indecomposable such as Choi's map) and ANY Hermitian `D > 0`, `W >= 0` (`W != 0`), the two-block conic corner over `PSD + Σ (id ⊗ Φ_j*)(PSD)` factorizes identically as `c_P(D, W) * vartheta(G)` for every graph `G`.
  3. **Exact `14`-Diagonal Polar Collapse & `Petbar` `1+sqrt(5)` Proof (`w09`, `w02`):** All `11,907` non-diagonal maximal independent sets of `C_7 ⊠ Cbar_7` are redundant on `STAB(C_7)^o × QSTAB(C_7)` (`w09`), leaving only the `14` diagonals; `Petbar`'s `1+sqrt(5)` pinch follows from `STAB(Petbar)^o` + uniform `C_5 <= sqrt(5)` alone and is realized by an exact rank-3 umbrella pullback of `Δ` along `h = [5,7,9,4,9,6,8]` (`w02`, verified `pet_edge_orth_err = 1.67e-16`).
  4. **Unconditional No-Go Theorems (`w05`, `w08`, `w12`, `w03`, `w11`, `w14`):** All non-DD bilinear corners (`w05`), 2D `(vartheta, vartheta_bar)` subadditive entropy tilts & convex 4D `(vartheta, vartheta_bar, chi_bar_f, chi_f)` functionals via `vartheta(C_7)^2 - 10.5 >= 0.506915699 > 0` (`w08`), `12` disjoint-union `C3/P3`-violating families incl. `POD1C` (`w12`), matrix-level `B_5^*` relaxations (`w03`), `C_9 ⊠ Cbar_9` / `Pet ⊠ Petbar` non-diagonal pinches (`w11`), and `0/15` non-Haemers Pod 2 families detecting Haemers' `G_27` gap `7 < 9` (`w14`) are closed cleanly.
- **New Exclusions 1–3 & retired `p2_w11`:** All 15 workers honor Buckets `1..37`, New Exclusions 1–3, and `p2_w11` (`T_7(1.75)`) retirement; `POD1C` (`Cbar_7 ⊔ K_1`) is independently re-verified via 100-step `Fraction` `Q(rho)` bisection (`c_LB * vartheta(C_7) = 1.018051558217 > 1`).

---

## 2. Full 15-Worker Audit Matrix & CLARABEL Dual-Eig Compliance

Gate v8 receipt thresholds: `solver == "CLARABEL"`, `status == "optimal"`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`. All `15/15` workers import `cvxpy`; `415` embedded receipt dicts were audited across all worker JSON outputs (`48` dicts exceed strict explicit thresholds — **all** non-candidates, reflecting default `1e-8` stopping drift, raw `cvxpy` dual-variable quirks, or intentional negative-control/calibration tests).

| Worker | Status | Cand / Gate | Closest Buckets | Embedded Dicts | Threshold Viols | Worst `min_dual_eig` | Worst `max_eq_res` | Worst `duality_gap` | Lead Audit Note |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| `r2_p2_w01` | `numerical` | `F / F` | `[3,10,16,37]` | 38 | 0 | `-2.20e-10` | `1.06e-12` | `1.83e-10` | **2 complement-flip typos** in printed `Paley(17)` witnesses (see §4). |
| `r2_p2_w02` | `proved (written proof)` | `F / F` | `[3,13,36,37]` | 21 | **13** | **`-8.72e-09`** | `2.28e-13` | `1.86e-08` | `submission.json` cites `min_solver_dual_eig = +7.45e-11`; `output.json` honestly flags explicit `Z` drift (`passes_gate_v8_receipt_thresholds: false`). Re-verified `Pet m*` at `tol=1e-10`: `-6.25e-11`. |
| `r2_p2_w03` | `killed` | `F / F` | `[3,10,29,37]` | 0 | 0 | n/a | n/a | n/a | Custom JSON schema; README reports `CLARABEL optimal`, gaps `<= 1.6e-8`. |
| `r2_p2_w04` | `computer-assisted (exact arithmetic)` | `F / F` | `[3,37]` | 8 | 0 | `+6.69e-14`* | `1.74e-13` | `9.45e-12` | *Caveat: reports `cons[0].dual_value` (`min_solver_dual_eig`). Lead re-verified explicit `Z` on `H_8`: `-6.45e-11` (`PASS`). |
| `r2_p2_w05` | `proved (written proof)` | `F / F` | `[3,5,15,29]` | 49 | 0† | `0.00e+00` | `4.42e-11` | `1.23e-08` | †`1` non-CLARABEL/non-optimal fallback (`complex_sym.Petbar`: `optimal_inaccurate` -> `exact_analytic_certificate`); `submission.json` says `65/65 optimal`. |
| `r2_p2_w06` | `proved (written proof)` | `F / F` | `[3,10,29,32,37]` | 40 | **13** | **`-3.62e-01`** | `7.19e-13` | **`1.44e-07`** | `12` raw `cvxpy` `M1 k2_cplx_noncomm` duals (erratum 3 in `w06/README.md`) + `verify_theorem.json` `M1 C7` (`min_eig_S=-4.45e-9, gap=1.44e-7`) and `k3_PPT+Choi` (`K1_duality_gap=1.27e-7`). Written theorem itself is airtight. |
| `r2_p2_w07` | `computer-assisted (exact arithmetic)` | `F / F` | `[10,37]` | 0 | 0 | n/a | n/a | n/a | `graph_lab.py` imports `cvxpy`; `output.json` stores `min_primal_eig` rather than Gate-v8 dual receipts. |
| `r2_p2_w08` | `killed` | `F / F` | `[3,7,13,29,32,36,37]` | 19 | 0 | `+2.61e-13` | `1.49e-14` | `0.00e+00` | Clean receipts + exact `Fraction` certification of `vartheta(C_7)^2 > 21/2`. |
| `r2_p2_w09` | `computer-assisted (exact arithmetic)` | `F / F` | `[3,10,16,37]` | 3 | 0 | `+5.88e-11` | `1.56e-09` | `4.83e-09` | Minor `1.01e-7` drift on `S_edge` (`3.285983964` vs Lead's reflection-reduced `3.285983863`, `SCS diff 2.32e-12`). |
| `r2_p2_w10` | `numerical` | `F / F` | `[3,10,14,16,24,37]` | 63 | 0 | `+7.00e-17`* | `1.59e-12` | `1.17e-09` | *Caveat: reports `psd_con.dual_value` (`min_solver_dual_eig`). Lead re-verified explicit `Z` on `H_10`: `-1.12e-10` (`PASS`). |
| `r2_p2_w11` | `numerical` | `F / F` | `[3,10,16,37]` | 88 | 0 | `+1.08e-13` | `4.56e-11` | `2.13e-10` | Clean receipts across `C_9 ⊠ Cbar_9` and `Pet ⊠ Petbar` (`158` solves). |
| `r2_p2_w12` | `computer-assisted (exact arithmetic)` | `F / F` | `[1,3,36,37]` | 19 | **13** | **`-3.64e-08`** | `3.39e-13` | `3.01e-08` | Default CLARABEL `1e-8` tolerance drift on explicit `Z` (`K4_u_C7` worst); exact claims use `Fraction`/closed forms. |
| `r2_p2_w13` | `killed` | `F / F` | `[3,10,13,36,37]` | 21 | 0 | `+3.12e-11` | n/a | n/a | Only manifest in Pod 2 (`blindspot_manifest.json`, **killed trap**). Rerun passes **`55/55`** (README/submission write `"59/59"`). Shallow AST misses transitive `import script` (`imports_cvxpy: false`). |
| `r2_p2_w14` | `computer-assisted (exact arithmetic)` | `F / F` | `[2,3,16,29,30,33,36,37]` | 30 | 0 | `-1.26e-10` | `2.28e-10` | `9.04e-09` | Clean explicit `Z` receipts; `G_27` `rank_Q = rank_GF2 = 7` independently verified. |
| `r2_p2_w15` | `computer-assisted (exact arithmetic)` | `F / F` | `[1,3,5,10,15,16,29,36,37]` | 16 | **9** | **`-1.99e-08`** | `3.09e-11` | **`2.34e-07`** | Includes `1` intentional `SCS` negative control (`neg_ctrl_scs_receipt`) + `1` intentional default-CLARABEL drift calibration (`duality_gap=2.34e-7`) + `8` default-tol explicit `Z` drifts in `[-9.01e-9, -1.81e-9]`. Stale scan (`w13/w14` were in progress). |

---

## 3. Epistemic Classification (Proved / Exact / Numerical / Killed)

### Proved (Written Proofs)
- **Universal Positive-Map Factorization Theorem (`r2_p2_w06`, audited by `r2_p2_lead`):** For any finite family `P` of positive maps `Φ_j: M_k -> M_k` and Hermitian `D > 0`, `W >= 0` (`W != 0`), `φ_{P;D,W}(G) = c_P(D,W) * vartheta(G)` for every graph `G`. *(Minor prose typo in `w06/README.md` line 21: `\odot` means 2×2 blockwise tensor product `[[vartheta P_00, 1^T⊗P_01], [1⊗P_10, vartheta^{-1} 11^T⊗P_11]]`; proof holds unconditionally.)*
- **`Petbar` `1 + sqrt(5)` Pinch & Bipolar Frustum Duality (`r2_p2_w02`):** From `STAB(Petbar)^o` + single `C_5 <= sqrt(5)` cap alone (no `TH(Pet)`), `<b, m*> <= 1 + sqrt(5)`; `P_{Cbar_7}(r_0)^o = K(r_0)` leaves zero extra cuts from `b_Pet*` for `φ(C_7) >= 1 + sqrt(5)`.
- **14-Diagonal Polar Collapse on `C_7 ⊠ Cbar_7` (`r2_p2_w09`):** All `11,907` non-diagonal maximal IS (`|I| <= 6`) satisfy `b^T A_I w <= 1` on `STAB(C_7)^o × QSTAB(C_7)`.
- **2D Subadditive & 4D Convex Entropy No-Go Theorems (`r2_p2_w08`):** Subadditive `(vartheta(G), vartheta(Gbar))` tilts cannot lift `φ(Cbar_7)`; all positively-homogeneous convex 4D `(vartheta, vartheta_bar, chi_bar_f, chi_f)` functionals satisfy `φ(C_7) >= vartheta(C_7)` unconditionally from `vartheta(C_7)^2 > 21/2`.
- **Non-DD Bilinear & `C3/P3` Additivity Proofs (`r2_p2_w05`, `r2_p2_w12`):** Operator-norm SDP symmetrization `Re(x^T B x) >= vartheta(G)`, AM–GM collapse of separate-orthonormal nuclear-norm corners to `TH(Gbar)`, symplectic `Ω ⊗ Ω` reduction to Krein space (Bucket 5), free-sum `C3` iff conditions (`p=1, q=1, α=1`), and `POD1C` separating hyperplanes.
- **Matrix-Level `B_5^*` & `H3` Asymptotic Kills (`r2_p2_w03`, `r2_p2_w13`):** Pure-DC orthogonality `‖P_{V_{S1}⊗V_{S2}} v_{Δ_n}‖^2 = 1/n` (odd `n >= 5`); `H3(e_3 > 0)` odd-cycle cap `raw_t(C_n) -> 1/e_3` and `C_7 <= C_9` pullback violation (`f*(M_{C_9})[6,1] = +e_3 != 0`).
- **Poset/Realizability Proofs (`r2_p2_w10`, `r2_p2_w11`):** `Cbar_7 ⊔ K_1 </<= C_7`; `max_I vartheta(C_13, m_I) = 3` on `C_7 ⊠ Cbar_13`; Nemhauser–Trotter half-integrality collapse of all `83` non-diagonal maximal orbits of `C_9 ⊠ Cbar_9` and `Pet ⊠ Petbar`.

### Computer-Assisted (Exact Arithmetic — Lead Independently Verified)
- **All 11 Gate v8 co-homomorphisms** verified (`C_7 <= Pet` uses `[0,0,2,2,8,6,9]` in standard pentagon-pentagram ordering; `Cbar_7 <= Petbar` uses `[5,7,9,4,9,6,8]`; `C_7 <= C_9` pullback map `[0,1,2,3,4,5,7]` maps distance-2 `(6,1)` to distance-3 `(7,1)`).
- **100-step `Fraction` `Q(rho)` certificate (`rho_width = 7.89e-33`):**
  - `vartheta(C_7) = 3.3176672073940954`, `vartheta(Cbar_7) = 2.109916264174742`.
  - **New Exclusion 1 (`POD1C`):** `c_LB * vartheta(C_7) = 1.0180515582171563 > 1` (`w01, w04, w07, w10, w15`); at `c = 6137/20000 = 0.30685`, `c * vartheta(C_7) = 1.0180261825888781 > 1` (`w12`). **Exact reconciliation of the `2.54e-5` difference between `w01` and `w12`!**
  - **`w08` Theorem 2 precondition:** `vartheta(C_7)^2 - 21/2 = 0.5069156990181356 > 0`.
- **`Paley(17)` exact graph structure:** self-complementary via `x -> 3x mod 17`; `0` induced `C_7` or `Cbar_7`; `w04`'s `I_1` (`S_8`, `12` edges), `w10`'s `I_10` (`S_10`, `24` edges), `w07`'s `f = [0,10,13,8,14,0,12]`, and `w01`'s 7-set are all `0`-conflict in `C_7 ⊠ Paley(17)`; `H_8 <= C_7` and `H_10 <= C_7` via `π_1`; `Aut(Paley(17))` embeds `S_8` into `S_10` via `x -> 8x+15` and `x -> 9x+13 mod 17` (image `{0,4,5,6,7,11,13,15}`).
- **`G_27 = SRG(27,10,1,5)` (`w14`, Lead verified):** `rank_Q(I - A(G_27)) = rank_{GF(2)}(I - A(G_27)) = 7`, duality floor `27/7 = 3.857143`.
- **`H3(0.005, 0.70)` exact Cayley LP kills (`w13`, Lead verified):** `C_25 = 11.886957 < 12` (`e_3=0.005`), `C_41 = 19.778365 < 20` (`e_3=0.002`), `C_51 = 24.915607 < 25` (`e_3=0.001`), `C_81 = 39.739885 < 40` (`e_3=0.0005`).

### Numerical (Tight Dual-Certified `CLARABEL` + `SCS` — Lead Re-Verified)
- **`H_8` (`comp(Paley(17))[S_8]`):** `CLARABEL` primal `3.301694342465431`, dual `3.301694342437573`, explicit `min_dual_eig = -6.45e-11`, `max_eq_res = 1.34e-13`, `gap = 2.79e-11`, `SCS = 3.301694342417295` (`diff = 4.81e-11`). **Vertex-critical:** deleting `{0,1,3,4,5,16}` gives `3.000000000`; deleting `8` or `13` gives `3.236067978` (`1+sqrt(5)`).
- **`H_10` (`comp(Paley(17))[S_10]`):** `CLARABEL` primal `3.301694342749320`, dual `3.301694342692416`, explicit `min_dual_eig = -1.12e-10`, `max_eq_res = 1.59e-12`, `gap = 5.69e-11`, `SCS = 3.301694342384220` (`diff = 3.65e-10`).
- **`Petbar` `m*` (`w02`):** `CLARABEL` primal `3.236067977660598`, dual `3.236067977609025`, explicit `min_dual_eig = -6.25e-11`, `max_eq_res = 1.07e-13`, `gap = 5.16e-11`, `SCS = 3.236067977499778` (`diff = 1.61e-10`).
- **`S_edge` (`w09`, reflection-reduced):** `CLARABEL = 3.285983863407224`, `SCS = 3.285983863409540` (`diff = 2.32e-12`), `r_edge = 0.304322857801`.
- **`G_27` & `G_27_bar` (`w14`):** `vartheta(G_27) = 9.000000000924`, `vartheta(G_27_bar) = 3.000000000014`.

### Killed / Refuted / Discrepancies Resolved
- **All tested Pod 2 corner families:** `M1–M7` (`w06`), `H1–H6` incl. `H3` (`w13`), `F1–F8` (`w08`), non-DD bilinear `2a–2e` & `ρ(A)` & `‖A^k‖^{1/k}` (`w05`), `B_5^*` matrix relaxations (`w03`), `12` `C3/P3`-violating families (`w12`), non-diagonal `C_9 ⊠ Cbar_9` / `Pet ⊠ Petbar` pinches (`w11`), and `0/15` non-Haemers `G_27` detectors (`w14`).
- **Bucket 37's `Petbar` runner-up ceiling:** Superseded by `Paley(17)` `H_8`/`H_10` (`3.3016943425 > 3.2588400662 = Theta_LB(C_7)`).

---

## 4. Errata & Hardening Recommendations for Pod 6 (`Gate v9`)

### Worker Errata Caught by Lead Audit
1. **`r2_p2_w01` (2 complement-flip typos on `Paley(17)`):**
   - Printed 7-set `[(0,6),(2,6),(0,0),(2,1),(4,10),(4,4),(4,7)]` puts `C_5 + pendant` in `Paley(17)` (`3.236067978`) instead of `comp(Paley(17))` (**`3.000000000`**; confirmed by `w15` and `r2_p2_lead`). `w07`'s `f=[0,10,13,8,14,0,12]` genuinely hits `3.236067978` on `comp(Paley(17))`.
   - Printed `cohom_Cbar7_le_P17_witness: [0,1,0,1,0,1,2]` is **`False`** for `Cbar_7 <= Paley(17)` and **`True`** for `Cbar_7 <= comp(Paley(17))` (new catch by `r2_p2_lead`).
2. **`r2_p2_w13` check count & shallow AST:** `README.md` and `submission.json` state `59/59` Gate v8 checks; live Gate v8 (`2026-12-20-v8`) actually executes **`55/55` checks**. Also `blindspot_eval.py` imports `script` (which imports `cvxpy`), so shallow AST audit reports `imports_cvxpy: false`.
3. **`r2_p2_w02`, `r2_p2_w04`, `r2_p2_w10` receipt label nuance:** Distinguish `min_solver_dual_eig` (`cons[0].dual_value`) from reconstructed explicit `min_dual_eig = min eig(tI + S - W)`. `w04` and `w10` pass explicit reconstruction at `tol=1e-10` when re-verified by `r2_p2_lead`; `w02` passed when re-verified on `Pet m*` at `tol=1e-10`.
4. **`r2_p2_w05` receipt count:** `output.json` contains `1` `optimal_inaccurate` fallback (`complex_sym.Petbar`), not `65/65 optimal CLARABEL`.
5. **`r2_p2_w09` `S_edge`:** Exact reflection-reduced value is `3.285983863407` (`SCS diff = 2.32e-12`), `1.01e-7` below `w09`'s `3.285983964017`.
6. **`r2_p2_w15` snapshot timing:** Written before `w13` and `w14` completed; superseded here (`15/15` complete).

### Actionable Gate v9 Recommendations for Pod 6
1. **Close `r2_p2_w13`'s `H3(0.005, 0.70)` blind spot:** add unclipped `P_6 >= 3`, `C13_sq >= 39`, `C_7^3 >= Theta_LB^3` (or `>= 33`), a large odd cycle (`C_25 >= 12` or `C_41 >= 20`), and explicit Axiom 3 pullback check `C_7 <= C_9`.
2. **Tighten AST & receipt auditing:** walk transitively imported local `.py` files for `cvxpy` imports, require explicit reconstructed dual-matrix `eigvalsh(Z)` rather than raw `cons[0].dual_value`, and watch default `CLARABEL` `1e-8` drift clearing `STRICT_MARGIN = 1e-9` on Gate 3 (`r2_p2_w15` calibration catch).
3. **Add `G_27` (`w14`) & `Paley(17)` `H_8` (`w04/w10/w15`)** as diagnostic benchmark graphs (`G_27` separates non-Haemers entropy heuristics; `H_8` tests whether any proposed corner shrinks `C(Paley(17))` inside `TH(comp(Paley(17)))`).
