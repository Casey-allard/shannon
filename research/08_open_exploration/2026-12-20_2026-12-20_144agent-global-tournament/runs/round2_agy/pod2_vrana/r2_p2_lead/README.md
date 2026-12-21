# `r2_p2_lead` — Pod 2 (`pod2_vrana`) Round-2 Lead Audit

**Pod:** `pod2_vrana` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` | **Gate passed:** `false`  
**Full pod synthesis:** [POD2_R2_SUMMARY.md](../POD2_R2_SUMMARY.md)  
**Reproduce:**
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_lead/script.py
```
Runtime: `1.61 s`, zero warnings under `-W error`. Outputs: [output.json](output.json), [w13_blindspot_gate_rerun.json](w13_blindspot_gate_rerun.json).

---

## Proved / Audited Written Proofs
- Audited `r2_p2_w06`'s 6-line **Universal Positive-Map Factorization Theorem** (positive maps `Φ_j: M_k -> M_k`, Hermitian `D > 0, W >= 0`, `W != 0` ⇒ `φ_{P;D,W}(G) = c_P(D,W) * vartheta(G)`): proof is algebraically airtight (minor notation note: `\odot` means 2×2 blockwise tensor product).
- Cross-checked written proofs in `w02` (`STAB(Petbar)^o + C_5` cap), `w03` (pure-DC orthogonality), `w05` (non-DD bilinear collapses), `w08` (2D/4D entropy no-gos), `w09` (14-diagonal polar collapse), `w10` (`Cbar_7 ⊔ K_1 </<= C_7`), `w11` (half-integrality orbit collapse), `w12` (`C3/P3` iff conditions), and `w13` (`H3` odd-cycle & `C_7 <= C_9` kills).

## Computer-Assisted (Exact Arithmetic)
- **Worker & hygiene audit (`r2_p2_w01`–`r2_p2_w15`):** `15/15` complete (`README.md`, `script.py`, `output.json`, `submission.json`), `15/15` valid `closest_buckets` in `1..37`, `0` candidates, `0` `__pycache__`, `1` manifest (`r2_p2_w13/blindspot_manifest.json`, explicitly killed trap).
- **Gate v8 rerun on `w13/blindspot_manifest.json`:** `passed: true`, **`55/55` checks** (`failed_checks: []`, `gate_version: "2026-12-20-v8"`; `w13` prose wrote `"59/59"`). Shallow AST audit sees `imports_cvxpy: false` despite transitive `import script`.
- **11/11 Gate v8 co-homomorphisms** verified (`C_7 <= Pet`: `[0,0,2,2,8,6,9]`), plus `Cbar_7 <= Petbar` (`[5,7,9,4,9,6,8]`) and `C_7 <= C_9` pullback (`[0,1,2,3,4,5,7]`, mapping dist-2 `(6,1)` to dist-3 `(7,1)`).
- **100-step `Fraction` `Q(rho)` certificate (`rho_width = 7.89e-33`):** `vartheta(C_7) = 3.3176672073940954`, `vartheta(Cbar_7) = 2.109916264174742`, `POD1C` `c_LB*vartheta(C_7) = 1.0180515582171563 > 1` (`c=6137/20000` gives `1.0180261825888781 > 1`), `w08` Thm 2 `vartheta(C_7)^2 - 10.5 = 0.5069156990181356 > 0`.
- **`Paley(17)` exact checks:** self-complementary (`x -> 3x mod 17`), no induced `C_7`/`Cbar_7`, `w04` `I_1` (`S_8`, `12` edges), `w10` `I_10` (`S_10`, `24` edges), `w07` `f=[0,10,13,8,14,0,12]`, `H_8 <= C_7`, `H_10 <= C_7`, `Aut(Paley(17))` embeds `S_8` into `S_10` via `x -> 8x+15, 9x+13 mod 17`.
- **`G_27 = SRG(27,10,1,5)` (`w14`):** `rank_Q(I - A) = rank_{GF(2)}(I - A) = 7`.
- **`H3` Cayley LP kills (`w13`):** `C_25 = 11.886957 < 12`, `C_41 = 19.778365 < 20`, `C_51 = 24.915607 < 25`, `C_81 = 39.739885 < 40`.

## Numerical (Tight `CLARABEL` `tol=1e-10` + `SCS` Cross-Checks)
- **Solver-receipt audit:** `415` embedded receipt dicts across `15/15` `cvxpy`-importing workers (`48` violate strict explicit v8 thresholds across `w02/w06/w12/w15`, plus `1` `optimal_inaccurate` fallback in `w05`; `w04/w10` reported `cons[0].dual_value`). All Lead re-verification SDPs pass strict explicit `Z` thresholds (`worst min_dual_eig = -1.115e-10 >= -1e-9`, `max_eq_residual = 1.592e-12 <= 1e-8`, `max_duality_gap = 5.690e-11 <= 1e-7`).
- **`H_8` (`comp(Paley(17))[S_8]`):** `3.301694342465431` (`SCS diff = 4.81e-11`), vertex-critical (`3.000000` dropping `{0,1,3,4,5,16}`; `3.236068` dropping `8` or `13`).
- **`H_10` (`comp(Paley(17))[S_10]`):** `3.301694342749320` (`SCS diff = 3.65e-10`).
- **`Petbar` `m*`:** `3.236067977660598` (`SCS diff = 1.61e-10`, rank-3 umbrella `pet_edge_orth_err = 1.67e-16`).
- **`S_edge` (reflection-reduced):** `3.285983863407224` (`SCS diff = 2.32e-12`).
- **`G_27` / `G_27_bar`:** `9.000000000924` / `3.000000000014`.

## Killed / Errata Caught
- **0 valid candidates, 0 corridor move** (`3.258840066218353 ≤ Θ(C_7) ≤ 3.3176672073940954`).
- Caught **2 complement-flip typos in `r2_p2_w01`** (`7`-set gives `3.0` on `comp(Paley(17))`; `[0,1,0,1,0,1,2]` is `False` for `Cbar_7 <= Paley(17)`, `True` for `Cbar_7 <= comp(Paley(17))`).
- Caught **`w13` `"59/59"` vs actual `55/55`**, **`w02`/`w04`/`w10` `min_solver_dual_eig` vs explicit `Z`**, **`w05` 1 `optimal_inaccurate` fallback**, **`w09` `1.01e-7` `S_edge` drift**, and updated `w15`'s stale `w13/w14` in-progress note.
