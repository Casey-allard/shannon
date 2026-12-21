# `r2_p6_w15` — Independent Species 2 Disjoint-Union, `Paley(17)`, and Strong-Square Audit Checker

**Pod:** `pod6_redteam` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` (audit tool)

Runnable independent checker testing Species 2 convex-corner / multiplicative functional families on:
1. **Disjoint-union additivity** (`C_5 ⊔ K_1`, `Cbar_7 ⊔ K_1`), including the exact rational refutation of `POD1C-FINITE-POSET-ANSATZ`'s default `TH(bar G)` extension at 8 vertices.
2. **`Paley(17)`** (`SRG(17, 8, 3, 4)`, self-complementary via `v -> 3v mod 17`, induced `C_5 ⊔ K_1`, co-homomorphisms, and `TH(P17bar)` pinches).
3. **Strong-square lower bounds** (`alpha(C_9^2) >= 18`, `alpha(C_13^2) >= 39`, plus controls `C_5^2 = 5`, `C_7^2 = 10`) and 6 reference Species 2 family audits.

Reproduce:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
```
Runtime: `0.8712 s` (Python `3.15.0`, zero warnings under `-W error`).

---

## 1. Proved / Exact Arithmetic Results

- **Exact `Fraction` brackets (Chebyshev minimal polynomial, 90 bisection steps):**
  - `vartheta(C_7) = 3.3176672073940954`, `vartheta(Cbar_7) = 2.109916264174742`
  - `vartheta(C_9) = 4.360089581434065` (`vartheta(C_9)^2 - 18 >= 1.0103811581298783 > 0`, floor `19`)
  - `vartheta(C_13) = 6.404168562937425` (`vartheta(C_13)^2 - 39 >= 2.013374982516004 > 0`, floor `41`)
  - `1 + sqrt(5) = 3.23606797749979`, `sqrt(17) = 4.123105625617661`
- **Exact refutation of `POD1C-FINITE-POSET-ANSATZ` default `TH(bar G)` extension at 8 vertices (`Cbar_7 ⊔ K_1`):**
  - Verified 0-conflict diagonal independent set `Delta = {(i,i) : i in Z_7}` and 10-vertex `Delta ⊔ (I_3 × {*})` in `C_7 ⊠ (Cbar_7 ⊔ K_1)`.
  - At `c = 6137/20000 = 0.30685`, embedding `b_0 = (vartheta(C_7)/7) 1_7 in TH(C_7)` as `b = (b_0, 0) in TH(C_7 ∨ K_1) = TH(bar(Cbar_7 ⊔ K_1))` yields exact Kronecker weight:
    `c * vartheta(C_7) = 1.0180261825888781 > 1` (at `c = 1/Theta_LB(C_7)`: `1.0180515582171563 > 1`; Lovász control `c = 1/vartheta(C_7)`: `1.0`).
  - Free-sum convex interpolation `W(lambda) = c*(lambda*vartheta(C_7) + 3*(1-lambda))` exceeds `1` for all `lambda > lambda_crit = 0.8150709013205147` (`0.8148151908460545` at `Theta_LB`; uniform point `W_unif = 0.9866825147980045`).
  - Contravariance failure along induced `Cbar_7 <= Cbar_7 ⊔ K_1`: `sum(b_0) - 1/c = 0.058745910343419167 > 0` (`0.05882714117574239` at `Theta_LB`).
  - Disjoint-union additivity shortfall: `required 3.14795` vs `default TH(bar G) = 3.1099162642952303` (gap `0.038033735704769533`).
  - *Note:* Extending disjoint unions by the explicit free-sum corner `conv((C(G) × {0}) ∪ {(0, 1)})` restores additivity on `C_5 ⊔ K_1` and `Cbar_7 ⊔ K_1` and removes `Delta`, so the refutation kills the *default `TH(bar G)` extension* specifically; no global rule for non-decomposable graphs (e.g., `Paley(17)`) is supplied.
- **Exact `Paley(17)` structure & co-homomorphisms:**
  - `SRG(17, 8, 3, 4)`, self-complementary via `v -> 3v mod 17`, `alpha = 3` (sample `[0, 3, 6]`), no induced `C_7` in `Paley(17)` or its complement.
  - Exact induced `C_5 ⊔ K_1` in `Paley(17)`: `[3, 5, 6, 10, 11, 0]` (`3-5-6-10-11-3 ⊔ {0}`). Its self-complementary image `[9, 15, 1, 13, 16, 0]` is an induced `C_5 ⊔ K_1` in `Paley(17)bar`.
  - Verified co-homomorphisms: `Cbar_7 ⊔ K_1 <= C_5 ⊔ K_1` (`[0,2,0,2,4,1,3,5]`), `C_5 ⊔ K_1 <= Paley(17)` (`[3,5,6,10,11,0]`), `Cbar_7 ⊔ K_1 <= Paley(17)` (`[3,6,3,6,11,5,10,0]`), `Cbar_7 ⊔ K_1 <= C_9`, `C_5 ⊔ K_1 <= C_9`, `Cbar_7 <= Paley(17)`, `C_5 <= Paley(17)`, plus all 10 Gate v8 monotonicities.
  - Proved nonexistent: `C_7 <= C_5 ⊔ K_1`, `C_5 ⊔ K_1 <= C_7`, `Cbar_7 ⊔ K_1 <= C_7`, `C_7 <= Cbar_7 ⊔ K_1`, `C_5 ⊔ K_1 <= Cbar_7 ⊔ K_1`, `C_7 <= Paley(17)`, `Paley(17) <= C_9`, `C_5 ⊔ K_1 <= C_5`, `Cbar_7 ⊔ K_1 <= C_5`.
  - Exact max distinct `QNR(17)` vertices hit by any independent set in `C_7 ⊠ Paley(17)[QNR(17)]` is `7` (max `|I| = 7`).
- **Exact strong-square zero-conflict witnesses (all verified on full adjacency matrices):**
  - `C_5^2`: `M = 5`, slope `2`, shift `[0]`, `0` conflicts (`25×25`).
  - `C_7^2`: `M = 10`, `0` conflicts (`49×49`, exact `alpha = 10`).
  - `C_9^2`: `M = 18`, slope `2`, shifts `[0, 4]`, `0` conflicts (`81×81`, `sqrt(18) = 4.242640687119285`).
  - `C_13^2`: `M = 39`, slope `2`, shifts `[0, 4, 8]`, `0` conflicts (`169×169`, `sqrt(39) = 6.244997998398398`).

## 2. Numerical (`CLARABEL`, Dual-Verified) Results

Aggregate receipt across all **31** SDP solves (`solver='CLARABEL'`, `status='optimal'`):
- `min_dual_eig`: `+1.720512470976698e-13` (`>= -1e-9`)
- `max_eq_residual`: `1.5621146920142788e-11` (`<= 1e-8`)
- `duality_gap`: `1.532605153897748e-10` (`<= 1e-7`)

Key `Paley(17)` pinches over `C(Paley(17)) = TH(Paley(17)bar)`:
- Induced `C_5 ⊔ K_1` in `Paley(17)bar` (`[9, 15, 1, 13, 16, 0]`): **`3.2360679773503622`** (`= 1 + sqrt(5)`).
- Induced `C_5 ⊔ K_1` in `Paley(17)` (`[3, 5, 6, 10, 11, 0]`, join `C_5 ∨ K_1` in `Paley(17)bar`): `2.2360679775257646` (`= sqrt(5)`).
- 8-vertex `QNR(17)` (`[3, 5, 6, 7, 10, 11, 12, 14]`): `3.4142135623708123` (`= 2 + sqrt(2)`).
- `C_7 ⊠ Paley(17)` size-10 independent set `I10`: `3.196557593781129`.
- `vartheta(Cbar_7 ⊔ K_1) = 3.1099162642952303`, `vartheta(C_5 ⊔ K_1) = 3.2360679778720294`, `vartheta(Paley(17)) = 4.123105626566318`.
- `M9` PSD embedding check for `(b_0, 0)` in `TH(C_7 ∨ K_1)`: `min_eig = -9.88397304207832e-11`, `max_edge_residual = 7.67969071837998e-20`.

## 3. Refuted / Killed Summary (6 Reference Families)

| Family | Axioms (excl. Gate 3) | Gate 3 | Failed Checks |
|---|---|---|---|
| `lovasz_vartheta` | PASS | FAIL | `C7_below_vartheta`, `Cbar7_above_vartheta` |
| `fractional_clique_cover_chibarf` | PASS | FAIL | `C7_below_vartheta` |
| `pod1c_default_TH_extension` | **REFUTED** | PASS | `additivity.Cbar7_u_K1`, `corner.C7_box_Cbar7uK1_delta`, `corner.contravariance_Cbar7_le_Cbar7uK1` |
| `pod1c_freesum_extension_no_global_rule` | INCOMPLETE | PASS | `corner.global_definition_and_closure_proved` |
| `pod1c_theta_lb_boundary_default_TH` | **REFUTED** | PASS | `additivity.Cbar7_u_K1`, `corner.C7_box_Cbar7uK1_delta`, `corner.contravariance_Cbar7_le_Cbar7uK1` |
| `independence_number_alpha` | FAIL | FAIL | `lb.{C5,C7,C9,C13,C5_u_K1,Paley17}`, `submult.{C5_sq,C7_sq,C9_sq,C13_sq,C7_x_Cbar7}`, all 4 dualities |
