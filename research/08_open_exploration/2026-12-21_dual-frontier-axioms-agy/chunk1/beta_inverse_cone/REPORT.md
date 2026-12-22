# Team `Beta-InverseCone` — Chunk 1 Report

**Program:** Beta (Species 2 — Vrana Dual Corners & PSD-Incomparable Cones)  
**Deliverables:** [script.py](script.py) (`28.05 s`, Python 3.15, zero warnings under `-W error`) · [results.json](results.json)  
**Verdicts:**
- **Task B1 (`P_min` Bare-Axiom Polytope & Pinches):** `EXACT_NUMERICAL` (all 15 invariants, 105/105 strict co-homomorphisms with `0` unknown, 14-diagonal `C_7 ⊠ Cbar_7` & `H_8 ⊠ Hbar_8` pinches).
- **Task B2 (Inverse PSD-Incomparable Cone Generator Problem):** `EXACT_NUMERICAL` + `REFUTED` (naive single-generator cones refuted unconditionally; two-generator `K_b` hits exact `W32.3` on `n = 7` but fails `K_7 ⊗ K_7` via `COP_49` collapse, sign-parity cancellation on `X_lov(C_7)^⊗2`, and negativity amplification; exact surviving axioms derived for Chunk 2).

---

## 1. Task B1 — Exact Bare-Axiom Multi-Graph Poset Polytope on `P_min`

### 1.1 Exact 15-Graph Invariants & Co-Homomorphism Poset Correction

All 15 graphs in `P_min` were constructed from scratch with exact MILP `alpha`/`omega`, HiGHS LP `chi_bar_f` (over all maximal cliques), and dual-certified `CLARABEL` `vartheta` (explicitly reconstructed dual matrix `Z = tI + S - J`, worst `duality_gap = 6.18e-8` on `G_27`).

| Graph | `n` | `m` | `alpha` | `omega` | `chi_bar_f` | `vartheta` (`CLARABEL`) | `gap` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `K_2` | 2 | 1 | 1 | 2 | 1.000000 | `1.0000000000` | `5.66e-10` |
| `P_3` | 3 | 2 | 2 | 2 | 2.000000 | `1.9999999978` | `6.98e-10` |
| `C_4` | 4 | 4 | 2 | 2 | 2.000000 | `1.9999999998` | `1.45e-10` |
| `P_6` | 6 | 5 | 3 | 2 | 3.000000 | `3.0000000134` | `2.70e-10` |
| `C_5` | 5 | 5 | 2 | 2 | 2.500000 | `2.2360679793` | `3.37e-10` |
| `C_7` | 7 | 7 | 3 | 2 | 3.500000 | `3.3176672104` | `2.87e-09` |
| `Cbar_7` | 7 | 14 | 2 | 3 | 2.333333 | `2.1099162676` | `7.04e-10` |
| `C_9` | 9 | 9 | 4 | 2 | 4.500000 | `4.3600895675` | `1.37e-08` |
| `Cbar_9` | 9 | 27 | 2 | 4 | 2.250000 | `2.0641777863` | `1.38e-08` |
| `C_13` | 13 | 13 | 6 | 2 | 6.500000 | `6.4041685666` | `1.64e-09` |
| `Pet` | 10 | 15 | 4 | 2 | 5.000000 | `4.0000000107` | `4.31e-09` |
| `Petbar` | 10 | 30 | 2 | 4 | 2.500000 | `2.5000000143` | `9.44e-09` |
| `H_8` (`comp(Paley(17))[S_8]`) | 8 | 12 | 3 | 3 | 3.500000 | `3.3016943763` | `3.34e-08` |
| `Hbar_8` (`Paley(17)[S_8]`) | 8 | 16 | 3 | 3 | 3.000000 | `3.0000000045` | `1.45e-10` |
| `G_27` (`SRG(27,10,1,5)`) | 27 | 135 | 6 | 3 | 9.000000 | `9.0000000924` | `6.18e-08` |

**Co-homomorphism verification (`G <= H` iff `Hom(Gbar, Hbar) != empty`, 210 ordered pairs):**
- **105/105 strict edges verified** (`0` unknown/timed out), plus auxiliary anchors `P_3 <= Kbar_2` (`[0,0,1]`), `C_4 <= Kbar_2` (`[0,0,1,1]`), `P_6 <= Kbar_3` (`[0,0,2,2,1,1]`).
- **Refuted brief typo:** `Petbar <= C_5` is **FALSE** (`vartheta(Petbar) = 2.5 > sqrt(5) = vartheta(C_5)`). The **TRUE** direction is **`C_5 <= Petbar`** (witness `[0, 2, 7, 8, 6]`).
- **Exact Hasse diagram (transitive reduction):**
  `P_3 ≡ C_4`, `P_6 ≡ Hbar_8` (`P_6 <= Hbar_8`: `[1,1,6,6,5,5]`; `Hbar_8 <= P_6`: `[0,4,4,2,2,0,2,0]`), `K_2 <= Cbar_9 <= Cbar_7 <= C_5 <= {C_7, Petbar}`, `H_8 <= C_7 <= {C_9, Pet} <= {C_13, G_27}`.
  *(Because `Hbar_8 ≡ P_6` and `P_6 = 3`, **`phi(Hbar_8) = 3.0` is forced identically in every regime**. Note also `Cbar_13` is outside `P_min`; its dual Lovász value is `13 / vartheta(C_13) = 2.029928`.)*
- **Verified `H_8 <= C_7` witness:** `[0, 4, 6, 3, 1, 5, 5, 2]` (fiber multiplicity `[1,1,1,1,1,2,1]`, `vartheta(C_7, mult) = 4.000000`).

### 1.2 Surviving Log-Space Feasibility Polytope (`HiGHS` LP)

| Regime | Feasible? | `C_7` | `Cbar_7` | `C_5` | `Cbar_9` | `Petbar` | `H_8` | `Hbar_8` | `G_27` |
|---|:---:|---|---|---|---|---|---|---|---|
| `R0_bare` (`G_27 <= 9`) | yes | `[3.2588, 3.5000]` | `[2.0000, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.5000]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R1` (`C_7 <= vartheta`) | yes | `[3.2588, 3.3177]` | `[2.1099, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.3177]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R2` (`C_7 <= 3.30`) | yes | `[3.2588, 3.3000]` | `[2.1212, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.3000]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R3` (`C_7 <= 3.28`) | yes | `[3.2588, 3.2800]` | `[2.1341, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.2800]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R4` (`C_7 = Theta_LB`) | yes | `[3.2588, 3.2588]` | `[2.1480, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.2588]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R5` (`R1 + G_27 <= 7`) | yes | `[3.2588, 3.3177]` | `[2.1099, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.0000, 3.3177]` | `[3.0, 3.0]` | `[6.0, 7.0]` |
| `R6` (`R1 + C_5 = sqrt(5)`) | yes | `[3.2588, 3.3177]` | `[2.1099, 2.2361]` | `[2.2361, 2.2361]` | `[2.0000, 2.2361]` | `[2.2361, 2.5000]` | `[3.0000, 3.3177]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R6c` (`Theta_LB + C_5 = sqrt(5)`) | yes | `[3.2588, 3.2588]` | `[2.1480, 2.2361]` | `[2.2361, 2.2361]` | `[2.0000, 2.2361]` | `[2.2361, 2.5000]` | `[3.0000, 3.2588]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R7` (`R1 + H_8 >= vt(H_8)`) | yes | **`[3.3017, 3.3177]`** | `[2.1099, 2.3333]` | `[2.2361, 2.5000]` | `[2.0000, 2.2500]` | `[2.2361, 2.5000]` | `[3.3017, 3.3177]` | `[3.0, 3.0]` | `[6.0, 9.0]` |
| `R7b` (`C_7 <= 3.30 + H_8 >= vt(H_8)`) | **NO** | — | — | — | — | — | — | — | — |

*(Across all regimes: `C_9 ∈ [4.2426, 4.5000]`, `C_13 ∈ [6.2450, 6.5000]`, `Pet ∈ [4.0000, 5.0000]`. Tightening `G_27 <= 7` only moves `G_27` itself because `C_9, Pet <= 5.0 < 7`.)*

### 1.3 Exact `14`-Diagonal `C_7 ⊠ Cbar_7` & `Paley(17)` `H_8 ⊠ Hbar_8` Pinches

- **Exact `C_7 ⊠ Cbar_7` tangent constants:** `S_edge(TH(C_7)) = 3.285984314` (`vt_check_edge = 0.999999999`, `min_primal_eig = -8.64e-9`, `max_eq_res = 7.89e-9`); `S_3IS(TH(Cbar_7)) = 2.071797132` (`min_eig = -5.77e-9`).
- **Exact `Paley(17)` `H_8 ⊠ Hbar_8` constants:** non-VT degrees `H_8: [2,3,3,2,3,4,4,3]`, `Hbar_8: [5,4,4,5,4,3,3,4]`; `vartheta(H_8) = 3.301694376` (`SCS diff = 3.39e-8`), `vartheta(Hbar_8) = 3.000000004` (`SCS diff = 4.46e-9`), **`product = 9.905083 > 8` (`excess = +1.905083`)**, `alpha(H_8 ⊠ Hbar_8) = 9 > 8`. Vertex-criticality verified: deleting any of `{0,1,3,4,5,16}` gives `3.0`; deleting `8` or `13` gives `1 + sqrt(5) = 3.236068`. `I_1` verified 0-conflict inside `C_7 ⊠ Hbar_8`.

| `phi(C_7)` | `r_0 = 1/phi(C_7)` | `phi(Cbar_7)_min` (14-diag) | `r_0 * vt(C_7)` | `r_0 * S_edge` | Min `TH(C_7)` shrink | `r_0 * vt(H_8)` | Min `TH(Hbar_8)` shrink |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3.258841` (`Theta_LB`) | `0.306858` | `2.148003` | `1.018051` | **`1.008329` (full)** | `1.773%` | `1.013150` | `1.298%` |
| `3.280000` | `0.304878` | `2.134146` | `1.011484` | **`1.001824` (full)** | `1.135%` | `1.006614` | `0.657%` |
| `3.300000` | `0.303030` | `2.121212` | `1.005354` | `0.995753` (partial) | `0.533%` | `1.000513` | `0.051%` |
| `3.310000` | `0.302115` | `2.114804` | `1.002316` | `0.992745` (partial) | `0.231%` | `0.997491` | `0.000%` |
| `3.317667` (`vartheta`) | `0.301417` | `2.109916` | `1.000000` | `0.990450` (none) | `0.000%` | `0.995186` | `0.000%` |

*(Key structural contrast: on `Cbar_7`, at the `C_5` ceiling `s_0 = 1/sqrt(5)`, `s_0 * vartheta(Cbar_7) = 0.943583` — 5.64% strict slack. On `H_8 ⊠ Hbar_8`, the 8 diagonals `Delta_8` only imply `phi(Hbar_8) >= 8/phi(C_7) ∈ [2.411, 2.455]`, completely shadowed by `phi(Hbar_8) = 3.0`, whereas `H_8 <= C_7` + `TH(Hbar_8) ⊆ C(Hbar_8)` immediately pinches `C_7 >= 3.301694`.)*

---

## 2. Task B2 — Inverse PSD-Incomparable Cone Generator Problem (`n = 7, 8`)

### 2.1 Minimal-Negativity Primal (`W_p`) & Dual (`W_d`) Witnesses in `COP_7 \ PSD_7`

1. **Primal `W_p` (lifting `Cbar_7` above `vartheta(Cbar_7) = 2.109916`):**  
   Among ALL entrywise nonnegative `W_p ∈ NN_7 ⊆ COP_7` supported on `I + E(C_7)` with `Tr(W_p) = 7` and `sum(W_p) = 7 * s_target`, the **exact** minimal-negativity optimum is the `D_7`-invariant circulant `W_p = I + ((s_target - 1)/2) A_1` (general `CLARABEL` SDP matches circulant to `<= 1.73e-13`).
2. **Dual `W_d` (cutting off `X_lov(C_7)`):**  
   For `W_d = tI + yA_1 - J ∈ COP_7 \ PSD_7` (`y_lov = 1.841166`), the minimal-negativity `y_min_cop` exhibits a **~7.5× negativity asymmetry** vs `W_p`:

| `phi(C_7)` | `W_p`: `c_A1` | `W_p`: `lmin` | `W_p`: `\|lmin\|/Tr` | `W_d`: `y_min_cop` | `W_d`: `lmin` | `W_d`: `\|lmin\|/Tr` | `<W_d, X_lov(C_7)>` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3.310000` | `0.557402` | `-0.004403` | `0.000629` | `1.855169` | `-0.032899` | `0.002035` | `-0.007667` |
| `3.300000` | `0.560606` | `-0.010177` | `0.001454` | `1.873687` | `-0.076267` | `0.004737` | `-0.017667` |
| `3.280000` | `0.567073` | `-0.021831` | `0.003119` | `1.911647` | `-0.164669` | `0.010318` | `-0.037667` |
| `3.258841` | `0.574002` | `-0.034315` | `0.004902` | `1.953280` | `-0.260849` | `0.016497` | `-0.058826` |

- **Spectral eigen-projector witness `W_eig ∈ COP_7 \ PSD_7`:** cutting `<W_eig, X_lov(C_7)> = -0.05` yields `W_eig = 0.166713 P_0 + 1.884614 P_1 + 1.777281 P_2 - 0.245252 P_3` (`lmin = -0.245252`, `|lmin|/Tr = 0.035036`, converged in `13` cutting-plane iterations).
- **`H_8` (`n = 8`) minimal-negativity dual witness at `t = 3.29 < 3.301694`:** `min_negativity_eta = 0.062914` (`<Z, X_lov(H_8)> = -0.011694`, converged).

### 2.2 `n = 7` Cone Evaluations & `G <= C_7` Pullbacks

| Cone Definition on `n = 7` | `phi(C_7)` | `phi(Cbar_7)` | Hits `W32.3` on `n = 7`? |
|---|---:|---:|:---:|
| `K_a = cone(DNN_7 ∪ O(W_p_330))` (single primal) | `3.317667` | `2.121212` | **NO** (`X_lov(C_7) ∈ DNN_7`) |
| `K_a' = PSD_7 ∩ {<g W_d_330 g^T, X> >= 0}` (single dual) | `3.300000` | `2.109916` | **NO** (`K_a' ⊆ PSD_7`) |
| **`K_b = cone(DNN_7 ∪ O(W_p_330)) ∩ {<g W_d_330 g^T, X> >= 0}`** | **`3.300000`** | **`2.121212`** | **YES (`prod = 7.000000`)** |
| `K_c = cone(DNN_7 ∪ O(W_p_330)) ∩ {<g W_eig g^T, X> >= 0}` | `3.251065` | `2.121212` | **NO** (`< Theta_LB = 3.258841`) |

**Co-homomorphism pullbacks `F^T (g W_d g^T) F` along verified `G <= C_7` maps:**
- `K_2, P_3, C_4, P_6, C_5`: **100% untouched** (`delta = 0.000000`) for both `W_d_330` and `W_eig_opt`.
- `H_8`: cut from `3.301694` to **`3.300000`** (`delta = -0.001694`) by `W_d_330`, and to **`3.251065`** (`delta = -0.050630`) by `W_eig_opt`.

### 2.3 Exact Five-Part `⊗`-Closure Obstruction Theorem (Why Naive `K_b` Dies at `n = 49`)

Even though `K_b(W_p_330, W_d_330)` hits `W32.3` cleanly on `n = 7` and preserves `K_2, P_3, C_4, P_6, C_5` under pullback, **every** tested naive indefinite dual generator fails `K_7 ⊗ K_7` closure immediately:

1. **Failure of `COP_7 ⊗ COP_7 ⊆ COP_49` (linear in gap `vartheta(C_7) - t`):**

   | Tensor Product (`49 × 49`) | `lambda_min` | Neg. amp. | `min_quad` on `Delta_48` | Special-vec check | `in COP_49`? |
   |---|---:|---:|---:|---:|:---:|
   | `Wp_330 ⊗ Wp_330` | `-0.021588` | `2.12×` | `+0.091199` | `+11.400` (`14` diags) | yes (`NN_7^⊗2 ⊆ NN_49`) |
   | `Wd_330 ⊗ Wd_330` | `-0.429874` | `5.64×` | **`-0.017512`** | `+5.868` (`I_10`) | **NO** |
   | `Wd_3I3A ⊗ Wd_3I3A` (Motzkin–Straus) | `-16.217440` | `6.74×` | **`-0.750000`** | **`-62.000`** (`I_10`) | **NO** |
   | `Wd_330 ⊗ Wp_330` | `-0.161778` | `2.12×` | **`-0.001571`** | `+22.957` (`14` diags) | **NO** |
   | `W_eig ⊗ W_eig` | `-0.462205` | `1.88×` | **`-0.027667`** | **`-0.786`** (`I_10`) | **NO** |
   | `W_eig ⊗ Wp_330` | `-0.520231` | `2.12×` | **`-0.001964`** | `+9.431` (`14` diags) | **NO** |

   Across the entire target corridor, `min_quad(W_d(t) ⊗ W_d(t)) ≈ -(vartheta(C_7) - t)`:
   `t = 3.31 → -0.007526`, `t = 3.30 → -0.017512`, `t = 3.28 → -0.038056`, `t = 3.258841 → -0.060409`.
2. **Sign-parity cancellation on `X_lov(C_7)^⊗2`:**  
   `⟨W_d_330 ⊗ W_d_330, X_lov(C_7) ⊗ X_lov(C_7)⟩ = (-0.017667)^2 = +0.000312 > 0`. Pure tensor powers `W_d^⊗2` **cannot** cut off `X_lov(C_7)^⊗2`; mixed tensors `W_d ⊗ J_m` / `W_d ⊗ (I_m/m)` (giving `-0.040635 < 0`) are **mandatory**.
3. **Exact Lovász product identity isolates `W_d ⊗ W_d`:**  
   For `A_d = 3I + 3A_1` (`W_d = A_d - J_7 ∈ COP_7`), on `C_7^2`'s exact 10-IS `I_10`:  
   `u^T (A_d^⊗2 - J_49) u = u^T (W_d^⊗2) u + u^T (W_d ⊗ J_7) u + u^T (J_7 ⊗ W_d) u = (-62) + (+26) + (+26) = -10 < 0`.  
   The mixed terms are **strictly positive**; **`W_d ⊗ W_d = -62` alone kills validity**.
4. **Eigenvalue amplification:** every generator with `lambda_min < 0` amplifies under `⊗2` by `lambda_max(W)` (`2.12×` for `W_p_330`, `5.64×` for `W_d_330`, `6.74×` for `3I+3A_1-J`).
5. **Non-trivial `W_p` power inflation:** `W_p_330 ⊗ W_p_330 ∈ NN_49 ⊆ COP_49` achieves `(7/3.30)^2 = 4.499541 > vartheta(Cbar_7)^2 = 4.451747` on `Cbar_7^2`, so `W_p` stays harmless only if the dual cone `K_{mn}^*` avoids `W_p^⊗k` inflation uniformly in `k`.

---

## 3. Exact Structural Axioms & Concrete Chunk 2 Specifications

Any **surviving** `⊗`-closed, PSD-incomparable matrix cone family `{K_n}` beating `vartheta(C_7)` MUST simultaneously satisfy:
1. **Mixed-tensor (partial-contraction) axiom:** `K_m^* ⊗ CP_n ⊆ K_{mn}^*` (equivalently `X ∈ K_{mn} ⇒ (I_m ⊗ 1_n^T) X (I_m ⊗ 1_n) ∈ K_m`), closing the sign-parity cancellation on `X_lov(C_7)^⊗2`.
2. **COP-preserving bilinear tensor closure:** for all `M_1 ∈ K_m^* \ PSD_m` and `M_2 ∈ K_n^* \ PSD_n`, **not merely** `M_1 ∈ COP_m` and `M_2 ∈ COP_n`, we must have `M_1 ⊗ M_2 ∈ COP_{mn}` (equivalently, `K_m^*` must lie inside a **Kronecker-closed subcone of `COP`**, such as `NN + PSD`? — ruled out by Bucket 38 / non-PSD-cut — or a genuinely non-`PSD` **subcone of `COP` closed under `⊗`**, e.g. via completely-positive-semidefinite / polynomial-SOS / factor-width / hyperbolic representations!).
3. **Asymmetric `H_8` compliance:** any cut lowering `C_7` below `3.301694` must simultaneously lower `H_8` below `vartheta(H_8)` while keeping `Hbar_8 = 3.0`, `C_5 >= sqrt(5)`, `P_6 = 3`, and `G_27` consistent.

### Recommended Chunk 2 Micro-Problems
1. **`chunk2/beta_new_cones` (Kronecker-Closed Subcones of `COP` Strictly Incomparable with `PSD`):** Search specifically for **multiplicatively closed (`M_1, M_2 ∈ C ⇒ M_1 ⊗ M_2 ∈ C`) cones `C ⊆ COP`** that contain at least one `M ∉ PSD + NN` — specifically test: (a) **nonnegative-factorized / Parrilo `r`-SOS** dual cones (note: `K_n^{r}` is `⊗`-closed up to degree? Verify `2r` growth!), (b) **asymmetric / non-self-polar** dual pairs where `K_n` is **not** `COP`-symmetric (`C(Gbar) ⊂neq C(G)^o`), and (c) **hyperbolic / Gårding / `S_{+,k}`** cones for `k ≥ 4` (cross-feeding `Beta-Audit-NonMatrix`).
2. **`chunk2/beta_nonmatrix` (Escaping `M_1 ⊗ M_2 ∈ COP_{mn}`):** Test non-matrix / higher-order tensor & hypergraph corner families where the dual certificate is **not** a quadratic form `x^T (M_1 ⊗ M_2) x ≥ 0` on `Delta_{mn-1}`, checking directly against the `R7`/`R2` box (`C_7 ∈ [3.258841, 3.30]`, `Cbar_7 ∈ [2.121212, 2.236068]`, `H_8 ∈ [3.0, 3.30]`, `Hbar_8 = 3.0`).
