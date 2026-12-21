# p1_qi_w3 — Multi-Copy Werner–Holevo / Catalytic Resource Monotones

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`). None of the 17 evaluated monotone variants across 6 quantum-information families passed all of Gates 1–3 on the 9 Species 2 graph keys (`Kbar_2`, `Kbar_3`, `Kbar_4`, `C5`, `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`).

## Bucket Separation (Explicitly Breaking Buckets 3 and 28)
- **Closest Buckets:** `3` (Hilbert-space/PSD norm), `10` (non-self-dual cones), `28` (catalytic Haemers `>= 3.5`).
- **Breaks Bucket 28:** No matrix rank, minrk, field, or submodular dimension functional is used anywhere; all constructions are quantum resource monotones (Gross discrete Wigner/mana, stabilizer-state `RoM`/`R_g`, Werner–Holevo positive-map cones, graph-restricted swap partial-transpose trace norms, Max-Rains, and `DD`/`DD*`/`2×2-PSD` cones).
- **Breaks Bucket 3:** Replaces Hilbert-space PSD/`l2` norms with `l1`/polytope magic gauges (`RoM`, `R_g^STAB`, Gross Wigner `l1`), non-PSD Werner–Holevo positive maps `Tr(M)I + tM >= 0`, partial-transpose trace norms, and theta-body-free LP/SOCP cones (`DD`, `DD*`, `2×2-PSD`).

## Proved Exact Results
1. **Circulant Stabilizer Collapse & Exact `STAB \ DFT` Identity (`proved (written proof)` + exact numeric verification):**
   For any odd prime `p` and any vertex-transitive circulant graph `G` on `Z_p`, optimal `X_th(G)` is circulant PSD with `Tr = 1`, hence diagonal in the DFT basis (one of the `p+1` MUBs forming Gross's stabilizer polytope `STAB_p`). Therefore `X_th(G) ∈ STAB_p`, `W_Xth >= 0`, `RoM(X_th) = 1`, `R_g^STAB(X_th) = 0`, and `vartheta_{W+}(G) = vartheta(G)` identically on `C5`, `C7`, `Cbar7`.
   Moreover, deleting the DFT basis yields `S' = STAB_p \ DFT_p`, and:
   `1 + R_g^{S'}(X_th(G)) = vartheta(G)` **exactly** (upper bound via `w_S = vartheta(G)/|S'|` giving `(vartheta(G)/p) I_p ⪰ X_th`; lower bound via dual witness `Y = p |f_0><f_0|`, since `Tr(Y S) = 1` for all `S ∈ S'` and `Tr(Y X_th) = vartheta(G)`). Verified to `0.0` residual (`1e-10` rounding) on `C5`, `C7`, `Cbar7`.
2. **Graph-Restricted Swap Partial-Transpose Identity & Validity Refutation (`proved (written proof)` + `computer-assisted (exact arithmetic)`):**
   `F_G = sum_{i ~ j or i=j} |i,j><j,i|` satisfies `F_{G ⊠ H} = F_G ⊗ F_H` and `||(F_G)^{T_B}||_1 = ||I + A_G||_1` (checked on `C7` to machine precision). The normalized ratio `||I + A_G||_1 / ||I + A_G||_∞` is strictly multiplicative, breaks `E`-vs-`Ebar` symmetry (`C7 = 3.402584`, `Cbar7 = 2.397584`, `C7*Cbar7 = 8.1580`), passes Gates 1 & 2 on the 9 keys, and gives `75/11 = 6.818182` on `G27`, **but** is refuted as an `alpha(G)` upper bound by `K_10 ⊔ Kbar_2` (`alpha = 2`, spectrum `{10, 1, 1, 0^9}`, ratio `12/10 = 1.2 < 2`).
3. **2-Copy Bijection Log-Negativity Ceiling (`computer-assisted (exact arithmetic)` + `proved (written proof)`):**
   For `LN_2(G) = max ||Y^{T_B}||_1` over `Y ⪰ 0, Tr(Y) = 1, Y_{E(G⊠G)} = 0`, any partial-bijection independent set `M` gives `exp(LN_2) >= |M|`. Thus `C5` (`{(t, 2t mod 5)}`) gives `LN_2 >= 5 = vartheta(C5)^2`, `C7` (`{(t, 2t mod 7)}`) hits the ceiling `LN_2(C7) = 7`, and `Cbar7` has max partial-bijection independent set `4 <= vartheta(Cbar7)^2 = 4.451747` (massive `E`-vs-`Ebar` asymmetry). Taking `sqrt(LN_2)` fails Gate 1 validity on `Kbar_m` (`sqrt(m) < m`).
4. **Theta-Body-Free `DD` / `DD*` / `2×2-PSD` Exact Collapse (`proved (written proof)` + numeric verification):**
   - `DD_primal_LP <= 2` for every graph (fails `Kbar_3 = 2 < 3`).
   - `DD_star_dual_LP = 1` identically (set `B_ij = (B_ii+B_jj)/2`).
   - `DD_dual_LP = 1 + Δ(G)` on all 9 keys (`Kbar_m = 1`, `C5 = 3`, `C7 = 3`, `Cbar7 = 5`, `C5_sq = 9`, `C7_sq = 9`, `C7_x_Cbar7 = 15`, `G27 = 11`); multiplicative because `1 + Δ(G ⊠ H) = (1 + Δ(G))(1 + Δ(H))`, but fails `Kbar_m` validity (`1 < m`).
   - `two_by_two_PSD_SOCP = 1 + (n - 1 - d)` on regular graphs (by AM-GM, attained uniformly); fails strong-product submultiplicativity (`C5_sq = 17 > 9`, `C7_sq = 41 > 25`, `C7_x_Cbar7 = 35 > 15`).

## Numerical Results (`script.py` -> `output.json`)
All runs executed under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (exit 0, runtime `1m26s`, tolerance `1e-7` in `check_gates`).

| Family | `Kbar_2` | `Kbar_3` | `Kbar_4` | `C5` | `C7` | `Cbar7` | `C7·Cbar7` | G1 | G2 | G3 | SymBrk |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|:---:|:---:|
| `WH_dual_t=1` | 1.000 | 1.000 | 1.000 | 1.2060 | 1.1387 | 1.2897 | 1.4686 | F | F | F | YES |
| `WH_dual_t=2` | 1.000 | 1.000 | 1.000 | 1.3532 | 1.2466 | 1.5150 | 1.8887 | F | F | F | YES |
| `WH_dual_t=5` | 1.000 | 1.000 | 1.000 | 1.6180 | 1.4625 | 1.9657 | 2.8748 | F | F | F | YES |
| `WH_primal_t=1` | 4.000 | 9.000 | 16.000 | 8.4164 | 19.5413 | 9.8793 | 193.0553 | F | P | F | YES |
| `WH_primal_t=2` | 3.000 | 6.000 | 10.000 | 5.3262 | 11.4295 | 5.9946 | 68.5156 | F | P | F | YES |
| `WH_primal_t=5` | 2.400 | 4.200 | 6.400 | 3.4721 | 6.5624 | 3.6638 | 24.0433 | F | P | F | YES |
| `swap_PT_l1_norm` | 2.000 | 3.000 | 4.000 | 7.4721 | 10.2078 | 11.9879 | 122.3697 | P | P | F | YES |
| `K_l1_over_linf` | 2.000 | 3.000 | 4.000 | 2.4907 | 3.4026 | 2.3976 | 8.1580 | P | P | F | YES |
| `Kbar_l1_over_linf` | 1.000 | 1.000 | 1.000 | 2.4907 | 2.3976 | 3.4026 | 8.1580 | F | P | P | YES |
| `mc_Xth_log_negativity_exp` | 2.000 | 3.000 | 4.000 | 2.2361 | 3.3177 | 2.1099 | 7.0000 | P | P | F | no |
| `opt_diag_LN_nonneg_Schrijver` | 2.000 | 3.000 | 4.000 | 2.2361 | 3.3177 | 2.1099 | 7.0000 | P | P | F | no |
| `inv_purity_Xth` | 1.000 | 1.000 | 1.000 | 2.8346 | 2.7549 | 4.3318 | 11.9335 | F | P | P | YES |
| `DD_dual_LP` | 1.000 | 1.000 | 1.000 | 3.0000 | 3.0000 | 5.0000 | 15.0000 | F | P | P | YES |
| `DD_star_dual_LP` | 1.000 | 1.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | F | F | F | YES |
| `DD_primal_LP` | 2.000 | 2.000 | 2.000 | 2.0000 | 2.0000 | 2.0000 | 4.0000 | F | F | F | YES |
| `two_by_two_PSD_SOCP` | 2.000 | 3.000 | 4.000 | 3.0000 | 5.0000 | 3.0000 | 15.0000 | F | P | F | YES |
| `asym_l1_coherence_Xth_kron` | 1.825 | 2.615 | 3.390 | 2.4455 | 3.4028 | 2.3444 | 7.9775 | F | P | F | YES |

Additional numerical diagnostics (in `output.json`):
- **Optimal independent-set magic:** `C5` (`W_l1 = 1.647214`, `RoM = 4.236068`, `R_g = 1.000000`), `C7` (`W_l1 = 2.008742`, `RoM = 5.753977`, `R_g = 1.757940`), `Cbar7` (`W_l1 = 1.641994`, `RoM = 5.493959`, `R_g = 1.000000`).
- **Higher-power optimal codes:** `C5^2` linear 5-set is stabilizer (`W_l1 = 1.000000`), whereas `C5^4` nonlinear keyed-flat 25-set is strictly magic (`W_l1 = 3.588854`), and verified `C7^2` 10-set `[(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]` has `W_l1 = 4.516264` (`W_neg = 1.758132`).
- **Max-Rains on `X_th^MC`:** Verified equal to `LN_mc = vartheta(G)` on `Kbar_2` (`2.000000`), `Kbar_3` (`3.000000`), `C5` (`2.236068`), with `tau = X_th^MC` upper bound `3.317667` (`C7`) and `2.109916` (`Cbar7`).
- **Catalytic check:** No tested family reduced `sqrt(phi(C7_sq))` or `phi(C7_x_Cbar7)/phi(Cbar7)` below `vartheta(C7)` while remaining valid on `Kbar_m` (only invalid `asym_l1_coherence_Xth_kron` dropped `3.4028 -> 3.0126 -> 2.7020`, reflecting its `Kbar_m < m` failure).

## What Was Killed & Why
- **Circulant Gross Wigner / `STAB_p` / `STAB_p \ DFT_p`:** Collapses back to `vartheta(G)` (cannot beat Gate 3).
- **Werner–Holevo positive-map cones `K_WH(t)`:** Dual fails `Kbar_m` (`= 1.0` at `B = J_m`); primal relaxes PSD so fails submultiplicativity and inflates above `vartheta(G)` (`19.5413` on `C7` at `t=1`).
- **Swap PT `l1` / normalized `||I+A||_1/||I+A||_inf`:** First is too loose (`C7 = 10.2078`); second fails general `alpha(G)` validity (`K_10 ⊔ Kbar_2` gives `1.2 < 2`) and fails Gate 3 (`C7 = 3.4026`).
- **MC Log-Negativity & Max-Rains:** Collapse identically to `vartheta(G)` / Schrijver `vartheta'(G)`.
- **2-Copy Bijection `LN_2(G)`:** Hits `5` on `C5` and `7` on `C7` (`sqrt(LN_2(Kbar_m)) = sqrt(m) < m`).
- **Theta-body-free `DD`, `DD*`, `2×2-PSD`, asymmetric `l1`-coherence:** Respectively capped at `2`, collapsed to `1`, collapsed to `1 + Δ(G)` (fails `Kbar_m`), fails submultiplicativity (`C7_sq = 41 > 25`), or fails `Kbar_m` validity (`1.825 < 2`).
