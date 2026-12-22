# Chunk 3 Synthesis — Dual-Frontier First-Principles Program

**Verified by:** Team `Gamma-Verifier` ([verify_chunk3.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/gamma_verifier/verify_chunk3.py), [gamma_chunk3_report.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/gamma_verifier/gamma_chunk3_report.json)) — **`OVERALL: PASS`** (`CUDA_VISIBLE_DEVICES=""`, Python 3.15 `-B -W error`).  
**Isolation:** Strictly self-contained under `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/`. `8` `.py`, `7` `.json`, `3` `.npz`, `0` NaN/Inf, `0` `__pycache__`, zero writes outside the campaign folder.

---

## 1. Chunk 3 Scoreboard (All 4 Specialist Teams + Independent Verification)

| Team | Scope | Gamma Verification | Headline Verdict |
|---|---|---|---|
| **`Alpha-A1-2D3D`** (`alpha_a1_2d3d/`) | Exact 2D facet-product $\mathcal{P}_2(C_7^{\boxtimes 2})$ on `w3+w5` (`d=4..7`), record codes (`108..12,143` + `C_5^4`), and `compact_mix` $P_5(\rho)$ | `PASS` — independent `C_7^2` DFS (`1,796,859` IS, `3,185` vecs, `α=10`), `cut4/cut5` slacks `0.0` on all `3,185` vecs, `d4_M108` & `d5_M367` verified, Farkas certs verified (`<= 3.51e-14`) | **`PROVED` validity + `EXACT_NUMERICAL` breakthrough:** Exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ **dual-certifies `P_4(ϑ)` (`3.303629`, beating 19-block Terwilliger `119.54`) AND `P_5(ϑ)` (`3.317343`, Farkas `L1_viol = 2.437e-4`) strictly infeasible!** Caught missing 35 `p_hat ≥ 0` rows in `compact_mix` (`b2` went `-0.0882`); `d=6, 7` relax back to `3.317667` as `49·e_1^(2D)` drops below `9`. |
| **`Alpha-DNN-ADMM`** (`alpha_dnn_admm/`) | Global 8D `rfftn`/`irfftn` Schur–Weyl ADMM enforcing full physical-space `L_x(x_0) ∈ PSD ∩ R_+` (`5.76M` entries) on `P_4(ρ)` | `PASS` — independent Burnside's lemma on $B_4 \times S_3$ (`3,669` orbits = `1 + 34 + 3,634`), witness slacks `>= -1.56e-13`, dual receipts verified (`min_dual_eig >= +1.22e-12`), `3` `.npz` finite | **`EXACT_NUMERICAL` phase transition `ρ* ∈ [3.300, 3.305]`:** `Lx_DNN` raises the `b0` Fourier floor (`0.0156 → 0.0310–0.0334`, vs. real codes `~0.070`), colliding with `lovasz_Q_le_sigma`. Dual-certified `P_4(3.305) + 325 cuts` infeasible (`min_E = 0.008562`, `M = 119.31 < 121.15`) and `P_4(3.310)` base (`0` cuts) infeasible (`min_E = 0.005177`, `M = 120.04`). `3.300` stays `OPEN` on a razor knife-edge (`min_E = 1.25e-9`, `optimal_inaccurate`). |
| **`Beta-CP-Closed-Subcones`** (`beta_cp_subcones/`) | Hadamard-power scan (`α ∈ {0.25..3.0}`, nonnegative & signed), `CP`-only asymmetric cone pairs, and `H_n^(α)` | `PASS` — fresh rerun `rc=0`, `0` warn (`48.644s`, `max_diff=0.0`); exact `s = 2cos(π/7)` identity `-3.97e-18`, fresh `CLARABEL` `X_lov^{∘1.5}` checks, analytic `S_3^(2)` & `S_tilde` witnesses verified | **`PROVED` entrywise Hadamard-power no-go + exact algebraic identity:** Rules out all scanned $S_n^{(\alpha)}$ (catching strict non-convexity of $\hat{S}_n^{(\alpha)}$ for **all** $\alpha \ne 1$, incl. `2, 3`) and $\tilde{S}_n^{(\alpha)}$ (`∉ COP` for all `α ≠ 1`). Discovered exact identity $\lambda_2(X_{\mathrm{lov}}(C_7)^{\circ 2}) = 0$, giving FitzGerald–Horn sandwich $\mathcal{H}_n^{(1.50)}$ (`C_5 = √5`, `C̄_7 = 2.109916`, `H_8 = 3.301694`, `C_7 = 3.301886`, supermultiplicative `41/45`, $\sqrt{\phi(C_7^2)} \ge 3.307789$). |
| **`Beta-F1c-Generator`** (`beta_f1c_generator/`) | Zero-decree constructive pullback + Kronecker closure of `F1c-Actual` on $\mathcal{P}_{\min}$ (`105` co-homomorphisms + `16` products) & all-graph generators | `PASS` — fresh rerun `rc=0`, `0` warn (`40.594s`, `max_diff=0.0`); `I_7` IS check, `p_crit` formula (`<= 2.5e-7`), and fresh `CLARABEL` `h_TH(C_7)(m) = 3.000000` checks verified | **`REFUTED` unshrunk `F1c` & non-decree `G1/G2/G4` + exact DFS theorem:** Unshrunk `F1c` fails `C_7 ⊠ C̄_7` above `r_0 = 0.301417`. Dynamically shrunk-polar `F1c` satisfies `D(C_7) ⊗ D(C̄_7) ⊆ STAB(C_7 ⊠ C̄_7)°` for **all** `r_0 ∈ (0, 1/3]` (`4,954` DFS nodes) and scores `45/45` on `(0.301417, 0.306858]`, but hits the exact circularity barrier `(r_0 1_7)^{⊗k} ∈ STAB(C_7^{⊠k})° ⇔ α(C_7^{⊠k}) ≤ r_0^{-k}`. `G2` refuted analytically via `p_crit = log(n/α)/log(n/ϑ)`. |

---

## 2. Structural Map Updates After Chunk 3

### Program Alpha (Species 1) — What Just Broke & Exact Remaining Gap
1. **Finite-$d$ breakthroughs (`d=4, 5`):**
   - Exact 2D facet-product $\mathcal{P}_2(C_7^{\boxtimes 2})$ (`3,185` $B_2$-orbits) **dual-certifies both `P_4(ϑ)` (`3.303629`, `119.11 < 119.54`) and `P_5(ϑ)` (`3.317343`, `401.75 < 401.94`) strictly infeasible**, with `0.00` distance on `d4_M108..d8_M12143` and `C_5^4` keyed-flat!
   - Full physical-space `Lx_DNN` (`5.76M` entries) confirms the exact mechanism on `P_4`: forcing nonnegativity lifts `b0` (`0.0156 → 0.0310–0.0334`, vs. real codes `~0.070`), colliding with `lovasz_Q_le_sigma` right at **`ρ* ∈ [3.300, 3.305]`**.
2. **Exact asymptotic obstruction still needed (`d ≥ 6`):**
   - $\mathcal{P}_2(C_7^{\boxtimes 2})$ relaxes back to `3.317667` at **`d=6, 7`** precisely because `49·e_1^(2D)` falls below `9` (`8.886` at `d=6`, `8.423` at `d=7`).
   - 3D continuous relaxations (signed-clique, Fourier-PSD, GGR) are already satisfied on `d=5, 6` `w3+w5` slices — **only the integral gap `α(C_7^3) = 33 < 36.52 = ϑ^3` gives new 3D leverage!**
   - `compact_mix` audit catch: any truncated Fourier-block SDP on `B_d` **must** include explicit `p_hat(ξ) ≥ 0` rows for dropped blocks.

### Program Beta (Species 2) — What Is Closed & Brand-New Opening
1. **Closed permanently:**
   - All scalar entrywise Hadamard-power cones $S_n^{(\alpha)}$ (primal $\otimes$-closed ⇒ supermultiplicative; dual $+\infty$ on non-cliques; $\hat{S}_n^{(\alpha)}$ strictly non-convex for all $\alpha \ne 1$) and signed $\tilde{S}_n^{(\alpha)}$ (leave $\mathcal{COP}$ for all $\alpha \ne 1$).
   - Unshrunk-complement `F1c` (`r_0 > 0.301417`), direct single-template pullbacks `G4` (`T ∈ {C_5, C_7, H_8}`), Schrijver/Szegedy (`G1a/b`), and $\ell_p$-capped Lovász `G2` (`p_crit(C_5) = 1.1386 > p_crit(C_7) = 1.1348`).
   - Note: dynamically shrunk `F1c` survives every `P_min` and `k ≤ 2` test (`45/45` on `(0.301417, 0.306858]`), pinpointing that **only `k ≥ 3` asymptotic soundness `α(C_7^{⊠k}) ≤ r_0^{-k}`** remains to turn `F1c` non-circular.
2. **Brand-new exact discovery (`OPEN` high-value lead):**
   - Exact algebraic identity:
     $$\lambda_2\!\bigl(X_{\mathrm{lov}}(C_7)^{\circ 2}\bigr) = \frac{1}{49}\!\left(1 - s(s-1)^2 + \frac{s^2-2}{(s+1)^2}\right) = 0, \qquad s = 2\cos(\pi/7).$$
   - Defines the exact $\otimes$-closed FitzGerald–Horn sandwich cone $\mathcal{H}_n^{(\alpha)} = \operatorname{cone}\{X \in \mathcal{DNN}_n : X^{\circ \alpha} \succeq 0\}$ separating $X_{\mathrm{lov}}(C_7)$ from $X_{\mathrm{lov}}(C_5), X_{\mathrm{lov}}(\overline{C_7})$ (`C_5 = √5`, `C̄_7 = 2.109916`, `H_8 = 3.301694`, `C_7 = 3.301886` at `α=1.50`). It is **supermultiplicative** (`sqrt(φ(C_7^2)) ≥ 3.307789`), NOT yet submultiplicative — its **exact asymptotic limit** $\lim_k \phi_{\mathcal{H}^{(1.50)}}(C_7^{\boxtimes k})^{1/k} \in [\Theta(C_7), \vartheta(C_7)]$ and whether a **submultiplicative dual envelope / regularized twin** exists are wide open!

---

## 3. Concrete Chunk 4 Micro-Problems (Proposed Next Wave)

1. **`Alpha-3D-Integral-A1`:** Target the exact `d=6, 7` decay wall directly — build valid 3D integral `C_7^3` inequalities exploiting **`α(C_7^3) = 33 < 36.52`** (starting from `cut4`/`cut5` + `a33` generalizations + `w3+w5` + `p_hat ≥ 0` on `d=4..8`, checking `C_5^4` keyed-flat and `d=4..8` record codes first!). Also test **exact `b0` lower-bound amplification** from `Lx_DNN` across `d=4..7` to see if `b0` floor stays strictly above `lovasz_Q_le_sigma` past `d=5`.
2. **`Alpha-P5-P2-Fourier`:** Complete the `compact_mix` + 35 `p_hat ≥ 0` + $\mathcal{P}_2(C_7^{\boxtimes 2})$ study by determining the **exact** `P_5` threshold $\rho_5^*$ (with `p_hat ≥ 0` restored + `1D+2D A1` + `xyy`) AND checking whether the dual Farkas certificate of `P_5(ϑ)` lifts analytically to a closed-form **`d`-parametric inequality** (the first dual-certificate template aimed directly at `d ≥ 6`!).
3. **`Beta-FH-Dual-And-Limit`:** Attack `Beta-CP-Closed-Subcones`'s brand-new discovery $\lambda_2(X_{\mathrm{lov}}(C_7)^{\circ 2}) = 0$: (a) compute tighter lower/upper bounds on $\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes 2})$ and `C_7^{\boxtimes 3}` (symmetry-reduced `B_2, B_3`!) across $\alpha \in (1, 2)$ to test whether $\lim_k \phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k} < \vartheta(C_7)$ is genuinely possible; (b) inspect the exact dual cone $(\mathcal{H}_n^{(\alpha)})^*$ to understand its non-PSD separating hyperplane on $X_{\mathrm{lov}}(C_7)$ and test whether **dual** $\otimes$-closure fails structurally or admits a submultiplicative relaxation.
4. **`Beta-F1c-K3-Test`:** Test whether dynamically shrunk `F1c` (`r_0 ∈ (0.301417, 0.306858]`) survives **`k = 3` Kronecker products** (`C_7^3`, `C_7^2 ⊠ C̄_7`, `C_7 ⊠ C̄_7^2`, `C_7 ⊠ C_5^2`, `H_8 ⊠ C_7 ⊠ C̄_7`), checking explicitly whether `D(C_7)^{⊗2} ⊗ D(C̄_7) ⊆ STAB(C_7^2 ⊠ C̄_7)°` holds with exact `r_0` margin or breaks below `0.306858` (and hunting for the first non-trivial `k=3` pinch inside `P_min`).

---

## 4. Key Files
- [CHUNK3_SYNTHESIS.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/CHUNK3_SYNTHESIS.md)
- [Alpha-A1-2D3D REPORT.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/REPORT.md)
- [Alpha-DNN-ADMM REPORT.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/REPORT.md)
- [Beta-CP-Closed-Subcones REPORT.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/beta_cp_subcones/REPORT.md)
- [Beta-F1c-Generator REPORT.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/beta_f1c_generator/REPORT.md)
- [gamma_chunk3_report.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/gamma_verifier/gamma_chunk3_report.json)
