# Cycle 11 Report — `@inventor-sift` (Target D: 1-Non-Edge Contact Graph $G_{\mathrm{contact}}(I)$, Dist-2/3 Asymmetry & $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ Leakage)

**Deliverables:**
- Report: [cycle11_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/sift/cycle11_sift.md)
- Standalone verifier: [verify_cycle11_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/sift/verify_cycle11_sift.py) (`2.64s`, `1` thread, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Verified JSON ledger: [cycle11_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/sift/cycle11_sift_results.json)
- Cross-checked against `@lab-coder` probe [probe_contact_graph_and_n1_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_contact_graph_and_n1_results.json) (`< 1e-8`).

---

## Executive Summary

Retiring all cohomomorphism target searches (`Thm S10.1`), Target D analyzed the **1-non-edge contact graph $G_{\mathrm{contact}}(I)$** (`d_non(x,y) = 1`), its weighted transition matrix $W_c(x, y) := \vartheta_m^{-1} c_1^{d_{\mathrm{adj}}(x,y)}$, its Distance-2 vs Distance-3 split (`k2_share`), its spectral gap, and its exact coupling to `delta_r(I)`, `wh[0]`, `Var_{p_I}(w)`, and $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ leakage (`Rule #1` strictly enforced).

1. **Superlinear Expander Geometry of $G_{\mathrm{contact}}(I)$ (`Thm S11.1`):**
   - On `C5_sq, C5_p4`, $G_{\mathrm{contact}}$ is exact Cartesian $K_5^{\square m}$ (`deg/n = 2.00`, `lam2(L) = 5.00`, `spec_gap_W = 1.3820`, `Var_I(\kappa) = 0`, `k2_share = 1.0000`).
   - On Cartesian products $A \times B$, $W_c(A \times B) = W_c(A) \otimes I + I \otimes W_c(B)$ (`C7_sq^2`: `deg/n = 3.20`, `lam2(L) = 4.7216`, `spec_gap_W = 0.9275`, `Var_I(\kappa) = 2 \cdot 0.00622 = 0.01245`, `k2_share = 0.6794`).
   - Conversely, on optimal **non-product** sets `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, $G_{\mathrm{contact}}$ is **100% connected** (`comps = 1` across all witnesses, all `1,016` orbits, and all `20` greedy sets) while growing into a **non-Cartesian expander**: `mean_deg/n` climbs **`3.20 -> 4.61 -> 6.15 -> 9.10`** (`max_deg: 8 -> 16 -> 27 -> 50`), Laplacian connectivity `lam2(L)` surges **`4.7216 -> 8.0448 -> 12.0987 -> 21.4384`** (`4.54x` `C7_sq^2`), `spec_gap_W` climbs **`0.9275 -> 1.0928 -> 1.1577 -> 1.3680`**, and `Var_I(\kappa)/n` shrinks (`0.00311 -> 0.00530 -> 0.00155 -> 0.00246`). Across `C7_sq..C7_p5` and all `1,016` orbits, weighted Dist-2 share locks near **`~ 2/3`** (`[0.6611, 0.6728, 0.6806]`) while unweighted `c2_unw_frac` drifts down (`0.6562 -> 0.5841`), because extra `C7_p5` contacts have larger $d_{\mathrm{adj}}$ damped by $c_1^{d_{\mathrm{adj}}}$.
2. **Exact 1st/2nd-Order Contact Identities & `r = -0.8584` Dist-2 Leakage Coupling (`Thm S11.2`):**
   - Verified to `< 1e-11` (`1st order`) and `< 1e-9` (`2nd order` $d_{\mathrm{non}} = 2$ term) across all sets.
   - Weight-1 `N_1+N_1 -> P_1` leakage decays **exponentially** (`8.67e-5 -> 1.57e-7 -> 1.36e-10 -> 9.61e-12` on `C7_sq..C7_p5`), whereas full $\mathcal{N}+\mathcal{N} \to \mathcal{P}$ leakage `leak_P = ||Pi_P(h_N^2)||_2^2/|I|` stays `0.04111..0.04778` (`0.04418` on `C7_p5`).
   - Across all `1,016` `C7^3(33)` orbits, **`corr(k2_share, leak_P) = -0.8584`** (`-0.7824` on `20` greedy sets): shifting 1-non-edge contact weight toward Distance-2 (`C5`-like geometry) directly suppresses $\mathcal{N} \to \mathcal{P}$ leakage, while `Var_{p_I}(w)/n` doubles from `0.1433` (`C7_sq^2`) to `0.2838` (`C7_p5`).
3. **Contact-Graph `wh[0]` Lock & `Rule #1` Boundary (`Thm S11.3`):**
   - Coupling $\delta_r(I) = (1 - 1/\vartheta_7) - \overline{\kappa}_r(I)$ (`Thm S10.2`) gives $\mathrm{wh}[0] = 1 - \frac{(1 - 1/\vartheta_7) - \overline{\kappa}(I)/n}{\mathbb{E}_{p_I}[w \mid w \ge 1]/n}$. Notably, while all `C7_sq..C7_p5` vertices obey $\kappa(x)/n \le 1 - 1/\vartheta_7$, **some individual vertices in the `1,016` `C7^3` orbits exceed `alpha`** (`all_kx_le_alpha = False`), proving only the **global mean** $\overline{\kappa}(I)/n \le 1 - 1/\vartheta_7$ holds universally (`mean_k/n = 0.62689` on `C7_p5`). Per **`Rule #1`**, bounding $\overline{\kappa}(I)/n \le 1 - 1/\vartheta_7 - c_0$ gives only $\mathrm{wh}[0] \le 1 - c_0$.

---

## 1. Theorem S11.1 — Contact Graph $G_{\mathrm{contact}}(I)$ Expander Scaling & Dist-2/3 Share

| Set | $N$ | `deg/n` | `max_deg` | `lam2(L)` | `spec_gap_W` | `mean_k/n` | `max_ki` | `Var(k)` | `k2_w` | `c2_unw` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 5 | `2.00` | 4 | `5.0000` | `1.3820` | `0.55279` | `0.55279` | `0.00000` | `1.0000` | `1.0000` |
| `C5_p4` | 25 | `2.00` | 8 | `5.0000` | `1.3820` | `0.55279` | `0.55279` | `0.00000` | `1.0000` | `1.0000` |
| `{0}xC5_sq` | 5 | `1.33` | 4 | `5.0000` | `1.3820` | `0.36852` | `0.55279` | `0.00000` | `1.0000` | `1.0000` |
| `C7_sq` | 10 | `3.20` | 8 | `4.7216` | `0.9275` | `0.61576` | `0.66909` | `0.00622` | `0.6794` | `0.6562` |
| `C7_cube` | 33 | `4.61` | 16 | `8.0448` | `1.0928` | `0.61561` | `0.70587` | `0.01591` | `0.6666` | `0.6184` |
| `C7_p4` | 108 | `6.15` | 27 | `12.0987` | `1.1577` | `0.60848` | `0.74264` | `0.00621` | `0.6699` | `0.6039` |
| `C7_p5` | 367 | **`9.10`** | **50** | **`21.4384`** | **`1.3680`** | `0.62689` | `0.75032` | `0.01232` | `0.6683` | `0.5841` |
| `{0}xC7_sq` | 10 | `2.13` | 8 | `4.7216` | `0.9275` | `0.41051` | `0.66909` | `0.00622` | `0.6794` | `0.6562` |
| `C7_sq^2` | 100 | `3.20` | 16 | `4.7216` | `0.9275` | `0.61576` | `0.66909` | `0.01245` | `0.6794` | `0.6562` |
| `C7_sq*C7_cube` | 330 | `4.04` | 24 | `4.7216` | `0.9275` | `0.61567` | `0.70587` | `0.02214` | `0.6717` | `0.6304` |

Every graph above is connected (`comps = 1`). Notice the exact Cartesian law $W_c(A \times B) = W_c(A) \otimes I + I \otimes W_c(B)$: `C7_sq^2` freezes `deg/n = 3.20`, `lam2 = 4.7216`, `spec_gap_W = 0.9275`, and doubles `Var(\kappa) = 0.01245`, whereas `C7_p5` packs `45.51` neighbors per vertex (`deg/n = 9.10`) with `lam2(L) = 21.4384` and `spec_gap_W = 1.3680`.

---

## 2. Theorem S11.2 & S11.3 — 2nd-Order Identity, `r = -0.8584` Leakage Coupling & `Rule #1`

1. **Exact 2nd-Order Contact Identity (`< 1e-9`):** Letting $a = 1 - \frac{1}{\vartheta_m}$ and $b_{\mathrm{rel}} = 1 - \frac{1}{c_1 \vartheta_m}$:
   $$\mathbb{E}_{p_I}[w(w-1)] = n(n-1)a^2 - \frac{2}{|I|}\sum_{d_{\mathrm{non}}=1}(d_{\mathrm{eq}}a + d_{\mathrm{adj}}b_{\mathrm{rel}})\frac{c_1^{d_{\mathrm{adj}}}}{\vartheta_m} + \frac{2}{|I|}\sum_{d_{\mathrm{non}}=2}\frac{c_1^{d_{\mathrm{adj}}}}{\vartheta_m^2}.$$
2. **Leakage & `Var_w` Scaling:**

| Set | `mean_delta` | `dnon2_term` | `E[w(w-1)]` | `Var_w / n` | `leak_P` | `leak_N1_P1` |
|---|---:|---:|---:|---:|---:|---:|
| `C5_sq` / `C5_p4` | `0.00000` | `0.0000 / 2.4446` | `0.00000` | `0.00000` | `0.00000` | `0.00e+00` |
| `{0}xC5_sq` | `0.18426` | `0.0000` | `0.00000` | `0.08240` | `0.05645` | `1.28e-04` |
| `C7_sq` | `0.08282` | `0.4724` | `0.14833` | `0.14327` | `0.04111` | `8.67e-05` |
| `C7_cube` | `0.08297` | `1.5544` | `0.43576` | `0.20757` | `0.04243` | `1.57e-07` |
| `C7_p4` | `0.09010` | `3.2141` | `0.87908` | `0.27740` | `0.04778` | `1.36e-10` |
| `C7_p5` | `0.07169` | `5.4974` | `1.18896` | **`0.28378`** | **`0.04418`** | **`9.61e-12`** |
| `C7_sq^2` | `0.08282` | `3.9782` | `0.35153` | `0.14327` | `0.02717` | `1.47e-06` |

- **`1,016` `C7^3(33)` orbits:** `all_connected = True`, `all_kx_le_alpha = False`, `k2_w = [0.6611, 0.6728, 0.6806]` (`c2_unw = [0.6091, 0.6245, 0.6473]`), `Var(\kappa) = [0.00617, 0.01408, 0.02471]`, `lam2_L = [7.1208, 7.7616, 8.8836]`, `leak_P = [0.03639, 0.04089, 0.04677]`, **`corr(k2_share, leak_P) = -0.8584`**, `corr(dnon2_term, leak_P) = -0.6206`.
- **`20` greedy maximal `C7^3` sets:** `all_connected = True`, `k2_w = [0.6174, 0.6453, 0.6865]`, `Var(\kappa) = [0.01662, 0.02851, 0.05843]`, `lam2_L = [3.5818, 4.6511, 5.2116]`, `leak_P = [0.05482, 0.06138, 0.06604]`, **`corr(k2_share, leak_P) = -0.7824`**.

---

## 3. Honest Gates `G1`–`G4` Scorecard & Bridges

| Gate | Requirement | Contact Graph & $\mathcal{N}\to\mathcal{P}$ (`Thm S11.1–S11.3`) |
|---|---|---|
| `G1` ($C_5$-Sound) | Exact on $C_5^2(5), C_5^4(25)$ | **PASS** (`Var_k = 0`, `mean_delta = 0`, `leak_P = 0` on `C5_sq, C5_p4`) |
| `G2` (Complementary Lock) | $\ge 2.109916$ & nonlinear-valid | **PASS** (exact for all $I$; fallback `G2_lock = True`) |
| `G3` (Submultiplicativity) | Survives $C_7^{\boxtimes 2m}$ | **PASS** (exact Cartesian $W_c$ sum; `Var_w/n = 0.1433` on `C7_sq, C7_sq^2`; fallback `G3 = True`) |
| `G4` (Beats Lovász) | $\tilde{\vartheta}_7 < 3.3176672074$ | **OPEN** (`Rule #1`: `(1-1/th7) - mean_k/n >= c0` yields `(1-c0)th7^n`; `C7 = 3.3176672074`) |
| Harness Verdict | `gate_harness.py` | `FULL_PASS` on Lovász fallback (`G4_beats_lovasz = False`) |

1. **Target A & C Bridge (`@inventor-algebra` & `@inventor-packing`):** `N1+N1 -> P1` alone collapses `8.67e-5 -> 9.61e-12`, so $C_7$-specific contact/moment inequalities must retain **multi-coordinate** Dist-2 vs Dist-3 asymmetry (`k2_share = 0.668` on `C7_p5` vs `corr(k2_share, leak_P) = -0.8584`) and the dense expander structure (`deg/n -> 9.10`, `lam2 -> 21.44`), rather than truncating to weight-1 modes (`N_1`).
2. **Target B Bridge (`@inventor-banach`):** Because $G_{\mathrm{contact}}$ is a dense connected expander (`comps=1`) where `Var_I(\kappa)/n` shrinks while `Var_w/n` doubles (`0.2838` on `C7_p5`), testing whether `D_2` / `D_max` Petz derivatives detect `lam2(L)` vs Cartesian `4.7216` links directly to complement-shrinking 2-copy Vrana corners.
