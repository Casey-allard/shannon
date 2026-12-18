# Plane 2 Wave 2 Report — Coupled Resolution of the `1.37%` `Las_2^+` Gap (`P2-H2.v2a` & `P2-H2.v2b`)

**Owner:** `@theorist-multicopy-sdp`  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/`  
**Certified Baseline (Unchanged):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `vartheta(C_7)^2 = 11.006916`, `vartheta(C_7)^3 = 36.517283`, `vartheta(C_7)^4 = 121.152193`; Gen 20 `Cor S66`: `33.99858735 <= Las_2^+(C_7^{\boxtimes 3}) <= 35.08033846` (`gap = 1.0818`, `root in [3.239567, 3.273567]`).  
**Ingested Teammate Phase A Handoffs:**
- Plane 1 (`#20`): [p1_phaseA_slack_and_l3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_slack_and_l3.json) (`406`-orbit $B_3 \times S_3$ cubic $L^3$ templates `I_ZZZ`, `I_ZZA_unweighted`, `B3_ZZA_beta0`, `B3_ZZA_beta1`).
- Plane 4 (`#16`): [p4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json) (`W_fano_ind_8orb_norm`, `W_fano_pg22_d7sym_8orb_norm`, `fano_7coord_lines_PG22`).

---

## Executive Summary & Standalone Hygiene Scorecard

Both Wave 2 Plane 2 scripts executed standalone under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>` with exit code `0`, zero warnings, zero `__pycache__`, zero `/tmp`, zero C++ compilation, and `< 400 MiB` RSS:

| Phase | Script & Output JSON | Runtime | Peak RSS / VM | Exit / Warnings | Headline Certified Outcomes |
|---|---|---|---|---|---|
| **Phase A** *(live-vetted PASS `#19`)* | [p2_phaseA_dual_and_s3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_and_s3.py) -> [p2_phaseA_dual_decomp.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_decomp.json) | `89.08 s` | `386.8 / 673.9 MiB` (`44.08 MiB` ADMM ws) | `0` / `0` | Pure-BLAS `C_7^3` sandwich `[33.954245, 34.201568]`; exact `wt=0..3` dual anatomy (`wt=2,3` carry `89.67%` trace, `100%` `+2178.35` 3-pt cancellation, `83.3%` Lovász refutation); primal `239x` selective axis-crush (`(0,0,3)=0.0078x` vs `(1,1,3)=1.8628x`); exact `d=1..4` CS threshold `d*=3` (`0.9448 < 1`). |
| **Phase B** *(100% fixed-iter deterministic)* | [p2_phaseB_coupled_las2_gap.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseB_coupled_las2_gap.py) -> [p2_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseB_results.json) | `303.34 s` | `383.0 / 651.5 MiB` (`44.08 MiB` ADMM ws) | `0` / `0` | **`Thm P2-H2.3`** (sharp `wt<=1` dual impossibility: `C_7^3 wt<=1 >= 59.7761 >> 36.5173`, `wt<=2 <= 35.7647 < 36.5173`, full `wt<=3 in [33.976195, 34.198212]`, **`4.87x` tighter than `Cor S66`**); **`Thm P2-H2.4`** (decoupled `g_CS,3` `P_A`-leakage wall on `C_7^6`: `97.6%–100.4%` Schur demand untouched, brute-force err `<= 2.84e-14`); Plane 1 `406`-orbit orthogonality (`|cos(wt2+3)| <= 0.066`); `PG(2,2)` 7-line Steiner amplification (`22–43x`); exact `1161 x 1161` `C_7^4` `wt=2` failure & Kronecker dual sign flip (`(-1.4653)^2 = +2.1472`). |

---

# 5-Block Hypothesis Record: `P2-H2.v2` (`P2-H2.v2a` + `P2-H2.v2b`)

## 1. Lineage ID & Tier Target
- **Lineage ID:** `P2-H2.v2` (Wave 2 dual-track mutation of Wave 1 `P2-H2.v1`, which proved `Thm P2-H2.1` codim-2 `H_{12}` lock and `Thm P2-H2.2` 1D product-$y_3$ Cauchy–Schwarz barrier `1.088875 > 1` -> Master Seal `MS-W1-4`). `P2-H1` (`NPA-(1+AB)`) was permanently retired after Wave 1 (`MS-W1-2`).
- **Target Tier:** **Tier II / Tier III (Option 1 Structural Decision)** — Settle the final `1.37%` gap of $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \in [3.23653270, 3.31766721]$ (`gen20 Thm S65(b)`) via two coupled tracks:
  - **`P2-H2.v2a` (Primal Co-Design Track):** Test non-product $S_3$-triangle kernels (`W_3 >= 0` escaping `1.0889 > 1`), Plane 4's Fano 7-triangle / `PSL(2,7)` 7-line Steiner coupling (`fano_7coord_lines_PG22`), decoupled 3-coordinate `g_3` (`B_CS(3) = 0.9448 < 1`) on $C_7^{\boxtimes 6} = (C_7^{\boxtimes 3})^{\boxtimes 2}$, and 2-coordinate block-entangled selective-axis-crush co-designs on $C_7^{\boxtimes 4} = (C_7^{\boxtimes 2})^{\boxtimes 2}$ — auditing **BOTH `wt <= 1` AND `wt = 2, 3, 4`** `S19-3` Hermitian blocks.
  - **`P2-H2.v2b` (Dual Anatomy & Restriction Track):** Decompose the exact dual of FULL `Las_2^+(C_7^{\boxtimes 3})` (`22,671` orbits, `< 45 MiB` pure-BLAS Parseval-ADMM, zero C++, zero `/tmp`), execute the exact Hamming-weight dual-restriction ladder (`wt <= 1, 2, 3`), measure exact `406`-orbit alignment with Plane 1's `Z_Gal` cubic $L^3$ templates, and diagnose finite-$d$ dual lifting (`C_7^2 -> C_7^4`).

## 2. Exact Mathematical Formulation
1. **Pure-BLAS Chunked Parseval-ADMM (`FullLas2ParsevalEngine`, Zero `/tmp`, `44.08 MiB` Working Set):**
   - On $C_p^{\boxtimes d}$ ($N = p^d$, $K$ non-edge $\pm$-pairs, $C$ character orbits under $B_d$), every $\le 4$-pt independent set is canonicalized via a two-stage vectorized $G = \mathbb{Z}_p^d \rtimes B_d$ map (`1.04 s` setup on full $C_7^{\boxtimes 3}$: `22,671` orbits = `1 + 16 + 406 + 22,248`), with chunked BLAS (`chunk_pairs = 2048`, `< 12 MiB` scratch) and `np.bincount` adjoints.
   - Exact Parseval diagonality $\langle \mathcal{A}(y), \mathcal{A}(z) \rangle_W = \sum_o D_o y_o z_o$ holds to `5.5e-16` (`adjoint_err = 8.3e-15`), and center-of-mass phase gauge guarantees strictly real symmetric $B_d$ blocks (`S19-3` probe `max_imag_err = 5.1e-13`).
   - **Zero-Solver-Trust Dual Upper Bound:** Because $M_2(y) \succeq 0, y \ge 0$ forces $0 \le y_o \le y_1$ for every orbit $o \ge 1$ via $2\times 2$ principal minors, ANY verified PSD dual $Z = (Z_\chi)_{\chi \in \mathcal{C}}$ ($\lambda_{\min}(Z_\chi) \ge 0$ checked independently via `np.linalg.eigvalsh`) yields
     $$\mathrm{Las}_2^+(G) \;\le\; \frac{N \, Z_0[0, 0]}{-(\mathcal{A}^* Z)_{\mathrm{oid}_1} - \sum_{o \neq \mathrm{oid}_1} \max(0, (\mathcal{A}^* Z)_o)}.$$
   - **Exact `wt <= k` Dual-Restriction Ladder:** Skipping PSD projection on blocks with $\mathrm{wt}(\chi) > k$ sets $U_\chi \equiv 0 \implies Z_\chi \equiv 0$ identically while preserving exact Parseval diagonality, certifying from BOTH sides the exact optimal bound achievable by ANY dual supported strictly on $\mathrm{wt}(\chi) \le k$:
     $$\mathrm{Las}_2^{+, \mathrm{wt} \le k}(G) = \max\{N y_1 : M_2(\chi; y) \succeq 0\;\forall \mathrm{wt}(\chi) \le k,\; y \ge 0\} = \min\{Z_0[0,0] : Z \succeq 0,\; Z|_{\mathrm{wt} > k} = 0,\; \mathcal{A}^* Z \le -c\}.$$
2. **Exact 36-Term Factorized FULL $b_0(\chi)$ on $C_7^{\boxtimes 6} = (C_7^{\boxtimes 3})^{\boxtimes 2}$ (`117,649` Vertices):**
   - For PSD $y_2(u) = c_6^2 (1 - A_3^{\otimes 2}(u))$ paired with decoupled 3-point cumulant $W_3 = g_3(u_L)g_3(t_L)g_3(t_L-u_L) \cdot g_3(u_R)g_3(t_R)g_3(t_R-u_R)$, the exact full 3-point Fourier vector $b_0^{\mathrm{EXACT}}(\chi_L, \chi_R)$ includes ALL `8` terms of $[P_A(0, u, t) - W_3(0, u, t)]$ $\times$ `4` inclusion-exclusion edge masks $(1 - E_6(t))(1 - E_6(t-u))$ PLUS `4` degenerate $t = 0, u$ `y_2(u)` phase terms (`36` rank-1 complex outer products $v_a(\chi_L) \otimes v_a(\chi_R)$). Its exact `116,920`-non-edge norm squared is computed with ZERO truncation via $36 \times 36$ complex Gram matrices (brute-force cross-checked on $C_7^{\boxtimes 3}$ to **`2.13e-14`** on Lovász and **`2.84e-14`** on $g_{\mathrm{CS},3}$).
3. **Exact `1161 x 1161` Full Complex Hermitian Blocks on $C_7^{\boxtimes 4} = (C_7^{\boxtimes 2})^{\boxtimes 2}$:**
   - For any 2D distribution $y^{(2)}$ on $C_7^{\boxtimes 2}$ ($N_2 = 49$), $y^{(4)} = y^{(2)} \otimes y^{(2)}$ vanishes automatically on every edge of $C_7^{\boxtimes 4}$ with ZERO extra edge-masking, and every `1161 x 1161` complex Hermitian block $M_2(\chi_L, \chi_R)$ is assembled exactly as $F^{(2)}(\chi_L)_{u_L, v_L} \cdot F^{(2)}(\chi_R)_{u_R, v_R}$ (`S19-3` complex `eigvalsh`, `max_imag <= 5.7e-15`).

## 3. Pre-Mortem Clearance
- Live-vetted PASS by `@adversarial-referee` in `#19` (Phase A) and strictly compliant with `#14` (`WAVE2 PRE-MORTEM READY`) and `#22` (Phase B Bridge):
  - Zero Master Seal (`MS-W1-1..6`) touches: zero `NPA-(1+AB)` (`MS-W1-2`), zero 1D product-$y_3$ or hard-$k_{\mathrm{ne}}\ge 2$ codim-2 `H_{12}` single-block repeats (`MS-W1-4`).
  - Strict `S19-3` compliance (`2p x 2p` real-block lift / true complex SVD / exact complex Hermitian `eigvalsh`; all `B_d` reality checks verified `<= 5.1e-13`).
  - Strict `S79` & `W30.1` compliance: `wt <= k` restriction is used strictly as a dual-impossibility ladder (NEVER as a `Las_2^+` upper bound claim), and finite-$d$ `Las_2^+(C_7^{\boxtimes 3}) \le 34.1982` is NEVER claimed as a `G3`-sound upper bound on $\Theta(C_7)$.

## 4. Verified Gate Scorecard & Exact Tables

### 4.1 **`Thm P2-H2.3`** — Exact Hamming-Weight Dual-Restriction Ladder & Tightened `Las_2^+(C_7^{\boxtimes 3})`

> **Theorem P2-H2.3 (Sharp `wt <= 1` Dual Impossibility & `wt = 2` Threshold on $C_p^{\boxtimes 3}$):** On both $C_5^{\boxtimes 3}$ and $C_7^{\boxtimes 3}$, **NO** dual certificate $Z = Z^{(0)} + Z^{(1)} \succeq 0$ supported strictly on Hamming weights $\mathrm{wt}(\chi) \le 1$ can beat $\vartheta(C_p)^3$ (zero-solver-trust certified primal feasible points on all `wt <= 1` blocks prove $\mathrm{Las}_2^{+, \mathrm{wt} \le 1}(C_5^{\boxtimes 3}) \ge 28.7352 \gg 11.1803 = \vartheta_5^3$ and $\mathrm{Las}_2^{+, \mathrm{wt} \le 1}(C_7^{\boxtimes 3}) \ge 59.7761 \gg 36.5173 = \vartheta_7^3$, cube root $\ge 3.9100 > 3.5$). Conversely, enabling **`wt = 2`** characters immediately breaks strictly below $\vartheta^3$ on BOTH graphs (`C_5^3 <= 10.5214 < 11.1803`, **`C_7^3 <= 35.7647 < 36.5173`**), and full `wt <= 3` tightens `Las_2^+(C_7^{\boxtimes 3})` to **`[33.976195, 34.198212]`** (**`4.87x` tighter** than Gen 20 `Cor S66` `[33.9986, 35.0803]`).

| Graph | Active Weights | Active Chars | Certified Primal LB | Certified Dual UB | Root Bracket | vs $\vartheta^d$ | Status |
|---|---|---:|---:|---:|---|---:|---|
| $C_7^{\boxtimes 2}$ | `wt <= 1` | `13 / 49` | `9.642418` | `10.130154` | `[3.1052, 3.1828]` | `11.006916` | Dual `< TH7^2` |
| $C_7^{\boxtimes 2}$ | `wt <= 2` *(full)* | `49 / 49` | `10.000529` | `10.030026` | `[3.1624, 3.1670]` | `11.006916` | Ref Clarabel `10.008759` |
| $C_5^{\boxtimes 3}$ | **`wt <= 1`** | `13 / 125` | **`28.735231`** | `106.370881` | `[3.0629, 4.7381]` | `11.180340` | **EXCEEDS `TH5^3` (`2.57x`)** |
| $C_5^{\boxtimes 3}$ | **`wt <= 2`** | `61 / 125` | `9.779220` | **`10.521375`** | `[2.1385, 2.1912]` | `11.180340` | **Dual `< TH5^3`** |
| $C_5^{\boxtimes 3}$ | `wt <= 3` *(full)* | `125 / 125` | `10.195038` | `10.460860` | `[2.1684, 2.1870]` | `11.180340` | Ref Clarabel `10.433409` |
| $C_7^{\boxtimes 3}$ | **`wt <= 1`** | `19 / 343` | **`59.776061`** | `None` *(>59.8)* | **`>= 3.909991`** | `36.517283` | **EXCEEDS `TH7^3` (`1.64x`, `> 3.5`)** |
| $C_7^{\boxtimes 3}$ | **`wt <= 2`** | `127 / 343` | `29.482554` | **`35.764715`** | `[3.0893, 3.2947]` | `36.517283` | **Dual `< TH7^3` (`-2.06%`)** |
| $C_7^{\boxtimes 3}$ | **`wt <= 3` *(full)*** | `343 / 343` | **`33.976195`** | **`34.198212`** | **`[3.238856, 3.245895]`** | `36.517283` | **`4.87x` tighter than `Cor S66`** |

#### Exact Full `Las_2^+(C_7^{\boxtimes 3})` Dual Anatomy by Hamming Weight (Phase A `[33.954245, 34.201568]`, Verified on `I3_33`: `total_eval = +0.9360 >= 0`):

| Hamming Weight | Chars | Trace Share | `-AZ[oid_1]` Share | `b_0` 3-pt `||.||_F^2` | `sum AZ_3pt` | `sum AZ_4pt` | `<Z^{(w)}, M_2(y_Lov)>` | `<Z^{(w)}, M_2(I3_33)>` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `wt = 0` | `1` | `3.48%` | `+129.31%` | `0.813` | `-2,170.56` | `+92,955.02` | `+1.368859` | `+0.067130` |
| `wt = 1` | `18` | `6.86%` | `-2.11%` | `9.217` *(active `[0,0,1]` = `1.810`)* | `-7.95` | `-37,564.43` | `-0.788472` | `+0.077110` |
| `wt = 2` | `108` | `33.24%` | `-10.13%` | `21.524` | `+1,387.59` | `-49,541.92` | **`-2.323315`** | `+0.282173` |
| `wt = 3` | `216` | `56.43%` | `-17.06%` | `22.948` | `+790.76` | `-22,180.99` | **`-1.611385`** | `+0.509614` |
| **Total** | **`343`** | **`100.0%`** | **`100.0%`** | **`54.502`** | **`-0.16`** | **`-16,332.32`** | **`-3.354313`** | **`+0.936027`** |

- **Primal Selective Axis-Crush on Full `C_7^3`:** Optimal `y_2*/y_2^{Lov}` crushes pure-axis `(0,0,3)` to **`0.0078x`** (`99.2%` zeroed) while boosting mixed `(1,1,3)` to **`1.8628x`** (`239x` contrast inside `k_ne = 1`) and `(0,3,3)` to `1.7385x`; median 3-pt non-product departure `y_3* / (y_2^3 / y_1^2)` is **`10.01x`** (`97.5%` of all `406` orbits `> 1.5x`).

### 4.2 Cross-Plane Alignment: Plane 1 `406`-Orbit Cubic $L^3$ Templates vs `Las_2^+(C_7^{\boxtimes 3})` Duals

Exact `406/406` orbit bijection verified between `p1_phaseA_slack_and_l3.json` and `FullLas2ParsevalEngine(7, 3)`:

| Plane 1 Cubic Template | `cos(AZ_3, wt=0)` | `cos(AZ_3, wt=1)` | `cos(AZ_3, wt=2)` | `cos(AZ_3, wt=3)` | `cos(AZ_3, wt=2+3)` | Eval on `I3_33` | Eval on `Las_2^*` | Eval on `y_Lov` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `I_ZZZ` | `-0.279` | `+0.062` | `-0.046` | `+0.056` | **`+0.007`** | `5.04` | `5.49` | `7.67` |
| `I_ZZA_unweighted` | `+0.179` | `-0.001` | `+0.073` | `-0.115` | **`-0.043`** | `-2.38` | `-2.60` | `-3.61` |
| `B3_ZZA_beta0` | **`+0.469`** | `-0.050` | `+0.016` | `-0.070` | **`-0.066`** | `-0.73` | `-0.82` | `-1.01` |
| `B3_ZZA_beta1` | `+0.162` | `-0.009` | `+0.041` | `-0.069` | **`-0.031`** | `-1.88` | `-2.02` | `-2.84` |

**Finding:** `B3_ZZA_beta0` aligns moderately (`+0.469`) with the `wt = 0` DC dual, while ALL 4 `Z_Gal` cubic templates are **nearly orthogonal** (`|cos| <= 0.115`, `|cos(wt=2+3)| <= 0.066`) to `Las_2^+(C_7^3)`'s `wt = 2, 3` 3-pt dual spectrum (`+2178.35`). Thus Plane 1's `Z_Gal` cubic $L^3$ cuts and Plane 2's `wt >= 2` `Las_2^+` duals act along non-redundant orthogonal directions (while `Las_2^*` already matches `I3_33` much more closely than `y_Lov`: `5.49 vs 5.04 vs 7.67` on `I_ZZZ`).

### 4.3 **`Thm P2-H2.4`** — Exact $d$-Dim Block-Product CS Threshold $d^* = 3$ vs Decoupled `P_A`-Leakage Wall on $C_7^{\boxtimes 6}$ & `PG(2,2)` Steiner Bridge

> **Theorem P2-H2.4 (Block-Product Threshold $d^* = 3$ & Decoupled `P_A`-Leakage Wall):**
> 1. Extending `Thm P2-H2.2` to $d$-coordinate blocks, $B_{\mathrm{CS}}(d) = r_7^{3d}(3^d + (3^d - r_7^{-d})^2/(7^d - 3^d))^2$ stays strictly `> 1` at `d = 1` (`1.088875`) and **`d = 2` (`1.026654 > 1`)**, breaking strictly below `1` right at **`d = 3` (`0.944803 < 1`, `0/406` negative 3-pt orbits, `min_y3 = +0.25151`)** and `d = 4` (`0.876837 < 1`).
> 2. **Fourier–PSD Pareto Obstruction:** Achieving $B(g_3) < 1$ requires $\max_{\chi \neq 0}|r_7^3 \widehat{g_3}(\chi)| > 1.5$ (`tau = inf -> 0.9448`, `tau = 2.0 -> 0.9558 < 1`, **`tau = 1.5 -> 1.1407 > 1`**, `tau = 1.2 -> 1.7191`, `tau = 1.0 -> 3.7237` [one-sided PSD `3.3689 > 1`]), forcing $g_3$ to decouple from PSD $y_2$.
> 3. **Exact `P_A`-Leakage Wall on $C_7^{\boxtimes 6} = (C_7^{\boxtimes 3})^{\boxtimes 2}$ (Brute-force verified to `2.13e-14` / `2.84e-14`):** Replacing only the cumulant `-W_3 = -g_{CS,3}^3` while keeping PSD $y_2 = 1 - A_7^{\otimes 6}$ (and its inclusion-exclusion prefix `P_A` + degenerate `y_2` terms) leaves **`97.6%–100.4%` of the full `117,649`-dim `b_0(\chi)` Schur demand untouched across ALL `wt = 1, 2 (intra & cross), 3` blocks** (and actually *increases* Schur demand on `wt2_intra_33`, `wt2_cross_1x2`, `wt2_cross_3x3`, `wt3_cross_13x3`).

| $C_7^{\boxtimes 6}$ Block ($\beta = 0.70$) | `wt` | `m_1` Factor | Exact Full `b_0` Demand: `Lovász` | Exact Full `b_0` Demand: `Decoupled g_CS,3` | Exact Full `b_0` Demand: `g_{tau=1.5}` | `g_CS,3 / Lov` |
|---|---:|---:|---:|---:|---:|---:|
| `wt1_act1` `(000\|001)` | `1` | `0.3000` | `300.577` | `293.279` | `294.561` | `97.57%` |
| `wt1_zm3` `(000\|003)` | `1` | `1.5888` | `1,541.730` | `1,540.638` | `1,540.557` | `99.93%` |
| `wt2_intra_11` `(000\|011)` | `2` | `0.3000` | `302.047` | `298.249` | `298.988` | `98.74%` |
| `wt2_intra_33` `(000\|033)` | `2` | `0.5047` | `496.713` | **`498.628`** | `498.777` | **`100.39%` (worse!)** |
| `wt2_cross_1x1` `(001\|001)` | `2` | `0.3000` | `302.047` | `297.809` | `298.851` | `98.60%` |
| `wt2_cross_1x2` `(001\|002)` | `2` | `0.3000` | `297.928` | **`299.039`** | `299.095` | **`100.37%` (worse!)** |
| `wt2_cross_3x3` `(003\|003)` | `2` | `0.5047` | `496.713` | **`498.608`** | `498.470` | **`100.38%` (worse!)** |
| `wt3_intra_111` `(000\|111)` | `3` | `0.3000` | `303.882` | `302.039` | `302.384` | `99.39%` |
| `wt3_cross_13x3` `(013\|003)` | `3` | `0.5047` | `497.226` | **`499.084`** | `498.967` | **`100.37%` (worse!)** |

- **Plane 4 Fano / `PG(2,2)` Bridge (`p4_phaseA_handoff.json` ingested):**
  - Cross-verified Plane 4's Lovász-pinned 1D $S_3$ norm `1.828073` (`w_(2,2,3) = 0`), while free-zero-mode `moment_free_zm_nonneg` clears `0.736599 < 1` across all 4 masks (at non-$\vartheta_7$ row-0 normalization).
  - Clarified exact combinatorics: $C_7$'s 7 independent triangles `{a, a+2, a+4}` (`diffs = {2,2,3}`, pairwise intersections `{0,0,1,1,2,2}`) are a cyclic tight-path hypergraph, NOT `PG(2,2)` `{a, a+1, a+3}` (`diffs = {1,2,3}`, all pairwise intersections `= 1`). Under full `S19-3` optimization over ALL 7 characters `c = 0..6`, chiral `PG(2,2)` splitting symmetrizes identically (`w+ == w- = -0.341619`, `2.875802` unchanged).
  - Exact `PSL(2,7)` 7-line Steiner `S(2,3,7)` coupling (`fano_7coord_lines_PG22`, `21/21` pairs covered once) on `g_CS,3` amplifies `wt = 1, 2` contraction factors to **`unmasked[wt1 = 33.9969, wt2 = 22.0816]`** and **`E_both[wt1 = 43.3288, wt2 = 29.4264]`** (`>> 1`), because single-line `g_CS,3` `wt = 1, 2` `||v||_2^2` stays `2.47–4.03 > 1`.
  - Meanwhile, exact supermultiplicativity of `Las_2^+(C_7^3)^{\otimes 2}` gives an exact verified PSD baseline on all `117,649` blocks of $C_7^{\boxtimes 6}$ at **`1,154.381138`** (`root = 3.238855`, `min_eig_3d = +1.00e-10`).

### 4.4 Exact `1161 x 1161` Full Complex Block Audit on $C_7^{\boxtimes 4} = (C_7^{\boxtimes 2})^{\boxtimes 2}$ & Kronecker Dual Sign-Flip Autopsy

Unconstrained $C_7^{\boxtimes 4}$ ADMM (`1.407B` 4-pts $\implies$ `7.86 GB` CSR) strictly exceeds `2 GiB`; our exact `1161 x 1161` complex Hermitian evaluation on $C_7^{\boxtimes 4} = (C_7^{\boxtimes 2})^{\boxtimes 2}$ (`< 250 MiB` RAM, `S19-3 max_imag <= 5.7e-15`) audits ALL `wt = 0, 1, 2 (intra & cross), 3, 4` blocks:

| 2-Coord Co-Design on $C_7^{\boxtimes 4}$ | Val (`C_7^4`) | `4`-th Root (`% TH7`) | All `13` Blocks PSD? | Worst Block (`min_eig_M`) | `wt1_act1` Schur | `wt2_intra_11` Schur | `wt2_cross_1x1` Schur |
|---|---:|---:|---|---|---:|---:|---:|
| `exact_Las2_C7_2_sq_PSD` | `100.011` | `3.16236` (`95.32%`) | **`True`** | `wt2_intra_13` (`0.000`) | `-0.000` | `-0.000` | `-0.000` |
| `blend_35pct_Lov_2coord` | `107.180` | `3.21757` (`96.98%`) | `False` | **`wt2_intra_11`** (`-0.3416`) | `-176.66` | `-48.51` | **`-7,090.21`** |
| `blend_65pct_Lov_2coord` | `113.522` | `3.26415` (`98.39%`) | `False` | **`wt2_intra_11`** (`-0.7350`) | `-1,812.00` | `-403.07` | **`-524,054.78`** |
| `pure_Lovasz_C7_4` (`100%`) | `121.152` | `3.31767` (`100.00%`) | `False` | **`wt2_intra_11`** (`-1.2974`) | `-inf` | `-inf` | `-inf` |

- **Kronecker Dual Sign-Flip Autopsy:** On $C_7^{\boxtimes 2}$, our certified dual $Z^{(2)}$ refutes the true `100%` Lovász primal via $\langle Z^{(2)}, M_2(y_{\mathrm{Lov}}^{(2)})\rangle = -1.465349 < 0$ (`wt0 = +0.2342, wt1 = -0.5649, wt2 = -1.1347`). Tensoring $Z^{(2)} \otimes Z^{(2)}$ onto $C_7^{\boxtimes 4}$ flips the total evaluation to **`(-1.465349)^2 = +2.147249 > 0`** (`wt0=+0.055, wt1=-0.265, wt2=-0.212, wt3=+1.282, wt4=+1.287`), directly exhibiting the sign-flip obstruction behind `Las_2^+` supermultiplicativity (`Thm W30.1`).

## 5. Mandatory Autopsy -> Wave 3 Recommendation

- **Combined Wave 1 + Wave 2 Structural Diagnosis of the `1.37%` `Las_2^+` Gap (`[3.238856, 3.317667]`):**
  Across Waves 1–2, Plane 2 has now proved **FOUR exact Tier III structural barriers** bounding both sides of the final `1.37%` gap:
  1. `Thm P2-H2.1` (`MS-W1-4`): Hard-$k_{\mathrm{ne}}\ge 2$ (`G_{d,2}`) triggers a codimension-2 $H_{12}$ trace lock (`Las_2^+(G_{3,2}(C_7)) <= 9.105 << 11.007`).
  2. `Thm P2-H2.2` (`MS-W1-4`): 1D (and now 2D!) block-product $y_3$ obeys $B_{\mathrm{CS}}(1) = 1.0889 > 1, B_{\mathrm{CS}}(2) = 1.0267 > 1$.
  3. **`Thm P2-H2.3` (New Wave 2 Seal):** Constant-weight `wt <= 1` duals are provably impossible at $d \ge 3$ (`C_7^3 wt<=1 >= 59.776 >> 36.517`, `C_5^3 wt<=1 >= 28.735 >> 11.180`); genuine `wt >= 2` (and scaling `wt = \Omega(d)`) duals are mathematically mandatory.
  4. **`Thm P2-H2.4` (New Wave 2 Seal):** Even at the `d^* = 3` threshold where decoupled $g_{\mathrm{CS},3}$ clears `B_CS(3) = 0.9448 < 1`, decoupling `-W_3` from PSD $y_2 = 1 - A_7^{\otimes 6}$ leaves `97.6%–100.4%` of the exact `117,649`-dim $b_0(\chi)$ Schur demand trapped inside `P_A` + degenerate `y_2` across ALL `wt = 1, 2, 3`; Steiner 7-line `PG(2,2)` coupling amplifies `wt = 1, 2` (`22–43x`); and 2D blends on $C_7^{\boxtimes 4}$ break `wt = 2` FIRST (`wt2_intra_11`, `wt2_cross_1x1 = -7,090`).
- **Strategic Implication & Wave 3 Pivot:**
  - **Recommended New Master Seals:** Add **`Thm P2-H2.3`** (`wt <= 1`-only `Las_2^+` duals at $d \ge 3$) and **`Thm P2-H2.4`** (decoupled cumulant-only `g_3` swaps over fixed Lovász $P_A$, `PG(2,2)` 1D/7-line Steiner `W_3` lifts, and 2D convex-blend `y_Lov` lifts on $C_7^{\boxtimes 4}$) to the Master Seal List.
  - **Honest Strategic Assessment:** Even though our `C_7^3` sandwich `[33.9762, 34.1982]` (`root in [3.2389, 3.2459]`) is now **`4.87x` tighter** than `Cor S66`, remember `Thm W30.1`: **even settling the final `1.37%` gap of $\lim_{n\to\infty} \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n}$ ONLY yields an Option 1 breakthrough if the limit is strictly `< 3.317667`**, and our Wave 2 findings (`C_5^3` exhibits the EXACT SAME `wt <= 1` blowup `>= 28.74`, `wt <= 2` break `<= 10.52`, and `83.6%` `wt = 2, 3` dual trace share even though $\lim_n \mathrm{Las}_2^+(C_5^{\boxtimes n})^{1/n} = \sqrt{5}$ by `Cor S64'`!) strongly suggest that `Las_2^+(C_7^{\boxtimes n})^{1/n}` rebounds toward $\vartheta(C_7)$ via non-factorizable multi-coordinate couplings (which require `>= 8 GB` unconstrained at $d = 4$) rather than sustaining an asymptotic dual below $\vartheta(C_7)$.
  - **Wave 3 Concrete Mutation (`P2-H3.v1` — Pivot Plane 2 SDP Capacity to Option 1/2 Breakthrough Bottlenecks):**
    1. If continuing `P2-H2` at all: attack ONLY the **shift-quotient $C_7^{\boxtimes 4} / \langle (1,2,3,1) \rangle$ (`N = 343` cosets, `< 80 MiB`!)** `Las_2^+` SDP directly to measure `Las_2^+(C_7^{\boxtimes 4})^{1/4}` (`d = 3 -> 4` rebound slope) under `< 2 GiB`.
    2. **Higher-Leverage Pivot:** Redeploy Plane 2's `< 80 MiB` pure-BLAS Parseval-ADMM & symmetry-reduced SDP engine directly to **Plane 1's `P1-H2.v2` non-orthogonal `Z_Gal` cubic/quartic SOS cuts** (exploiting our Phase B discovery that `Las_2^+` `wt = 2, 3` duals and `Z_Gal` `B3_ZZA` cuts are `|cos| <= 0.066` orthogonal!) OR to **high-dimensional `Level-1 / Level-2` $\vartheta_+$ SDPs on Option 2 `circ7m(2^k)` / `E_8` spinor quotients** with Plane 3.
