# Beta-4Tensor-HM (Chunk 2, Task B2-3) — Exact `cap_ratio` + Hilbert–Mumford Nullcone Audit of Bucket 30

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk2/beta_4tensor_hm/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `39.218 s`, exit `0`, **zero warnings under `-W error`**  
**Artifacts:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/beta_4tensor_hm/script.py), [results.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/beta_4tensor_hm/results.json)  
**Calibration Anchors:** $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23`), $\vartheta(C_7) = 3.3176672073940954$, $\vartheta(\overline{C_7}) = 2.1099162641747420$, $\sqrt{5} = 2.2360679774997898$, $\bar{\chi}(C_7) = 4$, $\bar{\chi}_f(C_7) = 3.5$.

---

## Executive Verdict on Bucket 30

**Status: `PARTIALLY_BROKEN_AT_SEMISTABILITY` / `NO_WITNESS_BELOW_4_ON_C7` (Sub-3.5 / Sub-$\vartheta$ remains unattained).**

1. **Prior `float64` semistability claim (`all clique-4 tensors on C_7 with T_{iiii}=1 are SL_7^4-semistable`) is `DISPROVED` three independent ways — including at full flattening rank `[7,7,7,7]`, connected 5-vertex support, and $D_7$-circulant symmetry:**
   - **Full-rank `[7,7,7,7]` clique-cover $T_q$-planting:** $T_{cc4\_q} = T_q^{\oplus 3} \oplus D_4(1)$ on $\{0,1\}\sqcup\{2,3\}\sqcup\{4,5\}\sqcup\{6\}$ is a valid clique-4 tensor on $C_7$ ($T_{iiii}=1$, exact zero on all 2,296 non-clique tuples), **provably in the $\mathrm{SL}_7(\mathbb{C})^4$ nullcone** with certified Hilbert–Mumford 1-PS (`delta = 1.60`, auto-extracted by BGOWW-SVD + HiGHS LP), exact Strassen bound **$F_{1/4} = 3\cdot 2^{h(1/4)} + 1 = 6.2642960518 < 7$**.
   - **Full-rank `[7,7,7,7]` connected 5-vertex nullcone:** $T_{cc4\_q} + \tfrac{1}{2}\mathrm{sym}(e_5 e_6^3 + e_0 e_6^3)$ connects $\{4,5\}\text{–}\{6\}\text{–}\{0,1\}$, remains strictly valid clique-4 on $C_7$, **certified $\mathrm{SL}_7(\mathbb{C})^4$ nullcone** (`delta = 1.25`, `lam = [0.75, -1, 0.75, -1, 0.75, -1, 0.75]`), exact $\zeta^{1/4} = 6.511594 < 7$ (Gibbs dual `6.531973`).
   - **$S_4$-symmetric, $D_7$-circulant nullcone:** $T_{C_7}^- = \tfrac{1}{2}\sum_{i=0}^6 (e_i - e_{i+1})^{\otimes 4}$ is a valid clique-4 tensor with $T_{iiii}=1$ and $\mathbf{1}$ in every flattening kernel (`flat_ranks = [6,6,6,6]`, `F_{1/4} = 6.0 < 7`; active 6D core is semistable). On $C_5$, $T_{C_5}^-$ gives `flat_ranks = [4,4,4,4]`, `F_{1/4} = 4.0 < 5`.
2. **Clique-cover rank-1 gives exact `F_{1/4} = 4.0` on $C_7$** ($\mathbf{1}_{\{0,1\}}^{\otimes 4} + \mathbf{1}_{\{2,3\}}^{\otimes 4} + \mathbf{1}_{\{4,5\}}^{\otimes 4} + \mathbf{1}_{\{6\}}^{\otimes 4}$, `flat_ranks = [4,4,4,4]`, active 4D core semistable at `cap_ratio = 0.653061`).
3. **Zero witnesses found with $F_{1/4} < 4.0$ (let alone $< 3.5$ or $< \vartheta(C_7) = 3.317667$):** Across all 12 adversarial `cap_ratio` minimization families (72 restarts across `C_5, C_7, Cbar_7` covering clique real/signed, complex, no-`ijjj`, and open-$P_3$), all 27 cyclic edge-sum variants, and all rank-3/4/5 factorized Haemers/Lovász cores, **no valid graph 4-tensor on $C_7$ broke below `4.0`**.
4. **New structural finding on $C_7$ rank-4 Haemers matrices and cores:**
   - Exhaustive enumeration over all `2^14 = 16,384` directed $\mathbb{F}_2$-matrices fitting $C_7$ found `0` of rank $\le 3$, `49` of rank `4` (`7` symmetric clique-cover, **`21` non-clique-cover** with $>4$ distinct rows, triangular bridge pattern).
   - For the rank-4 clique-cover projection $U_{cc4}$, the **unique** core $C\in\mathbb{C}^{4^4}$ under *any* connected $H$-mask (`clique_K4`, `closed_C4`, `open_P3`, `star_K13`) is $D_4(4)$ (`null_dim = 0`, `D4_res = 0`).
   - For perturbed biorthogonal rank-4 factors $(U,V)$ on $C_7$, `clique_K4` is **infeasible** (`feas_res = 9.06e-3`), whereas `closed_C4`/`open_P3`/`star_K13` admit a **unique** 10-nonzero core $C = (G\otimes I\otimes G\otimes I)D_4(4)$ with unipotent $G\in\mathrm{SL}_4(\mathbb{R})$ — still in the exact $\mathrm{SL}_4^4$-orbit of $D_4(4)$ (`F_{1/4} = 4.000000`, `cap_ratio = 4/||C||_F^2 = 0.661212`).

---

## 1. Sound `cap_ratio` + Hilbert–Mumford 1-PS Engine & Stage 1 Calibration

### Why `float64` BGOWW `marg_err` Failed & How It Is Fixed
On a nullcone tensor, once accumulated group elements $g_m \in \mathrm{SL}_n(\mathbb{C})$ reach condition number $\kappa$, `float64` roundoff $\epsilon_{\mathrm{mach}} \sim 2.22\times 10^{-16}$ in forbidden negative-weight entries amplifies by $\prod_{m=1}^4 \|g_m\|_2$, overwhelming the true decaying norm $\|T_{\mathrm{bal}}\|_F$. `sound_audit_4tensor` eliminates false positives by:
1. Re-evaluating $T_{\mathrm{bal}} = (g_1\otimes g_2\otimes g_3\otimes g_4)T_0$ **freshly from original $T_0$** with $|\det g_m|=1$ every iteration.
2. Tracking the exact **backward-error ratio** $\eta_{\mathrm{err}} = \epsilon_{\mathrm{mach}} (\prod_m \|g_m\|_2)\|T_0\|_F / \|T_{\mathrm{bal}}\|_F$ alongside `cap_ratio`, `log_cap`, and `grad_norm = sqrt(sum ||rho_m - I/n||_F^2)`.
3. Snapshotting `g_m` at collapse (`cap_ratio < 1e-4` or `eta_err > 1e-4`), extracting candidate unitaries $U_m = V_m^H$ from `svd(g_m)`, and solving the exact **HiGHS LP** for traceless $\lambda^{(m)} \in \mathbb{R}^{d_m}$ with strict margin $\delta > 0$ and zeroed-weight residual check (`bad_energy_frac < 1e-20`, `max_bad_over_max_abs < 1e-10`).
4. Certifying upper bounds on $F_{(1/4,1/4,1/4,1/4)}(T)$ via both the closed-form **Gibbs dual** $\inf_{\beta\ge 0} \exp\!\big(\tfrac{1}{4}\sum_m \log Z_m(\beta) - \tfrac{\beta\delta}{4}\big)$ and the exact **support functional** $\zeta^{1/4}(T') = \max_{P\in\mathrm{conv}(\mathrm{supp}(T'))} \exp\!\big(\tfrac{1}{4}\sum_m H(P_m)\big)$ (`CLARABEL`).

### Calibration Table (All Exact Checks Passed)

| Benchmark | Dim | Status | `cap_ratio` | Certified $F_{1/4}$ Bound | Exact Formula / Verification |
|---|---:|---|---:|---:|---|
| $D_4(2), D_4(4), D_4(7)$ | $2,4,7$ | `SEMISTABLE_CERTIFIED` | `1.000000` | `2.0, 4.0, 7.0` | `eta = 2.22e-16` |
| $K_2$ binary quartic $T_q = (x+\omega y)^3(x-\omega y)$ | $2$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | **`1.75476535`** | Auto BGOWW-SVD + LP; 80-digit Decimal `max_non_w1 = 4.00e-80` |
| `SL4_nullcone_weight_le5` | $4$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | `3.900680` | Standard-basis LP (`delta > 0`) |
| Little-CW $U_2^{(4)}$ ($\mathbb{C}^2$) | $2$ | `SEMISTABLE_CERTIFIED` | `1.000000` | `2.000000` | $2\sqrt{1} = 2$ (control) |
| Little-CW $U_3^{(4)}$ ($\mathbb{C}^3$) | $3$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | `2.828427` | $2\sqrt{2} = 2.828427 < 3$ |
| Little-CW $U_4^{(4)}$ ($\mathbb{C}^4$) | $4$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | **`3.464102`** | $2\sqrt{3} = 3.464102 < 4$ |
| Little-CW $U_5^{(4)}$ ($\mathbb{C}^5$) | $5$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | **`4.000000`** | $2\sqrt{4} = 4.000000 < 5$ |
| Little-CW $U_7^{(4)}$ ($\mathbb{C}^7$) | $7$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | **`4.898979`** | $2\sqrt{6} = 4.898979 < 7$ |
| $U_{4,5,7}^{(4)} + e_0^{\otimes 4}$ | $4,5,7$ | `NULLCONE_CERTIFIED_HM` | $\to 0$ | `< d` | Same 1-PS (weight $+4$ on $e_0^{\otimes 4}$) |

*Note on $K_c$ generalization $W_4^{(c)}$:* In the eigenbasis, $u_0^3 \sum_{k=1}^{c-1} u_k = u_0^3 v$ depends only on a single linear combination $v$, so `make_Kc_W4(c)` actually has **flattening rank `[2,2,2,2]`** for all $c \ge 2$ (not rank $c$), and is equivalent to $W_4$ with true active-core $F_{1/4} = 2^{h(1/4)} = 1.754765$. The full-space LP check gives $\zeta^{1/4}(W_4^{(c)}) = 2^{h(1/4)}(c-1)^{1/4}$ (`K_3: 2.086779`, `K_4: 2.309401`), both strictly $< c$.

---

## 2. Stage 2 — $T_q$ Planting, Cyclic Edge Sums, & Adversarial Search on $C_5, C_7, \overline{C_7}$

### A. Explicit Graph-Valid Nullcone Witnesses ($T_{iiii}=1$, Zero on All Non-Cliques)

| Construction | Graph | `flat_ranks` | Status | `delta` | Exact $F_{1/4}$ / $\zeta^{1/4}$ UB | Gibbs UB | 1-PS Decay at $t=10$ |
|---|---|---:|---|---:|---:|---:|---:|
| $T_q^{\oplus 2} \oplus D_4(1)$ | $C_5$ | `[5,5,5,5]` | `NULLCONE_CERTIFIED_HM` | `1.4545` | **`4.509531`** | `4.509531` | `1.233e-3` |
| **$T_q^{\oplus 3} \oplus D_4(1)$** | **$C_7$** | **`[7,7,7,7]`** | **`NULLCONE_CERTIFIED_HM`** | **`1.6000`** | **`6.264296`** | `6.264296` | `6.310e-4` |
| $T_q^{\oplus 3} \oplus D_4(1)$ | $\overline{C_7}$ | `[7,7,7,7]` | `NULLCONE_CERTIFIED_HM` | `1.6000` | `6.264296` | `6.264296` | `6.310e-4` |
| $W_4^{(3)} \oplus T_q \oplus T_q$ | $\overline{C_7}$ | `[6,6,6,6]` | `NULLCONE_RANK_DEFICIENT` + `HM` | `2.2500` | `5.596310` (`5.2643` active) | `5.656854` | `3.162e-5` |
| **$T_{cc4\_q} + \tfrac{1}{2}\mathrm{sym}(e_5 e_6^3 + e_0 e_6^3)$** | **$C_7$** | **`[7,7,7,7]`** | **`NULLCONE_CERTIFIED_HM`** | **`1.2500`** | **`6.511594`** | `6.531973` | certified |
| $\mathbf{1}_{01}^4+\mathbf{1}_{23}^4+\mathbf{1}_{45}^4+\mathbf{1}_6^4$ | $C_7$ | `[4,4,4,4]` | `NULLCONE_RANK_DEFICIENT` | — | **`4.000000`** | — | active core semistable |

- On $C_7$, the connected 5-vertex witness uses the exact traceless 1-PS $\lambda = (+0.75, -1, +0.75, -1, +0.75, -1, +0.75)$ in the $(u_k, v_k, e_6)$ basis; every bridge term $e_5 e_6^3 = \frac{u_2 - v_2}{2\omega} e_6^3$ and $e_0 e_6^3 = \frac{u_0 + v_0}{2} e_6^3$ keeps weights $\in \{+1.25, +3.00\} > 0$.
- **Exact $K_2$-to-$C_7$ relation:** On a single $K_2$ edge, $T_q$ gives $F_{1/4}(K_2) = 1.754765 \ge \alpha(K_2) = 1$, and $\mathbf{1}_{K_2}^{\otimes 4}$ gives exact $F_{1/4}(K_2) = 1$. Planting $T_q$ on the disjoint clique cover $K_2^{\sqcup 3} \sqcup K_1$ gives $3 \cdot 1.754765 + 1 = 6.264296$, which is strictly **worse** than $\mathbf{1}_{K_2}^{\otimes 4}$-cover (`4.0`) and **never** threatens $\vartheta(C_7) = 3.317667$. Note that **every** valid clique-4 (or connected-$H$) 4-tensor $T$ on $C_7$ satisfies $T^{\otimes N}|_{I_N^4} = D_4(|I_N|)$, so $\Theta(C_7) \le F_{1/4}(T)$ (hence $F_{1/4}(T) \ge 3.258841$ unconditionally, and trivially $\ge 3.0$ from $T|_{I_3^4} = D_4(3)$).

### B. Cyclic All-Edge Rank-1 & $T_q$ Sums (`C5, C7, Cbar7`)
- **All 7-edge $T_q$ sums** (`edge_Tq_half`, `edge_Tq_one`, `edge_Tq_minus_half`) and all `plus_1`, `imag_i`, `alt_sign`, `cyc_root_i_pi_8`, `cyc_root_i_pi_4_sym` sums are **`SEMISTABLE_CERTIFIED`** (`cap_ratio ∈ [0.0213, 0.8612]`, `eta <= 8.97e-11`, `F_{1/4} = n`).
- **Exception — `minus_1`** ($\sum_{(i,j)\in E} w (e_i - e_j)^{\otimes 4}$): $\mathbf{1} \in \ker$ on every mode! Valid clique-4, $S_4$-symmetric, $D_n$-circulant, **`NULLCONE_RANK_DEFICIENT`** with `flat_ranks = [n-1, n-1, n-1, n-1]` (`C_5: F=4.0`, `C_7: F=6.0`, `Cbar_7: F=6.0`). Each active $(n-1)$-dimensional core is `SEMISTABLE_CERTIFIED` (`cap_ratio = 0.5778, 0.4034, 0.7907`).

### C. Adversarial `cap_ratio` Minimization (Envelope Gradient Descent, 72 Restarts)
- **`0` nullcones found** across all 12 families (`C5, C7, Cbar7` × `{clique_real_signed, clique_complex, clique_no_ijjj_complex, openP3_complex}`).
- `67/72` converged directly to `SEMISTABLE_CERTIFIED` within 600 iters (`C7` min `cap_ratio = 0.2569`, `F_{1/4} = 7.0`).
- The `5` runs flagged `SLOW_CONVERGENCE_OR_BOUNDARY` (`no_ijjj_complex`, `cap_ratio >= 0.2034`, `F_{1/4} >= 4.999999 / 6.999997`) were re-checked at 3,000 iters: fresh random `no_ijjj_amp2` converged cleanly to `SEMISTABLE_CERTIFIED` (`cap_ratio = 0.8314 / 0.8107`, `grad < 2e-11`, `eta < 1e-15`), and sparse chiral `no_ijjj_amp5` is already exact-balanced (`cap_ratio = 1.0, grad = 0.0`) at initialization.

---

## 3. Stage 3 — Rank-3/4/5 Factorized Cores & Exhaustive $\mathbb{F}_2$-Haemers on $C_7$

1. **Exhaustive $\mathbb{F}_2$-Haemers Rank-4 Classification on $C_7$ (`16,384` directed matrices):**
   - Rank $\le 3$: `0` (confirms $\operatorname{minrk}_{\mathbb{F}_2}(C_7) = 4$).
   - Rank `4`: `49` total (`7` symmetric clique-cover, **`21` non-clique-cover** with $>4$ distinct rows — triangular bridge pattern exemplified by `M[5,6] = 1, M[6,5] = 0`).
2. **Exact Core Subspace SVD Checks ($T = (U\otimes V\otimes W\otimes Z)C$ across all 4 connected $H$-masks):**
   - `C5` Lovász umbrella ($r=3$, `3^4=81`): **infeasible** on all 4 masks (`null_dim = 0`, `feas_res >= 0.54`).
   - `Cbar7` Lovász umbrella ($r=3$, `3^4=81`): **infeasible** on all 4 masks (`null_dim = 0`, `feas_res >= 0.88`).
   - `C7` Lovász umbrella ($r=5$, `5^4=625`): **infeasible** on all 4 masks (`null_dim = 0`, `feas_res >= 0.26`).
   - `C7` clique-cover $U_{cc4}$ ($r=4$, `4^4=256`): **unique feasible core is $D_4(4)$** on all 4 masks (`rank = 256`, `null_dim = 0`, `D4_res = 0.0`).
   - `C7` perturbed biorthogonal rank-4 $(U,V)$: **infeasible** under `clique_K4` (`feas_res = 9.06e-3`); **uniquely feasible** under `closed_C4`/`open_P3`/`star_K13` (`15/15` random real/complex trials, `feas_res = 1.78e-15`), **BUT** the unique 10-nonzero core is explicitly $C = (G\otimes I\otimes G\otimes I)D_4(4)$ for unipotent $G\in\mathrm{SL}_4(\mathbb{R})$ — i.e., in the exact $\mathrm{SL}_4^4$-orbit of $D_4(4)$ (`SEMISTABLE_CERTIFIED`, `F_{1/4} = 4.000000`, `cap_ratio = 4/||C||_F^2 = 0.661212` for `seed=1`, `0.824577` for `seed=7`).
3. **Unconstrained $\mathbb{C}^{4^4}$ Controls (why graph constraints matter):**
   - $T_q\oplus T_q$ has `C_{aaaa}=1`, `NULLCONE_CERTIFIED_HM`, `F_{1/4} = 3.509531`.
   - $\mathbf{1}^{\otimes 4}$ has `C_{aaaa}=1`, `F_{1/4} = 1.0`.
   - $W_4^{(4)}$ has `C_{aaaa}=1`, `F_{1/4} = 1.754765` (active 2D core), **but** pulling it back via $U_{cc4}$ violates non-edges of $C_7$ by **`1.598395`**.
   - Disjoint-pair $M_H\otimes M_H$ (invalid: disconnected $H$) has `flat_ranks=[4,4,4,4]`, `F_{1/4}=4.0` (does not certify $\Theta(C_7)$).

---

## 4. Exact Closure Statement for Bucket 30

- **Closed permanently:**
  - All flattening/slice ranks of valid connected-$H$ 4-tensors on $C_7$ are $\ge \operatorname{minrk}_{\mathbb{F}}(C_7) \ge 3.5$ (Chunk 1).
  - The old claim *"all clique-supported 4-tensors on $C_7$ with $T_{iiii}=1$ are $\mathrm{SL}_7^4$-semistable"* is **refuted** (even at full flattening rank `[7,7,7,7]`, connected 5-vertex support, and $D_7$-circulant symmetry).
  - Every `sound_audit_4tensor` verdict is now immune to `float64` BGOWW noise-amplification false positives via backward-error $\eta_{\mathrm{err}}$ + HiGHS LP Hilbert–Mumford certification + 80-digit Decimal control.
  - Clique-cover rank-1 gives $F_{1/4}(C_7) = 4.0$, and $T_q$-planting gives $6.264296$ (connected: $6.511594$); $D_7$-circulant $T_{C_7}^-$ gives $6.0$.
  - On $C_7$, fixed rank-3/4/5 Lovász and biorthogonal Haemers factorizations yield **no** core with $F_{1/4} < 4.0$ (only $D_4(4)$ or its unipotent $\mathrm{SL}_4^4$-orbit).
- **Remaining narrow theoretical gap (why Bucket 30 is *not* 100% universally sealed for all 4-tensors):**
  - No *theorem* yet rules out an exotic high-degree **nonlinearly** optimized rank-4/5 factorized tensor (not from fixed Haemers $U,V$ or Lovász umbrella) or an exotic **non-clique-cover** connected-$H$ complex 4-tensor on $C_7$ with $F_{1/4}(T) \in [3.258841, 3.5)$. However, all tested families stayed strictly at `>= 4.0` (and all full-rank non-planted adversarial families stayed at `7.0`).
