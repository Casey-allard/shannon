# `p1_os_lead` — Pod 1 `operator_spaces` Subteam Lead Synthesis

**Verdict:** `killed` (`is_candidate = false`, `gate_passed = false`). Zero viable Species 2 candidates survived across `p1_os_w1`, `p1_os_w2`, `p1_os_w3` (nor sibling `agents/pod1-opspace`).  
**Closest Buckets:** Buckets **3** (Hilbert PSD / $\ell_2$), **4** (Banach $\ell_p$ / Ando), **13** (Schatten-$p$ pinching), **15** (asymmetric $\ell_p \to \ell_q$ / biorthogonal Lovász), **23** (non-convex Schatten-$p$ quasi-norm).  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (`6.0366s`, exit `0`, zero uncaught warnings).  
**Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json), [README.md](README.md).

---

## 1. Subteam Coverage Summary (All Workers Killed)

| Worker | Constructions Tested | Assumptions Broken vs Buckets 3/4/13/15/23 | Gate Outcome |
|---|---|---|---|
| `p1_os_w1` | 8 families: Haagerup products of `R, C, R+C, R∩C` (`S_1, S_2, S_inf`), interpolated `S_p`, `h*_diag` & `gamma_2`, `k=2` Jordan block amplification, asymmetric $\mathbb{Z}_n$-circulants, DSW Haagerup norm, `(R+C)`-split / `(R∩C)` row-col norms, `||M||_1^2/||M||_2^2` ratio | Asymmetric non-commuting operator spaces, non-Hermitian/complex masks, $k=2$ matrix amplifications, non-symmetric circulants, DSW $M_n \otimes_h M_n$ | **KILLED.** `S_inf` hits `vartheta` on `C_5, C_7, Cbar_7` but breaks Gate 1 $\boxtimes$ on `C5_sq` (`7.725425`), `C7_sq` (`19.647475`), `C7_x_Cbar7` (`19.647478`); `S_1` & DSW collapse to `n`; `S_2` & `F7` break Gate 1 & Gate 3; `k=2` collapses via Slice-Map Collapse Thm. |
| `p1_os_w2` | True cb Schur-multiplier norm `gamma_2(M)` (Paulsen Thm 8.7), `gamma_2^*`, asymmetric `nu^2`, weighted diag-prob `gamma_2^{-1}`, `sqrt(phi_Gr)`, `phi_cb_diag1`, plus Cycle-29 bug audit | Breaks Bucket 4 Hadamard failure (`gamma_2(H_4)/gamma_2(H_2)^2 = 1.0` vs `2.0`) and Bucket 15 edge penalty (`gamma_2(K_2(1,1)) = 1.0`) | **KILLED.** `min_haemers_gamma2 = 1`, `lovasz_comp_gamma2 = 1`, `gamma_2(I+A_G)` fails `Kbar_m`; `gamma_2^* = nu^2 = n`; `sqrt(phi_Gr)` is supermultiplicative (`C5_sq`: `13.897324 > 11.180340`); `phi_cb_diag1 = vartheta` on all VT graphs (nuclear-norm PSD forcing). |
| `p1_os_w3` | 5 primal-space ($B|_E=0$) families: `S_p` ($p\ge 1$), `S_p` quasi-norm ($0<p<1$), Haagerup–Kosaki $L_p^{(\theta)}(D)$, row-col $\gamma_{p,q}$, triangular bimodule $\tau_{p,q}$ ($B=LR$), Cholesky handle $\vartheta_p^{\mathrm{chol}}$ | Non-self-dual $p\neq 2$, non-Hermitian $B$, non-$O(N)$-invariant triangular/Cholesky factorizations, primal $B|_E=0$ space | **KILLED.** `S_p` ($p\ge 1$), Kosaki $L_p^{(\theta)}(D)$, and $\gamma_{p,q}$ keep $C_7 \ge \vartheta(C_7)$; `S_p` ($0<p<1$), $\tau_{p,q}$ ($p\neq 2$), and $\vartheta_p^{\mathrm{chol}}$ ($p<2$) crush $C_5$'s unique rank-3 $B_5^*$ below $\sqrt{5}$ (failing Gate 2 & Gate 1 on `C5_sq`). |
| `agents/pod1-opspace` (sibling) | $\phi_p(G)=\|I+A_G\|_{S_p}^p$ ($p\ge 1$), Vrana-wedge LP, $\theta^{1-t}\bar\chi_f^t$ interpolation, `POD1C-SCHATTEN-P1` gate check | Unitary-invariant spectral point (Bucket 4/13); passes Gates 1 & 2 | **KILLED** via `verify_candidate.py` (`gate_result.json`: `passed=false`, failed `gate3.C7_below_vartheta`: `10.207751` vs `3.317667`, margin `-6.890084`). |

---

## 2. Independent Dual-Solver Cross-Check (`CLARABEL` vs `SCS`)

[script.py](script.py) re-implemented all key SDPs/SOCPs/LPs with zero shared code from `p1_os_w1..w3` and ran both `CLARABEL` and `SCS` (`eps=1e-7..1e-10`):

- **62 `CLARABEL` vs `SCS` checks completed in `6.0366s`.**
- **Maximum discrepancy:** `3.731e-07` (at `w2.cycle29.J4.cycle29_diag_only`); next four are `3.076e-07` (`Lovasz_L7` diag-only), `2.244e-07` (`w1.s_inf_asym.Cbar7`), `9.729e-08` (`w1.s_inf_sym.Cbar7`), and `9.237e-08` (`lovasz.G27`).
- **One boundary warning captured cleanly:** `w1.f7a_rc_split.C5_sq` returns `CLARABEL` `optimal_inaccurate` (`4.1231056282`, squared `17.0000000210`) vs `SCS` `optimal` (`4.1231056256`, squared `16.9999999999`, `abs_diff = 2.561e-09`), because $Z=0$ lies on the SOC cone boundary.
- **Note on `n=49` `S_inf`:** `p1_os_w1` ran `SCS` (`eps=1e-6`) alone at `n=49`, producing `~3e-6` drift (`19.64747212`–`19.64747803`). Our exact 2D-DFT LP (`CLARABEL` vs `SCS` `eps=1e-10`) pins both `C7_sq` and `C7_x_Cbar7` to `19.6474745272` (`abs_diff = 1.09e-08` and `3.97e-08`).

---

## 3. Verified Proofs, Structural Unification, and Audit Catches

### What Is Proved / Verified Beyond Worker Reports
1. **Unified Exact Closed Form for `w1` (`S_inf`), `w2` (`phi_Gr / n` & Cycle-29 diag-only SDP):**  
   By exact duality, $\min_{M \in \mathcal{F}_{\overline{L}}(G)} \|M\|_{\mathrm{op}} = \frac{1}{n}\phi_{\mathrm{Gr}}(G)$ on vertex-transitive graphs. On `C5_sq`, `C7_sq`, and `C7_x_Cbar7`, this value matches the closed form $q^2(\cos(\pi/q) - \frac{1}{2}) = \frac{q}{2}(\lambda_{\max}(L_q)-\lambda_{\min}(L_q))$ to solver precision:
   - `C5_sq`: `7.725424859373625` vs `7.725424859373686` (`diff = 6.13e-14`)
   - `C7_sq`: `19.647474527218545` vs `19.647474527218538` (`diff = 7.11e-15`)
   - `C7_x_Cbar7`: `19.64747452713183` vs `19.647474527218538` (`diff = 8.67e-11`)  
   (This also explains why `C7_sq` and `C7_x_Cbar7` returned the exact same `19.64747453...` in `p1_os_w1` and `p1_os_w2`.)
2. **Exact `S_1 = n` witness (`p1_os_w1` `F1`):** $X = 0$ gives $M = J_n \succeq 0$ with $\|J_n\|_{S_1} = n$ identically on every graph (`w1`'s `49.000021`/`49.000027` was solely Huber-smoothing error).
3. **Cycle-29 bug audit verified (`p1_os_w2`):** Directly confirmed in `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_clifford_phase_cvz_and_cbnorm.py` (lines 169–193) that constraining `P, Q` diagonal computes $\|M\|_{\mathrm{op}}$ instead of $\gamma_2(M)$ (`J_4`: `4.0` vs `1.0`; `I+A_C5`: `3.0` vs `1.49442719`; `L_5`: `2.23606798` vs `1.68328157`; `L_7`: `3.31766721` vs `2.31194111`, dual-solver verified `< 3.8e-7`).
4. **Complex `B_5^*` uniqueness gap sealed (`p1_os_w3`):** `p1_os_w3` checked $\operatorname{Sym}^2(\mathbb{R}^3)$ (rank `5`, nullity `1`) but omitted the imaginary block $\Lambda^2(\mathbb{R}^3)$ (dim `3`) for complex Hermitian $B = V_3(X_r + i X_i)V_3^T$. We checked $K_{\text{skew}}$: rank `3`, nullity `0` (singular values `[0.85065081, 0.85065081, 0.52573111]`), closing uniqueness over all of $\mathbb{C}^{5\times 5}$.
5. **Haagerup–Kosaki $L_p^{(\theta)}(D)$ proof closure (`p1_os_w3` Family 2):** Since optimal primal Lovász $B^*$ is entrywise nonnegative on `C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7, G27` (`min >= -1.38e-16`; `0.0` in 2D-DFT), singleton independent sets force $\max_v d_v \le 1$ after normalization, so $d_i^{-\beta} d_j^{-\alpha} \ge 1$ and $\|D^{-\beta}(J+X)D^{-\alpha}\|_{\mathrm{op}} \ge \langle B^*, D^{-\beta}(J+X)D^{-\alpha}\rangle \ge \vartheta(G)$ for **all** $D > 0$ and $\theta \in [0, 1]$ at $p=1$ (and $\ge \sqrt{n^2-2|E|}$ at $p=2$). Confirmed across 7 structured non-uniform `D` profiles on `C_7` (`theta=0.0, 0.25`, min `3.31766721`).
6. **Triangular $\tau_{p,q}$ & Cholesky handle $\vartheta_p^{\mathrm{chol}}$ verification (`p1_os_w3` Families 4 & 5):**
   - For $\tau_{p,q}$: both 3-vertex ordering classes in $C_5$ have nonzero leading $3\times 3$ minor (`P_3`: `0.0049442719`; `K_2+K_1`: `0.0018885438`). 20-start BFGS over $D \in \mathbb{R}_{>0}^3$ reproduces $\tau_{p,q}(B_5^*) = 1.0137782435$ (`p=1.25`), `1.0030819641` (`p=1.5, 3.0`, also `1.0030819641` on `K_2+K_1` order), `1.0005135516` (`p=1.75`), `1.0082049912` (`p=4.0`), with $G = L_3^T L_3$ off-diagonal `0.0763932`.
   - For $\vartheta_p^{\mathrm{chol}}$: exact zero-jitter $L_3$ on $\vartheta(C_5)B_5^*$ gives $w_3 = [0.6687403, 0.6687403, 0.3249197]$ (`res = 2.78e-16`), $\|w_3\|_p = 1.66240031$ (`p=1`), `1.17824851` (`p=1.5`), `1.0` (`p=2`), `0.85836819` (`p=3`). Thus $p < 2$ breaks Gate 2 (`C_5 < sqrt(5)`) and Gate 1 (`C5_sq`), while $p > 2$ has $\|w\|_p \le \|w\|_2$ giving $C_7 \ge \vartheta(C_7)$ (`C5 >= 2.6957 / 3.0349 / 3.4873` at `p = 2.5 / 3 / 4`, and `K_2 >= 2^{1-2/p} > 1`).

### Audit Catches (Minor Reporting Errors in Worker Files)
- **`p1_os_w2` `phi_cb_diag1` on non-VT graphs:** Equal to $\max\{\frac{1}{n}\mathbf{1}^T S\mathbf{1}: S\succeq 0, S_{ii}=1, S_E=0\}$, which is $\le \vartheta(G)$ (not $\ge \vartheta(G)$) on general graphs and fails validity on `K_{1,3}` (`2.5 < 3 = \alpha(K_{1,3})`, verified by both `CLARABEL` and `SCS`, `diff = 5.30e-10`). On vertex-transitive graphs it equals $\vartheta(G)$ identically.
- **`p1_os_w2` `asymmetric_cycle_C7` reference label:** Reported ratio `(1+2c_lov)/gamma_2 = 2.1099162642` equals $\vartheta(\overline{C_7})$ (`diff = 4.44e-16`), not the `vartheta_C7 = 3.31766721` stored in that JSON field.
- **`p1_os_w1` `evaluate_gates` tolerance artifact:** `F1_C_xh_R_S_inf_real_sym` marked `gate2_C5_ge_sqrt5` and `gate3_Cbar7_gt_vartheta_comp` `false` solely because `-5.6e-9` solver drift exceeded its strict `1e-9` threshold; mathematically $S_\infty = \vartheta$ on `C_5, C_7, Cbar_7`.
- **Sibling `pod1-opspace` manifest prose typo:** Wrote `phi_1(Cbar7)=8.494` in claim prose, while its own evaluator, `output.json`, and `gate_result.json` compute `11.98791841486987` (verified here directly from eigenvalues of $I + A_{\overline{C_7}}$).

---

## 4. What Remains Only Numerical
- Global optimality of non-convex multi-start optimizations in `p1_os_w3` outside $B_5^*$ (`Family 1b` on `C_7, Cbar_7`, `Family 3` beyond analytical lower bounds, `Family 4` on `C_7, Cbar_7`, `Family 5` on `C_7, Cbar_7`).
- `tau_{p,q}(B_5^*) > 1` for arbitrary real $p \neq 2$ is numerically pinned at `{1.25, 1.5, 1.75, 3.0, 4.0}` via 20-start BFGS (with the structural off-diagonal obstruction $G_{ij} \neq 0$ documented); no symbolic proof for all $p \neq 2$ is claimed.
- `p1_os_w1` `F1` complex `S_inf` (`n <= 7`) and `F5` random complex circulant trials (though convexity proves real symmetrization).

## 5. Exact Subteam Obstruction (What Any Future Operator-Space Route Must Break)
Every operator-space transplant tested falls into one of two dead zones:
1. **Collapse at or above $\vartheta(C_7)$ (Buckets 3, 4, 13, 15):** Scalar collapse (`R, C, R+C, R∩C` $\to \ell_2$; Haagerup $\to S_1, S_2, S_\infty$), $k\ge 2$ slice-map collapse, nuclear-norm PSD forcing (`phi_cb_diag1`), entrywise-nonnegative $B^*$ Kosaki collapse, and VT lower bounds ($\gamma_{p,q}$) lock $C_7 \ge \vartheta(C_7)$ (with intermediate norms breaking $\boxtimes$-submultiplicativity).
2. **Rank-penalty over-kill of $C_5$ (Bucket 23 + primal norms tighter than $S_1$):** Every tested norm tighter than $S_1$ that preserves rank-1 independent sets lowers $C_7$ *only* by penalizing matrix rank, which unavoidably crushes $C_5$'s unique rank-3 optimal matrix $B_5^*$ below $\sqrt{5}$ — failing Gate 2 and Gate 1 (`C5_sq`).

Therefore, **zero viable Species 2 candidates** exist in this subteam run; `checks/verify_candidate.py` was not re-run in `p1_os_lead` (sibling `agents/pod1-opspace/candidates/schatten_p1/gate_result.json` already records the expected Gate 3 kill for `POD1C-SCHATTEN-P1`). Any surviving operator-space candidate must simultaneously avoid scalar/slice-map/PSD collapse *and* distinguish $C_5$'s unique rank-3 $B_5^*$ from $C_7$'s optimal face without penalizing rank blindly.
