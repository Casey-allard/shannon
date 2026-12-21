# `p2_w22` — Banach Tensor Norms ($d_2, g_2, \varepsilon, \pi, \gamma_2$) on Zero-on-Non-Edge Fitting Operators

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`). None of the tested Banach tensor norms or interpolated/asymmetric variants separates $C_7$ from $\overline{C_7}$ strictly beyond $\vartheta(C_7)$ while passing Gates 1–3.

## Closest Exclusion Buckets
- **Buckets 3, 4, 10, 13, 15** (Hilbert/PSD/orthogonal reps, Banach operator-norm extensions, 3-tensor projective norm, Schatten-$p$ pinching, asymmetric $\ell_p \to \ell_q$).

## What Is Proved (Written Proofs, Verified Numerically)

1. **Sign-Flip Pinching Obstruction (kills all Way-1 direct fitting norms $\inf_{A \text{ fits } G} f(\alpha(A))$):**
   Let $\alpha$ be any convex gauge/norm invariant under diagonal sign conjugations $A \mapsto D_\sigma A D_\sigma$ ($\sigma \in \{\pm 1\}^n$). Every Banach tensor norm ($\varepsilon_{p,q}, \pi_{p,q}, g_2, d_2, \gamma_2, \gamma_2^*, \mathcal{N}_{p,q}$) and every convex/complex/geometric interpolation between them has this invariance. Averaging over $\sigma$ gives
   $$\alpha(I_n) = \alpha\Bigl(\frac{1}{2^n}\sum_{\sigma} D_\sigma A D_\sigma\Bigr) \le \alpha(A)$$
   for **every** (symmetric or non-symmetric, real or complex) matrix $A$ with $A_{ii} = 1$. Any monotone transform $f(\alpha(\cdot))$ passing Gate 1 ($\phi(\overline{K}_m) \ge m$) is therefore locked at $\phi(G) \ge n$ ($C_5 \ge 5$, $C_7 \ge 7$, $\overline{C_7} \ge 7$).
   - Verified numerically in `family_A_direct_zo_pinching`: `min_alpha / alpha(I_n) = 1.00000000` (within `5.3e-9`) across `S1_pi22`, `g2_l2_linf`, `d2_linf_l2`, `gamma2`, `N_2_1`, `N_4_1`, `N_2_2` on `C5`, `C7`, `Cbar7`.

2. **Vertex-Transitive Collapse of the Entire $\mathcal{N}_{p,q}$ ($S_1$–$g_2$–$d_2$–$\gamma_2$) Square (kills all Way-2 interpolations):**
   Define
   $$\mathcal{N}_{p,q}(A) := \min \Bigl\{ \sqrt{\|\operatorname{diag}(P)\|_p \|\operatorname{diag}(Q)\|_q} : \begin{pmatrix} P & A^T \\ A & Q \end{pmatrix} \succeq 0 \Bigr\},$$
   which recovers $\|A\|_{S_1} = \pi_{2,2}(A)$ at $(1,1)$, $g_2(A;\ell_2,\ell_\infty)$ at $(\infty,1)$, $d_2(A;\ell_\infty,\ell_2)$ at $(1,\infty)$, and $\gamma_2(A)$ at $(\infty,\infty)$, and satisfies $\mathcal{N}_{p,q}(I_n) = \mathcal{N}_{p,q}(J_n) = n^{(1/p+1/q)/2}$ and $\otimes$-submultiplicativity for all $(p,q) \in [1,\infty]^2$.
   Setting
   $$\Phi_{\mathcal{N}_{p,q}}(G) := \frac{n^2}{\max\bigl\{\mathbf{1}^T A \mathbf{1} : A_{ii}=1,\, A_{ij}=0\text{ on }\overline{E}(G),\, \mathcal{N}_{p,q}(A) \le n^{(1/p+1/q)/2}\bigr\}},$$
   for **every** vertex-transitive graph $G$, convexity and $\operatorname{Aut}(G)$-averaging make $\operatorname{diag}(P) = p_0\mathbf{1}$ and $\operatorname{diag}(Q) = q_0\mathbf{1}$ constant, reducing the two norm bounds to $p_0 q_0 \le 1$ (independent of $(p,q)$!). Rescaling $(P,Q) \mapsto (tP, t^{-1}Q)$ sets $p_0 = q_0 = 1$, forcing $\operatorname{Tr}(P + Q - A - A^T) = 0$, hence $P = A^T$, $Q = A$, and **$A = A^T \succeq 0$**.
   - Therefore $\Phi_{\mathcal{N}_{p,q}}(G) = \vartheta(G)$ **identically** on every vertex-transitive graph for all $(p,q) \in [1,\infty]^2$, and any nonzero skew-symmetric edge component ($A_{i,i+1} \ne A_{i,i-1}$) is strictly **infeasible**.
   - Verified numerically in `family_BC_interpolated_corners` (max deviation from $\vartheta$ on `C5, C7, Cbar7` is `2.52e-9`; `max_asym_C7 <= 9.95e-10`) and `family_E_skew_asymmetry_cycles` (`c_skew = 0.25` infeasible on every corner; free `c_skew <= 1.7e-8`).
   - Exact 2D-DFT cross-check on `C5_sq, C7_sq, C7_x_Cbar7` matches $\vartheta$ to `<= 6.91e-10`: `C5_sq = 5.000000001`, `C7_sq = 11.006915699`, `C7_x_Cbar7 = 7.000000000`.

## What Was Killed Numerically

- **Dual $\mathcal{N}_{p,q}^*$ (`psi_Npq_dual`, interpolating $\|\cdot\|_{\mathrm{op}}, \pi_2, \gamma_2^*$):**
  - On non-vertex-transitive `P_3`, it genuinely varies from `2.000000` (`(1,1)`) down to `5/3 = 1.666667 < alpha(P_3) = 2` (`gamma_2`, failing validity!).
  - On vertex-transitive `C5, C7, Cbar7`, it collapses identically to $\vartheta(G)$ (max dev `2.35e-8`).
  - **Fails Gate 1 submultiplicativity** because minimizing $\|B\|_2$ (rather than $\lambda_{\max}(B)$) penalizes large negative eigenvalues in tensor products: `C5_sq = 7.725425 > 5.0`, `C7_sq = 19.647475 > 11.006916`, `C7_x_Cbar7 = 19.647475 > 7.0`.

- **True non-Hilbert $\pi_{p,p'}$ ($p \ne 2$, dual of $\|\cdot\|_{p \to p}$):**
  - At $p = 1$ ($\pi_{1,\infty}(A) = \sum_i \max_j |A_{ij}|$), exact LP gives `C5 = 5/3 = 1.666667 < sqrt(5)` (fails Gate 2 and `< alpha(C5)`), `C7 = 7/3 = 2.333333 < 3`, `Cbar7 = 7/5 = 1.400000 < 2`, `C7 * Cbar7 = 49/15 = 3.266667 < 7`.
  - For all $p \in (1,\infty) \setminus \{2\}$, Riesz–Thorin symmetrization $\|B\|_{2\to 2} \le \|B\|_{p\to p}$ (symmetric $B$) implies $\{A : \pi_{p,p'}(A) \le n\} \supseteq \{A : \|A\|_{S_1} \le n\}$, pulling `Phi` strictly below $\vartheta$ on **both** `C5` and `C7`. Verified directly via dual witness maximization: for `p = 1.5` and `p = 3.0`, `c = c_lov + 0.005 = 0.623034` remains feasible on `C5` (`Phi(C5) <= 2.226113 < sqrt(5)` — fails Gate 2), whereas at `p = 2.0` it is infeasible (`5.028471 > 5`).

- **Diagonal-vs-edge asymmetric scaling $A_w = I + w E$ (`family_F_weighted_diag_edge`):**
  - `w = 0.5`: `C5 = 1.440036 < sqrt(5)` (fails Gate 2), `C7 = 2.174026`, `Cbar7 = 1.242162` (`C7*Cbar7 = 2.700493 < 7`), and fails Gate 1 (`C5_sq - C5^2 = +0.704075`, `C7_sq - C7^2 = +1.473401`, `C7_x_Cbar7 - C7*Cbar7 = +1.068737`).
  - `w = 1.0`: recovers $\vartheta$ exactly (`C5 = 2.236068, C7 = 3.317667, Cbar7 = 2.109916`).
  - `w = 2.0`: passes Gate 1 and Gate 2, but pushes `C7 = 4.501729 > vartheta(C7)` (fails Gate 3).

- **Direct injective norm $\varepsilon_{p,q} = \|A\|_{p' \to q}$ (`eps_pq_direct_zo`):**
  - Matches Bucket 4/15: adding off-diagonal entries to $I_n$ strictly increases $\|A\|_{p'\to q}$ for symmetric $A$, locking the optimum at $I_n$ (or failing submultiplicativity for $p' > q$).

## Executable Gate Verification
- `manifest.json` + `evaluate.py` ran through `checks/verify_candidate.py` (see `gate_result.json`).
