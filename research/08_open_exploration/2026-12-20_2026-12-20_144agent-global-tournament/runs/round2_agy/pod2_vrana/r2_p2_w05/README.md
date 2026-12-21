# `r2_p2_w05` — Non-Diagonal-Dominant Asymmetric Bilinear Corner Search

**Pod:** `pod2_vrana` | **Is candidate:** `false` | **Gate passed:** `false` | **Status:** `proved (written proof)` (negative result / no survivor)

Reproduce with:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
Runtime: `32.01 s`, zero warnings, `65/65` `CLARABEL` SDPs `optimal` (`min_dual_eig = +2.042e-11`, `max_eq_residual = 4.417e-11`, `max_duality_gap = 4.647e-08`).

## Scope
Tested non-diagonal-dominant asymmetric bilinear forms $b_i = u_i^T M v_i$ with non-Hermitian ($M \neq M^*$) and non-PSD ($M \not\succeq 0$) $M$ (targeting assumptions behind Buckets 3 and 29), specifically checking the $C_7 \boxtimes \overline{C_7}$ diagonal pinch $\Delta = \{(i,i) : i \in \mathbb{Z}_7\}$, the 8-vertex graph $\overline{C_7} \sqcup K_1$, and all 19 Gate v8 graph keys (`K_2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Cbar9, C13, Pet, Petbar, C5, C7, Cbar7, C5_sq, C7_sq, C9_sq, C7_x_Cbar7`).

## 1. Proved (written proof)

1. **Test 1 — Non-Hermitian / non-PSD operator-norm corner collapses to $\ge \vartheta(G)$:**
   For any $B = S + K$ ($S = S^T$, $K = -K^T$, $S_{ij} = 1$ on $\{i=j\} \cup \overline{E}$) or complex-symmetric $B = S + i T$ ($T = T^T$, $T_{ij} = 0$ on $\{i=j\} \cup \overline{E}$), every real unit vector $x$ satisfies
   $$x^T S x = \operatorname{Re}(x^T B x) \le \|B\|_{\mathrm{op}},$$
   so $\min \|B\|_{\mathrm{op}} \ge \min \lambda_{\max}(S) = \vartheta(G)$ even when skew-symmetric $K$ is completely unrestricted on **all** off-diagonal pairs (including non-edges).
2. **Regime 2a — Separate orthonormal reps $(U, V)$ of $G$ with $\|M\|_1 \le 1$ collapse to $\operatorname{TH}(\overline{G})$:**
   Taking SVD $M = \sum_k \sigma_k a_k c_k^T$ with $\sum_k \sigma_k \le 1$, AM–GM yields
   $$b_i = u_i^T M v_i = \sum_k \sigma_k (u_i^T a_k)(v_i^T c_k) \le \sum_k \sigma_k \frac{(u_i^T a_k)^2 + (v_i^T c_k)^2}{2} \in \operatorname{conv}(\operatorname{TH}(\overline{G})) = \operatorname{TH}(\overline{G}),$$
   for every non-Hermitian, non-PSD $M$ with $\|M\|_1 \le 1$.
3. **Regime 2e — Symplectic $\Omega = \begin{pmatrix}0&1\\-1&0\end{pmatrix}$ collapses to Bucket 5 (Krein space) under $\otimes$:**
   $\Omega$ is non-Hermitian and skew-symmetric, yet $\Omega \otimes \Omega$ is **symmetric indefinite** with eigenvalues $\{-1, -1, +1, +1\}$, mapping cross-orthogonality directly back to Krein-space indefinite orthogonality (Bucket 5).
4. **Circulant non-Hermitian perturbation on $C_n$ strictly worsens $\rho(A)$:**
   With $A_{i,i+1} = 1 - a$, $A_{i,i-1} = 1 - b$, $|\lambda_k|^2 = (a+b)^2\cos^2(2\pi k/n) + (a-b)^2\sin^2(2\pi k/n)$ is minimized at $a = b$ (Hermitian).

## 2. Exact / Analytical Counterexamples & Baselines

- **Regime 2b ($\|M\|_{\mathrm{op}} \le 1$ or $\rho(M) \le 1$):** on $\overline{K}_2$, the non-Hermitian rotation $R(0.3)$ ($\|R\|_{\mathrm{op}} = \rho(R) = 1$) gives $\sum b = 1.910673 > 1$. On $C_7 \boxtimes \overline{C_7}$ diagonal pinch, $\sum_{i=0}^6 b_i b'_i = 7.000000 > 1$.
- **Regime 2c (unit-norm cross-biorthogonal $u_i^T v_j = 0$ on non-edges, $\|u_i\|=\|v_i\|=1$, rank-1 nilpotent $M = a c^T$ with $a \perp c$):** on $\overline{K}_2$, $u_1=(1,0), v_1=(\tfrac{1}{\sqrt2},-\tfrac{1}{\sqrt2}), u_2=(-\tfrac{1}{\sqrt2},-\tfrac{1}{\sqrt2}), v_2=(0,1)$ with $a=(\tfrac{1}{\sqrt2},\tfrac{1}{\sqrt2}), c=(\tfrac{1}{\sqrt2},-\tfrac{1}{\sqrt2})$ gives $b_1 = b_2 = 1/\sqrt{2}$, $\sum b = \sqrt{2} = 1.414213562373095 > 1$.
- **Regime 2d (exact biorthogonal $u_i^T v_j = \delta_{ij}$, $\|u_i\|\|v_i\| \le \kappa$, $\kappa = 1.5$):** on $\overline{K}_1$, Jordan block $J_2$ gives $b_1 = \sqrt{\kappa^2 - 1} = 1.118034 > 1$. On $C_7 \boxtimes \overline{C_7}$, the oblique diagonal pinch operator $P_\Delta = \sum_{i=0}^6 (v_i u_i^T) \otimes (v'_i u'_i{}^T)$ (active-block tilt `0.8`) is an exact rank-7 non-Hermitian idempotent (`idempotent_err_F = 3.48e-15`, `trace = 7.0`, `biorthogonal_err <= 1.11e-15`) with $\|P_\Delta\|_{\mathrm{op}} = 1.309808 > 1$.
- **Regime 2e ($\Omega$ on $\overline{K}_2$):** unit isotropic vectors give $b_1 = b_2 = 1$, $\sum b = 2.0 > 1$.
- **Spectral radius $\rho(A)$ on $P_3$:** both real non-Hermitian `[[1,1,1],[-1,1,0],[1,0,1]]` and complex-symmetric non-Hermitian `[[1,i,1],[i,1,0],[1,0,1]]` have characteristic polynomial $(\lambda-1)^3$, giving $\rho(A) = 1.0 < 2.0 = \alpha(P_3)$, and $\|A^k\|_{\mathrm{op}}^{1/k} = 1.949650 < 2.0$ starting at $k = 4$.
- **$\mathrm{Petbar}$ complex-symmetric `||B||_op`:** $B = I + A_{\mathrm{Pet}} - \tfrac14 A_{\overline{\mathrm{Pet}}}$ has spectrum $\{2.5^6, -1.25^4\}$, exact $\|B\|_{\mathrm{op}} = 2.5 = \vartheta(\overline{\mathrm{Pet}})$. (Note: raw `4n x 4n` `CLARABEL` hit `optimal_inaccurate` at `2.5000000226`, `min_dual_eig = 3.86e-10`, `eq_res = 3.61e-14`, due to 6-fold degeneracy at `+2.5`.)
- **$\overline{C_7} \sqcup K_1$ (8 vertices):** exact $\alpha = 3$, $\vartheta(\overline{C_7} \sqcup K_1) = 3.1099162606139936 = \vartheta(\overline{C_7}) + 1$ (diff `3.56e-9`); uniform corner validity requires $2 c_{\overline{C_7}} + c_{K_1} \le 1$ (since $\alpha(\overline{C_7}) = 2$).
- **Exact entrywise/norm baselines** (recorded for all 19+1 keys): $C_7$: $\rho(|A|)=\|A\|_{1\to1}=\|A\|_{\infty\to\infty}=5$, $\|A\|_F \ge \sqrt{35}=5.916$, $\|A\|_1 \ge 7$; $\overline{C_7}$: $3, 3, 3, \sqrt{21}=4.583, 7$.

## 3. Numerical (`CLARABEL`-verified & optimization)

- **Test 1 (`CLARABEL`, 65 SDPs, all `optimal`):**
  - `edge_skew`, `all_skew`, and `complex_sym` all satisfy `min(val - theta) >= -2.12e-8` across tested keys.
  - Because $\|B\|_{\mathrm{op}}$ also bounds $-\lambda_{\min}(S)$, it strictly **exceeds** $\vartheta(G)$ on `Cbar9` (`2.156973` vs `2.064178`, excess `+0.092795`) and on `C5_sq` (`7.725425 = 25(\cos(\pi/5) - \tfrac12)` vs `5.0`, excess `+2.725425`, reproducing Bucket 29's `S_inf`).
- **Regime 2a (`CLARABEL` + 200 random non-Hermitian/non-PSD $M$):**
  - SDP max uniform $r$ on $C_7$ over $\|M\|_1 \le 1$ hits `0.3014166069` (`r_C7 + 4.81e-10`; optimal $M$ is symmetric, `||M - M^T||_F = 2.44e-15`).
  - Purely skew-symmetric $M$ ($\|M\|_1 \le 1$) gives `0.126850`.
  - Random non-Hermitian/non-PSD $M$ (`nilpotent_rank1, jordan_2x2, skew_indef, cyclic_shift`) max $C_7 \boxtimes \overline{C_7}$ diagonal pinch = `0.118869 <= 1.0`.
- **Non-Hermitian $\rho(A)$ and $\|A^k\|_{\mathrm{op}}^{1/k}$ optimization:**
  - $\rho(A)$ violates $\alpha$ / Gate 2: `P3 = 1.001345`, `C4 = 1.408022`, `C5 = 1.518053`, `C7 = 2.003992`.
  - $\|A^2\|_{\mathrm{op}}^{1/2}$ violates Gate 2 on $C_5$ (`2.123304 < sqrt(5) = 2.236068`, deficit `0.112764`, BFGS 8 restarts; and $A_G$ with $1$ on non-edges is not $A_G \otimes A_H$ closed for strong products).
  - $\|A^3\|_{\mathrm{op}}^{1/3}$ violates `C4` (`1.794344 < 2`), `C5` (`2.083934 < sqrt(5)`), and `C7` (`3.202732 < 3.258840`).

## 4. Killed / Refuted

All five non-diagonal-dominant asymmetric bilinear regimes (2a–2e), non-Hermitian operator-norm SDP variants (`edge_skew`, `all_skew`, `complex_sym`), non-Hermitian spectral radius $\rho(A)$, and finite-power norms $\|A^k\|_{\mathrm{op}}^{1/k}$ ($k \ge 2$) are **killed/refuted**: none produces a valid, Kronecker-closed corner with $\phi(C_7) < \vartheta(C_7)$ surviving the $C_7 \boxtimes \overline{C_7}$ diagonal pinch and $\overline{C_7} \sqcup K_1$.
