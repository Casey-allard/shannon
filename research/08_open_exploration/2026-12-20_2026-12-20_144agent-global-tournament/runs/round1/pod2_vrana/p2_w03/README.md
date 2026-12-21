# p2_w03 — Paulsen Off-Diagonal 2×2 Matrix-System Asymmetric CP-Map Dual Corners

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false` — exact Lovász collapse on Gate 3).

## Closest Closed Buckets & What Assumption Was Broken
- **Closest buckets:** Bucket **3** (Hilbert-Space / PSD / Orthogonal Rep), Bucket **10** (Non-Self-Dual Matrix Cones), Bucket **15** (Asymmetric $\ell_p \to \ell_q$ & Biorthogonal Lovász).
- **Assumptions explicitly tested/broken:** Hermitian symmetry ($M \ne M^*$), equal diagonal blocks ($P \ne Q$, $P_{vv} = \alpha_v, Q_{vv} = 1/\alpha_v$), support restriction of $P, Q$ to $S_G$ (allowing arbitrary off-diagonal $P, Q \in M_n(\mathbb{C})_+$ via Paulsen's Schur-cb $\gamma_2$ lemma), self-adjointness of $S_G$ (directed cycle $S_{\vec{C}_7}$), complete positivity ($\mathrm{BP}(2, n)$ block-positive cone), and operator-norm contraction (Sz.-Nagy–Foiaș $\mathcal{C}_\rho$ for $\rho > 2$).

## Summary of Results (5 Constructions)

### 1. Proved Exact Collapses (`proved (written proof)` + numerically verified in `script.py` / `output.json`)

- **P1a — Null-Vector Lock ($P_{vv} = Q_{vv} = M_{vv} = 1$, $P, Q \in M_n(\mathbb{C})_+$ unconstrained):**
  For each $v$, $z_v = (e_v, -e_v)^T$ satisfies $z_v^* W z_v = 1 + 1 - 1 - 1 = 0$. Since $W \succeq 0$, $W z_v = 0$, forcing $P = M = M^* = Q \succeq 0$ even when $P, Q$ are *not* restricted to $S_G$ and $M$ is *not* assumed Hermitian. Verified numerically on $C_5, C_7, \overline{C_7}$ ($\max|P-M|, \max|M-M^*| \sim 10^{-11}$ or less; exact collapse to $\vartheta$).
- **P1b — Asymmetric Vector-Handle Corner ($P, Q \in S_G^+$, $M \in S_G$ non-Hermitian, $|m_v| < 1$ or vertex-dependent $P_{vv} = \alpha_v, Q_{vv} = 1/\alpha_v$):**
  Diagonal similarity scaling ($D_\alpha$) removes all $\alpha_v > 0$, and diagonal unitary conjugation ($D_\theta, D_\phi$) strips all unit-modulus phase twists $\eta_v = e^{2\pi i v/n}$ and reduces the valid weight $b_v = |z_{+,v}|^2 + |z_{-,v}|^2$ directly into $\operatorname{TH}(\overline{G})$ (verified on $C_5, C_7, \overline{C_7}$ with `fourier`, `same`, `i_same`, `m_val in {0, 0.2, 0.5, 0.8}`, and non-constant `alphas`).
- **P2 — Asymmetric Paulsen Schur-cb ($\gamma_2$) Dual Corner ($P, Q \in M_n(\mathbb{C})_+$ arbitrary, $P_{vv} = Q_{vv} = 1$, $M \in S_G$ non-Hermitian, $M_{vv} = 1$, $\begin{pmatrix} P & M - cJ \\ M^* - cJ & Q \end{pmatrix} \succeq 0$):**
  - **Validity (every graph $G$):** On any independent set $I$ of size $k$, $M[I,I] = I_k$, and $S_k$-averaging yields $\gamma_2(I_k - cJ_k) \le 1 \iff c \le 2/k$, so $b_v = c/2 \in \operatorname{STAB}(G)^\circ$.
  - **Exact Universal Collapse Theorem (every graph $G$, not only vertex-transitive):** Let $X^* \in \operatorname{TH}(G)$ be optimal for $\vartheta(G)$ ($\operatorname{Tr}(X^*) = 1$, $X^* \succeq 0$, $X^*_E = 0$, $\sum X^*_{uv} = \vartheta(G)$). Normalizing $C_{uv} = X^*_{uv}/\sqrt{X^*_{uu} X^*_{vv}}$ gives an orthonormal-representation Gram matrix, so $\lambda_{\max}(C) \le \vartheta(G) \iff \operatorname{diag}(X^*) \succeq \frac{1}{\vartheta(G)} X^*$. Setting $B := \frac{1}{2\vartheta(G)} X^*$ and $D := \frac{1}{4}\operatorname{diag}(X^*)$, the dual matrix
    $$Y := \begin{pmatrix} D & B - D \\ B - D & D \end{pmatrix} \succeq 0$$
    is unitarily congruent to $\operatorname{diag}(B, 2D - B) \succeq 0$, has $\operatorname{Tr}(D) = 1/4$, $\sum(B-D) = 1/4$, and $(B-D)_E = 0$. Pairing $W$ with $Y$ kills the skew-Hermitian part of $M$ identically (since $B - D$ is Hermitian) and gives
    $$0 \le \langle W, Y \rangle = 2\operatorname{Tr}(B) - \frac{c}{2} = \frac{1}{\vartheta(G)} - \frac{c}{2} \implies \frac{c}{2} \le \frac{1}{\vartheta(G)}.$$
    Verified with explicit primal+dual certificates on 11 graphs including non-vertex-transitive $P_3, P_4, K_1 \sqcup C_5$ as well as $G_{27}, C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}$.
- **P4 — Block-Positive (Positive Non-CP) Cone $\mathrm{BP}(2, n)$:**
  Testing $W = \begin{pmatrix} P - u u^* & M - u w^* \\ M^* - w u^* & Q - w w^* \end{pmatrix} \in \mathrm{BP}(2, n)$ ($P, Q, M \in S_G$, $P_{vv} = Q_{vv} = M_{vv} = 1$) at $(a, b) = (1, -1)$ forces $P + Q - M - M^* \succeq (u - w)(u - w)^*$, whose diagonal vanishes on every independent set $I$, forcing $u = w$. Testing at $(a, b) = (1, 1)$ then gives $S = (P+Q+M+M^*)/4 \in S_G^+$, $S_{vv} = 1$, $S \succeq u u^*$, collapsing even $\mathrm{BP}(2, n)$ to $\operatorname{TH}(\overline{G})$.

### 2. Killed / Invalid Variants (`refuted` / `numerical` in `script.py` / `output.json`)

- **P2 with $M_{vv} = t \in [0, 1)$:** Fails independent-set validity on $\overline{K}_m$ because $\gamma_2(t I_k - c J_k) \le 1 \iff c \le 1 - (1 - 2/k)t \to 1 - t > 0$ as $k \to \infty$.
- **P2 with vertex-dependent diagonals $P_{vv} = \alpha_v, Q_{vv} = 1/\alpha_v$:** Strictly degrades $C_7$ radius below $1/\vartheta(C_7)$ (`0.301417` $\to$ `0.255182` $\to$ `0.216943`).
- **P3 — Directed Cycle Operator System $\mathcal{S}(S_{\vec{C}_n})$:** Fails strong-product closure ($S_{\vec{C}_7}^{\otimes 2}$ omits $(i,j) \to (i+1,j-1)$ edges of $C_7^{\boxtimes 2}$) and gives strictly worse $\gamma_2$ values (`C5: 3.659972`, `C7: 5.475155`).
- **P5 — Sz.-Nagy–Foiaș / Ando Operator-Radius Classes $\mathcal{C}_\rho$:** For $\rho \in [1, 2]$, symmetrizes back to $\vartheta(C_7)$. For $\rho > 2$, fails principal-submatrix monotonicity on nilpotent $T_{\mathrm{nil}} = \begin{pmatrix} 1 & 1 \\ -1 & -1 \end{pmatrix}$ ($\operatorname{spec} = \{0,0\}$): $w_3(T_{\mathrm{nil}}) = 0.666667 < 1 = w_3(T_{\mathrm{nil}}[0,0])$, destroying validity on independent sets.

## Gate Execution (`checks/verify_candidate.py`)
Ran `evaluate.py` via `checks/verify_candidate.py` in `47.42s` (exit code `2`, zero warnings):
- **Gate 1 (Validity & Submultiplicativity):** PASS (`Kbar_2 = 2.000000`, `Kbar_3 = 3.000000`, `Kbar_4 = 4.000000`, `C5_sq = 5.000000`, `C7_sq = 11.006916`, `C7_x_Cbar7 = 7.000000`).
- **Gate 2 ($C_5$):** PASS (`C5 = 2.2360679928 >= sqrt(5)`).
- **Complement Duality:** PASS (`C7 * Cbar7 = 7.0000001829 >= 7`).
- **Gate 3 ($C_7 < \vartheta(C_7)$):** **FAIL** (`C7 = 3.3176672363` vs `3.3176672074`, margin `-2.89e-8`; `Cbar7 = 2.1099163009`, solver tolerance `+3.68e-8` around exact `vartheta(Cbar7) = 2.1099162642`).

## Files
- `script.py` — full P1–P5 test suite and universal dual-certificate verifier.
- `output.json` — captured JSON output of `script.py`.
- `evaluate.py` — Species 2 evaluator for the asymmetric Paulsen Schur-cb ($\gamma_2$) corner.
- `manifest.json` — gate manifest with Buckets 1–28 attestation.
- `gate_result.json` — output of `checks/verify_candidate.py`.
- `submission.json` — structured submission record.
- `README.md` — this summary.
