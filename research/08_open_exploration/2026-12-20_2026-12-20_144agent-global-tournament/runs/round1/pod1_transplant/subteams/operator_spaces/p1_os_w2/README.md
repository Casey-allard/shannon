# p1_os_w2 — Completely-Bounded (cb) Schur-Multiplier Norms

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`).  
**Closest obstruction buckets:** Buckets **3**, **4**, and **15**.  
**Script & output:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w2/script.py) (9.364s under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w2/output.json).

---

## 1. Exact Definition & Assumptions Broken (Buckets 4 & 15)

By Paulsen (Thm 8.7), the completely-bounded Schur-multiplier norm of $M \in M_n(\mathbb{C})$ equals the factorization norm:
$$\|M\|_{\mathrm{cb}} = \gamma_2(M) = \min \left\{ t \ge 0 : \exists P, Q \in \mathrm{PSD}_n,\; \operatorname{diag}(P) \le t\mathbf{1},\; \operatorname{diag}(Q) \le t\mathbf{1},\; \begin{pmatrix} P & M \\ M^* & Q \end{pmatrix} \succeq 0 \right\},$$
with exact dual $\gamma_2(M) = \max_{\|u\|_2=\|v\|_2=1} \|\operatorname{diag}(u) M \operatorname{diag}(v)\|_1$.

- **Breaks Bucket 4 (Hadamard failure):** Verified via CLARABEL SDP: $\gamma_2(H_2) = 1.4142135624$, $\gamma_2(H_4) = 1.9999999999$, ratio `0.9999999999` (vs. $\|H_4\|_{\infty \to 1} / \|H_2\|_{\infty \to 1}^2 = 8/4 = 2.0$). Also verified on non-Hermitian asymmetric $A \otimes B$ (`ratio = 1.0000000041`).
- **Breaks Bucket 15 ($\ell_p \to \ell_q$ penalty):** $\gamma_2(K_2(1,1)) = 1.0 = \gamma_2(I_2)$, and $\gamma_2(I + c(A^+ + A^-)) = 1.0$ across $c \in [-0.5, 0.5]$ on $C_5$ and $C_7$.
- **Prior-art bug audit (Cycle 29):** `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_clifford_phase_cvz_and_cbnorm.py` constrained `P, Q` to be **diagonal** (`cp.diag(d1)`), which actually computes the operator norm $\|M\|_{\mathrm{op}}$ rather than $\gamma_2(M)$:
  - $J_4$: true $\gamma_2 = 1.0$ vs. Cycle-29 SDP `4.00000013` ($\|J_4\|_{\mathrm{op}} = 4.0$).
  - $I + A_{C_5}$: true $\gamma_2 = 1.49442719$ vs. Cycle-29 SDP `3.0`.
  - $L_5$ (Lovász dual on $C_5$): true $\gamma_2 = 1.68328157$ vs. Cycle-29 SDP `2.23606804`.
  - $L_7$ (Lovász dual on $C_7$): true $\gamma_2 = 2.31194111$ vs. Cycle-29 SDP `3.31766751`.

---

## 2. What Is Proved (Written Proofs + Dual Certificates)

Let $\mathcal{F}_H(G) = \{A \in M_n(\mathbb{C}) : A_{ii}=1,\; A_{ij}=0 \text{ on non-edges } \overline{E}(G)\}$ and $\mathcal{F}_{\overline{L}}(G) = \{M \in M_n(\mathbb{C}) : M_{ii}=1,\; M_{ij}=1 \text{ on } \overline{E}(G)\}$.

1. **$\min_{A \in \mathcal{F}_H(G)} \gamma_2(A) = 1$** (real, symmetric, asymmetric, or complex): $A_{ii}=1 \implies P_{ii} Q_{ii} \ge 1 \implies t \ge 1$; attained at $A = P = Q = I_n$.
2. **$\min_{A \in \mathcal{F}_H(G)} \gamma_2^*(A) = n$** (valid & submultiplicative): $\gamma_2^*(A) \ge |\langle A, I_n\rangle| = n$; attained at $A = D_1 = D_2 = I_n$.
3. **$\min_{A \in \mathcal{F}_H(G)} \nu(A)^2 = n$** where $\nu(A)^2 = \min\{\max_i P_{ii} \cdot \operatorname{Tr}(Q) : \begin{pmatrix} P & A \\ A^* & Q \end{pmatrix} \succeq 0\}$ (valid & submultiplicative): $\max_i P_{ii}\cdot \operatorname{Tr}(Q) \ge \sum_i P_{ii} Q_{ii} \ge n$; attained at $A = P = Q = I_n$.
4. **$\min_{M \in \mathcal{F}_{\overline{L}}(G)} \gamma_2(M) = 1$** (real or complex): $M_{ii}=1 \implies t \ge 1$; attained at $M = P = Q = J_n$.
5. **Weighted diagonal-prob $\left(\min_{A_{ii}=w_i\ge 0,\sum w_i=1, A_{\overline{E}}=0}\gamma_2(A)\right)^{-1} = n$**: $\gamma_2(A) \ge \max_i w_i \ge 1/n$; attained at $I_n/n$ (and $J_n/n$ on $K_n$).
6. **Exponent-asymmetric $(\alpha, 1-\alpha)$ cb norm ($\alpha \ne 1/2$):** $\inf \|\operatorname{diag}(P)\|_\infty^\alpha \|\operatorname{diag}(Q)\|_\infty^{1-\alpha} = 0$ identically by rescaling $(P, Q) \mapsto (cP, c^{-1}Q)$.
7. **Exact collapse of $\phi_{\mathrm{cb}\text{-}\mathrm{diag1}}(G) := \max\{\frac{1}{n}\operatorname{Re}\langle J, X\rangle : \gamma_2(X) \le 1,\; X_{ii}=1,\; X_E=0\} = \vartheta_{\mathrm{VT}}(G)$** (for **every** graph $G$, even non-Hermitian/complex $X$): take $u=v=n^{-1/2}\mathbf{1}$ in the dual of $\gamma_2$ to get $\|X\|_1 \le n\gamma_2(X) \le n$. Symmetrizing $S = (X+X^*)/2$ preserves $S_{ii}=1$ ($\operatorname{Tr}(S)=n$), $S_E=0$, and $\operatorname{Re}\langle J, X\rangle$, with $\|S\|_1 \le \|X\|_1 \le n$. Hence $\sum_k |\lambda_k(S)| \le \sum_k \lambda_k(S)$, forcing $S \succeq 0$ identically. (Thus it equals $\vartheta(G)$ on every vertex-transitive graph — Bucket 3.)
8. **Validity kills on ratio/normalized variants:**
   - $\operatorname{er}_{\mathrm{cb}}(A)=\|A\|_1/\gamma_2(A)$ and $\operatorname{sr}_{\mathrm{cb}}(A)=\|A\|_F^2/\gamma_2(A)^2$ fail validity on $K_2 \sqcup \overline{K}_4$ ($\alpha=5$): $A = \bigl[\begin{smallmatrix}1&10\\-10&1\end{smallmatrix}\bigr] \oplus I_4$ gives `er_cb = 2.398015`, `sr_cb = 2.039604` (even unit-entry $\bigl[\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\bigr] \oplus I_4$ gives `er_cb = 4.828427`, `sr_cb = 4.0`).
   - $n / \max_{|A_{ij}|\le 1} \gamma_2(A)$ fails validity on $K_{4,4}$ ($\alpha=4, n=8$): $A = \bigl[\begin{smallmatrix}I_4 & H_4 \\ -H_4 & I_4\end{smallmatrix}\bigr]$ gives $\gamma_2(A) = 2.236068$ ($\sqrt{5}$), ratio `3.577709 < 4`.
9. **Indefinite $\gamma_2$-Lovász on `G_27`:** $(1 + 10c)/\gamma_2(I + c A_{G_{27}}) \to 27/6 = 4.5 < 6 = \alpha(G_{27})$ as $c \to \infty$ (because the normalized diagonal $1/\gamma_2 \to 0$).

---

## 3. Numerical Gate Table (All 7 Functionals Killed)

| Variant | $\overline{K}_2,\overline{K}_3,\overline{K}_4$ | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | $C_7 \boxtimes \overline{C_7}$ | $G_{27}$ | Gate 1 | Gate 2 | Gate 3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|:---:|
| `min_haemers_gamma2` | 1, 1, 1 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | FAIL ($\overline{K}_m$) | FAIL | FAIL ($\overline{C_7}$) |
| `min_haemers_gamma2_star` | 2, 3, 4 | 5.0 | 7.0 | 7.0 | 25.0 | 49.0 | 49.0 | 27.0 | PASS | PASS | FAIL ($C_7$) |
| `min_haemers_nu_sq` | 2, 3, 4 | 5.0 | 7.0 | 7.0 | 25.0 | 49.0 | 49.0 | 27.0 | PASS | PASS | FAIL ($C_7$) |
| `lovasz_comp_gamma2` | 1, 1, 1 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | FAIL ($\overline{K}_m$) | FAIL | FAIL ($\overline{C_7}$) |
| `gamma2(I + A_G)` | 1, 1, 1 | 1.494427 | 1.458250 | 1.712560 | 2.233313 | 2.126493 | 2.497341 | 2.777778 | FAIL ($\overline{K}_m$) | FAIL | FAIL ($\overline{C_7}$) |
| `sqrt(phi_Gr)` (supermult!) | 2, 3, 4 | 3.343702 | 4.819094 | 3.843100 | 13.897324 | 31.027830 | 31.027830 | 15.588457 | FAIL (submult) | PASS | FAIL ($C_7$) |
| `phi_cb_diag1` ($=\vartheta_{\mathrm{VT}}$) | 2, 3, 4 | 2.236068 | 3.317667 | 2.109916 | 5.0 | 11.006916 | 7.0 | 9.0 | PASS | PASS | FAIL (exact $\vartheta$) |

*Also checked:* `phi_Gr` and `min_{M in F_Lbar} ||M||_op` (Cycle 29's diag-only SDP) are **strictly supermultiplicative** on strong products (`C5_sq`: `min ||M||_op = 7.725425 > 5.0`, `sqrt(phi_Gr) = 13.897324 > 11.180340`; `C7_sq`: `19.647475 > 11.006916`, `sqrt(phi_Gr) = 31.027830 > 23.223670`; `C7_x_Cbar7`: `19.647474 > 7.0`, `sqrt(phi_Gr) = 31.027830 > 18.520259`).

## 4. What Is Only Numerical vs. Exact

- **Exact written proofs (zero gap):** Items 1–7 above (plus exact zero-gap primal-dual spectral certificates for $\gamma_2(I+A_G)$, $\gamma_2(I+A_{\overline{G}})$, and `L27`, and exact 2D-DFT LP values on $C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}$).
- **Numerical verification (CLARABEL, max discrepancy `~1e-8`):** All $n \le 7$ primal/dual SDPs, FFT-vs-SDP checks at real `(0.7, -0.3)` (`max_diff <= 1.4e-8`) and complex asymmetric weights (`diff <= 1.3e-9`), Cycle-29 bug audit, Hadamard/asymmetric multiplicativity checks, and asymmetric `(c1, c2)` grid sweeps on $C_5$ and $C_7$.
