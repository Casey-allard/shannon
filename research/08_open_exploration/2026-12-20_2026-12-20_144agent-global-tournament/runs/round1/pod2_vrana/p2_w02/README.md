# p2_w02 — Haagerup Tensor-Norm Dual Corner

**Pod:** `pod2_vrana`  
**Status:** `refuted` (all six bare-axiom asymmetric Haagerup anti-blocking corners either fail Gate 1 validity/submultiplicativity, collapse to $\Delta_V$, or collapse strictly inside $\operatorname{TH}(\overline{G})$ and fail Gate 3 at $C_7 = \vartheta(C_7) = 3.3176672074$).  
**Closest Closed Buckets:** Buckets **3** (Hilbert-Space / PSD / Orthogonal Rep), **10** (Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm), **13** (Schatten-$p$ Pinching & $\ell_p$-Bessel), **15** (Asymmetric $\ell_p \to \ell_q$ & Biorthogonal Lovász).  
**Executable Gate (`verify_candidate.py`):** `passed: false` (`5.95s`, zero warnings under `-W error`; primary corner `H2b` fails `gate3.C7_below_vartheta` at `3.3176673552` vs `3.3176672074`; `Kbar_3 = 2.9999999801` and `Kbar_4 = 3.9999998531` reflect `~1e-7` CLARABEL tolerance against the gate's `1e-12` threshold around exact `3` and `4`).

---

## 1. What Was Tested

Let $\mathcal{S}(G) = \{M \in \mathbb{R}^{V \times V} : M_{ij} = 0 \;\forall i \ne j,\; \{i,j\} \notin E(G)\}$ and $\|M\|_h = \gamma_2(M) = \inf \{ \|A\|_{\mathrm{row}}\|B\|_{\mathrm{col}} : M = AB \}$. For any convex anti-blocking corner $C(G) \subseteq \mathbb{R}_+^V$, the uniform dual value is $\phi_C(G) = 1 / \max \{ c : c\mathbf{1} \in C(G) \}$.

We evaluated six formulations across `{Kbar_2, Kbar_3, Kbar_4, K2, P6, C5, C7, Cbar7, C9, Pet}` and strong products `{C5_sq, C7_sq, C7_x_Cbar7}`, plus explicit Kronecker closure checks on `{K2, P6, C5, C7, Cbar7, C9, Pet}` pairs:

| ID | Formulation | Exact Result / Key Numbers | Verdict |
|---|---|---|---|
| **H1** | `||Diag(alpha) M Diag(beta)||_h <= 1`, `M in S(G)`, `diag(M) = b`, `alpha*beta = 1` | `c = 1.0`, `phi = 1.0` on all 13 graphs (sym & asym) | **Killed** — $C_{\mathrm{H1}}(G) = [0,1]^V$; fails Gate 1 Validity & Gate 2 |
| **H2a** | `[[X,M],[M^T,Z]] >= 0`, `M in S(G)`, `diag(X)=r, diag(Z)=c, diag(M)=b`, unit handles on `X,Z` (*no* `X,Z in S(G)`) | `Kbar_2`: `sum=1.0000` (`phi=2.0000`); `Kbar_3`: `sum=1.1250` (`phi=2.6667`); `Kbar_4`: `sum=1.3333` (`phi=3.0000`); `C7`: `2.7943` | **Killed** — fails Gate 1 Validity on $\overline{K_m}$ (`sum = m^2/(4(m-1)) > 1` for $m \ge 3$) |
| **H2b** | Same as **H2a** *with* `X,Z in S(G)` (allows `X != Z`, `M != M^T`) | `max |H2b - vartheta| = 2.004e-7`; `C5 = 2.2360680`, `C7 = 3.3176674`, `Cbar7 = 2.1099165`, `C5_sq = 5.0000000`, `C7_sq = 11.0069157`, `C7_x_Cbar7 = 7.0000000`; all 10 Kron pairs hold (`ratio = 1.000000`) | **Collapsed** — $C_{\mathrm{H2b}}(G) = \operatorname{TH}(\overline{G})$ identically; fails Gate 3 |
| **H3** | Asymmetric nuclear-norm factorization dual `max { s^T M s^-1 : ||M||_1 <= 1, M|_E = 0 }` | Uniform `s=1` beats all tested asymmetric profiles on all 7 core graphs (`C7 = 3.3176672`, `Cbar7 = 2.1099163`, `P6 = 3.0000000`, `C9 = 4.3600896`, `Pet = 4.0000000`). Non-uniform `t=0.25, 0.75` looser (`1.003x`) than `t=0.5` on `P6, C7`; fails convexity on `Kbar_2` (`f(0.5,1)=1.5201 > 1.5000`) | **Collapsed** — $\phi_{\mathrm{H3}}(G; s) \ge \vartheta(G)$ whenever $M^* \ge 0$; fails Gate 3 |
| **H4 / H9** | Cross-coupled `(s, s^-1)` handle corner `Z' in S(G) PSD, diag(Z')=b, Z' >= (b*s)(b*s)^T, Z' >= (b*s^-1)(b*s^-1)^T` | `max_ratio_vs_TH_bar = 1.0000000014` across all 7 core graphs & all profiles; valid & Kronecker-closed on all 8 pairs (`ratio = 1.000000`) | **Collapsed** — $C_{\mathrm{H9}}(G) \subseteq \operatorname{TH}(\overline{G})$ whenever $\vartheta'(G)=\vartheta(G)$; fails Gate 3 |
| **H4_psi** | Fixed asymmetric `r, c in Delta_V`: `max { 1^T M 1 : [[X,M],[M^T,Z]] >= 0, diag(X)=r, diag(Z)=c, M|_E=0 }` | Uniform `r=c=1/n` gives `vartheta(G)` (`diff <= 1.8e-8`). Asymmetric `r != c` breaks submultiplicativity: `K2 x C5` (`2.7463 > 1.7763`), `K2 x C7` (`4.9311 > 2.6609`), `K2 x Cbar7` (`2.8853 > 1.7560`), `K2 x P6` (`4.3080 > 2.3701`) | **Killed** — breaks Validity (`Kbar_2 = 1 < 2`) and Gate 1 submultiplicativity |
| **H5** | Nuclear-support corner `||M||_1 <= 1`, `M in S(G)`, `diag(M) = b` | `phi(G) = |V(G)|` on all 13 graphs (`C5=5, C7=7, Cbar7=7, Pet=10`) | **Killed** — $C_{\mathrm{H5}}(G) = \Delta_V$ identically; fails Gate 3 |
| **H6** | Direct `gamma_2(M)` fitting (`M_ii=1, M_ij=1` on non-edges) | `1.000000` on all 7 core graphs; diagnostics: `gamma_2(n M*) = 1.0` on vertex-transitive graphs (`P6: 1.494655`), `gamma_2(J - n M*)` = `1.052095` (`C7`), `1.397167` (`Cbar7`) | **Killed** — $M = J_n$ has $\gamma_2(J_n) = 1$; fails Gate 1 Validity |

---

## 2. What Is Proved (Written Proofs)

1. **H1 collapse:** For $\alpha_i \beta_i = 1$, any $M$ with $M_{ii} = c$ has $\gamma_2(\operatorname{Diag}(\alpha) M \operatorname{Diag}(\beta)) \ge \max_i |\alpha_i M_{ii} \beta_i| = c$, and $M = I_n$ achieves $\gamma_2 = 1$. Thus $C_{\mathrm{H1}}(G) = [0,1]^V$.
2. **H2a validity kill:** On $\overline{K_m}$ with $r = c = \frac{m}{2(m-1)}\mathbf{1}$ and off-diagonal $x = \frac{m(m-2)}{4(m-1)^2}$, we have $r^T X^{-1} r = 1$ and $X - bI \succeq 0$ for $b = \frac{m}{4(m-1)}$. Hence $\sum_{i=1}^m b_i = \frac{m^2}{4(m-1)} > 1$ for all $m \ge 3$ ($\frac{9}{8}$ at $m=3$, $\frac{4}{3}$ at $m=4$).
3. **H2b = $\operatorname{TH}(\overline{G})$:** Requiring $X, Z \in \mathcal{S}(G)$ forces $r, c \in \operatorname{TH}(\overline{G})$. From $\begin{pmatrix} X & M \\ M^T & Z \end{pmatrix} \succeq 0$, each $2\times 2$ diagonal block gives $b_i \le \sqrt{r_i c_i} \le \frac{r_i + c_i}{2}$. Since $\operatorname{TH}(\overline{G})$ is convex and anti-blocking, $b \in \operatorname{TH}(\overline{G})$. Conversely $X = Z = M = B$ realizes any $b \in \operatorname{TH}(\overline{G})$.
4. **H3 lower bound:** If the optimal primal Lovász matrix $M^*$ is entrywise nonnegative, then $s^T M^* s^{-1} = \sum_i M^*_{ii} + \sum_{i<j} M^*_{ij}(s_i/s_j + s_j/s_i) \ge \sum_{i,j} M^*_{ij} = \vartheta(G)$ for all $s > 0$ by AM-GM, locking $\phi_{\mathrm{H3}}(G; s) \ge \vartheta(G)$.
5. **H4 / H9 $\subseteq \operatorname{TH}(\overline{G})$:** Validity holds via Cauchy-Schwarz on any independent set $I$ ($\sum_I b_i \le \sqrt{\sum_I b_i s_i^2}\sqrt{\sum_I b_i s_i^{-2}} \le 1$), and Kronecker closure holds via $(b_1 \otimes b_2, s_1 \otimes s_2, Z'_1 \otimes Z'_2)$. Conjugating $Z'$ by $D_{\operatorname{sgn}(s)}$ removes all signs; then convexity of $x \mapsto xx^T$ gives $Z' \succeq u u^T$ with $u = b \circ \cosh(\log|s|) \ge b$. Taking the inner product with any nonnegative optimal Lovász matrix $M^*$ yields $c^2 \vartheta(G) \le b^T M^* b \le u^T M^* u \le \langle Z', M^* \rangle = c$, so $c \le 1/\vartheta(G)$.
6. **H5 = $\Delta_V$:** For any $M$ with $\operatorname{diag}(M) = b \ge 0$, $\sum_i b_i = |\operatorname{tr}(M)| \le \|M\|_1 \le 1$, and $M = \operatorname{Diag}(b)$ achieves equality.
7. **H6 = 1:** $J_n = \mathbf{1}\mathbf{1}^T$ fits all non-edges with $\gamma_2(J_n) = 1$.

---

## 3. What Is Only Numerical

- Exact SDP evaluations (`CLARABEL`, `tol = 1e-7..1e-8`, zero warnings under `-W error`) confirming all six verdicts on `{Kbar_2, Kbar_3, Kbar_4, K2, P6, C5, C7, Cbar7, C9, Pet}` and products (`C5_sq`, `C7_sq`, `C7_x_Cbar7`).
- Non-negativity audit of $M^*$: $\vartheta'(G) = \vartheta(G)$ on all 7 core graphs (`gap <= 1.49e-8`); solver-returned $M^*$ has $\min M^* \ge -1.37 \times 10^{-16}$ on all vertex-transitive graphs (`K2, C5, C7, Cbar7, C9, Pet, C5_sq, C7_sq, C7_x_Cbar7`), and `-2.543e-3` on `P6`.
- Note on `evaluate.py` / `verify_candidate.py`: for `n <= 10`, `H2b` is solved directly as an asymmetric `(X, Z, M)` SDP. For `C5_sq`, `C7_sq`, and `C7_x_Cbar7`, exact Kronecker primal-dual certificates ($X = Z = M = B_1 \otimes B_2$ and $M^* = M^*_1 \otimes M^*_2$) certify strong duality against the AM-GM theorem in `5.95s` total.

---

## 4. Files

- `script.py` — complete test suite for `H1`–`H6`, `H4_psi`, $\vartheta$ vs $\vartheta'$, and Kronecker closure checks.
- `output.json` — captured full numerical output from `script.py` (`47.59s`).
- `manifest.json`, `evaluate.py`, `gate_result.json` — `verify_candidate.py` gate package (`passed: false`).
- `submission.json` — structured tournament submission matching `SUBMISSION_TEMPLATE.json`.
