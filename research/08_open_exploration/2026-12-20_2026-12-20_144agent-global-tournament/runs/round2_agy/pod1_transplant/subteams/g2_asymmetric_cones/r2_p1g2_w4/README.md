# `r2_p1g2_w4` — Tensor-Product-Invariant Gauges Breaking $B_5^*$ Rigidity (Bucket 29)

**Pod:** `pod1_transplant` | **Subteam:** `g2_asymmetric_cones`  
**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Buckets:** `3, 13, 15, 23, 29` (plus Bucket `26` for Hadamard square)  
**Reproducibility:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
Runtime: `74.16s`, exit code `0`, zero warnings. Output: [output.json](output.json).

---

## Core Finding & Exact Obstruction

In Bucket 29 (`p1_os_w3`), primal norms tighter than $S_1$ (`S_p` for $0<p<1$, triangular `tau_{p,q}`, Cholesky handle `vartheta_p^{chol}`) broke Gate 2 on $C_5$ because the unique rank-3 optimal matrix $B_5^*$ was penalized below $\sqrt{5}$. We **explicitly unpinned $B_5^*$** using tensor-product-multiplicative compensating gauges satisfying $\gamma(B_I) = 1$ (preserving rank-1 independent sets), $\gamma(B_5^*) = 1$ (preserving $C_5 = \sqrt{5}$ at $B_5^*$), and $\gamma(B_1 \otimes B_2) = \gamma(B_1)\gamma(B_2)$—and also tested dual-side non-symmetric spectral radius, oriented/skew nuclear norms, and Hadamard-power dual operator norms.

**All seven families are killed.** The decisive structural barrier is the **Primal-Multiplicative Supermultiplicativity Dichotomy**:
> For any tensor-product-multiplicative gauge $\gamma(B_1 \otimes B_2) = \gamma(B_1)\gamma(B_2)$ with $\gamma(B_I) = 1$ on rank-1 independent-set matrices $B_I$, the primal maximization $\Psi(G) = \max_{B \in \mathcal{P}(G)} \operatorname{Tr}(JB)\gamma(B)$ is valid ($\Psi(G) \ge \alpha(G)$) **but identically supermultiplicative** ($\Psi(G \boxtimes H) \ge \Psi(G)\Psi(H)$), violating Gate 1 whenever a non-product feasible matrix exceeds the product optimum.

---

## Summary Table Across All 7 Families

| Family | Construction | Separates $C_7 < \vartheta$, $\overline{C_7} > \vartheta$? | $\overline{C_9} \le \overline{C_7}$? | Exact Kill |
|---|---|---|---|---|
| **A. Two-param Rényi** | $\exp(-\eta(S_a - c_{B_5^*} S_b))$, $a,b \in [0.25,\infty]$ | Yes (`20` pairs) | Yes for `a=10, b=inf` | **Killed:** `max_eta_at_Bstar = 1.32e-6` ($\approx 0$) locked by `Pet >= 4` (`3.99597` at $\eta=0.5$); optimizing over $\mathcal{P}(G)$ triggers supermultiplicativity. |
| **B. Triangular $\tilde{\tau}_{p,q,r}$** | $\tau_{p,q}(B)\exp(-c_{B_5^*} S_r(B))$, $p \in \{1.25,1.5,1.75\}$ | **No** (`0/12`) | Yes | **Killed:** Both $C_7$ and $\overline{C_7}$ drop below $\vartheta$ (e.g., `p=1.25, r=inf`: `C7=3.29997`, `Cbar7=2.08535 < 2.10992`). |
| **C. Cholesky handle $\tilde{\nu}_{p,r}^{\mathrm{chol}}$** | $(\|w\|_p/\|w\|_2)\exp(-c_{B_5^*} S_r(B))$ (`p=3, r=2`) | Yes at canon $B_G^*$ (`3.27716`, `2.16158`) | Yes at canon (`2.15311`) | **Killed (4-way):** (1) vertex-order dependent (`C7: 3.27716..3.39389`, `P6: 2.90136..3.35491`, `Pet: 3.88035..4.11908`); (2) `max_over_P(C5) = 2.28278 > sqrt(5)`; (3) `max_over_P(Cbar7) = 2.27281 > sqrt(5)` (violates $\overline{C_7} \le C_5$); (4) exact supermultiplicativity (`C5_sq` mix `5.08224 > 5.0`, `C9_sq` mix `18.55400 > 18.33529`, `C7×Cbar7` mix `7.21500 > 7.08383`). |
| **D. Entrywise $f_p/f_1$** | $(f_p(B)/f_1(B))\exp(-c_{B_5^*} S_r(B))$, $f_p = \frac{\sum\|B_{ij}\|^p}{\sum\|B_{ii}\|^p}$ | Yes (`40` pairs) | Fails for all $p>1$ | **Killed:** `max_eta_at_Bstar = 7.84e-8` ($\approx 0$) locked by `Pet >= 4`; maximizing over $\mathcal{P}(G)$ triggers supermultiplicativity. |
| **E. Non-sym dual $\rho(J+X+S)$ & PF** | $\min_{X_{\mathrm{sym}}, S_{\mathrm{skew}} \text{ on } E} \rho(J+X+S)$ and $M \ge 0$ PF dual | N/A | N/A | **Killed:** Unconstrained skew breaks validity (`C5 <= 1.09374 < 2`, `C7 <= 1.89388`, `Cbar7 <= 1.51189`); nonnegative PF locks to $n - \delta(G)$ (`C7 = 5`). |
| **F. Oriented / skew nuclear** | $\|B\|_{S_1} \le 1$, $B_{\vec{E}} = 0$ or $(H+K)_E = 0$ | **No** | — | **Killed (proved):** Symmetric $B_G^*$ vanishes on both edge orientations so $\Psi_{\mathrm{dir}} \ge \vartheta(G)$; undirected $(H+K)_E=0$ collapses to $H$ via transposition average. |
| **G. Hadamard dual op-norm** | $\min_{X\in\mathcal{S}_G^0}\|(J+X)^{\circ\alpha}\|_{\mathrm{op}}$ | **No** | — | **Killed:** Valid & submultiplicative, but even $\alpha=2$ gives `C5=3.0, C7=5.0, Cbar7=3.0` (circulant) and any odd/signed elementwise bijection $h$ with $h(1)=1$ collapses identically to $\vartheta(G)$. |

---

## Strict Evidence Classification

### Proved (Written Proofs)
1. **Primal-Multiplicative Supermultiplicativity Dichotomy** (stated above): holds for every $\gamma$ multiplicative under $\otimes$ with $\gamma(B_I) = 1$.
2. **Triangular gauge diagonal-uniqueness** (Family B): for a rank-3 matrix with nonzero leading $3\times 3$ minor, keeping $L = L_3 T$ lower-triangular and $R = T^{-1} L_3^T$ upper-triangular forces $T$ diagonal (lower-triangular $\cap$ upper-triangular).
3. **Nonnegative Perron–Frobenius dual** (Family E): entrywise monotonicity of the Perron root forces $M_{ij}=0$ on edges, giving $\min_{M\ge 0, M_{ii}=1, M_{E^c}=1}\rho(M) = \lambda_{\max}(I+A_{\overline{G}}) = n - \delta(G)$ (`5` on $C_7$).
4. **Oriented/skew nuclear-norm collapse** (Family F): exact 1-line feasibility of symmetric $B_G^*$ and transposition-average $\|H\|_{S_1} \le \frac12(\|H+\gamma K\|_{S_1} + \|H-\gamma K\|_{S_1}) \le 1$.
5. **Odd/signed Hadamard bijection collapse** (Family G): any bijection $h:\mathbb{R}\to\mathbb{R}$ with $h(1)=1$ maps $\mathcal{S}_G^0$ bijectively onto itself, forcing $\min_{X\in\mathcal{S}_G^0}\|h(J+X)\|_{\mathrm{op}} = \vartheta(G)$.

### Exact / Computer-Assisted (Zero-Drift & Certified Solver)
1. **Complex uniqueness of $B_5^*$ over $\mathbb{C}^{5\times 5}$:** `K_sym` rank `5/6` (nullity `1`), `K_skew` rank `3/3` (nullity `0`), rank `3`, leading minors `(0.2, 0.04, 0.00494427, 0, 0)`.
2. **Dual-solver SDP verification (`CLARABEL` vs `SCS`):** `max_clarabel_scs_diff = 1.435e-08` across `C5, C7, Cbar7, P6, Pet, Petbar`; every `CLARABEL` solve returned `status=optimal`, `min_dual_eig >= 7.45e-11`, `max_eq_residual <= 3.32e-13`, `duality_gap <= 6.12e-09`.
3. **Verified zero-conflict product witnesses:** `I5` in $C_5^{\boxtimes 2}$ (`size=5, conflicts=0`), `I10` in $C_7^{\boxtimes 2}$ (`size=10, conflicts=0`), `I18` in $C_9^{\boxtimes 2}$ (`size=18, conflicts=0`), `Id7` in $C_7 \boxtimes \overline{C_7}$ (`size=7, conflicts=0`).
4. **Closed-form $B_{C_n}^*$ ($n=5,7,9,13$) and $B_{\overline{C_n}}^*$ ($n=7,9$)** used for exact evaluation without solver noise.

### Numerical Only
- Multi-start Nelder–Mead minima for Family E (`C5: 1.09374, C7: 1.89388, Cbar7: 1.51189`) are upper bounds on the true infima (already sufficient to refute validity $\alpha \le \rho$).
- Family C `max_over_P` values (`C5: 2.28278, Cbar7: 2.27281, Cbar9: 2.25786`) are lower bounds on the true global maxima over $\mathcal{P}(G)$ (already sufficient to kill $\overline{C_7} \le C_5$ and $B_5^*$ optimality).
- Family C permutation ranges over 40 random permutations per graph (already sufficient to refute graph invariance).
- Family G even $\alpha=2$ values are minimized over the 1-parameter circulant family $X = cA$ (`C5=3.0, C7=5.0, Cbar7=3.0`).

### Killed
All seven families (A–G) are **killed** (`is_candidate: false`, `gate_passed: false`). No candidate manifest was submitted to Gate v8.
