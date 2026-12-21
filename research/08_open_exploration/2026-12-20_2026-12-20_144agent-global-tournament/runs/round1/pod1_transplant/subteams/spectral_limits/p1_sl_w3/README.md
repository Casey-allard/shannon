# `p1_sl_w3` — Nonlinear $p$-Laplacian & Graphon-Entropy Lovász–Szegedy Limits

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest closed buckets:** `[3, 4, 7, 13, 15]`  
**Closed assumptions broken:**
- **Bucket 3 (linear 2-Laplacian / PSD):** uses nonlinear graph $p$-Laplacian Rayleigh quotients ($p \ne 2$) and the non-symmetrizing Lumer–Bauer $\ell_p$ duality pairing $\langle |f|^{p-2} f, B f \rangle$ rather than $\ell_2$/PSD forms.
- **Bucket 4 (linear $\ell_p$ projections / Banach operator norms):** uses nonlinear variational quotients and Lumer numerical radii $r_p(B)$ rather than contractive linear $\ell_p$ projections or $\|A\|_{p \to q}$ operator norms.

All three transplanted families fail Gates 1–3 cleanly.

## What Is Proved (Written Proofs)

1. **Exact $p$-Hoffman Validity & $p$-Mean Equivalence ($p > 1$):** For any $d$-regular graph $G$ on $n$ vertices ($d > 0$) and independent set $I$ of size $\alpha$, shifting $f = \mathbf{1}_I - t\mathbf{1}$ to its optimal $p$-mean $t^* = \alpha^{1/(p-1)} / (\alpha^{1/(p-1)} + (n-\alpha)^{1/(p-1)})$ (satisfying $\sum |f_u|^{p-2} f_u = 0$) gives
   $$\mu_{\max}^{(p)}(G) \ge d\left(1 + \left(\frac{\alpha}{n-\alpha}\right)^{\frac{1}{p-1}}\right)^{p-1} \implies \alpha(G) \le \Phi_p^{\mathrm{Hof}}(G) := n \frac{u^{p-1}}{1 + u^{p-1}}, \quad u = \left(\frac{\mu_{\max}^{(p)}(G)}{d}\right)^{\frac{1}{p-1}} - 1.$$
   Moreover, $\max_{f \ne 0} \mathcal{R}_p(f) = \max_{\sum |f|^{p-2} f = 0} \mathcal{R}_p(f)$ identically (strict convexity of $t \mapsto \sum |f_u - t|^p$ preserves the numerator).
2. **Exact Duality & Spectral Floor for Lumer–Bauer $\ell_p$ Numerical Radius:** For $r_p(B) := \max_{f \ne 0} \langle |f|^{p-2} f, B f \rangle / \|f\|_p^p$ and conjugate $1/p + 1/q = 1$, the bijection $g = |f|^{p-2} f$ gives $r_p(B) = r_q(B^T)$. For any real eigenvalue $\lambda$ of $B$ with real eigenvector $v$, plugging $f = v$ yields $r_p(B) \ge \lambda$; hence for every real symmetric $B$ and every $p > 1$, $r_p(B) \ge \lambda_{\max}(B)$ (so $\min_{B = B^T \in \mathcal{M}(G)} r_p(B) \ge \vartheta(G)$).
3. **Collapse of Nonnegative-Cone Lumer–Bauer Radius:** Taking $B_{uv} = 1$ on $\{u=v\} \cup \overline{E}$ and $B_{uv} = -M$ ($M \to \infty$) on $E$ forces any maximizer $f \ge 0$ of $r_p^+(B)$ onto an independent set $I$, where Hölder gives $\sum_{u,v \in I} f_u^{p-1} f_v \le |I|\|f\|_p^p$, so $\min_{B \in \mathcal{M}(G)} r_p^+(B) = \alpha(G)$ identically for all $p > 1$ (fails Gate 2 on $C_5$ and Gate 1 on $C_5^{\boxtimes 2}$).
4. **Symmetric $\ell_p \to \ell_p$ Operator Norm Floor:** For real symmetric $B$, $\|B\|_{p \to p} = \|B\|_{q \to q}$, so Riesz–Thorin gives $\|B\|_{2 \to 2} \le \|B\|_{p \to p}$ and hence $\min_{B=B^T \in \mathcal{M}(G)} \|B\|_{p \to p} \ge \vartheta(G)$ for all $p \in [1, \infty]$.
5. **Dense Graphon Collapse:** In $C_7^{\boxtimes d}$, edge density $\rho_d = (3^d - 1)/(7^d - 1) \to 0$ and labeled triangle density $t(K_3, C_7^{\boxtimes d}) = (49^d - 3\cdot 21^d + 2\cdot 7^d)/7^{3d} \sim 7^{-d} \to 0$, so $\|W_{C_7^{\boxtimes d}}\|_\square \le \rho_d \to 0$ (consistent with repo prior art `F24`).

## What Is Numerical & Exact Kill Summary

Verified in [script.py](script.py) $\to$ [output.json](output.json) (all 9 Species-2 benchmark graphs; `witness_checks_exact_p_hoffman` matches closed-form formula to `abs_diff <= 7.1e-15`):

### 1. Nonlinear $p$-Laplacian Hoffman $\Phi_p^{\mathrm{Hof}}(G)$ (Killed)

| $p$ | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | $C_7 \boxtimes \overline{C_7}$ | Gates (G1, G2, G3) |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 1.25 | 2.41230 | 3.43663 | 3.13897 | 10.4388 | 21.1355 | 19.7018 | 0, 1, 0 |
| 1.50 | 2.34129 | 3.38751 | 2.84634 | 8.7435 | 18.4037 | 16.3327 | 0, 1, 0 |
| 1.75 | 2.28346 | 3.34874 | 2.63859 | 7.4019 | 16.1736 | 13.9942 | 0, 1, 0 |
| 2.00 | 2.23607 | 3.31767 | 2.51783 | 6.5738 | 14.6316 | 12.9131 | 0, 1, 0 |
| 2.50 | 2.20929 | 3.29334 | 2.45758 | 6.9340 | 15.1862 | 13.8527 | 0, 0, 1 |
| 3.00 | 2.19442 | 3.27897 | 2.45612 | 7.1225 | 15.4249 | 14.1916 | 0, 0, 1 |
| 4.00 | 2.17845 | 3.26278 | 2.46302 | 6.7397 | 15.6309 | 14.4671 | 0, 0, 1 |
| 6.00 | 2.16483 | 3.24828 | 2.46973 | 7.3233 | 15.7718 | 14.6489 | 0, 0, 1 |

- **Exact kill ($p < 2$):** exceeds $\vartheta(C_7) = 3.317667$ (Gate 3 fail) and violates submultiplicativity on all three products (Gate 1 fail).
- **Exact kill ($p > 2$):** drops below $\sqrt{5} = 2.236068$ on $C_5$ (Gate 2 fail; already $2.20929$ at $p=2.5$ and $2.16483$ at $p=6$), even drops below the certified Lean lower bound $\Theta(C_7) \ge 3.258840$ at $p=6$ ($3.24828$), and fails Gate 1 irredeemably (since $\alpha(C_5^{\boxtimes 2}) = 5 > \Phi_p^{\mathrm{Hof}}(C_5)^2$, no edge weighting can rescue submultiplicativity).
- Edge-orbit weighting on $\overline{C_7}$ minimizes at $w_2 = 0.7, w_3 = 0.3$ (`2.690838` at $p=1.5$, `2.151116` at $p=2.0$, `2.231918` at $p=3.0$) without changing the failure.

### 2. Lumer–Bauer Nonlinear $\ell_p$ Numerical Radius $r_p(B)$ (Killed)

| $p$ | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | $C_7 \boxtimes \overline{C_7}$ | Re-opt $C_7$ min $r_p$ | Gates (G1, G2, G3) |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 1.50 | 2.29261 | 3.42261 | 2.25396 | 5.2635 | 11.7631 | 7.7933 | 3.410192 | 0, 1, 0 |
| 2.00 | 2.23607 | 3.31767 | 2.10992 | 5.0000 | 11.0069 | 7.0000 | 3.317791 | 1, 1, 0 |
| 3.00 | 2.29261 | 3.42261 | 2.25396 | 5.2635 | 11.7631 | 7.7933 | 3.410192 | 0, 1, 0 |
| 4.00 | 2.38303 | 3.59441 | 2.46799 | 5.7280 | 13.2135 | 9.2367 | 3.547770 | 0, 1, 0 |

- Exact conjugate duality $r_{1.5}(B) = r_{3.0}(B)$ holds to `<= 4.44e-16` on $C_5, C_7, \overline{C_7}$.
- Adding skew asymmetry $b_{\pm 1} = b_1 \pm \gamma$ on $C_7$ strictly **increases** $r_p(B)$ for $p \ne 2$ (e.g., at $p=3.0$: `3.42261` $\to$ `3.46128` as $\gamma: 0 \to 1$).
- Random symmetric check (20 matrices, $7 \times 7$): `min(r_3(S) - lambda_max(S)) = 0.017449 >= 0`.
- Linear symmetric $\ell_1/\ell_\infty$ operator norms on Lovász-optimal $B$: `C5 = 3.763932`, `C7 = 6.682333`, `Cbar7 = 4.878002` (all far above $\vartheta$).

### 3. Graphon-Entropy & Hard-Core Free Energy (Killed)

- Dense graphon collapse on $C_7^{\boxtimes d}$ ($d=1..7$): $\rho_d$ drops `0.33333 -> 0.00265`, $t(K_3)$ drops `0.009996 (d=2) -> 1.205e-6 (d=7)`, and Chatterjee–Varadhan rate $I_{\rho_d}(0) = -\log(1 - \rho_d)$ vanishes `0.40547 -> 0.00266` (while $I_{1/2}(W_{C_7^{\boxtimes d}})$ climbs `0.0817 -> 0.9735` bits).
- Kahn–Zhao hard-core entropy bound converges down to $n/2 = 3.5$ on $C_7$ (`3.63174` at $\lambda=10^4$), reducing to Bucket 7.
- Mean-field free energy with edge penalty $\beta \to \infty$ converges to $\alpha(G)$ (`C5_lam100_beta1e4 = 2.004313`, `C7_lam100_beta1e4 = 3.006469`), failing Gate 2 on $C_5$ and submultiplicativity on $C_5^{\boxtimes 2}$.

## Note on `output.json` & Reproducibility

Reproduce with:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Note: `script.py` took `85.87s` because it sweeps 8 $p$-values × 9 graphs (including 49×49 strong products) plus Lumer–Bauer optimizations and circulant re-optimizations; no `manifest.json`/`gate_result.json` is emitted because no candidate passed Gates 1–3.
