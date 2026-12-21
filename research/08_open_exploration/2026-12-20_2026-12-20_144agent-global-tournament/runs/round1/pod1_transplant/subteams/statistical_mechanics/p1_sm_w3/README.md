# `p1_sm_w3` — Global Bethe / Chertkov–Chernyak Loop Series / Kikuchi / Minc–Bregman / Shearer Audit

**Pod:** `pod1_transplant` · **Subteam:** `statistical_mechanics`  
**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** Buckets **1** (Volume / Nonnegative Packing), **7** (Entropic / Chain-Rule), **9** (Spectral / $N(e)^{\otimes d}$), **19** ($2^d$-cube tiling), and **28** ($Z_{C_7^{\boxtimes 2}}$ Lee–Yang zeros).

Reproduce everything cleanly in ~7s with:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

---

## 1. What Was Proved / Exactly Verified

1. **Exact Independence Polynomials via Transfer Matrix (Bucket 28 cross-check):**
   Computed exact integer polynomials $Z_G(\lambda) = \sum_k i_k(G) \lambda^k$ for $\overline{K}_2, \overline{K}_3, \overline{K}_4, C_5, C_7, \overline{C_7}, C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}$. On $C_7^{\boxtimes 2}$ ($n=49, D=8, \omega=4$), transfer-matrix trace over the 29 independent sets of $C_7$ recovers degree `10`, `i_10 = 980`, `10/10` real roots, and `min|r| = 0.07315032`, matching Bucket 28. Also verified `C_7 x Cbar_7` has `(n, D, omega, alpha) = (49, 14, 6, 7)`.

2. **Exact Chertkov–Chernyak Hard-Core Loop Series (`rel_err <= 4.90e-14`):**
   Derived the exact closed-form hard-core BP factorized perturbation: at uniform cavity fixed point $q = \lambda(1-q)^D$ ($b = q/(1+q)$),
   $$\ln Z_{\text{Bethe}}(G, \lambda) = n\Bigl(\ln(1+q) - \tfrac{D}{2}\ln(1-q^2)\Bigr),$$
   $$\frac{Z_G(\lambda)}{Z_{\text{Bethe}}(G, \lambda)} = 1 + \sum_{\substack{\emptyset \neq C \subseteq E \\ \delta(C) \ge 2}} (-q)^{|C|} \prod_{v \in V(C)} \mu_{d_C(v)}(b),$$
   where $\mu_k(b) = \mathbb{E}_{X\sim\mathrm{Bern}(b)}[((X-b)/\sqrt{b(1-b)})^k]$ and odd cycles carry negative sign (frustration). Verified across $\lambda \in \{0.1, 0.5, 1, 2, 5, 20\}$:
   - `C_5` (`1` loop): max `rel_err = 1.52e-15`; at $\lambda = 1$, `S_signed = 0.991869`, `S_abs = 1.008131`.
   - `C_7` (`1` loop): max `rel_err = 1.77e-15`; at $\lambda = 1$, `S_signed = 0.998814`, `S_abs = 1.001186`.
   - `Cbar_7` (`3,083` loops): max `rel_err = 4.90e-14`; at $\lambda = 1$, `S_signed = 0.904365`, `S_even = +0.239856`, `S_odd = -0.335491`, `S_abs = 1.575347`.

3. **Ihara–Bass 1-Loop Match at Small $\lambda$:**
   On `C_7` and `C_7^2`, the 1-loop non-backtracking determinant $-\frac{1}{2}\ln\det(I + qB_G)$ matches `ln(Z_exact / Z_Bethe)` quantitatively at small $\lambda$: on `C_7^2` at $\lambda = 0.001$, `exact - Bethe = -1.914e-07`, triangle loop sum `= -1.914e-07`, and `1loop(-1/2) = -1.908e-07`.

4. **Universal-Cover Obstruction (Why All Local Variational Bounds Collapse to $\ge 3.5^d$):**
   Every wrapping odd cycle of $C_7^{\boxtimes d}$ has length $\ge 7$, so $C_7^{\boxtimes d}$ is locally isomorphic up to radius $r = 3$ to the infinite strong product $\mathbb{Z}^d_{\boxtimes}$. The periodic independent set $(2\mathbb{Z})^d \subset \mathbb{Z}^d_{\boxtimes}$ has density $2^{-d}$ and satisfies every local edge, clique, and radius-3 constraint. Consequently, every local variational free-energy upper bound (Bethe, finite-radius Kikuchi, TRW, Galvin–Tetali–Zhao, Shearer clique cover, finite-radius cluster expansion) locks $\lim_{\lambda\to\infty} \frac{\ln Z}{\ln \lambda} \ge (7/2)^d = 3.5^d > \vartheta(C_7)^d$.

---

## 2. Numerical Results & Exact Failure Modes

### Species-2 Gate Matrix (all tested variants **FAIL**)

| Functional | `C5` | `C7` | `Cbar7` | `C7*Cbar7` | G1 valid | G1 submult | G2 (`C5`) | G3 (`C7,Cbar7`) | PASS |
|---|---:|---:|---:|---:|:---:|:---:|:---:|:---:|:---:|
| Bethe ($\lambda \to \infty$) | 2.5000 | 3.5000 | 3.5000 | 12.2500 | Yes | **No** | Yes | **No** | **No** |
| Kikuchi-clique ($\lambda \to \infty$) | 2.5000 | 3.5000 | 2.3333 | 8.1667 | Yes | Yes | Yes | **No** | **No** |
| TRW ($\lambda \to \infty$) | 2.5000 | 3.5000 | 3.5000 | 12.2500 | Yes | **No** | Yes | **No** | **No** |
| GTZ ($\lambda \to \infty$) | 2.5000 | 3.5000 | 3.5000 | 12.2500 | Yes | **No** | Yes | **No** | **No** |
| Shearer-clique ($\lambda \to \infty$) | 2.5000 | 3.5000 | 2.3333 | 8.1667 | Yes | Yes | Yes | **No** | **No** |
| Bethe ($\lambda = 100$) | 2.5543 | 3.5760 | 2.9453 | 10.5323 | Yes | **No** | Yes | **No** | **No** |
| Kikuchi-clique ($\lambda = 100$) | 2.5543 | 3.5760 | 2.4464 | 8.7482 | Yes | Yes | Yes | **No** | **No** |

*(Edge-packing bounds fail submultiplicativity because $\frac{49}{2} = 24.5 > 3.5^2 = 12.25$ on $C_7 \boxtimes \overline{C_7}$. TRW spanning-tree polytope feasibility was exhaustively verified on $C_5, C_7, \overline{C_7}$.)*

### Upper-Bound Validity Check ($\lambda \in [0.1, 10^4]$)

- **TRW, GTZ, Shearer-clique:** Valid upper bounds on all 6 graphs at all tested $\lambda$ (`True` everywhere).
- **Bethe:** Upper-bounds all 6 tested *non-bipartite* graphs (`C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`), but is **not** a universal upper bound (by Ruozzi 2012 it underestimates bipartite graphs: on $C_4$ at $\lambda=1$, $Z_{\text{Bethe}} = \phi^4 \approx 6.854102 < 7 = Z_{C_4}(1)$, repaired by $1 + q^4 = 1.02128624$).
- **Möbius-inverted Maximal-Clique Kikuchi:** **Fails as an upper bound** on `Cbar7` (worst gap `-0.110117` at $\lambda=10$), `C7_sq` (`-0.019594` at $\lambda=1$), `C7_x_Cbar7` (`-0.406078` at $\lambda=5$), and on $C_7^{\boxtimes 7}$ at $\lambda=100$ (`Ki/n = 0.0194 < 0.0206 = 3686 ln(100)/7^7`).

### Scaling Across $C_7^{\boxtimes d}$ ($d = 1..7$)

| $d$ | $n=7^d$ | $D=3^d-1$ | $\lambda_c^{\text{tree}}$ | $\lambda_{\text{inst}}$ (BH) | $q_{\text{BH}}$ | single 7-cyc $r(1)$ | BM $\Gamma^{-1}$ | BM $^{1/d}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | $\infty$ | None | None | `-1.19e-03` | 6.07 | 6.0656 |
| 2 | 49 | 8 | 0.49032 | None | None | `-8.41e-06` | 46.87 | 6.8459 |
| 3 | 343 | 26 | 0.11561 | None | None | `-4.38e-08` | 338.41 | 6.9686 |
| 4 | 2,401 | 80 | 0.03507 | 4.82822 | 0.05451 | `-1.52e-10` | 2,390.56 | 6.9924 |
| 5 | 16,807 | 242 | 0.01135 | 0.82033 | 0.01611 | `-3.71e-13` | 16,781.95 | 6.9979 |
| 6 | 117,649 | 728 | 0.00375 | 0.23268 | 0.00521 | `-6.91e-16` | 117,586.46 | 6.9994 |
| 7 | 823,543 | 2,186 | 0.00124 | 0.07382 | 0.00172 | `-1.05e-18` | 823,382.30 | 6.9998 |

---

## 3. What Was Killed

- **Bethe / TRW / GTZ / Shearer-clique partition bounds:** Killed by **Gate 3** ($\ge 3.5$ per dimension, duplicate asymptotic barrier to Bucket 1; Bethe/TRW/GTZ also fail Gate 1 submultiplicativity).
- **Möbius-inverted maximal-clique Kikuchi ($d$-torus):** Killed both by **invalidity as an upper bound** (underestimates $Z$ on $\overline{C_7}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}$, and $C_7^{\boxtimes 7}$ at $\lambda=100$) and by **Gate 3** ($\lambda \to \infty$ ceiling $3.5^d$).
- **Minc–Bregman permanent on $I + \overline{A}$:** Killed as trivially vacuous ($\Gamma^{-1}(\mathrm{BM})^{1/d} \to 7.0$, reaching `6.9998` at $d=7$).
- **Chertkov–Chernyak loop series & cluster expansion as a tractable $\alpha(C_7^{\boxtimes d})$ bound:** Exact identity verified, and odd cycles carry the right negative sign, **but** cluster-expansion convergence vanishes as $\lambda_c \sim 1/(e \cdot 3^d)$, uniform Bethe–Hessian loses stability at $\lambda_{\text{inst}} \sim 3^{-d}$ for all $d \ge 4$, single wrapping 7-cycle weights decay to `-1.05e-18` at $d=7, \lambda=1$, and even on 7-vertex `Cbar_7` the loop sum already requires massive alternating cancellation across 3,083 generalized loops.
