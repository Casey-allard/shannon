# Stage 7 Priority #4 Report: Pure-Math UB-1 / UB-2 Moonshot (`ub_pisot_meandef`)

**Verdict:** **Rigorous Closure of UB-1's Pointwise Multiplicity-Polynomial / `MeanDef` Route (`Open Target` of `stage6/opus_ub_report.md` §6.2) + Audit of UB-2 Tensor-Spectrum Routes.** No candidate passed the `W32.3` calibration (`Theta(C_5)=sqrt(5)`, `Theta(C_6)=3`, `Theta(C_7 x C_7^c)=7`, `Phi(C_7^c) in (2.109916264, sqrt(5)]`) below `vartheta(C_7) = 3.3176672074`. Instead, this work proves why *every* rate-level inequality formulated purely in pointwise neighbor-weight multiplicities $n_k(y)$ (even jointly constrained by all three Galois conjugates $(r_1, r_2, r_3)$ and atomic norm $|\mathrm{Nm}| \ge 1$) collapses exponentially to $D_2/d \to 0$ and $\eta = 0$.

---

## 1. Exact Galois Triple-Channel Identities on $\mathbb{Z}_7^d$ (`pisot_meandef_probe.py`)
The adjacency polynomial $x^3 - 2x^2 - x + 1 = 0$ has three real algebraic unit conjugates ($r_1 r_2 r_3 = -1$) generating exact Toeplitz kernels $f_r = (1, r, 0, 0, 0, 0, r)$ with Fourier eigenvalues $\phi_r(t) = \frac{1 + 2r \cos(2\pi t / 7)}{1 + 2r}$:

| Conjugate | Value | $f_r(0) = 1+2r$ | $\phi_r(0..3)$ | Key Spectral Property |
|---|---|---|---|---|
| $r_1 = \gamma$ | $+0.5549581321$ | $+2.10991626$ | `[1.0, 0.80193774, 0.35689587, 0.0]` | Zeroes out $\{\pm 3\}$; generates Delsarte / Lovász kernel ($\frac{\vartheta}{7} f_{r_1}(0) = 1$) |
| $r_2 = \beta$ | $+2.2469796037$ | $+5.49395921$ | `[1.0, 0.69202147, 0.0, -0.55495813]` | 2nd Pisot root; $\phi_{r_2}(\pm 3) = -r_1$, mean growth $(\vartheta(1+2\beta)/7)^d = 2.603875^d$ |
| $r_3$ | $-0.8019377358$ | $-0.60387547$ | `[1.0, 0.0, -2.24697960, -4.04891734]` | Zeroes $\{\pm 1\}$; $\phi_{r_3}(\pm 3) = -r_2/r_1 = -4.04891734$, $(1+2r_1)(1+2r_2)(1+2r_3) = -7$ |

On every optimal independent set $I \subset \mathbb{Z}_7^d$ tested (`d = 1..5`: `3, 10, 33, 99, 367`), $P_y(r_1) - 1 \in \mathbb{Z}[r_1] \setminus \{0\}$ whenever $y \notin I$, enforcing the exact Galois algebraic-norm exclusion:
$$\left|\mathrm{Nm}_{\mathbb{Q}(\gamma)/\mathbb{Q}}(P_y(r_1) - 1)\right| = |P_y(r_1) - 1| \cdot |P_y(r_2) - 1| \cdot |P_y(r_3) - 1| \in \mathbb{Z}_{\ge 1},$$
confirmed empirically as **`min|Nm| = 1.000000` at all `d = 1..5`** (`min|P1-1|` decays exponentially: `0.109916` at $d=1,2$ to `0.002065` at $d=5$).

---

## 2. Exact `C_5^2` Falsification & True Spectral-Face Distribution (`ub_pisot_deep_test.py`)
- **Comparison against $C_5^d$:** On $C_5^2$, $I_5 = \{(x, 2x \bmod 5)\}$ achieves **$\eta = 0.000000$ and $D_2/d = 0.000000$ simultaneously**, yet places **`0.000000`** Fourier mass on $\{0, \pm 2\}^2$ (`4.000000` lies on $\{(1,2),(2,4),(3,1),(4,3)\} \subset \{0,\pm 1,\pm 2\}^2 \setminus \{0,\pm 1\}^2$, where at least one coordinate is $\pm 2$). Thus any theorem demanding concentration strictly on $\{0, \pm 3\}^d$ (rather than the full codimension-0 Lovász zero-face $\{\xi : \exists i,\, \xi_i \in \{\pm 3\}\}$) is false for $C_5$ at $\eta = 0$.
- **Negative spatial correlation in real sets:** In $d = 1..5$ optimal $C_7^d$ sets, actual packing variance $\mathrm{Var}_U(P_y(r_1))$ is `0.0397x .. 0.1305x` of the uncorrelated Poisson density baseline (`0.009548` vs `0.240616` at `d=5`, `WIT_CAL5`), and `H(X|Y)/d` strictly satisfies `C_ent - eta + D_KL/d` (`0.292797 < 0.309770` at `d=5`).

---

## 3. Theorem: Poisson-Integer Collapse of §6.2 Pointwise Multiplicity Bounds (`ub_galois_check2.py`)
For *any* dimension $d \ge 1$, let $n = (n_1, \dots, n_d) \in \mathbb{Z}_{\ge 0}^d$ follow independent Poisson marginals $n_k \sim \mathrm{Poisson}(\mu_k)$ with $\mu_k = \left(\frac{\vartheta(C_7)}{7}\right)^d \binom{d}{k} 2^k$ (bumping $n_d \mathrel{+}= 1$ on the measure-zero event $P_y(r_1)=1$). Then:
1. **Target density ($\eta = 0$):** $\mathbb{E}[n_k] = (\vartheta/7)^d \binom{d}{k} 2^k \implies \mathbb{E}[P_y(r_1)] = 1$.
2. **All pointwise Galois constraints hold identically:** $n_k \in \mathbb{Z}_{\ge 0}$, $P_y(r_1) \neq 1$, $|\mathrm{Nm}(P_y(r_1)-1)| \ge 1$, and $P_y(\beta) \ge \beta$ identically whenever $\sum n_k \ge 1$ (since $\beta = 2.24698 > 1$). Even the local $P_3^{\boxtimes d}$ cardinality cap $\sum n_k \le 2^d$ holds with probability $1 - o(1)$ (`Pr(sum > 2^d) = 0.00e+00` across `50,000` trials at `d = 5, 8, 12, 16, 20`, since $(3\vartheta/7)^d = 1.4219^d \ll 2^d$).
3. **Exponential decay of $D_2$ and $D_{\mathrm{KL}}$:**
   $$\mathrm{Var}(P_y(r_1)) = \sum_{k=1}^d \mu_k r_1^{2k} \le \left(\frac{\vartheta(C_7)(1 + 2 r_1^2)}{7}\right)^d = \mathbf{(0.76588682)^d \to 0!}$$
   Monte-Carlo verification (`50,000` constrained integer tuples per $d$):
   - `d=5`: `D_KL/d = 0.019881`, `D_2/d = 0.034764`, `min|Nm| = 1.00000`
   - `d=8`: `D_KL/d = 0.006876`, `D_2/d = 0.013157`, `min|Nm| = 1.00000`
   - `d=12`: `D_KL/d = 0.001632`, `D_2/d = 0.003245`, `min|Nm| = 1.00000`
   - `d=16`: `D_KL/d = 0.000413`, `D_2/d = 0.000829`, `min|Nm| = 1.00000`
   - `d=20`: `D_KL/d = 0.000123`, `D_2/d = 0.000246`, `min|Nm| = 91.00000`, `E_{P_Y}[ln P_1]/d = 0.000123`.

**Consequence:** The open target of `stage6/opus_ub_report.md` §6.2 — bounding $\mathbb{E}_{P_Y}[\ln S_I]$ strictly above zero using pointwise linear/convex constraints on $(n_1,\dots,n_d)$ and $(P_y(\gamma), P_y(\beta), P_y(r_3))$ — is **impossible**: an explicit integer-valued Poisson-Delsarte distribution satisfies every pointwise algebraic constraint with $\eta = 0$ and $D_{\mathrm{KL}}/d, D_2/d \le O(0.7659^d/d) \to 0$.

---

## 4. Audit of UB-2 & `Euclidean geometry in the asymptotic spectrum of tensors`
Inspection of `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf` (Theorem 1.1) confirms Euclidean mean-width prices $H(T; x) = W(S)\log_2 F_S(T)$ govern *placed tensors over a field $k$* monotonic under local linear maps. Because Bukh–Cox's Theorem R1 proves `minrk_F(C_7^{boxtimes d}) >= H_f^F(C_7)^d = 3.5^d > vartheta^d` for every field $F$, any spectral point evaluated via linear tensor embeddings of complement support patterns is bounded away below by $\ge 3.5$ (Wall 2) rather than `< 3.317667`. Breaking Wall 1 + Wall 2 + Theorem R1 + Poisson Collapse requires an invariant that uses **multi-vertex spatial coupling across overlapping neighborhoods in $\mathbb{Z}_7^d$** or a **genuinely non-linear (non-tensor-restriction) asymptotic spectrum invariant $\Phi \in \Delta(\mathcal{G})$** satisfying `W32.3`.
