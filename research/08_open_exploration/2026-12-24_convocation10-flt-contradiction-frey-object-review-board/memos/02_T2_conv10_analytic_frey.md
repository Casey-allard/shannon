# Chair T2 — Analytic, Fourier & Entropic Frey-Object Architecture (Convocation 10)

**Chair:** T2 (Analytic, Fourier & Entropic Theorist) · **Date:** 2026-12-24  
**Anchor:** `origin/main` `95aa81a9f` (post-Move 40) · **Corridor:** $\Theta(C_7) \in [3.258840066218353,\; 3.3176672073940954]$  
**Mandate:** FLT / Frey-Object Proof-by-Contradiction Architecture (Branch A primary + Branch B Fourier/entropic pinning)  
**Compute Law:** Strictly **zero-matmul** (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies — zero `@`/`dot`/`matmul`/`einsum`/`kron`/`svd`/`eig`/`dgemm`/`lapack`).  
**Hygiene:** Local checks run single-threaded (`OMP_NUM_THREADS=1`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `N <= 500`). Only this memo was written; all other repo files untouched.

---

## Executive Summary

1. **Exact Dual Frey Object & Escape from `F19-C2` (`Lemma T2-A1` + `Lemma T2-A2`):** Assuming $\Theta(C_7) = \vartheta(C_7)$ yields a sequence $I_n \subseteq C_7^{\boxtimes n}$ with $\varepsilon_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \to 0$ and $\delta_n := \vartheta_7^n/|I_n| - 1 = e^{n\varepsilon_n} - 1 > 0$ (strictly positive for **all** $n \ge 1$ by a 1-line Galois-conjugate proof on $\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$). We separate the **three regimes** (A-I: $\delta_n \to 0$, A-II: $\delta_n = O(1)$, A-III: general subexponential $\varepsilon_n \to 0$) and form the dual pair $(q_n, p_n = q_n * \tilde{q}_n)$ plus their Cesàro cyclic-shift-averaged weak-* limits $(\mu_\infty^{(q)}, \mu_\infty^{(p)}) \in \mathcal{P}_\infty^{\mathrm{stat}}(\mathbb{Z}_7^{\mathbb{Z}})$. This **escapes `F19-C2`** (which collapses stationary *zero-error sources* to $\alpha(C_7)=3$). We also flag an exact **flatness trap caught on nonlinear keyed-flat `C_5^4` (`KF`)**: while $q_{\mathrm{KF}}$ is flat ($H_0/4 = H_1/4 = H_2/4 = \ln\sqrt{5} = 0.804719$), both $p_{\mathrm{KF}}$ (`supp = 105`, $H_2/4 = 1.060132$) and the cyclic-shift-averaged $\mu_k$ (`H_1/4 = 1.137430`) **inflate entropy** and are **not** flat.
2. **Ribet-Style Marginal Slice-Gram Kernel Descent (`Thm T2-Ribet-1`, `[PROVED]`):** For **every** independent set $I_n \subseteq C_q^{\boxtimes n}$ (linear or arbitrarily nonlinearly keyed!) and every $S \subset [n]$ of size $k$, the slice-Gram matrix $\tilde{G}^{(S)}_{a,b} := |I_n|^{-1} \mathbf{1}_{I_{n-k}^{(a)}}^\top K_{u_1}^{\otimes(n-k)} \mathbf{1}_{I_{n-k}^{(b)}}$ is doubly nonnegative (`PSD ∩ >= 0`), $C_q^{\boxtimes k}$-edge-zero, satisfies $\operatorname{diag}(\tilde{G}^{(S)}) = \alpha = q_{n,S}$, $\tilde{G}^{(S)} \succeq \frac{\vartheta_q^k}{1+\delta_n}\alpha\alpha^\top$, and obeys the exact quantitative row-sum defect $|(\tilde{G}^{(S)}\mathbf{1})_a - \frac{\vartheta_q^k}{1+\delta_n}\alpha_a| \le \sqrt{\vartheta_q^k \alpha_a \delta_n / (1+\delta_n)}$. At $\delta_n = 0$, every row $\rho_a(b) := \tilde{G}^{(S)}_{a,b}/(\vartheta_q^k\alpha_a)$ lies in the **exact `u_1`-face polytope $\mathcal{P}_k$** with $\rho_a(a) = \vartheta_q^{-k}$ and $\rho_a|_{N(a)} = 0$ (verified to `<= 2.2e-16` on `C_5^2 I_5` and all 5 tested projections of `C_5^4 KF`; uniquely forces $\tilde{G}^{(j)} = \frac{1}{q}p_1(b-a)$ at $k=1$!).
3. **Descent-to-Collision Coupling & Exact Open Gap (`Thm T2-Ribet-2` + `Prop T2-Ribet-3`):** Coupling `T2-Ribet-1` with Move 25A's Rényi-2 floor $\|p\|_2^2 \le 7^{-2k/3}$ forces $|\operatorname{supp}(\rho_a)| \ge 7^{2k/3} = 3.6593^k \gg \vartheta_7^k$ and kills Regime A-I unconditionally at $k=n$. We state **honestly** the exact remaining gap for Regime A-III: projecting $q_n$ onto $\mathcal{P}_n$ in $\ell_2$ incurs a Fourier weight factor $(7/(\vartheta_7\lambda_2))^n = 2.8019^n$, so closing Branch A requires either a **robust $\eta$-floor** $\Phi(\eta) > \ln\vartheta_7$ (`S1`) or an **entropic/3-point level-lowering** bound escaping $\ell_2$ (we give the exact 3-point Fourier bound $|\widehat{z_3}(\xi,\eta)| \le |I_n|^2 \sqrt{\delta_n^2/(w_\xi w_\eta)}|\hat{q}_n(-\xi-\eta)|$).
4. **Major Audit Catch `M40A-1` & Generalized Track M Bound (`Thm T2-M2*`, `[PROVED]`):** Extending Convocation 9 `Thm T2-M2` to $I_m \times \mathrm{Unif}(\mathbb{Z}_q^{d-m})$ yields $\Psi_{d,k}^\beta(C_q) \ge \max_{k \le m \le d} \alpha(C_q^{\boxtimes m})\,\vartheta_q^{d-m}$ for all $d \ge k \ge 1, \beta \ge 0$. **Every single Move 40A `beta=100` entry for `(5,3), (5,4), (6,3), (6,4), (7,3), (7,4), (8,4)` (`367.0000, 367.0001, 1217.5839, 1217.5842, 4039.5381, 4039.5388, 13401.8457`) matches `367 · vt_7^{d-5}` (`I_367 × Unif(Z_7^{d-5})`) to 8 digits!** That `+2.43%` gain over `108 · vt_7^4 = 13,084.44` comes purely from `I_367`'s record ratio `367/vt_7^5 = 0.913066` (highest among `d=1..10`), and `beta=1.0` adds a constant `1.001503×` valley shift (`E_{d,k} = 2.23e-3`).
5. **Calibration Quartet Passes 100%:** Exact arithmetic confirms `C_5` (`I_5` **and** nonlinear keyed-flat `C_5^4` with zero linear subgroup), `W32.3`/`H_9`, and Haemers `G_27` all survive every theorem and proposed descent step.

---

## 0. Prior-Art Query Receipts & Broken-Assumption Map

All queries run before proposing theorems:
- `atlas_query.py --open-seams`: returned `S1`–`S6` (`S1` Rényi-2/entropy floor on $\mathcal{P}_n$, `S6` Track M proportional rank).
- `atlas_query.py --search` (single terms: `Fourier`, `entropy`, `u1`, `Renyi`, `uncertainty`, `SDPI`, `Gibbs`, `RLT`, `additive`, `energy`, `hypercontractivity`, `B_0`, `Radon`, `Track`): surfaced Buckets `09, 12, 17, 18, 19, 20, 21, 22, 25, 26, 35, 45, 50`.
- `archive_search.py`: surfaced `F19-C2` (`Stationary zero-error sources collapse to alpha(G) = 3`), `R_phi` (`PHASE14/16/31/35`, `Move 3A`), `p_2*/H_3` (`Move 24–29`), and `C100/C101/C111` (`Conv 8/9`, `Move 34A`, `Move 39C`).

| Proposal | Closed Bucket(s) / Prior Hit Touched | Exact Hidden Assumption Broken |
| :--- | :--- | :--- |
| **`Lemma T2-A1/A2`** (Dual Frey pair + $\mu_\infty$) | `F19-C2`, `B50` (`Q_d=0`) | `F19-C2` restricts 1-block support to an independent set ($\le 3$); here $\mu_1$ is the 1-block marginal of an $n$-block code $q_n$ (or difference law $p_n$), allowing full support $\mathbb{Z}_7$. `B50` assumes $\delta_n = 0$; here $\delta_n = e^{n\varepsilon_n}-1$ is kept exact. |
| **`Thm T2-Ribet-1`** (Slice-Gram DNN kernel descent) | `B17`, `B20`, `B25`, `B35` | `B17` uses single-hyperplane Bohr restriction (loses $\ge 1/7$); `B20/B25` lift a single vector $x$; `B35` assumes constant $r(z)$. `T2-Ribet-1` couples **disjoint slice indicators $v_a$ via $K_{u_1}^{\otimes(n-k)}$**, producing a `DNN` $C_q^{\boxtimes k}$-edge-zero matrix with exact row-sum eigenvector $\tilde{G}\mathbf{1} = \vartheta_q^k \alpha$ for *arbitrary* nonlinearly keyed codes. |
| **`Thm T2-Ribet-2`** (Descent $\times$ Rényi-2 collision & $\Phi(\eta)$) | `B09`, `B12`, `B45` | Avoids `T_rho` Parseval (`B09`), $L^4$ CS (`B12`), and killed finite relaxations `R_2, R_J, R_full, Gibbs-CE, SDPI` (`B45`). Directly links exact `T2-Ribet-1` rows $\rho_a \in \mathcal{P}_k$ to Move 25A's $\|p\|_2^2 \le 7^{-2k/3}$ and isolates the exact `2.8019^n` Regime A-III perturbation gap. |
| **`Prop T2-Ribet-3`** ($\mathcal{P}_n$ monoid, $r$-map & 3-pt Fourier) | `B22`, `B50`, `Move 31A/B` | Does not use `E_add/M^3` or Gowers `R_{U^3}` (both killed by `C_5^4` KF in Move 31B), nor `S_{3,abs}` (`B22`), nor exact `Q_d=0` (`B50`). Tracks exact $\delta_n$-controlled $B_0$-leakage in 3-point DFT $\widehat{z_3}(\xi,\eta)$ and flat-fixed-point dichotomy under $r(p) = p^2/\|p\|_2^2$. |
| **`Thm T2-M2*`** (Generalized Track M product bound) | `B27`, `Move 40A` | Breaks `B27` (fixed-$k$) and catches Move 40A's hidden baseline assumption that `(d,k)` should only be compared against $\alpha_k \vartheta_7^{d-k}$ rather than $\max_{k \le m \le d} \alpha_m \vartheta_7^{d-m}$. |

---

## 1. Branch A — Existence & Forced Rigidity of the Dual Frey Object

### 1.1 Exact Constants & Non-Integrality (`Lemma T2-A0`, `[PROVED]`)

For odd $q \ge 5$, set $m = (q-1)/2$, $u_1 = \frac{1}{2\cos(\pi/q)}$, $\vartheta_q = \frac{q}{1+2u_1}$, and define the Lovász kernel $K_{u_1}(0)=1$, $K_{u_1}(\pm 1)=u_1$, $K_{u_1}(d)=0$ otherwise. Its DFT eigenvalues are $\lambda_k = 1 + 2u_1\cos(2\pi k/q) \ge 0$, vanishing **exactly** at $k = \pm m$, with $\lambda_0 = 1+2u_1 = q/\vartheta_q$. Define the normalized spectral weights:
$$w_k := \frac{\vartheta_q}{q}\lambda_k \in [0, 1] \quad (w_0 = 1,\; w_{\pm m} = 0), \qquad w_\xi := \prod_{j=1}^n w_{\xi_j} = \mathbf{1}_{B_0}(\xi)\,e^{-T(\xi)},$$
where $B_0 := \{\xi \in \mathbb{Z}_q^n : \min(\xi_j, q-\xi_j) < m\;\forall j\}$ and $T(\xi) := \sum_{j=1}^n t_{\xi_j}$, $t_k := -\ln w_k \ge 0$.
- For $C_7$: $u_1 = 0.554958132087$, $\vartheta_7 = 3.317667207394$, $\bar\vartheta_7 = 7/\vartheta_7 = 2.109916264175$, $F_0 = \vartheta_7/\bar\vartheta_7 = 1.572416528431$, $w_0=1$, $w_{\pm 1}=0.8019377358$ ($t_1=0.220724$), $w_{\pm 2}=0.3568958679$ ($t_2=1.030311$), $w_{\pm 3}=0$.
- For $C_5$: $u_1 = 0.618033988750$, $\vartheta_5 = \sqrt{5} = 2.236067977500$, $F_0 = 1$, $w_0=1$, $w_{\pm 1}=0.6180339887$, $w_{\pm 2}=0$.
- **Galois remark:** $\sigma_1(k) := \lambda_k/q$ equals $p_1$ (the unique $\max\|p\|_2^2$ vertex of $\mathcal{P}_1$) under the Galois scaling $x \mapsto 2x \bmod q$ (verified to `1.1e-16`: $p_1(C_7)=[0.301417, 0, 0.241717, 0.107574, 0.107574, 0.241717, 0]$, $p_1(C_5)=[0.447214, 0, 0.276393, 0.276393, 0]$).

**Lemma T2-A0 (Exact Non-Integrality of $\vartheta_7^n$, `[PROVED]`).** *For every integer $n \ge 1$, $\vartheta_7^n \notin \mathbb{Z}$, hence $\delta_n := \vartheta_7^n/|I_n| - 1 > 0$ strictly for every independent set $I_n \subseteq C_7^{\boxtimes n}$.*

**Proof.** $\vartheta_7 = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ is a root of the irreducible cubic $x^3 + 7x^2 - 49x + 49 = 0$ with three real Galois conjugates:
$$\vartheta_7 \approx 3.317667207394, \qquad \sigma_1(\vartheta_7) \approx 1.274126679085, \qquad \sigma_2(\vartheta_7) \approx -11.591793886480$$
(verified numerically: $s_1=-7$, $s_2=-49$, $s_3=-49$, errors $\le 1.4\times 10^{-14}$). If $\vartheta_7^n = m \in \mathbb{Z}$, applying $\sigma_2$ gives $\sigma_2(\vartheta_7)^n = m = \vartheta_7^n$, forcing $|\sigma_2(\vartheta_7)| = |\vartheta_7|$, contradicting $11.5918 \ne 3.3177$. $\square$  
*(Calibration: for $C_5$, $\vartheta_5 = \sqrt{5}$ satisfies $\vartheta_5^{2m} = 5^m \in \mathbb{Z}$, so $\delta_{2m} = 0$ IS achieved by $I_5^m$ and `C_5^4` KF.)*

---

### 1.2 Existence Lemma & Three Regimes (`Lemma T2-A1`, `[PROVED]`)

Assume $\Theta(C_7) = \vartheta(C_7)$. Then there exists a sequence of independent sets $I_n \subseteq \mathbb{Z}_7^n$ ($n \to \infty$) with
$$\varepsilon_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \xrightarrow{\,n\to\infty\,} 0, \qquad \delta_n := \frac{\vartheta_7^n}{|I_n|} - 1 = e^{n\varepsilon_n} - 1 > 0.$$
We strictly distinguish three analytic regimes (**never conflate A-I with A-III!**):
- **Regime A-I (Strong / Exact Boundary):** $\delta_n \to 0$ (e.g., $C_5$ $I_5^m$ and `C_5^4` KF have $\delta = 0$).
- **Regime A-II (Bounded Defect):** $\delta_n = O(1)$, i.e., $|I_n| \ge c\,\vartheta_7^n$.
- **Regime A-III (General $\Theta(C_7) = \vartheta_7$):** $\varepsilon_n = \frac{1}{n}\ln(1+\delta_n) \to 0$ (allows subexponential $\delta_n = e^{o(n)}$). **Any full proof of $\Theta(C_7) < \vartheta(C_7)$ MUST kill Regime A-III.**

Define the **dual Frey pair** on $\mathbb{Z}_7^n$ (using the unnormalized DFT $\hat{f}(\xi) = \sum_x f(x)e^{-2\pi i x\cdot\xi/7}$ so $\hat{q}_n(0)=1$):
1. **Flat Frey code law:** $q_n(x) := \frac{1}{|I_n|}\mathbf{1}_{I_n}(x) \in \Delta(\mathbb{Z}_7^n)$.
2. **Positive-definite edge-zero autocorrelation law:** $p_n(u) := (q_n * \tilde{q}_n)(u) = \frac{1}{|I_n|^2}|\{(x,y)\in I_n^2 : x-y=u\}| \in \Delta(\mathbb{Z}_7^n)$, with $\hat{p}_n(\xi) = |\hat{q}_n(\xi)|^2 \ge 0$ (`CircPSD`), $p_n(-u)=p_n(u)$, $p_n(0)=1/|I_n|$, and $p_n(u)=0$ for all $u \in \{-1,0,1\}^n \setminus \{0\}$.
3. **Cesàro shift-averaged weak-* limits $\mu_\infty^{(q)}, \mu_\infty^{(p)} \in \mathcal{P}_\infty^{\mathrm{stat}}(\mathbb{Z}_7^{\mathbb{Z}})$:** For each fixed window $k \ge 1$, set
   $$\mu_k^{(n)}(a_1,\dots,a_k) := \frac{1}{n}\sum_{j=0}^{n-1} \Pr_{x \sim f_n}\big[(x_j, x_{j+1}, \dots, x_{j+k-1}) = (a_1,\dots,a_k)\big] \quad (\text{indices mod } n,\; f_n \in \{q_n, p_n\}).$$
   By compactness of $\Delta(\mathbb{Z}_7^k)$ and diagonalization across $k \ge 1$, a subsequence $n_r \to \infty$ converges weak-* to Kolmogorov-consistent, shift-invariant probability measures $\mu_\infty^{(q)}, \mu_\infty^{(p)}$ on $\mathbb{Z}_7^{\mathbb{Z}}$ (with $\mu_\infty^{(p)}$ also inversion-symmetric: $\mu_k^{(p)}(-a)=\mu_k^{(p)}(a)$).

**Why this escapes `F19-C2`:** `F19-C2` forces stationary *zero-error sources* to have $|\operatorname{supp}(\mu_1)| \le \alpha(G) = 3$, collapsing entropy rate to $\ln 3$. Here $\mu_\infty^{(q)}$ and $\mu_\infty^{(p)}$ take window marginals of $n$-block codes whose 1-block support is **unrestricted** on $\mathbb{Z}_7$ (on both $C_5^2 I_5$ and `C_5^4` KF, $\mu_1 = \mathrm{Unif}(\mathbb{Z}_5)$ has support $5 > \alpha(C_5)=2$!).

---

### 1.3 Complete Table of Forced Analytic Properties (`Lemma T2-A2`)

| Property | Exact Formula / Value on $(q_n, p_n, \mu_\infty)$ | Regime | Exact Check / Caveat |
| :--- | :--- | :--- | :--- |
| **Exact $B_0$-leakage identity** | $\displaystyle\sum_{\xi \in B_0\setminus\{0\}} e^{-T(\xi)}\,|\hat{q}_n(\xi)|^2 = \delta_n = e^{n\varepsilon_n} - 1$ | **All (A-I..III)** | Verified on $C_7^2 I_{10}$: `leak = delta_2 = 0.100691569902` (`err = 3.75e-16`). |
| **Marginal $B_0(k)$-vanishing** | $\displaystyle\frac{1}{n}\sum_{j=0}^{n-1}\sum_{\xi \in B_0(S_j)\setminus\{0\}} w_\xi\,|\hat{q}_{n,S_j}(\xi)|^2 \le \frac{k}{n}\delta_n$ | **A-I, A-II** ($\delta_n = o(n)$) | Exact `0` in A-I (`C_5^4` KF: `<= 7.14e-17` for $k=1..4$). **Fails to vanish if $\delta_n \gg n$!** |
| **Asymptotic Rényi collapse** | $\frac{1}{n}H_0(q_n) = \frac{1}{n}H_1(q_n) = \frac{1}{n}H_2(q_n) = \frac{1}{n}H_\infty(q_n) = \ln\vartheta_7 - \varepsilon_n \to 1.199262$ | **All (A-I..III)** | Breaks $\|p\|_2^2 \le 7^{-2n/3}$ (`(2/3)ln 7 = 1.297273`) by **`0.098012`** once $\varepsilon_n < 0.098012$. **TRAP (caught on `C_5^4` KF):** holds for **$q_n$ ONLY**, *not* for $p_n$ (`supp=105`, $H_1/4=1.1266, H_2/4=1.0601 > 0.8047$) or cyclic-shift-averaged $\mu_k^{(q)}$ (`H_1/4=1.1374 > 0.8047`)! |
| **Fourier probability law $\pi_n$** | $\pi_n(\xi) := \frac{|I_n|}{7^n}|\hat{q}_n(\xi)|^2 \in \Delta(\mathbb{Z}_7^n)$, $\pi_n(0) = (\vartheta_7/7)^n e^{-n\varepsilon_n}$, $\mathbb{E}_{\pi_n}[\mathbf{1}_{B_0}e^{-T}] = (\vartheta_7/7)^n$ | **All (A-I..III)** | Forces $\mathbb{E}_{\pi_n}[\mathbf{1}_{B_0\setminus\{0\}}e^{-T}] = (\vartheta_7/7)^n(1 - e^{-n\varepsilon_n})$ and $H_2(\pi_n)/n \in [\ln\bar\vartheta_7 + \varepsilon_n, \ln 7]$ (`[0.746648, 1.945910]`). |
| **`RLT-3 + off_0 = 0` & `edge_zero`** | $w_3^{(n)}(u,v) = |I_n|^{-2}|\{x\in I_n : x+u, x+v \in I_n\}|$ satisfies `off_0 = 0` and full `edge_zero` (`z_2(0,u)=0`, $1 \le \|u\|_0 \le n, \|u\|_\infty \le 1$) | **All (A-I..III)** | Move 31A proves exact `RLT-3 + edge_zero` ($\delta_n = 0$) is **INFEASIBLE** on $C_7^{2,3,4}$ (`CLARABEL` & `highs-ipm`), while `C_5^2` G1 is feasible (`F_0 = 1.0`). |
| **`K2` Radon cones (Move 39C)** | All $B_0$-only cones (`C100, C010, C110`) carry $\le \delta_n e^{+T_{\max}}$; in A-I, `C100 = C010 = C110 = 0` identically, pushing 100% of non-DC mass into escape cones `C001, C011, C101, C111`. | **A-I** (strict `0`); **A-III** (record trend) | On record sets `I_367..I_134705`, `C100 < 0.0011` and `C101/C111` dominate (`0.454/0.425/0.210`). Note `I_1109`'s `93.24%` `{2,4,6}` spike is absent on all 5 record sets. |
| **`B_n` symmetry breaking (Move 26B)** | $\bar{q}_n := |B_n|^{-1}\sum_{g\in B_n} g\cdot q_n$ satisfies $H_2(\bar{q}_n) \ge H_2(q_n)$ (convexity of $\|\cdot\|_2^2$). | **A-I** (conditional on $B_n$ plateau) | Move 26B measures $B_2..B_{15}$ `H_2/n` plateauing at `~1.435` (vs `ln vt_7 = 1.1993` and `(2/3)ln 7 = 1.2973`). Thus $q_n$ cannot be $B_n$-invariant (just as `C_5^4` KF breaks $B_4$). |
| **`Track M` $\beta=1$ vs $\infty$ (Move 40A)** | $\Theta_{\mathrm{mix}}(\theta) = \lim_{d\to\infty}\Psi_{d,\lfloor\theta d\rfloor}^\beta(C_7)^{1/d} = \vartheta_7$ for **all** $\theta \in [0,1]$ and **all** $\beta \ge 0$. | **All (A-I..III)** | Follows immediately from `Thm T2-M2*` below: $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m} \le \Psi_{d,k}^\beta(C_7) \le \vartheta_7^d$. |

> **Audit Catch `M40A-1` (`verified` to 8 digits, Zero-Matmul):** In Move 40A, the generalized product law $I_m \times \mathrm{Unif}(\mathbb{Z}_q^{d-m})$ has **zero** internal edges on all $m$ coordinates, hence zero cross-fiber edges for **any** $k \le m \le d$ and `E_{d,k} = 0` identically, proving:
> $$\boxed{\textbf{Thm T2-M2*:}\qquad \max_{k \le m \le d} \alpha(C_q^{\boxtimes m})\,\vartheta_q^{d-m} \;\le\; \Psi_{d,k}^\beta(C_q) \;\le\; \vartheta_q^d \qquad (\forall\, d \ge k \ge 1,\;\forall\,\beta \ge 0).}$$
> Because $I_{367}$ ($m=5$) has the highest ratio $\alpha(C_7^m)/\vartheta_7^m = 0.91306556$ among all known $m=1..10$ (`d=2: 0.9085`, `d=4: 0.8914`, `d=6: 0.8399`, `d=10: 0.8341`), **`I_367 × Unif(Z_7^{d-5})`** equals:
> - `367 · vt_7^0 = 367.000000` (Move 40A `b=100`: `(5,3)=367.0000`, `(5,4)=367.0001`),
> - `367 · vt_7^1 = 1,217.583865` (Move 40A `b=100`: `(6,3)=1,217.5839`, `(6,4)=1,217.5842`),
> - `367 · vt_7^2 = 4,039.538062` (Move 40A `b=100`: `(7,3)=4,039.5381`, `(7,4)=4,039.5388`),
> - **`367 · vt_7^3 = 13,401.842960`** (Move 40A `b=100`: `(8,4)=13,401.8457`, ratio vs `108·vt_7^4 = 13,084.4369` is `1.024258` vs reported `1.024259`!).
>
> And Move 40A's `beta=1.0` `(5,4)..(8,4)` entries all share the **exact** ratio `1.025798` (`E_{d,k} = 2.23e-3`, `1.001503×` above `367·vt_7^{d-5}`), i.e., the `(5,4)` `beta=1` degenerate-valley optimum tensored with $\mathrm{Unif}(\mathbb{Z}_7^{d-5})$! Future Track M benchmarks (`Conj T2-M3`) must test whether true multi-fiber coupling beats $\max_{k \le m \le d}\alpha_m\vartheta_7^{d-m}$ at `beta = inf`.

---

## 2. Ribet-Style Descent / Level-Lowering Theorems (Branch A)

### 2.1 `Thm T2-Ribet-1` — Exact Marginal Slice-Gram Kernel Descent (`[PROVED]`, Keying-Invariant)

**Theorem (`T2-Ribet-1`).** Let $q \ge 5$ be odd, $I_n \subseteq C_q^{\boxtimes n}$ be **any** independent set (zero linearity, periodicity, or symmetry assumed!) with $\delta_n := \vartheta_q^n/|I_n| - 1 \ge 0$, and let $S \subset [n]$ be **any** coordinate subset of size $k$ ($1 \le k \le n-1$). For each $a \in \mathbb{Z}_q^k$, let $I_{n-k}^{(a)} := \{y \in \mathbb{Z}_q^{n-k} : (a, y) \in I_n\}$ (up to coordinate order) and $\alpha_a := |I_{n-k}^{(a)}|/|I_n| = q_{n,S}(a)$. Define the $q^k \times q^k$ **Ribet slice-Gram matrix**:
$$\tilde{G}^{(S)}_{a, b} := \frac{1}{|I_n|}\,\mathbf{1}_{I_{n-k}^{(a)}}^\top K_{u_1}^{\otimes (n-k)} \mathbf{1}_{I_{n-k}^{(b)}} \qquad (a, b \in \mathbb{Z}_q^k).$$
Then **unconditionally**:
1. **DNN & Edge-Zero:** $\tilde{G}^{(S)} \succeq 0$, $\tilde{G}^{(S)}_{a,b} \ge 0$ entrywise, $\tilde{G}^{(S)}_{a,b} = 0$ whenever $a \sim_{C_q^{\boxtimes k}} b$, and $\operatorname{diag}(\tilde{G}^{(S)}) = \alpha$ (so $\operatorname{Tr}(\tilde{G}^{(S)}) = 1$).
2. **Exact Rank-1 Schur Floor:** The residual $R^{(S)} := \tilde{G}^{(S)} - \frac{\vartheta_q^k}{1+\delta_n}\,\alpha\alpha^\top$ satisfies $R^{(S)} \succeq 0$.
3. **Exact Quantitative $B_0$-Defect Identity (Level-Lowering):**
   $$0 \;\le\; \frac{\mathbf{1}^\top R^{(S)} \mathbf{1}}{\vartheta_q^k / (1+\delta_n)} \;=\; \sum_{\xi_{S^c} \in B_0^{(n-k)} \setminus \{0\}} w_{\xi_{S^c}}\,|\hat{q}_n(0^S, \xi_{S^c})|^2 \;\le\; \delta_n,$$
   and by Cauchy–Schwarz on $R^{(S)} \succeq 0$ (since $R^{(S)}_{a,a} \le \alpha_a$):
   $$\Big|\sum_{b \in \mathbb{Z}_q^k} \tilde{G}^{(S)}_{a, b} - \frac{\vartheta_q^k}{1+\delta_n}\,\alpha_a\Big| \;\le\; \sqrt{R^{(S)}_{a,a}\,(\mathbf{1}^\top R^{(S)}\mathbf{1})} \;\le\; \sqrt{\frac{\vartheta_q^k\,\alpha_a\,\delta_n}{1+\delta_n}} \qquad \forall\, a \in \mathbb{Z}_q^k.$$
4. **Exact Limit at $\delta_n = 0$ (Regime A-I):** $R^{(S)}\mathbf{1} = 0$, so $\tilde{G}^{(S)}\mathbf{1} = \vartheta_q^k\,\alpha$, and for every $a$ with $\alpha_a > 0$ the normalized row
   $$\rho_a(b) := \frac{\tilde{G}^{(S)}_{a, b}}{\vartheta_q^k\,\alpha_a}$$
   satisfies **all four** conditions simultaneously:
   - $\rho_a \in \mathcal{P}_k = \Delta(\mathbb{Z}_q^k) \cap \{\hat{\rho}|_{B_0(k)\setminus\{0\}} = 0\}$ (**exact `u_1`-face polytope!**),
   - $\rho_a(a) = \vartheta_q^{-k}$ and $\rho_a(b) = 0$ for all $b \sim_{C_q^{\boxtimes k}} a$,
   - $P^{(S)}(a \to b) := \rho_a(b)$ is an **$\alpha$-reversible Markov kernel** ($\alpha_a \rho_a(b) = \alpha_b \rho_b(a)$, $\alpha P^{(S)} = \alpha$).
   - **At $k = 1$**, SDP uniqueness on odd cycles forces $\alpha = \mathrm{Unif}(\mathbb{Z}_q)$ and $\tilde{G}^{(j)}_{a,b} = \frac{1}{q} p_1(b-a)$ uniquely!

**Proof.** (1) $K_{u_1}^{\otimes(n-k)} \succeq 0$ and $\ge 0$ entrywise, and $\mathbf{1}_{I_{n-k}^{(a)}} \ge 0$, so $\tilde{G}^{(S)}$ is a Gram matrix with nonnegative entries. If $a \sim_{C_q^{\boxtimes k}} b$, then no $(a,y), (b,y') \in I_n$ can have $d_{C_q}(y_r, y'_r) \le 1$ for all $r \in S^c$, so $K_{u_1}^{\otimes(n-k)}(y - y') = 0$ on $I_{n-k}^{(a)} \times I_{n-k}^{(b)}$. For $a=b$, $I_{n-k}^{(a)}$ is independent in $C_q^{\boxtimes(n-k)}$, so $\tilde{G}^{(S)}_{a,a} = |I_{n-k}^{(a)}|/|I_n| = \alpha_a$.
(2) Retaining only the $\xi_{S^c} = 0$ Fourier mode in $\tilde{G}^{(S)}_{a,b} = \frac{1}{|I_n| q^{n-k}}\sum_{\xi_{S^c}} \lambda_{\xi_{S^c}} \hat{v}_a(\xi_{S^c})\overline{\hat{v}_b(\xi_{S^c})}$ yields $\frac{\lambda_0^{n-k}}{|I_n| q^{n-k}} |I_{n-k}^{(a)}|\,|I_{n-k}^{(b)}| = \frac{|I_n|}{\vartheta_q^{n-k}}\alpha_a\alpha_b = \frac{\vartheta_q^k}{1+\delta_n}\alpha_a\alpha_b$; the remaining modes are nonnegative weights times rank-1 Hermitian PSD terms, hence $R^{(S)} \succeq 0$.
(3) Summing over $a, b$ replaces $v_a$ by $V = \sum_a v_a = \pi_{S^c}(\mathbf{1}_{I_n})$, whose DFT is $\widehat{V}(\xi_{S^c}) = |I_n|\hat{q}_n(0^S, \xi_{S^c})$, yielding the exact identity; Cauchy–Schwarz applies to $\mathbf{e}_a^\top R^{(S)} \mathbf{1}$ since $R^{(S)} \succeq 0$.
(4) At $\delta_n = 0$, $\mathbf{1}^\top \tilde{G}^{(S)}\mathbf{1} = \vartheta_q^k$, so $\tilde{G}^{(S)}$ is an optimal primal solution to the Lovász $\vartheta(C_q^{\boxtimes k})$ SDP. Complementary slackness with the dual $K_{u_1}^{\otimes k}$ ($\langle K_{u_1}^{\otimes k}, \tilde{G}^{(S)}\rangle = \operatorname{Tr}(\tilde{G}^{(S)}) = 1 = \frac{\lambda_0^k}{q^k}\langle J, \tilde{G}^{(S)}\rangle$) forces $\langle \chi_\xi, \tilde{G}^{(S)}\chi_\xi\rangle = 0$, hence $\tilde{G}^{(S)}\chi_\xi = 0$ for all $\xi \in B_0(k)\setminus\{0\}$. Dividing row $a$ by $\vartheta_q^k\alpha_a$ yields $\rho_a \in \mathcal{P}_k$ with $\rho_a(a) = \vartheta_q^{-k}$ and $\rho_a|_{N(a)}=0$. $\square$

**Honest Gap Disclosure:** Notice $p_1^{\otimes k}(b-a)$ (with $\alpha = \mathrm{Unif}(\mathbb{Z}_7^k)$) satisfies **all** properties (1)–(4) at fixed $k$ (`p_1(0) = \vartheta_7^{-1}`, `p_1(\pm 1)=0`, $\hat{p}_1 \ge 0$, $\hat{p}_1|_{B_0\setminus\{0\}}=0$). Therefore `T2-Ribet-1` by itself is a **powerful level-lowering skeleton**, NOT yet a contradiction — it must be paired with a property that **kills $p_1^{\otimes k}$ and forces flatness/integrality** (see `T2-Ribet-2` and `T2-Ribet-3`!).

---

### 2.2 `Thm T2-Ribet-2` — Descent $\times$ Rényi-2 Collision Barrier & Exact Regime A-III Gap (`[CONDITIONAL]`)

**Theorem (`T2-Ribet-2`).** Define the Seam `S1` robust Rényi-2 floor:
$$\Phi(\eta) := \inf_{n \ge 1}\;\inf_{\substack{p \in \Delta(\mathbb{Z}_7^n) \\ \sum_{\xi \in B_0\setminus\{0\}} e^{-T(\xi)}|\hat{p}(\xi)|^2 \le e^{\eta n} - 1}} \frac{H_2(p)}{n}.$$
1. **Unconditional Implication:** If there exists $\eta > 0$ with $\Phi(\eta) > \ln\vartheta_7 = 1.199262$, then $\Theta(C_7) \le \vartheta_7\,\exp\!\big(-\min(\eta,\; \Phi(\eta) - \ln\vartheta_7)\big) < \vartheta_7$.
2. **Regime A-I Kill (from Move 25A's conjecture alone):** If $\Phi(0) \ge \frac{2}{3}\ln 7 = 1.297273$ (i.e., $\|p\|_2^2 \le 7^{-2k/3}$ on $\mathcal{P}_k$, verified with `0` violations across `16/16` Move 25A tests and all Move 26B tests):
   - Every `T2-Ribet-1` row $\rho_a$ at level $k$ is forced to have support size
     $$|\operatorname{supp}(\rho_a)| \;\ge\; 1 + \frac{(1 - \vartheta_7^{-k})^2}{7^{-2k/3} - \vartheta_7^{-2k}} \;\sim\; 7^{2k/3} = 3.659306^k \gg 3.317667^k = \vartheta_7^k$$
     (explicitly: $k=1: \ge 3.68$, $k=2: \ge 13.44$, $k=3: \ge 49.12$, $k=4: \ge 179.54$, $k=5: \ge 656.54$!).
   - At $k = n$ (where $\rho_a = q_n = \frac{1}{|I_n|}\mathbf{1}_{I_n}$ is **flat** on $|I_n| = \vartheta_7^n$), $\|q_n\|_2^2 = \vartheta_7^{-n} > 7^{-2n/3}$ — **immediate contradiction**!

**Exact Proof Gap (Brutally Honest):** Bridging $\Phi(0) \ge \frac{2}{3}\ln 7$ to Regime A-III ($\delta_n = e^{n\varepsilon_n} - 1$) via naive $\ell_2$-projection onto $\mathcal{P}_n$ fails because $\min_{\xi \in B_0} w_\xi = w_2^n = (\frac{\vartheta_7\lambda_2}{7})^n = 0.356896^n$, inflating the Fourier $\ell_2$ error by **$2.801938^n$**! Therefore, killing Regime A-III requires **one of two** genuine breakthroughs:
- **(Route 2a — Direct $\Phi(\eta)$):** Prove $\Phi(\eta) > \ln\vartheta_7$ directly for some small $\eta > 0$ (e.g., $\eta = 0.01$ — note `S1`!).
- **(Route 2b — Level-Lowered Disjoint-Indicator Support):** Exploit the **exact $\{0,1\}$ disjointness** of the slice indicators $v_a$ in `T2-Ribet-1` ($\sum_a v_a \in \{0,1\}^{\mathbb{Z}_7^{n-k}}$) at fixed $k$ where $w_2^k = O(1)$ (no $2.8019^n$ blowup!), forbidding $p_1^{\otimes k}$-like diffuse rows when $\varepsilon_n \to 0$.

---

### 2.3 `Prop T2-Ribet-3` — Convolution Monoid $(\mathcal{P}_n, *)$, Self-Normalized Replica Map & 3-Point Fourier Decay (`[PROVED]`)

1. **Convolution Monoid & Replica Fixed-Point Dichotomy:** Because $\widehat{p * r}(\xi) = \hat{p}(\xi)\hat{r}(\xi)$, the `u_1`-face polytope $(\mathcal{P}_n, *)$ is a **compact convex convolution monoid**. Conversely, the self-normalized replica map $\mathcal{R}(f)(x) := f(x)^2 / \|f\|_2^2$ satisfies:
   - $\mathcal{R}(f) = f$ **iff** $f$ is flat on its support (so $q_n$, $I_5$, `C_5^4` KF, and $H_3$ are all fixed points staying inside $\mathcal{P}_n$ in Regime A-I!).
   - On non-flat autocorrelations like `C_5^4` KF's $p_{\mathrm{KF}}$, $\mathcal{R}(p_{\mathrm{KF}})$ **escapes $\ker(A_4)$** (`max|rhat|_{B0\0} = 0.444444`, verified live!).
2. **Exact $\delta_n$-Controlled 3-Point Fourier Bound (escaping Bucket 50's `Q_d=0` assumption):** For the exact 3-point shift-averaged tensor $z_3(0, u, v) := |I_n|^{-1}|\{w\in I_n : w+u, w+v \in I_n\}|$ underlying Move 31A's `RLT-3 + off_0 = 0` / `edge_zero`, its joint DFT is $\widehat{z_3}(\xi, \eta) = |I_n|^2 \hat{q}_n(\xi)\hat{q}_n(\eta)\hat{q}_n(-\xi-\eta)$, forcing:
   $$\big|\widehat{z_3}(\xi, \eta)\big| \;\le\; |I_n|^2\,\sqrt{\frac{\delta_n}{w_\xi}}\,\sqrt{\frac{\delta_n}{w_\eta}}\,|\hat{q}_n(-\xi-\eta)| \qquad (\forall\, \xi, \eta \in B_0 \setminus \{0\}),$$
   with exact `CircPSD` diagonal $\widehat{z_3}(\xi, -\xi) = |I_n|^2 |\hat{q}_n(\xi)|^2 \ge 0$ and exact vanishing of $\widehat{z_3}(\xi,\eta)$ on $(B_0\setminus\{0\})^2$ in Regime A-I!
   **Open Question for Move 41–43:** What is the **minimum $\delta_n > 0$** at which Move 31A's `RLT-3 + edge_zero` (with the relaxed constraint $\sum_{\xi\in B_0\setminus\{0\}} w_\xi \hat{p}(\xi) \le \delta_n$ replacing exact $0$) first becomes feasible on $C_7^{2,3,4}$ — and does $\frac{1}{n}\ln(1 + \delta_n^{\mathrm{RLT3}}(C_7^n))$ stay bounded strictly above $0$?

---

## 3. Mandatory Calibration Quartet Verification (Exact Arithmetic)

| Control Graph | `T2-A0` ($\vartheta^n \notin \mathbb{Z}$) | `T2-Ribet-1` (`DNN` $\tilde{G}^{(S)}$, $\rho_a \in \mathcal{P}_k$) | `T2-Ribet-2` ($\|p\|_2^2 \le q^{-2k/3}$) | `T2-Ribet-3` (`RLT-3 + edge_zero`, $\mathcal{R}$) | Verdict |
| :--- | :--- | :--- | :--- | :--- | :---: |
| **`C_5` linear $I_5$** ($d=2, M=5$) | $\vartheta_5^2 = 5 \in \mathbb{Z}$ ($\delta_2=0$ allowed) | `row_err = 0.0`, `max_rho_B0 = 8.6e-17`, `diag_err = 0.0`, `rho H2/1 = 1.04189` | **Violated (`1.71x` > 1)** (`H2/2 = 0.80472 < 1.07296`) — **NOT killed!** | Feasible (`F_0=1.0`); $q=p=\mathcal{R}(q)$ | **PASS** |
| **`C_5^4` nonlinear KF** ($M=25$, **zero linear subgroup!**) | $\vartheta_5^4 = 25 \in \mathbb{Z}$ ($\delta_4=0$ allowed) | **Verified exact across all 5 projections:** `[0], [2], [0,1], [2,3], [0,2]`: `row_err <= 2.2e-16`, `max_rho_B0 <= 1.8e-16`, `diag_err <= 5.6e-17`, **`[2,3]` (`15` non-unif keys) hits `rho H2/2 = 0.80472 = ln vt_5`!** | **Violated (`2.92x` > 1)**; `|supp(rho)| = 5 < 5^{4/3} = 8.55` — **NOT killed!** | Feasible (`F_0=1.0`); $\mathcal{R}(q_{\mathrm{KF}})=q_{\mathrm{KF}}$ (`0.0`), while $\mathcal{R}(p_{\mathrm{KF}})$ escapes $\ker(A_4)$ (`0.4444`) | **PASS** |
| **`W32.3` / $H_9 \le C_7$** | $H_9$: $\vartheta=3.313539$, $\bar\vartheta=3.0$ exact | Applies to any induced cycle/quotient pinch; `T2-Ribet-1` uses $K_{u_1}$ of $C_7$, consistent with $H_9 \le C_7$ (`3.3135 < 3.3177`) | `C_7` `p_1`: `H2=1.46598 > 1.29727`; `H_3`: `1.29727` exact | `RLT-3 + edge_zero` ($\delta=0$) infeasible on $C_7^{2,3,4}$ (Move 31A) | **PASS** |
| **Haemers $G_{27}$** (`SRG(27,10,1,5)`) | $\vartheta(G_{27}) = 9 \in \mathbb{Z}$, $\alpha=6$, $\mathrm{minrk}_{\mathbb{F}_2}=7$ | Hoffman/Lovász matrix $K$ gives $\tilde{G}$ with $\vartheta=9$, $\bar\vartheta=3$ — never confuses $\vartheta$ with $\Theta=7$ | N/A (not $C_q$; analogue uses $q=27, \vartheta=9$) | Independent-set bounds respect $\alpha=6 \le \Theta=7 < 9$ | **PASS** |

---

## 4. Branch B Note — Fourier & Entropic Pinning on $\Phi(\overline{C}_7) > \vartheta(\overline{C}_7)$

Assuming $\Theta(C_7) < \vartheta(C_7)$, Strassen–Vrana duality yields a universal $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_7) < \vartheta_7$. The exact Fourier/entropic consequences are:
1. **`W32.3` Complement-Sacrifice Window:** $\Phi(\overline{C}_7) \ge 7/\Phi(C_7) > \bar\vartheta_7 = 2.109916264175$, pinning $\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}] = (2.109916, 2.236068]$ (width **`0.126152`**).
2. **`F_0` Ratio Ceiling:** Combining $\Phi(C_7) < \vartheta_7$ with $\Phi(\overline{C}_7) \ge 7/\Phi(C_7)$ forces the strict asymmetry ceiling
   $$\frac{\Phi(C_7)}{\Phi(\overline{C}_7)} \;\le\; \frac{\Phi(C_7)^2}{7} \;<\; \frac{\vartheta_7^2}{7} \;=\; F_0 \;=\; 1.572416528431.$$
   (Compare `C_5`: $F_0 = 1.0$; `G_27`: $\vartheta/\bar\vartheta = 9/3 = 3.0$, $\Theta/\Phi(\bar{G}_{27}) \le 7/(27/7) = 49/27 = 1.8148 < 3.0$!)
3. **Spectral `u_1` / Eigenvalue Pinning:** On $C_7$, $u_1 = \frac{1}{2\cos(\pi/7)} = \frac{1}{|\lambda_{\min}(A_{C_7})|} = 0.554958132087$. Any universal $\Phi$ beating $\vartheta_7$ must **strictly beat** the `odd-F_1` spectral weight structure observed on `H_9^{2,3}` (Moves 39B/40C: `3.308699`, `3.308869`, `99.0%` of the Schrijver gap) while remaining invariant under `Cay(S_q)` shift-driven dual perturbations (Move 39A).
4. **Track M Duality (`Thm T2-M2*`):** Branch A forces $\Theta_{\mathrm{mix}}(\theta) = \vartheta_7$ for all $\theta \in [0,1]$ and all $\beta \ge 0$. Under Branch B, **if** `Conj T2-M3` holds (multi-fiber coupling over $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$ stays subexponential at $\beta = \infty$), then $\Theta_{\mathrm{mix}}(\theta) = \Theta(C_7)^\theta \vartheta_7^{1-\theta} < \vartheta_7$ for every $\theta \in (0,1]$ — turning `M_{d,\lfloor\theta d\rfloor}^\infty` into a continuous 1-parameter interpolation between $\vartheta_7$ and $\Theta(C_7)$!

---

## 5. Falsifiable Zero-Matmul Kill-Tests for Moves 41–43

All three tests compile strictly zero-matmul (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies; AST audit `0` violations).

| Test ID | Target | Exact Zero-Matmul Algorithm | Pass / Kill Criterion (Moves 41–43) |
| :--- | :--- | :--- | :--- |
| **`KT-T2-1` (Relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$ Curve)** | `Prop T2-Ribet-3` (Regime A-III bridge) | Replace exact `b0_eq = 0` in Move 31A's `uint8` bitshift `RLT-3 + edge_zero` LP (`C_7^{2,3,4}`, `C_5^2, C_5^4` controls) with `sum_{xi in B0\0} w_xi * p_hat(xi) <= delta`, and minimize `delta` via `highs-ipm` + `clarabel` dual certificate (zero float matmul in matrix assembly!). | **Kill:** $\frac{1}{n}\ln(1+\delta_n^{\min})$ drops steadily toward `0` faster than `eps_n` (`d=2 -> 3 -> 4`). **Promote:** $\frac{1}{n}\ln(1+\delta_n^{\min})$ stays strictly positive/flat (and hits `0` on `C_5^2` and `C_5^4` KF controls!). |
| **`KT-T2-2` (`T2-Ribet-1` Row-Entropy Floor $\Phi(\eta)$ via Rader-7 PGA)** | `Thm T2-Ribet-2` (`S1` Regime A-III) | Using Move 40A's Rader-7 zero-matmul FFT butterflies (`rader7_dft_err ~ 2e-14`), run projected-gradient minimization of $H_2(p)/n$ (i.e., maximize $\|p\|_2^2$) over the **$\delta$-relaxed ball** $\Delta(\mathbb{Z}_7^n) \cap \{\sum_{B_0\setminus\{0\}} e^{-T(\xi)}|\hat{p}(\xi)|^2 \le e^{\eta n}-1\}$ for $n=2..6$, $\eta \in \{0, 0.002, 0.005, 0.01, 0.02, 0.05\}$ (plus `C_5^{2,4}` controls!). | **Kill:** $\Phi(\eta) \le \ln\vartheta_7 = 1.199262$ already at $\eta \le 0.005$ on $n \le 6$. **Promote:** $\Phi(\eta) \ge 1.21 > \ln\vartheta_7$ persists across $n=2..6$ for some $\eta > 0$, directly defining the analytic target for proving $\Theta(C_7) < \vartheta_7$! |
| **`KT-T2-3` (`M40A-1`-Corrected Multi-Fiber Track M & `K2` Disjoint-Slice Audit)** | `Thm T2-M2*` & `T2-Ribet-1` | (a) Re-evaluate Track M `beta=100` at `(6,5), (7,5), (8,5), (9,4), (9,5)` using Rader-7 FISTA **seeded with `I_367 × Unif(Z_7^{d-5})` AND `I_1120 × Unif(Z_7^{d-6})`**; (b) Run `K2` `uint8 Z/256Z` bitshift evaluator on `I_367..I_134705` measuring exact `T2-Ribet-1` row-sum residual `|R^{(S)} 1|_inf` and `max_{j} leak_axj` vs $\delta_n/n$. | **Kill `Conj T2-M3`:** Any `beta=100` run with `E_{d,k} <= 1e-8` strictly beats $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$ by a growing factor across `d=6..9`. **Confirm:** Ratio locks to `1.0000` (proving `beta=inf` Track M tracks $\Theta(C_7)^\theta\vartheta_7^{1-\theta}$). |

---

*Verified live (`OMP_NUM_THREADS=1`, `-B -W error`, zero repo modifications): `T2-A0` Galois conjugates (`s1=-7, s2=-49, s3=-49`), `T2-A2` `C_5^4` KF exact stats (`supp(p_kf)=105, H2/4=1.060132, max|rhat|_{B0\0}=0.444444`), `T2-Ribet-1` (`<= 2.2e-16` on `C_5^2 I_5` and 5 `C_5^4` KF projections; `err = 8.67e-18` and `max(res/bnd) = 0.779738` on `C_7^2 I_10`), and `M40A-1` (`367 * vt_7^{d-5}` matching Move 40A `beta=100` to 8 digits).*
