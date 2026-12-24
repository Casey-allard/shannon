# Convocation 6 — Chair T2 Memo (Analytic, Fourier & Entropic Theorist)

- **Date:** 2026-12-24
- **Role:** Chair T2 (Analytic, Fourier & Entropic Theorist)
- **Inputs:** [`00_BLACKBOARD_BRIEF.md`](00_BLACKBOARD_BRIEF.md), [`docs/SYNTHESIS_PLAYBOOK.md`](../../../../docs/SYNTHESIS_PLAYBOOK.md), Move 16/18 READMEs & JSONs (`route_b_sparse_and_analytic_l2_out.json`, `r3_census_out.json`), `PHASE14_SYNTHESIS.md`, `u1-renyi2-stability/README.md`, `c1-sp-stress-test/README.md`.
- **Certified Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] $\le$ `3.2588407547461085` [`C23`, `d=700`] $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.
- **Compute hygiene:** Every verification below ran locally under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1` with `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, zero multiprocessing, `r <= 6` (`N <= 7^6`), `< 80 MB` RAM.

---

## 0. Exact Algebraic Constants (Verified to `1e-15`)

Let $\alpha := 2\cos(\pi/7) = \beta_0^{-1} \approx 1.8019377358$ ($\alpha^3 - \alpha^2 - 2\alpha + 1 = 0$), $\bar\vartheta_7 = 1 + 2\beta_0 \approx 2.1099162642$, $\vartheta_7 = 7/\bar\vartheta_7 \approx 3.3176672074$, $F_0 = \vartheta_7^2/7 = 7/\bar\vartheta_7^2 \approx 1.5724165284$.

To avoid symbol collision between the two matrices named $W$ in the repo:
- **Adjacency kernel (`u_1`-face):** $W_{u_1}^{\mathrm{adj}} = I + \beta_0 A(C_7)$ (`1` at $0$, $\beta_0$ at $\pm 1$, `0` at $\pm 2, \pm 3$). Its normalized Fourier transform is $\tilde W_7 = (1, u_1, u_2, 0, 0, u_2, u_1)$ with exact identities:
  $$u_1 = \alpha - 1 \approx 0.8019377358, \qquad u_2 = \frac{1}{\alpha + 1} = \frac{\beta_0}{1 + \beta_0} = \frac{u_1^2}{\alpha} \approx 0.3568958679, \qquad 1 + 2u_1 + 2u_2 = \vartheta_7.$$
- **Fourier transform of $\tilde W_7$:** $\widehat{\tilde W_7}(x) = \sum_{v \in \mathbb{Z}_7} \tilde W_7(v) e^{2\pi i v x / 7} = \vartheta_7 \beta_0^{|x|}$ for $x \in \{-1, 0, 1\}$, and $0$ for $x \in \{\pm 2, \pm 3\}$.

---

## 1. Resolution of Paradoxes 1 & 2 (Route B `E_+*(S)` Scaling & Non-Monotone `g*(w_1, w_2)`)

### 1.1 Exact Parseval–Kernel Equivalence (Verified `err <= 1e-10` on `r = 2..6`)

For any edge-free $P = [I_r \mid M] \in \mathbb{F}_7^{r \times 2r}$, $f_0^{(S)}(u) = \sum_{Px=u,\, x \in \{-1,0,1\}^{2r}} \beta_0^{\|x\|_0}$ (`Thm 17-1`), $Z = \{u \neq 0 : f_0^{(S)}(u) = 0\}$, and $Y_\mu(\xi) = -(F_0^r - 1)\widehat\mu(\xi)$ ($\mu \in \mathcal{P}_{\mathrm{sym}}(Z)$, $\mathbb{E}_p[Y_\mu] = 1$):

$$\mathbb{E}_p\big[Y_\mu^2\big] = (F_0^r - 1)\!\left(F_0^r\,\mu^\top F_0^{(S)}\mu - 1\right), \qquad \mathrm{Var}_p(Y_\mu) = F_0^r(F_0^r - 1)\!\left(\mu^\top F_0^{(S)}\mu - \frac{1}{F_0^r - 1}\right),$$

where $F_0^{(S)}(z, z') = f_0^{(S)}(z - z') \ge 0$ is symmetric PSD with $f_0^{(S)}(0) = 1$ and $\mathbb{E}_{u \in \mathbb{F}_7^r}[f_0^{(S)}(u)] = \bar\vartheta_7^{2r}/7^r = F_0^{-r}$.

**Three immediate exact consequences:**
1. **Exact collapse criterion for $E_2^*(S)$:**
   $$E_2^*(S) = 1 \iff \exists \mu \in \mathcal{P}_{\mathrm{sym}}(Z) : \widehat\mu(\xi) \equiv -\frac{1}{F_0^r - 1}\;\;\forall \xi \in \mathrm{Core}^* \iff (f_0^{(S)} * \mu)(u) = \frac{1 - f_0^{(S)}(u)}{F_0^r - 1}\;\;\forall u \in \mathbb{F}_7^r.$$
2. **Exact diagonal floor & coset-union cap:** Since $f_0^{(S)} \ge 0$ and $f_0^{(S)}(0) = 1$, $\mu^\top F_0^{(S)}\mu \ge \|\mu\|_2^2 \ge 1/|Z|$, giving $E_2^*(S) \ge (F_0^r - 1)(F_0^r/|Z| - 1)$ whenever $|Z| < F_0^r - 1$. For any independent set $I_0 \subseteq \mathbb{F}_7^r$ of cosets in $G_S$, $\mu = \mathrm{Unif}(I_0)$ has $\mu^\top F_0^{(S)}\mu = 1/|I_0|$, recovering $|I_0| \le F_0^r - 1$ directly from $\mathrm{Var}_p(Y_\mu) \ge 0$.
3. **Exact `r=3` census scaling & two-regime diagnosis (Paradox 1):**
   Across all `603` distinct edge-free `|Z|>0` classes at `r=3` (`sum(count) = 11,193,792`), `E_+*` percentiles `[0, 5, 25, 50, 75, 95, 100]` are `[1.1080, 1.1947, 1.3825, 1.6527, 2.2814, 2.9320, 3.7796]` (count-weighted mean **`1.8255`**), and `E_ct` percentiles are `[1.0357, 1.1108, 1.2458, 1.3767, 1.8071, 2.5245, 3.1533]` (weighted mean **`1.5503`**; median `(E_ct-1)/(E+*-1) = 0.7134`). Correlations:
   - `corr(log(E+*-1), log(n_Z)) = -0.535` (dominant driver!), `corr(E+*, R2) = -0.275`, `corr(E+*, n_core) = +0.018`.
   - `corr(log(E_ct-1), log(n_Z)) = -0.368`, `corr(E_ct, R2) = -0.078`, `corr(E_ct, n_core) = -0.067`.

| Benchmark (`r`) | `n_zp` | `n_cp` | `n_types` | `n_Z/F_0^r` | `E[n_Z]` rand | `E+*` | `log(E+*)/r` | `E_ct` (`core_type`) | `Pr(z-z' in Z)` unif |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M_H5` (`2`) | `4` | `5` | `4` | `3.24` | `9.4` | `1.3011` | `0.1316` | `1.3011` | `0.0000` |
| `r2_min` (`2`) | `11` | `6` | — | `8.90` | `9.4` | `1.1704` | `0.0787` | `1.1704` | `0.0000` |
| `r3_min` (`3`) | `32` | `20` | `12` | `16.46` | `41.0` | `1.1080` | `0.0342` | `1.0702` | `0.0439` |
| `S41-11 ORIG` (`4`) | `130` | `71` | `28` | `42.53` | `156.2` | `1.0605` | `0.0147` | **`1.0052`** | `0.0738` |
| `S41-11 Edm` (`4`) | `54` | `79` | `23` | `17.67` | `156.2` | `1.4429` | `0.0917` | `1.2404` | `0.0293` |
| `Y6_neg` (`6`) | `306` | `1,080` | `42` | `40.49` | `1,284.7` | `1.6642` | `0.0849` | `1.1300` | `0.0083` |
| `th_219 Edm` (`6`) | `1,403` | `1,084` | `57` | `185.64` | `1,284.7` | `1.4963` | `0.0672` | **`1.0014`** | `0.0303` |
| `Y8_neg` (`8`) | `3,256` | `13,640` | `82` | `174.25` | `3,294.9` | `2.2456` | `0.1011` | `1.1106` | — |

*(Note: `E[n_Z] rand := 7^r exp(-(9/7)^r)` is the Poisson heuristic for random syndromes uncovered by `{-1,0,1}^{2r}`.)*

**Paradox 1 Verdict:**
- The apparent decay `1.1704 -> 1.1080 -> 1.0605` is an **underdetermined-primal (`n_zp > n_cp`) effect** driven by large `n_Z` (note `S41-11 ORIG` has `n_zp/n_cp = 1.83`, `r3_min` has `1.60`, `r2_min` has `1.83`).
- Asymptotically, `|Core*|/2 ~ (25/7)^r / 2 = 3.5714^r / 2` **crushes** the random `n_Z ~ 7^r exp(-(9/7)^r)` (which peaks near `r=8..9` and collapses to `< 1` by `r=13`). However, **`th_219 Edm` (`r=6`) has `n_Z = 2,806` (`2.18x` random!) and `n_zp > n_cp` yet still maintains `E+* = 1.4963` (`log(E+*)/r = 0.0672`)**, while **`core_type_L2` collapses to `1.0014`** there because `n_zp / n_types = 24.6`!
- **Crucial caveat (scope):** Even proving `min E_+*(M) >= c^r` on all edge-free `r x r` `M` only bounds the maximum number of cosets of a **rate-`1/2` linear code** (`|I_0| <= F_0^r / sqrt(E_+*)`), i.e., **strictly `Theta_lin(C_7) < vartheta` (or coset-union extensions thereof)**, **NOT** unrestricted `Theta(C_7) < vartheta`, unless generalized to nonlinear sets where no syndrome kernel $P$ exists. Notice also that for a code with coset-union size $k = |I_0| \approx 1.5171^r$, we have $|Z| \ge k$ and $F_0^r / k \approx (1.5724/1.5171)^r = 1.0365^r$; proving $\Theta_{\mathrm{lin}} < \vartheta$ via Thm 16-2 requires $E_+^*(S) \ge c\,e^{4\delta r}$. On `Edm` / `Y_neg` benchmarks, `log(E+*)/r` sits in `[0.067, 0.101]` — **healthy, NOT yet monotone-increasing** (`0.0917 -> 0.0672` on `S41-11 Edm -> th_219 Edm`; `0.0849 -> 0.1011` on `Y6_neg -> Y8_neg`).

### 1.2 Exact Jensen–Farkas Explanation of Non-Monotone `g*(w_1, w_2)` (Paradox 2)

By convexity of $x \mapsto (x)_+^2$, `core_type_L2` is the **exact** dual of projecting $Y_\mu$ onto the $(w_1, w_2)$-type $\sigma$-algebra $\mathcal{T}$:
$$E_+^*(S) \ge E_{\mathrm{ct},+}^*(S) := \min_{\mu \in \mathcal{P}_{\mathrm{sym}}(Z)} \sum_{t \in \mathcal{T}} p_t \Big(\mathbb{E}_{\xi \in t}[Y_\mu(\xi)]\Big)_+^2.$$
Because $g \equiv 1$ satisfies $-\sum_{t} C_t(z) = 1/(F_0^r - 1)$ identically for all $z \in Z$ (where $C_t(z) = \sum_{\xi \in t} p(\xi)\cos(2\pi\langle\xi,z\rangle/7)$), setting $g(t) = 1 + \varepsilon\delta(t)$ with $\mathbb{E}_p[\delta] = 0$ pays $O(\varepsilon^2)$ in $\mathbb{E}_p[g^2]$ while gaining $O(\varepsilon)$ in $-\sum_t \delta(t) C_t(z)$. Hence:
$$E_{\mathrm{ct},+}^*(S) > 1 \iff \exists\,\delta : \mathcal{T} \to \mathbb{R}\text{ with } \mathbb{E}_p[\delta] = 0 \text{ and } -\sum_{t \in \mathcal{T}} \delta(t) C_t(z) > 0\;\;\forall z \in Z.$$
**Why EVERY monotone/exponential 2–3p tilt collapses to `const` for `r >= 4`:**
Restricting $\delta$ to a linear subspace $\mathcal{V}$ of dimension $m$ yields $E_{\mathcal{V},+}^* > 1$ iff $0 \notin \mathrm{conv}\{(\langle \phi_j, \bar C_\cdot(z)\rangle_{p_t})_{j=1}^m : z \in Z\}$. For degree `1` (`w_1, w_2`), $m = 2$; by $r \ge 3$ (`r3_min`, `S41-11 ORIG/Edm`, `Y6_neg`, `th_219 Edm`), $0$ lies strictly inside this 2D convex hull, forcing **all** affine/monotone/product-exponential tilts to collapse to `const` (`E_lb = 1.000000`). **By contrast, degree `2`–`4` non-monotone polynomials already beat `1.0` strictly** (exact `CLARABEL` solves):

| Benchmark (`r`) | `E_ct` (full) | `poly deg=1` (`2f`) | `poly deg=2` (`5f`) | `poly deg=3` (`9f`) | `poly deg=4` (`14f`) |
|---|---:|---:|---:|---:|---:|
| `M_H5` (`2`) | `1.301127` | **`1.299125`** | **`1.301127`** | `1.301127` | `1.301127` |
| `r3_min` (`3`) | `1.070157` | `1.000000` | **`1.009221`** | **`1.058159`** | **`1.070157`** |
| `S41-11 ORIG` (`4`) | `1.005241` | `1.000000` | `1.000000` | `1.000000` | **`1.000798`** |
| `S41-11 Edm` (`4`) | `1.240405` | `1.000000` | **`1.065282`** | **`1.161960`** | **`1.176836`** |
| `Y6_neg` (`6`) | `1.129957` | `1.000000` | **`1.002575`** | **`1.034653`** | **`1.078060`** |
| `th_219 Edm` (`6`) | `1.001381` | `1.000000` | `1.000000` | `1.000000` | `1.000000` |

*Honest note:* On `th_219 Edm` (`n_Z = 2,806`, `n_types = 57`), even `deg = 4` collapses to `1.000000`, so `core_type_L2` (`E_ct = 1.0014`) is asymptotically **much weaker** than full `E_+*` (`1.4963`) whenever $n_Z \gg |\mathcal{T}| \approx O(r^2)$.

*(Note on Paradox 3: `Cbar_7^2` `T_4^tr` is outside T2's primary assignment; from the analytic side, the inertness of `pal4` (`0.01%–0.20%`) and `4IS` (`1.1%–2.1%`) with persistent `delta_comm = 0.0061–0.0079` mirrors a non-commutative commutator obstruction invisible to palindromic/4-IS degree-4 cuts, left to T3/T4.)*

---

## 2. Mechanism `T2-1` — Exact Fiber Circle Invariant & `w_3`-Stratified Binomial-Moment Hierarchy on the Unrestricted `u_1`-Face

- **Scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (Seam `S1` — applies to ALL $p \in \mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$, linear **and** nonlinear).
- **Prior-art query receipts:**
  - `atlas_query.py --search "circle invariant signed drift B_i Lambda_i w_3 binomial moment"` → **`0 bucket(s), 0 open seam(s)`**.
  - `archive_search.py "signed drift B_i Lambda_i u1-face"` → `8` diagnostic hits (none involve the $u_1$-face quadrature circle invariant or `w_3`-stratified $\mathcal{L}_k(p)$ binomial moments).
- **Broken Bucket(s) & assumption(s):** *This escapes Bucket 45 (`R_full`, `R_J`, `R_2`, Gibbs-CE, SDPI) because it drops 2-replica collision bounds and 1D SDPI completely, exploiting instead the exact phase-quadrature linear relation between signed drift $B_i(x)$ and local jump rate $\Lambda_i(x)$ on every 1D fiber $x_{-i}$ plus the exact all-$k$ `w_3`-filtered binomial moments $\mathcal{L}_k(p)$ forced by $\mathrm{supp}(\hat p) \subseteq \{0\} \cup \{w_3(\xi) \ge 1\}$.*

### Exact Equations (Proved & Verified to `1e-15`–`1e-17` on `C_7` and `C_5`)

For any $p \in \mathcal{P}_n$ (`(W_{u_1}^{\mathrm{adj}})^{\otimes n} p = \vartheta_7^{-n} \mathbf{1}$), let $q(x, y) = \vartheta_7^n p(x) p(y) (W_{u_1}^{\mathrm{adj}})^{\otimes n}(y - x)$ be the exact symmetric coupling with marginals $p$, and $D := Y - X \in \{-1, 0, +1\}^n$. Define for each $i \in [n]$:
$$\Lambda_i(x) := \mathbb{E}_q[|D_i| \mid X = x] = a_+^{(i)}(x) + a_-^{(i)}(x), \qquad B_i(x) := \mathbb{E}_q[D_i \mid X = x] = a_+^{(i)}(x) - a_-^{(i)}(x),$$
where $a_0^{(i)}(x) = 1 - \Lambda_i(x) = \vartheta_7^n \big((W_{u_1}^{\mathrm{adj}})^{\otimes(n-1)} p\big)(x) \ge 0$, and $t_* := 2\beta_0/\bar\vartheta_7 = 0.52604754\dots$.

1. **Theorem `T2-1a` (Exact Fiber Circle Invariant):**
   Taking the $\mathbb{Z}_7^n$ Fourier transform of $\Lambda_i - t_*$ and $B_i$:
   $$\widehat{\Lambda_i - t_*}(\xi) = \big(2\beta_0 \cos(2\pi\xi_i/7)\big)\,\vartheta_7^n \widehat p(\xi)\prod_{j\neq i} \bar\vartheta_7 \tilde W_7(\xi_j), \qquad \widehat{B_i}(\xi) = \big(2i\beta_0 \sin(2\pi\xi_i/7)\big)\,\vartheta_7^n \widehat p(\xi)\prod_{j\neq i} \bar\vartheta_7 \tilde W_7(\xi_j).$$
   Since $\tilde W_7(\pm 3) = 0$ and $\widehat p(\xi) = 0$ on $\{0, \pm 1, \pm 2\}^n \setminus \{0\}$, **both** are supported identically on the single-coordinate slice $\Omega_i := \{\xi : \xi_i = \pm 3,\; \xi_j \in \{0, \pm 1, \pm 2\}\;\forall j \neq i\}$, where $\widehat B_i(\xi) = i\tan(2\pi\xi_i/7)\,\widehat{\Lambda_i - t_*}(\xi) = \mp i\tan(\pi/7)\,\widehat{\Lambda_i - t_*}(\xi)$. Inverse-transforming coordinate $i$ yields the **exact pointwise circle invariant on every 1D fiber $x_{-i} \in \mathbb{Z}_7^{n-1}$**:
   $$\big(\Lambda_i(x) - t_*\big)^2 + \cot^2\!\left(\frac{\pi}{7}\right) B_i(x)^2 = R_i(x_{-i})^2 \le t_*^2, \qquad \cot\!\left(\frac{\pi}{7}\right) = 2.0765213966.$$
   *(Verified `R2_x0_spread = 1.7e-17..1.3e-15` on `C_7` `p_1`, `p_1_asym`, `p_1^{\otimes 2}`, `H_3`, and `C_5` `5`-code!)*

2. **Theorem `T2-1b` (Exact `w_3`-Stratified Binomial-Moment Hierarchy):**
   With $\widehat p(\xi) = \sum_x p(x) e^{-2\pi i \langle \xi, x\rangle / 7}$ ($\widehat p(0) = 1$) and $w_3(\xi) := \#\{j : \xi_j = \pm 3\}$:
   $$\mathcal{L}_k(p) := \mathbb{E}_q\!\left[\binom{\|D\|_0}{k}\right] = \frac{7^n}{\bar\vartheta_7^k} \sum_{\xi \in \mathbb{Z}_7^n} |\widehat p(\xi)|^2 \,[z^k]\!\prod_{j=1}^n \big(\tilde W_7(\xi_j) + z \cdot 2\beta_0 \cos(2\pi\xi_j/7)\big) \ge 0 \qquad (0 \le k \le n).$$
   In particular, because $\Omega_1, \dots, \Omega_n$ are **pairwise disjoint** with union $\{w_3(\xi) = 1\}$, setting $\mathcal{E}_1(p) := 7^n \sum_{w_3(\xi)=1} |\widehat p(\xi)|^2 \prod_{\xi_j \neq \pm 3} \tilde W_7(\xi_j)$ gives the **exact level-1 identity**:
   $$n\Lambda_n(p) = \mathcal{L}_1(p) = \frac{1}{\bar\vartheta_7}\big(2\beta_0 n - \mathcal{E}_1(p)\big) \ge 0 \implies \mathcal{E}_1(p) \le 2\beta_0 n,$$
   *(Verified `err_Lk = 6.7e-16..5.7e-14` across `C_7` `n=1..3` and `C_5` `n=2`; note on `C_5` `n=2` `5`-code, $\mathcal{E}_1 = 2n\beta_5 = 2.472136$ and $\mathcal{L}_1 = \mathcal{L}_2 = 0$ identically! On `C_7` `n=3` `H_3`, $\mathcal{L}_k = [1, 0.764248, 0.764248, 0.254749]$, `L_1/3 = 0.254749`, `E_1/(2\beta_0 n) = 0.515730`.)*

3. **Exact Chain-Rule Drift Coupling to $H(p) - n\ln\vartheta_7$:**
   For the sequential conditional rows $q_i(d_i) = \Pr_q(D_i = d_i \mid X, Y_{<i})$ with $\lambda_i = a_+ + a_-$ and $b_i = a_+ - a_-$,
   $$H(p) - n\ln\vartheta_7 = \sum_{i=1}^n \mathbb{E}_q\big[\psi(\lambda_i)\big] - \sum_{i=1}^n \mathbb{E}_q\!\left[\lambda_i\,D_{\mathrm{KL}}\!\left(\mathrm{Ber}\!\Big(\frac{1 + b_i/\lambda_i}{2}\Big)\,\Big\|\,\mathrm{Ber}\!\Big(\frac12\Big)\right)\right],$$
   where $\psi(t) := h_2(t) + t\ln(2\beta_0) \ge t\ln(2\beta_0) = 0.1042845\,t$ strictly on $(0, 1)$. Thus **$\Theta(C_7) < \vartheta(C_7)$** follows if either:
   - **(Route `T2-1i`):** $\sup_{p \in \mathcal{P}_n} \mathcal{E}_1(p)/(2\beta_0 n) \le 1 - \delta$ uniformly ($\iff \inf_{p \in \mathcal{P}_n} \Lambda_n(p) \ge c_0 > 0$, directly ruling out independent sets of size $\ge \vartheta_7^n$ and via lower semicontinuity/slope forcing $\Theta < \vartheta$); **or**
   - **(Route `T2-1ii`):** The circle invariant + $\mathcal{L}_k \ge 0$ prevents $|b_i|/\lambda_i \to 1$ whenever $\lambda_i \in (0, 1)$, yielding $\sum_i \mathbb{E}_q[\psi(\lambda_i) - \lambda_i D_{\mathrm{KL}}(\cdot)] \ge c n$.

- **`C_5` calibration:** Exact $n=2$ $5$-code achieves $R_i \equiv t_*$, $\Lambda_2 = 0$, $B_i = 0$, $\mathcal{E}_1 = 2n\beta_5$, $\mathcal{L}_1 = \mathcal{L}_2 = 0$, and $H - n\ln\sqrt{5} = 0$ — **zero overkill**.
- **Sharpest weakest-lemma falsifier (`< 10 s` locally):**
  **Lemma `L2-1`:** Maximize $\mathcal{E}_1(p)/(2\beta_0 n)$ over $\mathcal{P}_n$ for $n = 1, 2, 3$ (and evaluate the exact `n=2, 3` linear/SDP relaxation imposing $p \ge 0, \sum p = 1, \hat p|_{B_0\setminus\{0\}} = 0, \mathcal{L}_k(p) \ge 0, \mathcal{L}_2 \ge \frac12(\mathcal{L}_1^2 - \mathcal{L}_1)$, and $(\Lambda_i - t_*)^2 + \cot^2(\pi/7) B_i^2 \le t_*^2$).
  - On `C_7` `n=1`: `min Lambda_1 = 0.234113` (`E_1/(2\beta_0) = 0.554958`).
  - **Refutes `T2-1i`'s convex relaxation immediately** if the `n=2` SDP relaxation allows $\mathcal{E}_1/(4\beta_0) = 1.0$, OR refutes the entropy lever if any sampled $p \in \mathcal{P}_3$ (`7^3 = 343` vertices!) satisfies $\Lambda_3(p) < 0.05$ with $\mathbb{E}_q[|b_i|/\lambda_i] > 0.95$.

---

## 3. Mechanism `T2-2` — Exact Differential Lee-Defect Syndrome Dual for `core_type_L2` & Positive-$L^2$

- **Scope tag:** **`Theta_lin(C_7) < vartheta`** (Route B linear-code coset-union exclusion; does **not** directly cover unrestricted nonlinear codes).
- **Prior-art query receipts:**
  - `atlas_query.py --search "Lee defect derivative falling factorial syndrome collision lambda_1 lambda_2"` → **`0 bucket(s), 0 open seam(s)`**.
  - `archive_search.py "falling factorial derivative W_lambda syndrome collision"` → `8` diagnostic hits (`Thm 17-1` cube-syndrome formula, `Gen 21 Thm W29.2` falling-factorial integer-multiplicity cuts on $N_I^{(K)}$; **none** differentiate the 2-parameter kernel $W_{\lambda_1, \lambda_2}$ around $(u_1, u_2)$ to identify `poly deg=d` `core_type_L2` duals with signed $\{2,3\}$-Lee-defect syndrome sums).
- **Broken Bucket(s) & assumption(s):** *This escapes Move 15's failed 1-shot `s`-tilts and Move 18's collapsed monotone/exponential 2–3p tilts by replacing globally convex product weights $e^{aw_1+bw_2}$ with signed differential moments $\partial_{\lambda_1}^a \partial_{\lambda_2}^b f_{\lambda_1, \lambda_2}^{(S)}(z)$ whose alternating $\cos(2\pi m b / 7)$ signs on $\{2,3\}$-defect coordinates reproduce the exact non-monotone structure of $g^*(w_1, w_2)$.*

### Exact Equations (Proved & Verified to `2.22e-15` on `M_H5` and `r = 2..6`)

Introduce the 2-parameter kernel $W_{\lambda_1, \lambda_2}$ on $\mathbb{Z}_7$ with $W(0) = 1$, $W(\pm 1) = \lambda_1$, $W(\pm 2) = \lambda_2$, $W(\pm 3) = 0$, and define:
$$f_{\lambda_1, \lambda_2}^{(S)}(z) := \sum_{\xi \in \mathbb{F}_7^r} \prod_{j=1}^{2r} W_{\lambda_1, \lambda_2}\big((\xi P)_j\big)\,\cos\!\left(\frac{2\pi \langle \xi, z\rangle}{7}\right) = \frac{1}{7^r} \sum_{\substack{x \in \mathbb{F}_7^{2r} \\ Px = z}} \prod_{j=1}^{2r} \widehat{W_{\lambda_1, \lambda_2}}(x_j),$$
where $\widehat{W_{\lambda_1, \lambda_2}}(b) = 1 + 2\lambda_1\cos(2\pi b/7) + 2\lambda_2\cos(4\pi b/7)$. At $(\lambda_1, \lambda_2) = (u_1, u_2)$:
- $\widehat{W_{u_1, u_2}}(0) = \vartheta_7$, $\widehat{W_{u_1, u_2}}(\pm 1) = \vartheta_7 \beta_0$, and **$\widehat{W_{u_1, u_2}}(\pm 2) = \widehat{W_{u_1, u_2}}(\pm 3) = 0$** (giving $f_{u_1, u_2}^{(S)}(z) = F_0^r f_0^{(S)}(z) = 0$ on $Z$).
- The partial derivatives are **exact alternating characters**:
  $$\partial_{\lambda_1}\widehat W(b) = 2\cos(2\pi b/7) \in \{+2, +1.247, -0.445, -1.802\}, \qquad \partial_{\lambda_2}\widehat W(b) = 2\cos(4\pi b/7) \in \{+2, -0.445, -1.802, +1.247\}.$$

**Theorem `T2-2` (Exact Falling-Factorial / Lee-Defect Syndrome Identity):**
For every $a, b \ge 0$ with $d = a + b \ge 1$ and every $z \in Z$, applying $\partial_{\lambda_1}^a \partial_{\lambda_2}^b\big|_{(u_1, u_2)}$ gives:
$$\sum_{\xi \in \mathrm{Core}^*} \frac{(w_1(\xi))_a\,(w_2(\xi))_b}{u_1^a u_2^b}\,W(\xi)\,\cos\!\left(\frac{2\pi\langle \xi, z\rangle}{7}\right) = \frac{1}{7^r} \sum_{\substack{x \in \mathbb{F}_7^{2r},\, Px = z \\ w_2(x) + w_3(x) \le d}} \sum_{\substack{(I_1, I_2) \text{ disj.} \\ |I_1|=a,\, |I_2|=b}} \prod_{k \in I_1} \partial_{\lambda_1}\widehat W(x_k) \prod_{\ell \in I_2} \partial_{\lambda_2}\widehat W(x_\ell) \prod_{j \notin I_1 \cup I_2} \widehat{W_{u_1, u_2}}(x_j),$$
where $(w)_a = w(w-1)\cdots(w-a+1)$ is the falling factorial. **Every term with $w_2(x) + w_3(x) > d$ vanishes identically!**

**Why this explains the non-monotone spikes & zeroes of $g^*(w_1, w_2)$:**
1. On `M_H5` (`r=2`), exact enumeration of all $7^4 = 2,401$ vectors confirms the identity to `err = 2.22e-15` ($\partial_{\lambda_1}$) and `7.77e-16` ($\partial_{\lambda_2}$): $\partial_{\lambda_1} f^{(S)}(z) = -3.635334$ on all `8/8` elements of $Z$, and $\partial_{\lambda_2} f^{(S)}(z) \in \{-0.466812, -0.078457\}$ on all `8/8`.
2. On `r3_min` (`64/64`), `S41-11 ORIG` (`260/260`), `S41-11 Edm` (`108/108`), `Y6_neg` (`612/612`), and `th_219 Edm` (`2,806/2,806`), **100%** of $Z$ has nonzero $\partial_{\lambda_1}$ and $\partial_{\lambda_2}$, proving every $z \in Z$ already admits a defect-$1$ representation $Px = z$ (`w_2(x) + w_3(x) = 1`).
3. **Analytic mechanism:** Because $\partial_{\lambda_1}\widehat W(\pm 3) = -1.802 < 0$ whereas $\partial_{\lambda_2}\widehat W(\pm 3) = +1.247 > 0$ (and flipped at $\pm 2$: $-0.445$ vs $-1.802$), linear combinations of falling factorials $(w_1)_a(w_2)_b$ **selectively isolate the exact $(b=\pm 2)$ vs $(b=\pm 3)$ defect counts** of $z \in Z$ and cancel their opposing signs — which **no** monotone/exponential tilt can do. In particular, an explicit non-monotone closed-form family:
   $$g(w_1, w_2) = \max\!\left(0,\; c_0 + \sum_{1 \le a + b \le d} c_{a,b}\,\frac{(w_1)_a (w_2)_b}{u_1^a u_2^b}\right)$$
   already certifies `E_lb > 1` at `d = 2` (5 params) on `M_H5` (`1.3011`), `r3_min` (`1.0092`), `S41-11 Edm` (`1.0653`), and `Y6_neg` (`1.0026`), and at `d = 4` (14 params) on `S41-11 ORIG` (`1.0008`).
4. **All-$r$ proof strategy (beyond `core_type_L2`):** Notice that `T2-2` explains the exact boundary of `core_type_L2` — to survive when $n_Z \gg |\mathcal{T}|$ (like `th_219 Edm`), an all-$r$ dual should pair the low-degree falling-factorial polynomial $g_d(w_1, w_2)$ with **syndrome-adapted nonnegative multipliers** (or test whether a fixed degree $d(r) = O(1)$ suffices on **Edmonds-repaired** cuts with bounded $n_Z / F_0^r$, where `n_Z` does not explode).

- **`C_5` calibration:** $Z(C_5) = \emptyset$, so $V_{L^2}^+ = 0$ — **zero overkill**.
- **Sharpest weakest-lemma falsifier (`< 10 s` locally):**
  1. Compute `poly deg=5, 6, 7` on `th_219 Edm` (`r=6`, `n_Z = 2,806`, `n_types = 57`) and on the `r=3` worst `core_type` class `[[0,2,5],[1,0,3],[3,2,2]]` (`E_ct = 1.0357`). **If `deg = 6` still fails to capture `> 20%` of `E_ct - 1 = 0.001381` on `th_219 Edm`**, then low-degree falling-factorial polynomials alone cannot scale asymptotically on high-`|Z|` Edmonds cuts.
  2. Test `poly deg=2, 3, 4` on **all `603` `r=3` census classes** (`< 2 s` total locally!): record what fraction of `603/603` classes beat `1.0` at `deg = 2` vs `deg = 3` vs `deg = 4`, and check the exact defect-`1` representation signs (`w_2(x)=1` vs `w_3(x)=1`) of the failing classes.

---

## 4. Recommended Next Experimental Queue (Priority Order)

1. **`T2-1` `< 10 s` Local Probe (`S1`, Unrestricted):** Exact `n = 2` SDP/SLSQP maximizing $\mathcal{E}_1(p)/(2\beta_0 n)$ over $\mathcal{P}_2$ with $\mathcal{L}_2 \ge \frac12(\mathcal{L}_1^2 - \mathcal{L}_1)$ and the fiber circle invariant, plus `n = 3` `renyi_floor`/hitting-plane $\Lambda_3(p)$ and $|b_i|/\lambda_i$ audit.
2. **`T2-2` `< 10 s` Local Probe (`Theta_lin`):** Sweep `poly deg = 2, 3, 4` across all `603` `r=3` classes and `deg = 5, 6, 7` on `th_219 Edm` (`r=6`), plus extract the `d = 2` vs `d = 3` defect-count sign table on `S41-11 Edm` (`r=4`) and `Y6_neg` (`r=6`).
3. **Route B `wick` Probe (`r = 8..10` Edmonds cuts):** Test whether `E_+*` (`not` `E_ct`!) keeps growing exponentially on Edmonds-repaired cuts beyond `Y8_neg` (`2.2456`) and check `n_Z / F_0^r` scaling directly.
