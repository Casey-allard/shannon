# Chair T4 Memo — Cross-Domain Blackboard Provocateur (`T4-1`, `T4-2`, & Proved Hyperplane/Fourier Lemmas)

**Convocation:** `Convocation 8` (`2026-12-24_convocation8-post-move33-review-board-and-blackboard`)  
**Role:** Chair T4 (*Cross-Domain Blackboard Provocateur*)  
**Certified Corridor (unchanged):** `3.258840066218353` (`proved (Lean)`) $\le$ `3.2588407547461085` (`C23`, `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) =$ `3.3176672073940954` ($\overline\vartheta_7 = 2.109916264437976\dots$; log-gap `0.0178903522`; **both branches open**).  
**Hygiene:** Local macOS single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), zero multiprocessing, dense `float64` `N <= 500`, zero `sympy`/`ortools` imports. **ONLY this memo written.**  
**Hard bans respected:** Zero use of `E_add`, Gowers `U^3` (`R_{U^3}`), Conv 7's killed `Y_k^{odd}` (`T4-2`), `vt'_sand`, `V_d(C_7)`, `core_NPA2`, fixed-degree `RLT-3`, `PZ`, `DNN-2`, `IDel_k^joint`, or Bucket `16/38/39` cones.

---

## Executive Summary

Attacking **Paradox 1** and **Paradox 4** from first principles yields **two genuinely novel mechanisms** plus **four proved exact lemmas/theorems** verified live on local Mac (`CLARABEL`, exact FFT, Lean `SmallPowers.lean` read-only witnesses):

1. **`T4-1` — Rebuilt Keying-Invariant FLT Contradiction Architecture (Zero `E_add`, Zero `R_{U^3}`, Zero `RLT-3`):**
   - Replaces the killed `E_add`/`R_{U^3}` split with **strictly keying-invariant** quantities: $\rho_{\max}(I_n) := \max_{\xi \ne 0} |\widehat{p_n}(\xi)|^2$, max `1D` affine coset density $\ell_1(I_n)$, `(vt_q/q)^n`-corrected Step 3, exact `edge_zero` infeasibility, and `T2-2a` Markov self-coupling $S$.
   - Introduces **three proved exact lemmas**:
     - **`Lemma T4-1a` (`proved`):** Exact `(vt_q/q)^n`-corrected Step 3 + pointwise `B_0`-exclusion forcing high-$|\hat{p}|^2$ characters into $B_0(n)^c$.
     - **`Lemma T4-1b` (`proved`, exact 4-line proof, sharp):** For every $\pi \in \Delta(\mathbb{Z}_q)$ ($q \ge 3$) with $|\hat{\pi}(1)| = r > \cos(\pi/q)$, $\max_t \pi(t) \ge \frac{1 + \sqrt{1 - (1 - r^2)/\sin^2(\pi/q)}}{2}$ (plus universal Parseval floor $(1 + 2r^2)/q$).
     - **`Thm T4-1d` (`proved` — New Hyperplane Quotient Bound):** For every nonzero $\xi \in \mathbb{Z}_q^n$, restricting $L_{u_1}^{\otimes n}$ to the affine hyperplane $H_{\xi, 0} = \{x : \xi \cdot x = 0\}$ gives $\vartheta(C_q^{\boxtimes n}[H_{\xi, 0}]) \le \vartheta_q^n / S_q(\xi)$ where $S_q(\xi) := 1 + \sum_{k=1}^{q-1} \tilde\lambda^{\otimes n}(k\xi)$, AND the exact Cayley quotient LP beats even $S_q(\xi) = 1$: **on `C_7^4`, ALL 5 weight-4 orbits satisfy $\vartheta(C_7^{\boxtimes 4}[H_{\xi, 0}]) \le 106.231142 < 108 \le \alpha(C_7^4)$** (including `(1,1,2,3)` where $k\xi \notin B_0(4)$ for all $k=1..6$!).
   - **Passes `C_5^4` nonlinear keyed-flat cleanly** (and we verified **double-keying** `(a, 2a + g(b), b, 2b + f(a))` fails: `0` valid `C_5^4` independent sets!).
2. **`T4-2` — Infinite-Dimensional Ergodic Shift-Invariant $u_1$-Face Measure Rigidity ($\mathcal{P}_\infty^{\mathrm{stat}}(C_q)$) & Track W Marton Type Bridge (`Paradox 1` + `Paradox 4`):**
   - Outside Buckets `1–51`: studies the compact convex polytope $\mathcal{P}_\infty^{\mathrm{stat}}(C_q) := \{\mu \in \mathcal{M}_{\mathrm{stat}}(\mathbb{Z}_q^{\mathbb{Z}}) : \forall k \ge 1,\; \widehat{\mu_k}|_{B_0(k)\setminus\{0\}} = 0\}$ of **two-sided shift-invariant processes** on $\mathbb{Z}_q^{\mathbb{Z}}$ obeying **all-$k$** $u_1$-face orthogonality simultaneously (not fixed-degree `RLT-3`!).
   - **`Prop T4-2a` (`proved`, verified live to `4.34e-17`):** `T2-2a` lifts unconditionally to Kolmogorov–Sinai entropy rate $h_{\mathrm{KS}}(\mu) - \ln\vartheta(C_q) \le \inf_{k\ge 1}\bigl(h_2(\varepsilon_k) + \varepsilon_k\ln(2u_1)\bigr)$. Exact shift-averaged generators verify:
     - `C_5^2 I_5` (`P=2`): `max|muhat_B0| = 0.000e+00`, $h_{\mathrm{KS}} = \ln\sqrt{5} = 0.804719$ (`gap = 0.000000`);
     - `C_5^4` nonlinear keyed-flat (`P=4`): **`max|muhat_B0| = 0.000e+00`**, $h_{\mathrm{KS}} = \ln\sqrt{5} = 0.804719$ (`gap = 0.000000`);
     - `C_7^3 H_3` (`x_1 + 2x_2 + 3x_3 = 0`, `P=3`): **`max|muhat_B0| = 0.000e+00`**, $h_{\mathrm{KS}} = \frac{1}{3}\ln 49 = 1.297273$ (`gap = +0.098012`);
     - `C_7` 1-step Markov random walk `RW(p_1)` (`X_{t+1} = X_t + \varepsilon_t`, $\varepsilon_t \stackrel{\mathrm{iid}}{\sim} p_1$): **`max|muhat_B0| = 4.337e-17`** (proved for ALL $k \ge 1$!), $h_{\mathrm{KS}} = 1.527638$ (`gap = +0.328376`).
   - Also pairs $\mathcal{P}_\infty^{\mathrm{stat}}(C_5, P^*)$ with the exact rank-3 Marton Gram matrix of `Track W` $P^* = [359, 19, 8, 8, 348]/742$ ($\lambda(C_5, P^*) = 1.2135175165$).

---

## Prior-Art Query Receipts (Mandatory)

- `atlas_query.py --search "hyperplane fiber entropy conditional keying skew automorphism"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "optimal transport Marton blowing up cube packing torus Keller Fuglede"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "weak tiling entropy power Dobrushin Ruelle transfer operator"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "PFR Gowers additive energy"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py` diagnostic hits (honestly cited, **not** claimed as new):
  - `T4-1 FLT keying-invariant C_5^4 keyed-flat`: Conv 7 `04_T4`/`05_A1` and Move 31B (`R_{U^3} = 0.104` killed by `C_5^4` KF; survivors `max|phat|^2` and `1D` coset density). **Novel here:** exact Fourier-to-mass sharp lemma `T4-1b`, exact hyperplane quotient bound `Thm T4-1d`, all-5-orbit `C_7^4` proof `<= 106.2311 < 108`, double-keying impossibility check, and keying-stripping Case A recursion.
  - `hyperplane character projection conditional entropy fiber keying`: `R5` (`socratic_step23_convocation`) proposed a *type-LP* on 7 slice pair-type distributions; `operation_c7_crash` noted `C_7^2` top hyperplane slice `7*7=49` refuted naive slicing. **Novel here:** we do NOT use naive slice-sum `sum_t alpha` or type-LP — we use the **exact Cayley hyperplane Lovász quotient $\vartheta(C_q^{\boxtimes n}[H_{\xi, 0}]) \le \vartheta_q^n / S_q(\xi)$** with coset-sum eigenvalue cancellation, combined with exact `Lemma T4-1b` (`r > cos(pi/q)`).
  - `shift-invariant ergodic measure P_inf stat Track W blowup`: Move 25 §1.2 numerically checked $\mathcal{P}_k^{\mathrm{stat}}$ (`k=2,3,4`) and found `p_2*, H_3` are shift-stationary; `operation_c7_crash` `FE-10` sketched Körner/Markov variational ideas; `X04` noted shift-invariant uniform-support processes. **Novel here:** exact membership proofs for `C_5^2 I_5`, `C_5^4` KF, `C_7^3 H_3`, and 1-step `RW(p_1)` inside all-$k$ $\mathcal{P}_\infty^{\mathrm{stat}}(C_q)$, exact `T2-2a` entropy-rate lifting, explicit `n*delta_n` weak-* pitfall catch, and `Track W` `P*` Marton coupling.

---

## Proposal `T4-1` — Rebuilt Keying-Invariant FLT Contradiction Architecture

- **Exact scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (FLT proof by contradiction assuming **`Unrestricted Theta(C_7) = vartheta`**, attacking **Paradox 1**).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This breaks the hidden **additive-subgroup / Gowers-$U^3$ assumption** of Conv 7's `T4-1` (killed by `C_5^4` nonlinear keying), the **fixed-degree truncation** of `RLT-3` (`0.824 -> 0.889 -> 0.987`, Move 31A), and **Bucket 51 (`IDel_k^joint`) / `DNN-2` / `PZ`**, because it uses ONLY keying-invariant character concentration $\rho_{\max}(I_n)$, `1D` coset density $\ell_1(I_n)$, exact Boolean flatness, exact `(vt_q/q)^n`-corrected Step 3, and the Cayley hyperplane quotient SDP.*

### Exact Equations & Three Proved Lemmas

For any odd cycle $C_q$ ($q = 2m + 1$), let $u_1 = \frac{1}{2\cos(\pi/q)}$, $\vartheta_q = \frac{q}{1+2u_1}$, $L_{u_1} = I + u_1 A_{C_q}$, $\tilde\lambda(\xi) = \frac{\vartheta_q}{q}\widehat{L_{u_1}}(\xi)$ ($\tilde\lambda(0)=1$, $\tilde\lambda(\pm m)=0$, $\tilde\lambda>0$ on $B_0 = \{0,\pm 1,\dots,\pm(m-1)\}$). For any independent set $I_n \subseteq C_q^{\boxtimes n}$ of size $M_n = \vartheta_q^{n(1-\delta_n)}$ ($\delta_n \ge 0$), let $p_n = \frac{1}{M_n}\mathbf{1}_{I_n}$ and $\mu_n(\xi) := \frac{M_n}{q^n}|\widehat{p_n}(\xi)|^2 \in \Delta(\mathbb{Z}_q^n)$.

#### `Lemma T4-1a` (Exact `(vt_q/q)^n`-Corrected Step 3 & `B_0`-Exclusion — `proved`)
Since $\sum_{\xi} \tilde\lambda^{\otimes n}(\xi)|\widehat{p_n}(\xi)|^2 = \vartheta_q^n \langle p_n, L_{u_1}^{\otimes n} p_n \rangle = \vartheta_q^n / M_n$ and $\tilde\lambda^{\otimes n}(0)|\widehat{p_n}(0)|^2 = 1$, multiplying by $M_n / q^n$ gives:
$$\boxed{\sum_{\xi \in B_0(n)\setminus\{0\}} \tilde\lambda^{\otimes n}(\xi)\,\mu_n(\xi) = \frac{\vartheta_q^n - M_n}{q^n} = \left(\frac{\vartheta_q}{q}\right)^n\!\bigl(1 - e^{-n\delta_n \ln\vartheta_q}\bigr).}$$
**Pointwise `B_0`-Exclusion Corollary:** For every $\xi \in B_0(n)\setminus\{0\}$,
$$\bigl|\widehat{p_n}(\xi)\bigr|^2 \le \frac{e^{n\delta_n\ln\vartheta_q} - 1}{\tilde\lambda^{\otimes n}(\xi)}.$$
Hence any character $\xi$ with $|\widehat{p_n}(\xi)|^2$ bounded away from $0$ when $n\delta_n$ is small MUST lie in the boundary shell $B_0(n)^c := \{\xi : \|\xi\|_\infty = m\}$ (or carry tiny $\tilde\lambda^{\otimes n}(\xi)$).

#### `Lemma T4-1b` (Sharp Universal Fourier-to-Hyperplane Concentration — `proved`, 4 lines)
Let $\pi \in \Delta(\mathbb{Z}_q)$ ($q \ge 3$) with $r := |\hat{\pi}(1)|$ and $M := \max_{t \in \mathbb{Z}_q} \pi(t)$. Then:
$$1 - r^2 = 2\sum_{s \ne t} \pi_s \pi_t \sin^2\!\left(\frac{\pi(s-t)}{q}\right) \ge 2\sin^2\!\left(\frac{\pi}{q}\right)\bigl(1 - \|\pi\|_2^2\bigr).$$
- **If $M \le 1/2$**, then $\|\pi\|_2^2 \le M \le 1/2$, forcing $1 - r^2 \ge \sin^2(\pi/q)$, i.e., $r \le \cos(\pi/q)$.
- **Contrapositive:** Whenever $r > \cos(\pi/q)$ (`0.809017` on $C_5$, `0.900969` on $C_7$), we MUST have $M > 1/2$, so $\|\pi\|_2^2 \le M^2 + (1-M)^2 = 1 - 2M(1-M)$, yielding:
$$\boxed{\max_{t \in \mathbb{Z}_q} \pi(t) \ge \Phi_q(r) := \frac{1 + \sqrt{1 - \dfrac{1 - r^2}{\sin^2(\pi/q)}}}{2} \qquad \bigl(\text{EXACTLY tight at } \pi = (M, 1-M, 0,\dots,0)!\bigr)}$$
For all $r \in [0, 1]$, Parseval gives the complementary floor $\max_t \pi(t) \ge \|\pi\|_2^2 \ge \frac{1 + 2r^2}{q}$ (and $H(\pi) \le H_2(\pi) \le \ln q - \ln(1 + 2r^2)$).

*Live `CLARABEL` verification of $\Phi_q(r)$ (global min over $\theta \in [0, \pi/q]$):*
- **`Z_5`:** `r=0.91 -> 0.8544 (exact 0.8544)`, `r=0.93 -> 0.8902 (0.8902)`, `r=0.95 -> 0.9236 (0.9236)`, `r=0.98 -> 0.9705 (0.9705)`.
- **`Z_7`:** `r=0.91 -> 0.6476 (exact 0.6474)`, `r=0.93 -> 0.7658 (0.7657)`, `r=0.95 -> 0.8472 (0.8472)`, `r=0.98 -> 0.9444 (0.9443)` *(0.0002 delta from 25-point $\theta$ grid)*.

#### `Thm T4-1d` (Exact Cayley Hyperplane Quotient Bound & `C_7^4` All-Orbit Proof — `proved`)
For any nonzero $\xi \in \mathbb{Z}_q^n$ and any shift $t \in \mathbb{Z}_q$, the affine hyperplane $H_{\xi, t} := \{x \in \mathbb{Z}_q^n : \xi \cdot x = t\}$ induces a Cayley graph isomorphic to $G_\xi := C_q^{\boxtimes n}[H_{\xi, 0}]$ on $\mathbb{Z}_q^{n-1}$. Restricting the Lovász matrix $L_{u_1}^{\otimes n}$ (where $\widehat{L_{u_1}^{\otimes n}}(\zeta) = (q/\vartheta_q)^n \tilde\lambda^{\otimes n}(\zeta)$) to $H_{\xi, 0}$ gives a valid dual matrix with eigenvalues $\frac{q^{n-1}}{\vartheta_q^n}\sum_{k=0}^{q-1}\tilde\lambda^{\otimes n}(\zeta + k\xi)$, proving unconditionally:
$$\boxed{\alpha\bigl(C_q^{\boxtimes n}[H_{\xi, t}]\bigr) \le \vartheta\bigl(C_q^{\boxtimes n}[H_{\xi, 0}]\bigr) \le \frac{\vartheta_q^n}{S_q(\xi)}, \qquad S_q(\xi) := 1 + \sum_{k=1}^{q-1}\tilde\lambda^{\otimes n}(k\xi).}$$
Moreover, the **exact** Cayley LP for $\vartheta(G_\xi)$ optimizes over *all* coset-sum-PSD duals $\sum_{k=0}^{q-1} \widehat{g}(\zeta + k\xi) \ge 0$ (allowing $\widehat{g}$ to go negative on $B_0(n)^c$!), strictly beating $\vartheta_q^n / S_q(\xi)$ even when $S_q(\xi) = 1$!

*Live `CLARABEL` verification of ALL hyperplane orbits on `C_5^2`, `C_7^2`, `C_7^3`, `C_7^4`:*

| Graph | Hyperplane $\xi$ | $|H|$ | $\deg$ | $\vartheta(G_\xi)$ | Ratio $\vartheta(G_\xi)/\vartheta_q^s$ | Any $k\xi \in B_0$? |
|---|---|---:|---:|---:|---:|:---:|
| **`C_5^2`** | `(1, 2)` | `5` | `0` | **`5.000000`** | **`1.000000`** | No |
| `C_7^2` | `(1,2), (1,3), (2,3)` | `7` | `0` | `7.000000` | `0.635964` (`= 7/\vartheta_7^2`) | No |
| `C_7^3` | `(1,1,3), (1,2,3), (1,1,2), (1,0,3)` | `49` | `2..4` | `23.223670` | `0.635964` (`= 7\vartheta_7/\vartheta_7^3`) | varies |
| `C_7^4` | `(1, 1, 0, 3)` *(top char of $I_{108}$!)* | `343` | `8` | `77.048410` | `0.635964` (`= 7\vartheta_7^2/\vartheta_7^4`) | Yes |
| `C_7^4` | `(1, 1, 1, 1)` | `343` | `18` | `56.428497` | `0.465765` | Yes |
| `C_7^4` | `(1, 1, 1, 2)` | `343` | `12` | `85.117726` | `0.702569` | Yes |
| `C_7^4` | `(1, 1, 2, 2)` | `343` | `12` | `77.048410` | `0.635964` | Yes |
| `C_7^4` | `(1, 1, 1, 3)` | `343` | `8` | **`106.231142`** | **`0.876840`** | Yes (`S_7=1.0729` $\to$ `112.92`) |
| **`C_7^4`** | **`(1, 1, 2, 3)`** | `343` | `10` | **`106.231141`** | **`0.876840`** | **No (`S_7 = 1.0000`!)** |

**Exact `C_7^4` Corollary:** Every single affine hyperplane $H_{\xi, t}$ in $\mathbb{Z}_7^4$ satisfies $\vartheta(C_7^{\boxtimes 4}[H_{\xi, t}]) \le 106.231142 < 108 \le \alpha(C_7^4)$. By `Lemma T4-1b`, **no** $108$-vertex independent set of $C_7^4$ can satisfy $|\widehat{p_4}(\xi)|^2 > 1 - 4(106.231142/108)(1 - 106.231142/108)\sin^2(\pi/7) = \mathbf{0.987869}$ for *any* $\xi \ne 0$!

### Keying-Invariant FLT Contradiction Chain (`Assume Theta(C_7) = vartheta(C_7)`)

Let $I_n \subseteq C_7^{\boxtimes n}$ have size $M_n = \vartheta_7^{n(1-\delta_n)}$ ($\delta_n \to 0^+$), $p_n = \frac{1}{M_n}\mathbf{1}_{I_n}$. Recall the exact 3-way identity $F_0 + \vartheta\,\mathrm{off}_0^{(j)} + \mu_j = \vartheta^n \langle p, L_{u_1}^{\otimes n} p\rangle$ (with `off_0 = mu_j = 0` on $I_n$), Move 31A's `edge_zero` infeasibility on `C_7^{2,3,4}`, and `T2-2a`'s exact bridge `||p||_2^2 <= 7^{-2n/3} => mu/n >= 0.01947296` on $\mathcal{P}_n$. Define the **keying-invariant** pair:
$$\rho_{\max}(I_n) := \max_{\xi \in \mathbb{Z}_q^n \setminus \{0\}} |\widehat{p_n}(\xi)|^2, \qquad \ell_1(I_n) := \max_{x_0 \in \mathbb{Z}_q^n,\; v \ne 0} \frac{|I_n \cap (x_0 + \mathbb{Z}_q v)|}{q}.$$

- **Case A (Keying-Invariant Hyperplane Rigidity: $\rho_{\max}(I_n) \ge 1 - \eta_n$ with $\eta_n \to 0$):**
  Pick $\xi$ achieving $|\widehat{p_n}(\xi)|^2 \ge 1 - \eta_n$. By `Lemma T4-1b`, some affine hyperplane $H_{\xi, t^*}$ captures fraction $\ge \Phi_7(\sqrt{1-\eta_n}) = 1 - O(\eta_n)$ of $I_n$. By `Thm T4-1d`, this forces:
  $$\vartheta\bigl(C_7^{\boxtimes n}[H_{\xi, 0}]\bigr) \ge \bigl(1 - O(\eta_n)\bigr) \vartheta_7^{n(1-\delta_n)}, \quad \text{i.e., } \frac{\vartheta(C_7^{\boxtimes n}[H_{\xi, 0}])}{\vartheta_7^n} \ge e^{-o(n)}.$$
  **Keying-Stripping Recursion:** If $\vartheta(C_q^{\boxtimes s}[H_{\xi_{\mathrm{supp}}, 0}]) = \vartheta_q^s$ (as happens on `C_5^2` and `C_5^4` KF!), partition $I_n$ into base fibers $I_u = \{v : (u, v) \in I_n\}$ and recurse on the fiber — **any nonlinear base-to-fiber key $f(u)$ vanishes into a constant phase $e^{2\pi i \eta\cdot f(u)/q}$**!
  *(Missing target theorem for Case A on `C_7`:* Show $\sup_{\xi \in \mathbb{Z}_7^n\setminus\{0\}} \frac{1}{n}\ln\bigl(\vartheta(C_7^{\boxtimes n}[H_{\xi, 0}])/\vartheta_7^n\bigr) \le -c < 0$? Note carefully: by block-fixing, if $\xi$ has weight $4$, $H_\xi \supseteq H_{\xi_4} \boxtimes C_7^{\boxtimes(n-4)}$ gives ratio $\ge 106.231/121.152 = 0.87684$ constant, NOT $e^{-cn}$ — **so for bounded-weight $\xi$**, Case A reduces $n \to n - s$ with a **strict constant-factor loss** $\frac{\vartheta(G_{\xi_s})}{\vartheta_7^s} \le 1 - c_s$! Iterating $\Omega(n)$ times kills it, whereas a **single** full-weight $\xi$ must beat the asymptotic Cayley LP $\vartheta(C_7^{\boxtimes n}[H_{\xi, 0}])^{1/n} < \vartheta_7$!)*
- **Case B (Keying-Invariant Anti-Concentration: $\rho_{\max}(I_n) \le 1 - \eta_0$ AND $\ell_1(I_n) \le 1 - \eta_0$):**
  Every affine hyperplane misses a constant fraction of $I_n$ AND every `1D` affine line hits $\le 6/7$ vertices (empirically `4/7..5/7` across all `C_7^{2..9}`). Combined with `(vt_7/7)^n`-corrected Step 3 (`Lemma T4-1a`) and exact Boolean flatness (`||p_n||_inf = 1/M_n`), this replaces the killed `E_add`/`R_{U^3}` anti-concentration branch with a **purely keying-invariant** impossibility target!

### Live Read-Only Structural Measurements (`SmallPowers.lean`, Exact FFT)

| Set | `M` | `d` | `max_{B0\{0}} |ph|^2` | `max_{B0^c} |ph|^2` | Top $\xi \in B_0^c$ | Top residue hist (mod `q`) | `H(xi·x)/ln q` | `h1` (`det`) | `h2` |
|---|---:|---:|---:|---:|---|---|---:|---:|---:|
| **`C_5^2 I_5`** | `5` | `2` | `0.0000` | **`1.0000`** | `[1, 2]` | `[5, 0, 0, 0, 0]` | `0.0000` | `0.0000` (`1.000`) | `1.6094` |
| **`C_5^4` KF** | `25` | `4` | `0.0000` | **`1.0000`** | `[1, 2, 0, 0]` | `[25, 0, 0, 0, 0]` | `0.0000` | `0.0000` (`1.000`) | `0.3607` |
| `C_7^2 I_10` | `10` | `2` | `0.0505` | `0.5485` | `[3, -1]` | `[0, 0, 0, 0, 3, 3, 4]` | `0.5596` | `0.4159` (`0.400`) | `2.3026` |
| `C_7^3 I_33` | `33` | `3` | `0.0397` | `0.4716` | `[1, 1, -3]` | `[1, 0, 0, 3, 10, 13, 6]` | `0.7003` | `0.2100` (`0.697`) | `1.5574` |
| `C_7^4 I_108` | `108` | `4` | `0.1928` | `0.4806` | `[1, 1, 0, 3]` | `[0, 22, 37, 37, 12, 0, 0]` | `0.6692` | `0.0674` (`0.903`) | `0.8414` |

*(Honest note on `h1`: `h1 -> 0` on `C_7^d` also happens for random sets of size $3.26^d$ inside $\mathbb{Z}_7^{d-1}$ because $(3.26/7)^d \to 0$; do NOT mistake raw `h1 -> 0` for structure without subtracting the random baseline. What IS structurally striking is that 100% of top characters lie in $B_0^c$ and concentrate on contiguous arcs of length 3–4 out of 7!)*

### Calibration Check (`C_5^2 G1`, `C_5^4` KF, Double-Keying, `W32.3`, `G_27`)
- **`C_5^2 I_5` (`G1`):** $\rho_{\max} = 1.0$, $\ell_1 = 1.0$, top $\xi = (1, 2) \in B_0^c$, $\vartheta(H_{(1,2),0}) = 5 = \vartheta_5^2$ $\implies$ **exact equality, zero contradiction**.
- **`C_5^4` nonlinear keyed-flat (`(u, 2u, v+u^2, 2v)`):** $\rho_{\max} = 1.0$, $\ell_1 = 1.0$, top $\xi = (1, 2, 0, 0) \in B_0^c$, `n_eq1 = 3` (`key1(a^2)`, `key_vec`, and dihedral `key_dih` ALL keep `max_all = 1.0, n_eq1 = 3, line = 1.0`!). Keying-stripping on $(u, 2u)$ yields exact `I_5` fibers on `(2, 3)` with $|\hat{p}_{I_u}(1,2)|^2 = 1.0$ $\implies$ **passes 100% cleanly**.
- **Double-keying stress test (`(a, 2a + g(b), b, 2b + f(a))`):** Exhaustively tested ALL nonconstant $g : \mathbb{Z}_5 \to \mathbb{Z}_5$ (`g(0)=0`) against $f \in \{a^2, \delta_0\}$: **`0` valid independent sets in `C_5^4`**! (Only single-sided `g`-only hits exist: `624`, all keeping $\rho_{\max} = 1.0$ on the untouched block!)
- **`W32.3` ($\overline{C_7}$):** `Lemma T4-1a/b` and `Thm T4-1d` apply verbatim using $L_{\overline{C_7}}$ ($\vartheta = 7/\vartheta_7 = 2.109916$); `C_5` survives at `2.236068`.
- **`G_27`:** Applies verbatim to any abelian Cayley graph via its optimal Lovász matrix; orthogonal to Haemers' $\mathbb{F}_2$-rank bound $\Theta(G_{27}) \le 7 < 9$.

### Sharpest Weakest-Lemma Falsifier (`< 10 s` local) & `wick` 32c CPU Plan
- **Weakest lemma (`WL-T4-1`):** *"For full-weight hyperplanes $\xi \in \mathbb{Z}_7^n$ ($n = 4, 5, 6, 7$), does $\max_{\xi: \mathrm{wt}(\xi)=n} \vartheta(C_7^{\boxtimes n}[H_{\xi, 0}]) / \vartheta_7^n$ stay strictly below $1$ and decay exponentially (say $\le 0.90$ at $n=5$, $\le 0.85$ at $n=6$), OR does it converge to $1.000$ as $n \to \infty$ (killing the full-weight Case A Cayley quotient step)?"*
- **`< 10 s` local test:** Verify `C_7^4` all 5 weight-4 orbits (`<= 106.231142`) and check `C_7^5` single-orbit Cayley LP for `xi = (1,1,2,3,3)` (`|H| = 2,401` via **1D FFT/cosine orbit symmetry** — wait, `2,401` has only `~12` coordinate-perm orbits, so `N_var <= 300`, instant locally or `< 1s` on `wick`!).
- **`wick` 32c CPU follow-up plan:** Compute exact $\vartheta(C_7^{\boxtimes n}[H_{\xi, 0}])$ across ALL weight-$n$ orbits for $n = 5, 6, 7$ (`7^4 = 2,401` to `7^6 = 117,649`) using pure-$O(N\log N)$ **batched FFT** ADMM/Dykstra PGA on $\mathbb{Z}_7^{n-1}$ (zero dense matmul; `uint8 Z/256Z` edge mask precomputed by Lee-distance bitshifts!). Simultaneously test the exact **Case B** keying-invariant lower bound on `C_7^{6..10}`: does $\max_{\xi\ne 0}|\widehat{p_n}(\xi)|^2$ stay $\ge c_0 > 0$ (or `<= 1 - c`) as $n$ grows?

---

## Proposal `T4-2` — Cross-Domain Wildcard: Ergodic Shift-Invariant $u_1$-Face Measure Rigidity ($\mathcal{P}_\infty^{\mathrm{stat}}(C_q)$) & Track W Marton Type Bridge

- **Exact scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (with direct **`Track W` `C_5[P^*]`** hook, attacking **Paradox 1 + Paradox 4** outside Buckets `1–51`).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This escapes **fixed-degree `RLT-3`** (Move 31A), **finite-$n$ `IDel_k^joint`** (Bucket 51), **exchangeable/de Finetti local-limit vacuity** (`MH-1` — we use **shift-invariant**, NOT exchangeable, measures!), and **Buckets `16/38/39`**, because $\mathcal{P}_\infty^{\mathrm{stat}}(C_q)$ enforces **exact all-$k$ $u_1$-face Fourier vanishing AND two-sided shift invariance** as a single dynamical-systems variational problem on the Kolmogorov–Sinai entropy rate $h_{\mathrm{KS}}(\mu)$.*

### Exact Definition & Dynamical-Systems Formulation

Define the compact convex polytope (weak-* topology) of **two-sided shift-invariant probability measures** on $\mathbb{Z}_q^{\mathbb{Z}}$ whose finite marginals lie in the exact $u_1$-face for **every** $k \ge 1$:
$$\mathcal{P}_\infty^{\mathrm{stat}}(C_q) := \Bigl\{ \mu \in \mathcal{M}_{\mathrm{stat}}(\mathbb{Z}_q^{\mathbb{Z}}) \;:\; \forall k \ge 1,\;\; \widehat{\mu_k}(\xi) = 0 \;\;\forall \xi \in B_0(k)\setminus\{0\} \Bigr\},$$
and its **minimum ergodic entropy rate**:
$$h_{\mathrm{KS}}^*(C_q) := \inf_{\mu \in \mathcal{P}_\infty^{\mathrm{stat}}(C_q)} h_{\mathrm{KS}}(\mu) = \inf_{\mu \in \mathcal{P}_\infty^{\mathrm{stat}}(C_q)} \inf_{k \ge 1} \frac{H(\mu_k)}{k}.$$
*(Since $h_{\mathrm{KS}}$ is affine and upper semicontinuous on finite-alphabet shifts — and by ergodic decomposition — the infimum is achieved over **ergodic** extreme points!)*

#### `Prop T4-2a` (Exact `T2-2a` Lifting & Complete `C_5` / `C_7` Membership Proofs — `proved`)
1. **Universal `T2-2a` entropy-rate bridge:** For every $\mu \in \mathcal{P}_\infty^{\mathrm{stat}}(C_q)$ and every $k \ge 1$, $\mu_k \in \mathcal{P}_k$, so `T2-2a` (exact reversible PSD Markov self-coupling $S$) gives:
   $$h_{\mathrm{KS}}(\mu) - \ln\vartheta(C_q) \le \frac{H(\mu_k)}{k} - \ln\vartheta(C_q) \le h_2(\varepsilon_k) + \varepsilon_k\ln(2u_1), \qquad \varepsilon_k := \frac{\mu(\mu_k)}{k}.$$
   In particular, **any** proof that $h_{\mathrm{KS}}^*(C_7) \ge \ln\vartheta_7 + c$ ($c > 0$) seals the entire infinite-dimensional stationary $u_1$-face!
2. **Exact membership of `C_5^2 I_5`, `C_5^4` KF, `C_7^3 H_3`, and `RW(p_1)` (all verified live):**
   - **`C_5^2 I_5` (`P=2`):** Shift-average of i.i.d. $(A_t, 2A_t)$ lies **exactly** in $\mathcal{P}_\infty^{\mathrm{stat}}(C_5)$: for any $\xi \in B_0(k)\setminus\{0\}$, the rightmost occupied block has coeff $\xi_0 + 2\xi_1 \not\equiv 0 \pmod 5$ (both shifts $s=0,1$). Live check `k=4`: `max|muhat_B0| = 0.000e+00`, $h_{\mathrm{KS}} = \ln\sqrt{5} = 0.804719$ (`gap = 0.000000`).
   - **`C_5^4` nonlinear keyed-flat (`P=4`):** Shift-average of i.i.d. $(A_t, 2A_t, B_t + A_t^2, 2B_t)$ lies **exactly** in $\mathcal{P}_\infty^{\mathrm{stat}}(C_5)$ (conditioning on $A_t$ kills the nonlinear key $A_t^2$ into a pure phase $e^{2\pi i \xi_2 A_t^2/5}$!). Live check `k=5`: **`max|muhat_B0| = 0.000e+00`**, $h_{\mathrm{KS}} = \ln\sqrt{5} = 0.804719$ (`gap = 0.000000`).
   - **`C_7^3 H_3` (`P=3`):** Shift-average of i.i.d. draws from $H_3 = \{(a, b, c) \in \mathbb{Z}_7^3 : a + 2b + 3c = 0\}$ ($c = 2a + 4b \bmod 7$). Since no nonzero multiple $k(1,2,3) \bmod 7$ lies in $\{-2,-1,0,1,2\}^3$ (checked `k=1..6`: all have `max|.| = 3`), every $\xi \in B_0(k)\setminus\{0\}$ vanishes across all 3 shifts! Live check `k=4`: **`max|muhat_B0| = 0.000e+00`**, $h_{\mathrm{KS}} = \frac{1}{3}\ln 49 = 1.297273$ (`gap = +0.098012`).
   - **`C_7` 1-step Markov Random Walk `RW(p_1)`:** $X_{t+1} = X_t + \varepsilon_t \pmod 7$ with $\varepsilon_t \stackrel{\mathrm{iid}}{\sim} p_1 = [0.301417, 0, 0.241717, 0.107574, 0.107574, 0.241717, 0]$ ($\widehat{p_1}(1) = \widehat{p_1}(2) = 0$). For ANY $k \ge 1$ and $\xi \in B_0(k)\setminus\{0\}$, if $j^*$ is the last nonzero index of $\xi$, then $\widehat{\mu_k}(\xi) = \mathbf{1}_{\sum\xi=0}\prod_{r=1}^{k-1}\widehat{p_1}(\sum_{j\ge r}\xi_j)$ contains the factor $\widehat{p_1}(\xi_{j^*}) = 0$! Live check `k=5`: **`max|muhat_B0| = 4.337e-17`**, $h_{\mathrm{KS}} = H(p_1) = 1.527638$ (`gap = +0.328376`).

#### Connecting $\Theta(C_7) = \vartheta(C_7)$ to $\mathcal{P}_\infty^{\mathrm{stat}}(C_7)$ — Honest Gap Flag & Two-Sided Remedy
- **Pitfall caught (do NOT gloss over!):** Taking a naive weak-* limit $\mu^*$ of shift-averaged block concatenations of $I_n$ ($M_n = \vartheta_7^{n(1-\delta_n)}$) gives $h_{\mathrm{KS}}(\mu^*) \ge \ln\vartheta_7$, **but** only forces $\widehat{\mu_k^*}|_{B_0(k)\setminus\{0\}} = 0$ automatically if $n\delta_n = o(\ln n)$ (because `Lemma T4-1a` bounds $|\widehat{p_n}(\tilde\xi_t)|^2 \le (e^{n\delta_n\ln\vartheta_7} - 1)/\tilde\lambda^{\otimes k}(\xi)$).
- **Exact Track W Companion ($\mathcal{P}_\infty^{\mathrm{stat}}(C_5, P^*)$ — Paradox 4):** Replace $B_0(k)$ by the nullspace complement of the exact **Marton fixed-type Gram matrix** $Y_P^*$ of $C_5$ at $P^* = [359, 19, 8, 8, 348]/742$. Live `CLARABEL` verification of $\ln\lambda(C_5, P) = H(P) + \max_{d \in \mathrm{TH}(C_5)} \sum_i P_i \ln d_i$:
  - Uniform $P = \mathbf{1}/5$: $\lambda = 2.2360679709$ (`exact sqrt(5)`).
  - **`P^* = [359, 19, 8, 8, 348]/742`:** $H(P^*) = 0.89790099$, $\lambda(C_5, P^*) = \mathbf{1.2135175165}$ ($\lambda^{1/5} = 1.0394634184$), `d_opt = [0.501985, 0.448285, 0.353047, 0.325226, 0.497912]`, **`rank(Y_opt) = 3`** (`eigs = [0, 0, 0, 0.368752, 0.823174, 1.934530]`).
  - **Open cross-domain test (`Paradox 4`):** Does ANY shift-invariant measure on $C_5^{\mathbb{Z}}$ with single-letter marginal $P^*$ and exact `TH(C_5)`-face orthogonality achieve $h_{\mathrm{KS}}(\mu) = \ln\lambda(C_5, P^*)$? (Wait: if $P^*$ is non-uniform, `C_5[P^*] <= H_6[w] <= C_7^5`, so proving $C(C_5, P^*) < \lambda(C_5, P^*)$ yields a **non-$\vartheta$ Vrana spectral point** on $C_5[q]$!)

### Calibration Check (`C_5^2 G1`, `C_5^4` KF, `W32.3`, `G_27`)
- **`C_5^2 G1`:** $h_{\mathrm{KS}}^*(\mathcal{P}_\infty^{\mathrm{stat}}(C_5)) = \ln\sqrt{5}$ (**exact equality**, $\mu_{C_5}$).
- **`C_5^4` nonlinear keyed-flat:** $\mu_{C_5^4\text{-KF}} \in \mathcal{P}_\infty^{\mathrm{stat}}(C_5)$ with $h_{\mathrm{KS}} = \ln\sqrt{5}$ (**passes cleanly!**).
- **`W32.3` ($\overline{C_7}$):** $\mathcal{P}_\infty^{\mathrm{stat}}(\overline{C_7})$ enforces $\widehat{\mu_k}|_{B_0(\overline{C_7}, k)\setminus\{0\}} = 0$ with lower anchor $\ln\vartheta(\overline{C_7}) = 0.746648$.
- **`G_27`:** Replaces $\mathbb{Z}_q$ Fourier characters by the zero-eigenspace of the optimal Lovász matrix $L_{G_{27}}$ (does not contradict $\Theta(G_{27}) \le 7 < 9$).

### Sharpest Weakest-Lemma Falsifier (`< 10 s` local) & `wick` 32c CPU Plan
- **Weakest lemma (`WL-T4-2`):** *"Does ANY stationary `u_1`-face process $\mu \in \mathcal{P}_\infty^{\mathrm{stat}}(C_7)$ — specifically a general (non-additive!) 1-step or 2-step Markov chain $T(x_{t+1}\mid x_t)$ on $\mathbb{Z}_7$, OR a periodic block-concatenated linear/nonlinear code of period $P = 4, 5, 6$ — achieve $h_{\mathrm{KS}}(\mu) < \frac{1}{3}\ln 49 = 1.297273$ (`gap < +0.098012`)?"*
- **`< 10 s` local test:** Minimize conditional entropy $H(X_1 \mid X_0)$ over ALL `7 x 7` doubly-stochastic (or general stationary $\pi T = \pi$) Markov kernels $T$ obeying $\widehat{\mu_2}|_{B_0(2)\setminus\{0\}} = 0$ AND $\widehat{\mu_3}|_{B_0(3)\setminus\{0\}} = 0$ (plus `T(x, x\pm 1) = 0`), and check if ANY non-circulant $T$ beats `RW(p_1)`'s `1.527638` or `H_3`'s `1.297273`! Also test the same LP/Frank-Wolfe minimization for $\mathcal{P}_\infty^{\mathrm{stat}}(C_5, P^*)$ (`5 x 5` Markov kernel with marginal $P^*$).
- **`wick` 32c CPU follow-up plan:**
  1. Run 32-core pure-FFT Dykstra PGA / Frank–Wolfe over **period-$P$ ($P = 4, 5, 6$) shift-invariant block generators** in $\mathcal{P}_\infty^{\mathrm{stat}}(C_7)$ (`N = 7^6 = 117,649`, zero dense matmul) to test whether $\mu_{H_3}$ (`+0.098012`) is the **global minimum** of $h_{\mathrm{KS}}$ on $\mathcal{P}_\infty^{\mathrm{stat}}(C_7)$!
  2. Run `uint8 Z/256Z` bitshift search for non-additive `2`-step Markov chains on $\mathbb{Z}_7$ (`49 -> 7` transition table) in $\mathcal{P}_\infty^{\mathrm{stat}}(C_7)$ minimizing $h_{\mathrm{KS}}(\mu)$.
  3. Test the **`C_5` `Track W`** `P^* = [359, 19, 8, 8, 348]/742` finite-power `S`-coupling envelope (`d = 1..6`, $N = 5^6 = 15,625$ pure-FFT!).

---

## Summary Table for Convocation 8 Synthesis

| ID | Mechanism | Scope | Passes `C_5^4` KF? | Key Proved Result | Sharpest Falsifier |
|---|---|---|---|---|---|
| **`T4-1`** | Keying-Invariant FLT (`rho_max`, `ell_1`, Hyperplane Quotient) | `Unrestricted Theta(C_7) < vartheta` | **YES** (exact fiber-stripping) | `T4-1a/b/d`: ALL `C_7^4` wt-4 orbits $\vartheta(G_\xi) \le 106.2311 < 108$ | Does $\max_{\mathrm{wt}=n}\vartheta(C_7^n[H_\xi])/\vartheta_7^n \to 1$? |
| **`T4-2`** | Ergodic $\mathcal{P}_\infty^{\mathrm{stat}}(C_q)$ Rigidity + `Track W` Marton Bridge | `Unrestricted Theta(C_7) < vartheta` + `Track W` | **YES** (`max|muhat_B0|=0`, `gap=0`) | `T4-2a`: `C_5^2`, `C_5^4` KF, `H_3` (`+0.0980`), `RW(p_1)` (`+0.3284`) exact | Can any Markov / `P=4..6` law in $\mathcal{P}_\infty^{\mathrm{stat}}(C_7)$ beat `H_3` (`+0.0980`)? |
