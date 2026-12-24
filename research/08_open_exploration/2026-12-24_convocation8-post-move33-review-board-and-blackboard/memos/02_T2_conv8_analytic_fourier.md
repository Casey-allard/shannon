# Chair T2 — Analytic, Fourier & Entropic Memo (Convocation 8, Paradox 1 + Track M `S6`)

**Chair:** T2 (Analytic, Fourier & Entropic Theorist) · **Date:** 2026-12-24  
**Targets:** **Paradox 1** (`S1` all-$n$ $u_1$-face `||p||_2^2 <= 7^{-2n/3}`, $\mu/n \ge c > 0$, keying-invariant Case B) & **Track M (`S6`)** ($L_{u_1}^{\otimes(d-k)} \otimes (I + \beta A_{C_7})^{\otimes k}$)  
**Scope Tag:** `Unrestricted Theta(C_7) < vartheta` (all mechanisms & bonus theorems below; `Thm T2-M` specifically scopes Track M `S6` $\to$ `Unrestricted Theta(C_7) < vartheta`)  
**Hard Bans Respected:** Zero additive energy `E_add`, zero Gowers $U^3$ (`R_{U^3}`), zero fixed-degree `RLT-3`, zero `PHASE 9` PZ, zero `R_full / R_J / R_2`, zero Gibbs-CE, zero SDPI (B45).  
**Hygiene:** Local macOS single-threaded (`OMP_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`), `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, zero `sympy`/`ortools`, zero multiprocessing, dense `float64` `N <= 350`. **Only this memo written.**

---

## Executive Summary

Attacking Paradox 1 and Track M (`S6`) strictly through **keying-invariant Fourier, spectral-operator, and entropic identities** yields **three proved bonus theorems (`Thm T2-C0`, `Thm T2-D`, `Thm T2-M`)**, one exact **Bernstein `G_k` crossover law**, one **honest audit catch** linking `T2-2a` to the `T4-1` anti-trap, and **two genuinely novel mechanisms (`T2-1`, `T2-2`)**:

1. **`Thm T2-C0` (`proved`, exact to `<= 2.78e-15` for odd $q \in \{5,7,9,11,13,15,21\}$):** The exact **regular-$q$-gon & 8-cone Galois-invariant Fourier ceiling** on $\mathcal{P}_n(C_q)$. On $C_7^n$, every $\xi \in \mathbb{Z}_7^n \setminus \{0\}$ missing at least one nonzero magnitude in $\{1,2,3\}$ has at least one forced zero Fourier mode in its 1D Radon projection $p_\xi$, capping $|\widehat{p}(\xi)|^2 \le u_1^2 = 0.307979$ (`C_{0,0,1}`, exact regular $7$-gon), $\le 0.478894$ (`C_{1,0,1}`), or $\le 0.643104$ (`C_{0,1,1}`). **Only** the 3-magnitude escape cone $C_{1,1,1}$ can carry $|\widehat{p}(\xi)|^2 > 0.643104$ (or `= 1.0`, as on `H_3`!).
2. **`Thm T2-D` (`proved`, exact to machine precision):** Setting $\rho_p := S/\vartheta^n = D_p^{1/2} K_{u_1}^{\otimes n} D_p^{1/2} \succeq 0$ gives $\operatorname{diag}(\rho_p) = p$ and $\lambda_{\max}(\rho_p) = \vartheta^{-n}$ (multiplicity $M(p) \le \alpha(C_q^{\boxtimes n})$), yielding an **exact, keying-invariant, Kronecker-additive quantum–classical dephasing split**:
   $$\frac{H(p)}{n} - \ln\vartheta = \underbrace{\frac{D(\rho_p \,\|\, \Delta(\rho_p))}{n}}_{\ge\, 0\;\text{(dephasing)}} + \underbrace{\frac{\operatorname{tr}(-S\ln S)}{n\,\vartheta^n}}_{\Delta_{\mathrm{spec}}(p)\,\ge\, 0\;\text{(additive!)}} \;\ge\; \frac{-\ln F_n(u_1^2)}{n} \;\ge\; \frac{1 - F_n(u_1^2)}{n} \;\ge\; 0,$$
   with $\operatorname{tr}(S^r) = \operatorname{tr}(P^r)$ for all $r \ge 1$! On `H_3`, **89.9%** of `H_gap = 0.098012` is purely spectral (`Delta_spec = 0.088126`, `deph = 0.009885`).
3. **Exact Bernstein `G_k` Identity & `H_3` vs `p_2*` Crossover (`proved`):** Writing $K_s = (1 - s/u_1)I + (s/u_1)K_{u_1}$ yields $F_n(s) = \sum_{k=0}^n \binom{n}{k}(1 - s/u_1)^k (s/u_1)^{n-k}\,\overline{G_k}(p)$ with $1 = \overline{G_0} \ge \overline{G_1} = 1 - \mu/n \ge \dots \ge \overline{G_n} = F_0(p)$. On `H_3`, `G_1 = G_2 = G_3 = 0.745251` identically (MDS distance $2$!), explaining **both** the exact crossover point **`s* = 0.3514432647` (`t* = ln(u_1/s*) = 0.456844`)** and Move 31C's `H_3^2 = 0.622192 > p_2*^3 = 0.600814` (at `n=6`, `H_3^2` overtakes `p_2*^3` at $k \ge 3$, right on the binomial peak $w_3 = 0.30131$!).
4. **`Thm T2-M` (`proved` for cross-fiber-free global minimizers, Track M `S6`):** Exact `P_4` closed form for `C_7 (d=2, k=1)` ($\Psi_{2,1}^\infty = 7 + \vartheta_7$, revealing `p_1` on `C_7` is literally `{0} ⊔ P_4` so $S(p_1) = [1] \oplus S_3$!) and an **exact zero-remainder fiber entropy identity**: $H(p) - \ln\Psi_{d,k}^\infty(C_7) = H_Q(X'\mid X,Z) - \mu_{\mathrm{fib}}\ln(1/u_1) = D(\tilde{\rho}\|\Delta(\tilde{\rho})) + \frac{1}{\Psi_{d,k}^\infty}\operatorname{tr}(-\tilde{S}\ln\tilde{S})$.
5. **Audit Catch on `T2-2a` vs `T4-1` Anti-Trap (essential honesty):** Proving `||p||_2^2 <= 7^{-2n/3}` on the **exact** $u_1$-face $\mathcal{P}_n$ forces $\mu(p)/n \ge 0.01947296$ **on $\mathcal{P}_n$** via `T2-2a` — **NOT** automatically unrestricted $\Theta(C_7) < \vartheta(C_7)$ by naive $\delta$-relaxation (defeated by `p_alpha` in `T4-1` Step 2!). Closing unrestricted $\Theta(C_7) < \vartheta(C_7)$ requires **either** the flat-corner perturbation bound (`T2-1`) **or** a uniform `S`/Bernstein floor directly on $\mathcal{F}_n(\delta_n)$ (`T2-2`).
6. **Two Novel Mechanisms:**
   - **`T2-1` — Escape-Cone $C_{1,1,1}$ Spectral Isolation & Perturbed Radon Anti-Concentration** (keying-invariant repaired FLT Case B + exact `Thm T2-C0` perturbation cap; **verified** `max|phat|^2 = 1.0` & `1D = 5/5` survive even **slope-keyed** and **non-parallel-shifted** `C_5^4`!).
   - **`T2-2` — Bernstein `G_k` & Quantum–Classical Dephasing Envelope on $\mathcal{P}_n$ / $\mathcal{F}_n(\delta_n)$** (unifies `mu/n = 1 - G_1`, `F_n(u_1^2) = tr(S^2)/vt^n`, `F_0 = G_n`, `edge_zero` infeasibility, and Track M `S_z` into one keying-invariant spectral–Bernstein hierarchy).

---

## 1. Proved Bonus Theorems (`T2-C0`, `T2-D`, `T2-M`) & Exact Bernstein Law

### 1.1 `Thm T2-C0` — Exact Regular-$q$-gon & 8-Cone Fourier Ceiling on $\mathcal{P}_n(C_q)$ (`proved`)

For odd $q = 2m+1 \ge 5$, let $u_1 = (2\cos(\pi/q))^{-1}$, $\vartheta_q = q/(1+2u_1)$, and $B_0^{(1)} = \{0, \pm 1, \dots, \pm(m-1)\}$. For any $p \in \mathcal{P}_n(C_q)$ and $\xi \in \mathbb{Z}_q^n \setminus \{0\}$, define the 1D Radon projection $p_\xi(t) := \Pr_{X\sim p}[\xi\cdot X \equiv t \pmod q]$, so $\widehat{p_\xi}(k) = \widehat{p}(k\xi)$ for all $k \in \mathbb{Z}_q$.

1. **Exact Regular-$q$-gon Theorem (all odd $q$, all $n \ge 1$):** For every $\xi \in \{0, \pm m\}^n \setminus \{0\}$, write $\xi = m v$ with $v \in \{0, \pm 1\}^n \setminus \{0\}$. Because $k v \in B_0^{(n)} \setminus \{0\}$ for all $1 \le k \le m-1$, we have **$p_v \in \mathcal{P}_1(C_q)$** exactly! For any $\mu \in \mathcal{P}_1(C_q)$ and every $s \in \mathbb{Z}_q$, the identities
   $$-\operatorname{Re}\!\big(e^{-2\pi i m s/q}\hat{\mu}(m)\big) = \frac{1}{2} - \frac{q}{2}\mu(s) \le \frac{1}{2}, \qquad \operatorname{Re}\!\big(e^{-2\pi i m s/q}\hat{\mu}(m)\big) = u_1 - \frac{q u_1}{2}\big(\mu(s+1)+\mu(s-1)\big) \le u_1$$
   hold because both $\delta_s$ and $\frac{1}{2}(\delta_{s+1}+\delta_{s-1})$ cancel all nonzero $B_0^{(1)}$-modes modulo constants and match $\chi_{\pm m}$. The $q$ half-planes $\operatorname{Re}(-e^{-2\pi i k/q} z) \le \frac{1}{2}$ define the exact regular $q$-gon inscribed in the circle of radius $\frac{1}{2\cos(\pi/q)} = u_1$, whose $q$ vertices are attained by shifted copies of $p_1$! Hence:
   $$\boxed{\widehat{p}(\xi) \in \operatorname{conv}\!\big\{u_1 e^{2\pi i k/q} : k \in \mathbb{Z}_q\big\}, \qquad |\widehat{p}(\xi)|^2 \le u_1^2 \qquad \forall\, \xi \in \{0, \pm m\}^n \setminus \{0\}.}$$
   *(Verified by 360-angle 1D LP: `q=5: 0.618033988750 (diff +1.1e-16)`, `q=7: 0.554958132087 (+3.3e-16)`, `q=9: 0.532088886238 (+7.8e-16)`, `q=11: 0.521108558113 (+7.8e-16)`, `q=13: 0.514963915475 (0)`, `q=15: 0.511170297433 (+8.9e-16)`, `q=21: 0.505647666658 (+2.8e-15)`; all $-\operatorname{Re}(\hat{\mu}(m)) \le 0.5000000000$ exact.)*

2. **Exact 8-Cone Galois-Invariant Partition on $C_7^n$:** Partition $\mathbb{Z}_7^n$ by coordinate magnitude indicators $\epsilon_r(\xi) := \mathbf{1}[\exists j : |\xi_j| = r]$ ($r \in \{1, 2, 3\}$), invariant under all of $\mathbb{Z}_7^\times = \{\pm 1, \pm 2, \pm 3\}$ and coordinate permutations. Checking $k\xi \in B_0^{(n)}$ for $k \in \{1, 2, 3\}$:
   - $1\xi \in B_0^{(n)} \iff \epsilon_3 = 0$ (zeros $C_{1,0,0}, C_{0,1,0}, C_{1,1,0}$);
   - $2\xi \in B_0^{(n)} \iff \epsilon_2 = 0$ (since $2\cdot\{\pm 1,\pm 3\} \subseteq \{\pm 1,\pm 2\}$);
   - $3\xi \in B_0^{(n)} \iff \epsilon_1 = 0$ (since $3\cdot\{\pm 2,\pm 3\} \subseteq \{\pm 1,\pm 2\}$).
   Solving the resulting exact 1D LPs on $\Delta(\mathbb{Z}_7)$ gives **all-$n$ unconditional ceilings on $\mathcal{P}_n(C_7)$**:

| Cone $C_{\epsilon_1,\epsilon_2,\epsilon_3}$ | Forced $p_\xi$ zeros | Exact all-$n$ max $|\widehat{p}(\xi)|^2$ on $\mathcal{P}_n(C_7)$ | Closed form |
| :--- | :---: | :---: | :--- |
| $C_{0,0,0} = \{0\}$ | — | `1.0000000000` | $1$ |
| $C_{1,0,0}, C_{0,1,0}, C_{1,1,0}$ ($B_0^{(n)}\setminus\{0\}$) | — | **`0.0000000000`** | $0$ |
| $C_{0,0,1}$ ($|\xi|\in\{0,3\}^n$) | $k = 1, 2$ | **`0.3079785284`** | $u_1^2 = (2\cos\frac{\pi}{7})^{-2}$ (exact, `p_1`) |
| $C_{1,0,1}$ ($|\xi|\in\{0,1,3\}^n$) | $k = 2$ | **`0.4788937172`** | $\big(\frac{\sin(3\pi/7)\sin(\pi/7)}{\sin^2(2\pi/7)}\big)^2$ |
| $C_{0,1,1}$ ($|\xi|\in\{0,2,3\}^n$) | $k = 3$ | **`0.6431041321`** | $(2\cos\frac{\pi}{7}-1)^2 = (\lambda_1/\lambda_0)^2$ |
| **$C_{1,1,1}$ (escape cone)** | **none** | `1.0000000000` | attained on `C_7^3 H_3` ($\xi=(1,2,3)$) |

*(Note: $|C_{1,1,1}| = 7^n - 3\cdot 5^n + 3\cdot 3^n - 1$. On $C_5^n$, only **2** magnitudes exist, so $C_{1,1}$ needs only 2 coordinates — exact `C_5^2 I_5` at $(1,2)$ — whereas $C_7^n$'s escape cone $C_{1,1,1}$ requires **3** magnitudes!)*

**Verified cone energy breakdown (local Mac, exact FFT):**
- `C_7^1 p_1` ($F_0=0.765887$, $\sum|\hat{p}|^2=1.61596$): `100%` of non-DC mass (`0.61596`) in $C_{0,0,1}$, `max = 0.307979` (exact $u_1^2$).
- `C_7^2 p_2*` ($F_0=0.695342$, $\sum|\hat{p}|^2=3.09549$): $C_{0,0,1}$: `0.06566` (`2.1%`, `max=0.013702`); $C_{1,0,1}$: `1.39717` (`45.1%`, `max=0.349292`); $C_{0,1,1}$: `0.63265` (`20.4%`, `max=0.144461`); $C_{1,1,1}$: empty.
- `C_7^3 H_3` ($F_0=0.745251$, $\sum|\hat{p}|^2=7.00000$): **`100%` of non-DC mass (`6.00000 / 7.00000 = 85.7%`) in $C_{1,1,1}$**, `max = 1.000000`; zero mass in $C_{0,0,1}, C_{1,0,1}, C_{0,1,1}$!

---

### 1.2 `Thm T2-D` — Exact Quantum–Classical Dephasing Split & Spectral Moments (`proved`)

From `T2-2a`, for any odd $q \ge 5$, $n \ge 1$, and $p \in \mathcal{P}_n(C_q)$, define $S := \vartheta_q^n D_p^{1/2} K_{u_1}^{\otimes n} D_p^{1/2} \succeq 0$ (similar to the Markov transition kernel $P(x\to y) = \vartheta_q^n p(y) K_{u_1}^{\otimes n}(x-y)$) and the density matrix **$\rho_p := S/\vartheta_q^n$**. Then:
1. $\rho_p \succeq 0$, $\operatorname{tr}(\rho_p) = 1$, **$\operatorname{diag}(\rho_p) = p$** (exact, since $K_{u_1}(0)=1$), and $\lambda_{\max}(\rho_p) = \vartheta_q^{-n}$ with multiplicity $M(p) = \dim\ker(I - S) \le \alpha(C_q^{\boxtimes n})$.
2. For every integer $r \ge 1$, **$\operatorname{tr}(S^r) = \operatorname{tr}(P^r)$** is the sum of $r$-step Markov return probabilities, with $\operatorname{tr}(S) = \vartheta_q^n$, $\operatorname{tr}(S^2)/\vartheta_q^n = F_n(u_1^2)$, and $\lim_{r\to\infty}\operatorname{tr}(S^r) = M(p)$.
3. By Schur–Horn pinching $\Delta(\rho_p) = \operatorname{diag}(p)$ and Jensen on $\mu_S(i) := \lambda_i(S)/\vartheta_q^n$:
   $$\boxed{\frac{H(p)}{n} - \ln\vartheta_q = \underbrace{\frac{D(\rho_p \,\|\, \Delta(\rho_p))}{n}}_{\operatorname{deph}(p)\,\ge\, 0} + \underbrace{\frac{\operatorname{tr}(-S\ln S)}{n\,\vartheta_q^n}}_{\Delta_{\mathrm{spec}}(p)\,\ge\, 0} \;\ge\; \frac{-\ln F_n(u_1^2)}{n} \;\ge\; \frac{1 - F_n(u_1^2)}{n} \;\ge\; 0.}$$
4. **Exact Kronecker additivity:** Because $S(p\otimes q) = S(p)\otimes S(q)$, both $n\,\Delta_{\mathrm{spec}}(p)$ and $n\,\operatorname{deph}(p)$ are **strictly additive** on tensor products!
5. **100% keying invariance:** For any exact independent set $I_n$ (even arbitrarily nonlinearly keyed!), $S_I = I_{|I_n|}$, so $\rho_I = I_{|I_n|}/|I_n|$, $\operatorname{deph}(p_I) = \Delta_{\mathrm{spec}}(p_I) = 0$, and $M(p_I) = |I_n|$.

**Verified numerically (local Mac, exact `eigvalsh`):**

| Law | `H_gap` | `deph` | `D_spec` | `H2_gap` ($-\frac{1}{n}\ln F_0$) | $-\frac{1}{n}\ln F_{u_1^2}$ | `M/vt^n` | `m_sub` | `lam2` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5^2 I_5` (`G1`) | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `1.000000` | `0.0000` | — |
| `C_5^4` keyed-flat | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `1.000000` | `0.0000` | — |
| `C_7^1 p_1` | `0.328376` | `0.153270` | `0.175106` | `0.266721` | `0.110027` | `0.602833` | `0.3972` | `0.9180` |
| `C_7^2 p_2*` | `0.224005` | `0.086375` | `0.137630` | `0.181676` | `0.084912` | `0.181704` | `0.8183` | `0.9898` |
| **`C_7^3 H_3`** | **`0.098012`** | **`0.009885`** | **`0.088126`** | **`0.098012`** | **`0.079085`** | **`0.191690`** | **`0.8083`** | **`0.9041`** |
| `G_27` uniform | `1.098612` | `0.284132` | `0.814481` | `1.098612` | `0.762140` | `0.111111` | `0.8889` | `0.4000` |

*(Here `m_sub = sum_{lam < 1} lam / vt^n`, `lam2 = max_{lam < 1} lam`. Note `D_spec(H_3) = 0.088126` is **89.9%** of `H_gap(H_3)`, and `-ln(F_{u_1^2})/3 = 0.079085` is **80.7%**!)*

---

### 1.3 Exact Bernstein `G_k(p)` Representation & `H_3` vs `p_2*` Crossover (`proved`)

For every $s \in [0, u_1]$, $K_s(d) := \delta_{d,0} + s\delta_{d,\pm 1} = (1 - s/u_1)I + (s/u_1)K_{u_1}$ identically. Expanding $K_s^{\otimes n}$ yields the **exact Bernstein representation** of $F_n(s) := \vartheta_q^n \langle p, K_s^{\otimes n} p \rangle$:
$$\boxed{F_n(s) = \sum_{k=0}^n \binom{n}{k}\left(1 - \frac{s}{u_1}\right)^k\left(\frac{s}{u_1}\right)^{n-k}\,\overline{G_k}(p), \qquad \overline{G_k}(p) := \binom{n}{k}^{-1}\sum_{|A|=k}\vartheta_q^n\big\langle p, (I^{\otimes A}\otimes K_{u_1}^{\otimes A^c})p\big\rangle.}$$
Because $K_{u_1} - I = u_1 A_{C_q} \ge 0$ entrywise, **unconditionally for all $p \in \mathcal{P}_n(C_q)$**:
$$1 = \overline{G_0}(p) \;\ge\; \overline{G_1}(p) = 1 - \frac{\mu(p)}{n} \;\ge\; \overline{G_2}(p) \;\ge\; \dots \;\ge\; \overline{G_n}(p) = F_0(p) = \vartheta_q^n\|p\|_2^2.$$
*(Verified to `bern_err = 1.11e-16` on `C_7^1 p_1`, `C_7^2 p_2*`, `C_7^3 H_3` and `2.22e-16` on `C_5^2 I_5`! Note $\overline{G_1}(p) = 1 - \mu(p)/n$ follows directly from `T4-1` Step 1's exact identity $F_0 + \vartheta\mathrm{off}_0^{(j)} + \mu_j = 1$!)*

**Exact `n = 6` crossover anatomy (`H_3^2` vs `p_2*^3`, explaining Move 31C & Move 29A/30A):**
- Because `H_3` is an exact MDS code of distance $2$ (`off_0 = 0` on every pair of coords!), `G_1(H_3) = G_2(H_3) = G_3(H_3) = 0.745251` identically!
- On `n = 6` at $s = u_1^2$ (binomial weight $p = 1 - u_1 = 0.445042$, peaking at $k = 3$ with $w_3 = 0.30131$):
  - `k = 1`: `H_3^2 = 0.745251 < p_2*^3 = 0.805966` (`diff = -0.060715`) — **`p_2*` wins `min_mu/n = 1 - G_1`**!
  - `k = 2`: `H_3^2 = 0.631339 < p_2*^3 = 0.658733` (`diff = -0.027394`).
  - **`k = 3`: `H_3^2 = 0.574384 > p_2*^3 = 0.545669` (`diff = +0.028715`, `w_3*diff = +0.008652`)** — **crossover right at the peak!**
  - `k = 4..6`: `H_3^2 = 0.555399` stays flat while `p_2*^3` drops `0.458045 -> 0.389684 -> 0.336198`, giving total **`F_{u_1^2}(H_3^2) - F_{u_1^2}(p_2*^3) = +0.021378`** (exact match to Move 31C's `0.622192 - 0.600814 = 0.021378`!).
- **Exact continuous crossover point** (where $F_3(s)^{1/3} = F_2(s)^{1/2}$):
  $$\boxed{s^* = 0.3514432647 \;\;(s^*/u_1 = 0.633279,\;\; t^* = \ln(u_1/s^*) = 0.456844), \qquad F_3(s^*)^{1/3} = F_2(s^*)^{1/2} = 0.9321504753.}$$
  This **simultaneously explains** Move 29A/30A's Chernoff-tilt flip between $t = 0.2$ and $t = 0.5$ AND Move 31C's `F_{u_1^2}` flip (since $u_1^2 = 0.307979 < s^* = 0.351443$, i.e. $t = \ln(1/u_1) = 0.588863 > t^* = 0.456844$!).

---

### 1.4 `Thm T2-M` — Track M (`S6`) Exact `P_4` Fiber Solution & Zero-Remainder Entropy Identity (`proved`)

Recall Track M's kernel $M_{d,k}(\beta) = L_{u_1}^{\otimes(d-k)} \otimes (I + \beta A_{C_7})^{\otimes k}$ at $\beta = u_1^{-(d-k)}$ (`Psi_{d,k}^\infty = (\min_{p\in\Delta} p^\top M_{d,k}^\infty p)^{-1}`).
1. **Exact `C_7 (d=2, k=1)` global minimizer (`KKT_gap = 2.78e-16`, `n_cross = 0`):** $\Psi_{2,1}^\infty(C_7) = 7 + \vartheta_7 = 10.31766721$ consists of 8 isolated vertices (weight `1.0` each) plus **one** $P_4$ fiber at $z=3$ with exact closed-form weights
   $$f_3 = \left(\frac{1}{1+u_1-u_1^2},\; \frac{1-u_1}{1+u_1-u_1^2},\; \frac{1-u_1}{1+u_1-u_1^2},\; \frac{1}{1+u_1-u_1^2}\right) = (0.801938,\; 0.356896,\; 0.356896,\; 0.801938),$$
   whose sum equals **$\vartheta_7 - 1 = 2.3176672073940954$** (`err = 4.44e-16`)! **Structural revelation:** $p_1$ on $C_7$ is literally **`{0} ⊔ P_4`**, which is why $S(p_1) = [1] \oplus S_3$ has eigenvalues $\{1, 1, 0.918040, 0.356896, 0.042731\}$ and $M(p_1) = 2$! (On `P_4`: `H_gap = 0.470060`, `D_spec = 0.250658`, `deph = 0.219402`.)
2. **Exact Zero-Remainder `S_z` Entropy Identity (`Thm T2-M`):** At **any** cross-fiber-free global minimizer $p(x, z) = w_z p_z(x)$ of $M_{d,k}^\infty$ (so $K_{u_1}^{\otimes(d-k)} f_z \equiv 1$ on $\operatorname{supp}(p_z)$ with $f_z = w_z \Psi_{d,k}^\infty p_z \in [0, 1]$), let $S_z := w_z \Psi_{d,k}^\infty D_{p_z}^{1/2} K_{u_1}^{\otimes(d-k)} D_{p_z}^{1/2} \succeq 0$ and $\tilde{S} := \bigoplus_z S_z$, $\tilde{\rho} := \tilde{S}/\Psi_{d,k}^\infty$. Then $\operatorname{tr}(\tilde{S}) = \sum_z \operatorname{tr}(S_z) = \Psi_{d,k}^\infty(C_7)$, $\lambda_{\max}(\tilde{S}) = 1$, $\operatorname{diag}(\tilde{\rho}) = p$, and the $H(p_Z)$ terms **cancel identically**:
   $$\boxed{H(p) - \ln\Psi_{d,k}^\infty(C_7) = H_Q(X' \mid X, Z) - \mu_{\mathrm{fib}}\ln\frac{1}{u_1} = D(\tilde{\rho} \,\|\, \Delta(\tilde{\rho})) + \frac{\operatorname{tr}(-\tilde{S}\ln\tilde{S})}{\Psi_{d,k}^\infty} \le (d-k)\big(h_2(\varepsilon_{\mathrm{fib}}) + \varepsilon_{\mathrm{fib}}\ln(2u_1)\big).}$$
   *(Verified at `C_7 (d=2, k=1)`: `w_3 = (vt_7-1)/(7+vt_7) = 0.224631`, `H(p) - ln(7+vt_7) = w_3 * 0.470060 = 0.105590`. On `C_7 (d=3, k=1)` local solve reached `Psi = 33.421428, n_cross = 0, KKT_gap = 9.71e-11`, confirming cross-fiber-free minimizers persist, though global optimum `34.598` exceeds this local min!)*

---

## 2. Mechanism `T2-1` — Escape-Cone $C_{1,1,1}$ Spectral Isolation & Perturbed Radon Anti-Concentration

- **Exact scope tag:** `Unrestricted Theta(C_7) < vartheta` (Paradox 1 + keying-invariant repaired FLT `T4-1` Case B).
- **Broken closed Bucket(s) & hidden assumption(s):**
  > *Breaks **Bucket 22/50** (single-copy signed Galois-orbit duals), **`Thm Gamma-2`** (`round7_galois.md` per-orbit CP Delsarte ghost, which tests CP per orbit rather than physical-space nonnegativity $p \ge 0$ in 1D Radon projections), and Move 31B's killed **`E_add` / `R_{U^3}`** metrics (killed by `C_5^4` nonlinear keying), replacing them with the 100% keying-invariant `Thm T2-C0` magnitude-cone ceilings and exact perturbed Radon bounds on $\mathcal{F}_n(\delta_n)$.*

### 2.1 Exact Equations
Assume $\Theta(C_7) = \vartheta_7$, so there exist independent sets $I_n \subseteq C_7^{\boxtimes n}$ of size $M_n = \vartheta_7^{n - \delta_n n}$ ($\delta_n \to 0^+$), with $p_I := \frac{1}{M_n}\mathbf{1}_{I_n} \in \mathcal{F}_n(\delta_n)$. By Move 31B's exact `(vt_7/7)^n`-corrected Step-3 identity:
$$\sum_{v \in B_0^{(n)}\setminus\{0\}} \tilde{\lambda}^{\otimes n}(v)\,|\widehat{p_I}(v)|^2 = \frac{\vartheta_7^n - M_n}{M_n} = e^{n\delta_n\ln\vartheta_7} - 1, \qquad \tilde{\lambda} = [1, 0.801938, 0.356896, 0, 0, 0.356896, 0.801938].$$
Hence for **every** $\xi \in \mathbb{Z}_7^n \setminus \{0\}$ and **every** $k \in \{1, 2, 3\}$ such that $k\xi \in B_0^{(n)} \setminus \{0\}$, the 1D Radon projection $p_\xi(t) = |I_n \cap \{\xi\cdot x = t\}|/|I_n|$ satisfies the **exact, keying-invariant perturbation bound**:
$$\boxed{\big|\widehat{p_\xi}(k)\big| = \big|\widehat{p_I}(k\xi)\big| \;\le\; \sqrt{\frac{e^{n\delta_n\ln\vartheta_7} - 1}{\tilde{\lambda}^{\otimes n}(k\xi)}} =: \eta_k(\xi; \delta_n).}$$
Coupling this with the exact 1D duals of `Thm T2-C0` (dual multiplier $y_k$ on $|\widehat{p_\xi}(k)| \le \eta_k$) yields an **all-$n$ spectral isolation dichotomy** for any surviving high-Fourier witness $|\widehat{p_I}(\xi)|^2 \ge \gamma$:
1. **Low-weight non-escape cones ($C_{0,0,1}, C_{1,0,1}, C_{0,1,1}$ with $\tilde{\lambda}(k\xi) \gg e^{n\delta_n\ln\vartheta_7}-1$):** $|\widehat{p_I}(\xi)|^2$ is **rigorously bounded** by $0.307979 + O(\eta_1 + \eta_2)$ on $C_{0,0,1}$, $0.478894 + O(\eta_2)$ on $C_{1,0,1}$, and $0.643104 + O(\eta_3)$ on $C_{0,1,1}$!
2. **Escape cone $C_{1,1,1}$ ($\epsilon_1 = \epsilon_2 = \epsilon_3 = 1$):** Any mode with $|\widehat{p_I}(\xi)|^2 > 0.643104 + o(1)$ (and low-weight $k\xi$) **must** live in $C_{1,1,1}$ — or else in the ultra-high-weight tail where $\tilde{\lambda}(k\xi) \le e^{n\delta_n\ln\vartheta_7} - 1$!
3. **Target `S1` closure (no $\delta_n$):** Restricting to $\mathcal{P}_n(C_7)$, test whether **every** $p \in \mathcal{P}_n(C_7)$ satisfies a **Radon-coupled 1D + coset floor**: whenever $\max_{\xi \in C_{1,1,1}} |\widehat{p}(\xi)|^2 \ge 1 - \tau$ (approaching `H_3`), the hyperplane slices $I_n \cap \{\xi\cdot x = t\}$ concentrate onto a proper subset of $\mathbb{Z}_7$, forcing non-trivial `1D` affine coset structure or a contradiction with `edge_zero` infeasibility on $\mathcal{P}_n(C_7)$.

### 2.2 Calibration Check (`C_5^2 G1`, `C_5^4` Keyed-Flat + **5 New Slope-Keyed Variants!**, `W32.3`, `G_27`)
- **`C_5^2 I_5` (`G1`):** $\xi = (2, -1) \in C_{1,1}$ gives $|\widehat{p}(\xi)|^2 = 1.000000$, `1D = 5/5`. **PASS.**
- **`C_5^4` nonlinear keyed-flat AND 5 new twisted variants tested live (local Mac, `< 1 s`, all `indep = True, M = 25`):**
  - `C5_4_linear`, `C5_4_kf` (quadratic shift), `C5_4_slope_3_2` (slope `2` on 3 fibers, `3` on 2 fibers!), `C5_4_2slope_shift`, `C5_4_randshift`, `C5_4_nonpar_shift`, `C5_4_slope_nonpar`: **ALL 7/7 give `max |phat|^2 = 1.000000` AND `max 1D = 5/5 (1.0000)`!** *(Why: in every block-fibered `C_5^4`, the base projection pins $\xi = (2, -1, 0, 0)$ with $|\widehat{p}(\xi)|^2 = 1.0$!)*
- **`W32.3` ($\overline{C_7}$):** `Thm T2-C0` operates on $\mathcal{P}_n(C_7)$ (`B_0` of $C_7$), not $\overline{C_7}$ (whose Lovász matrix uses two distinct orbit weights for distances $2, 3$); no conflict with $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. **PASS.**
- **Haemers `G_27`:** Non-circulant; the exact analog replaces $\mathbb{Z}_7$-characters with the 20D/6D eigenspaces of $A_{G_{27}}$ (eigenvalues $10, 1, -5$), where the zero-eigenvalue space plays the role of $B_0^c$. **Compatible.**

### 2.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local Mac) & `wick` 32c Plan
- **Weakest lemma (`WL-T2-1`):** *"Across pure-kernel independent sets $I_d \subseteq C_7^{\boxtimes d}$ ($d = 2..6$), does the maximizer $\xi^* = \arg\max_{\xi \neq 0} |\widehat{p_I}(\xi)|^2$ (and the bulk of non-DC Parseval energy) lie in $C_{1,1,1}$ vs the bounded cones $C_{0,0,1}/C_{1,0,1}/C_{0,1,1}$? And does a **non-product** `C_5^4` or `C_5^6` optimal independent set exist with `max |phat|^2 < 1` (testing whether `max |phat|^2 = 1` is truly invariant across *all* optimal `C_5^{2k}` codes, not just fibered ones)?"*
  - **`< 10 s` local Mac check:** Exact FFT cone breakdown on `C_7^2 I_{10}, C_7^3 I_{33}, C_7^4 I_{108}` (`N <= 2,401`, pure FFT) checking $(\xi^*, |\widehat{p}(\xi^*)|^2, \text{cone}, \eta_k(\xi^*))$, plus SA search for any non-fibered optimal `C_5^4` ($M=25$) with `max |phat|^2 < 1`.
- **`wick` 32c plan:** Run exact batched $O(N\log N)$ pure-FFT cone-decomposed spectra across `C_7^{5,6}` (from `ShannonC7/`) and `uint8 Z/256Z` bitshift-masked **sampled high-weight $C_{1,1,1}$ vs $C_{0,1,1}/C_{1,0,1}$** Radon histograms on `C_7^{8,9}`, tracking exact $\sum_{\xi\in C} |\widehat{p_I}(\xi)|^2$ and $\max_{\xi\in C} |\widehat{p_I}(\xi)|^2$ separately for all 4 live cones. Also compute the exact `T2-C0` perturbed LP curve $c_{\mathrm{cone}}(\eta_k)$ on $\Delta(\mathbb{Z}_7)$ (`< 1 s`).

---

## 3. Mechanism `T2-2` — Bernstein `G_k` & Quantum–Classical Dephasing Envelope (`S1` + Track M `S6`)

- **Exact scope tag:** `Unrestricted Theta(C_7) < vartheta` (unifies `S1` `||p||_2^2 <= 7^{-2n/3}`, `mu/n`, `F_{u_1^2}`, `edge_zero` infeasibility, and Track M `S6`).
- **Broken closed Bucket(s) & hidden assumption(s):**
  > *Breaks **Bucket 20** (`l_inf`/degree-2 optimal-face collapse), **Bucket 45** (`R_full, R_J, R_2`, single-step SDPI), and Move 31A's **fixed-degree `RLT-3` climb** (`0.824 -> 0.889 -> 0.987`), by replacing finite-level scalar moment relaxations with the **exact, keying-invariant, all-$n$ density operator $\rho_p = S/\vartheta^n$** (`Thm T2-D`) and the **exact Bernstein chain $1 = \overline{G_0} \ge \overline{G_1} = 1 - \mu/n \ge \dots \ge \overline{G_n} = F_0$**, where `edge_zero` corresponds to freezing $\rho_p = I_{\operatorname{supp}(p)}/|I|$.*

### 3.1 Exact Equations & Why `T2-2` Directly Attacks `||p||_2^2 <= 7^{-2n/3}` AND `T2-2a`
From `Thm T2-D` + exact Bernstein expansion:
1. **Two-sided sandwich connecting `mu/n`, `F_n(u_1^2)`, `Delta_spec(p)`, and `F_0(p)` (all $n$, exact!):**
   $$u_1^n + (1 - u_1^n) F_0(p) \;\le\; F_n(u_1^2) = \frac{\operatorname{tr}(S^2)}{\vartheta^n} \;\le\; 1 - (1 - u_1^n)\frac{\mu(p)}{n},$$
   $$\frac{H(p)}{n} - \ln\vartheta = \operatorname{deph}(p) + \Delta_{\mathrm{spec}}(p) \;\ge\; \frac{-\ln F_n(u_1^2)}{n} \;\ge\; \frac{1 - F_n(u_1^2)}{n} \;\ge\; 0.$$
   *(Consequence: **ANY** all-$n$ upper bound $F_n(u_1^2) \le e^{-c n}$ with $c > 0$ — strictly weaker than `F_0 <= 7^{-2n/3}`? No, stronger since $F_0 \le F_n(u_1^2)$! — immediately gives **both** $\mu(p)/n \ge c_{\mu}$ via `T2-2a` **and** `||p||_2^2 <= (e^{-c}/\vartheta)^n` **and** $\Delta_{\mathrm{spec}}(p) \ge c$! Note honestly that on `p_2*`, $F_{u_1^2}^{1/2} = 0.9186$, and on `H_3`, $F_{u_1^2}^{1/3} = 0.9240$, so **we need to test whether `max F_n(u_1^2)^{1/n} <= 1 - c < 1` or whether $\lim_n \max F_n(u_1^2)^{1/n} = 1$**!)*
2. **Exact Spectral-Defect Dichotomy (new target for `S1`!):** Because $\Delta_{\mathrm{spec}}(p) = \frac{1}{n}\mathbb{E}_{i\sim\mu_S}[-\ln\lambda_i(S)]$ is **exact additive** on tensor products, proving
   $$\inf_{p \in \mathcal{P}_n(C_7)} \Big(\operatorname{deph}(p) + \Delta_{\mathrm{spec}}(p)\Big) \ge c > 0 \quad \forall n$$
   is **100% equivalent** to proving $H(p)/n - \ln\vartheta \ge c > 0$ — and splits cleanly into two orthogonal regimes:
   - **High-dephasing regime** (`p_1`: `deph = 0.1533`, `p_2*`: `0.0864`): `S` has large off-diagonal Frobenius energy (`off_F2 = 0.130, 0.148`), bounded away from `I` (`edge_zero` impossible!).
   - **Low-dephasing / spectral regime** (`H_3`: **`deph = 0.0099`**, **`D_spec = 0.0881`**, `m_sub = 0.8083`, `lam2 = 0.9041`): `S` is almost diagonal yet **80.8% of its trace mass sits at eigenvalues $\le 0.9041 < 1$**!
3. **Exact `S` Connection to `edge_zero` Infeasibility (`Move 31A`):** Forcing `edge_zero` (`z_2(0, u) = 0` for `1 <= ||u||_0 <= n`) is literally forcing $\operatorname{off}_F^2(S) = 0$, i.e., **$\operatorname{deph}(p) = 0$ AND $\Delta_{\mathrm{spec}}(p) = 0$** (`M(p) = |supp(p)|`, $S = I_{\operatorname{supp}(p)}$). `Move 31A` proved `RLT-3 + off_F^2 = 0` is already infeasible on `C_7^{2,3,4}`! Adding the **Bernstein inequalities** $\overline{G_k}(p) \in [F_0(p), 1 - \mu(p)/n]$ and exact `G_2` (pair-collision) constraints gives a clean, non-RLT-3-climbing diagnostic for **`min_p (deph(p) + D_spec(p))`** and **`max_p F_n(u_1^2)`**.
4. **Track M (`S6`) Upgrade:** Apply $\Delta_{\mathrm{spec}}(\tilde{S}_z)$ and `deph` directly to the fiber operators $S_z$ (`Thm T2-M`) to test whether proportional-rank $M_{d,k}^\infty$ forces strictly positive fiber spectral defect $\frac{1}{d}\operatorname{tr}(-\tilde{S}\ln\tilde{S})/\Psi_{d,k}^\infty \ge c > 0$ (blocking $\Theta_{\mathrm{mix}}(\theta) \to \vartheta$).

### 3.2 Calibration Check (`C_5^2 G1`, `C_5^4` Keyed-Flat, `W32.3`, `G_27`)
- **`C_5^2 I_5` (`G1`) & `C_5^4` keyed-flat:** $S = I_5, I_{25}$; $\overline{G_k} = 1$ for all $k$; $F_n(u_1^2) = 1$; `deph = D_spec = 0`; `M(p) = 5, 25 = vt_5^n`. **PASS (exact zero everywhere).**
- **`W32.3` ($\overline{C_7}$):** `S` is well-defined using $\overline{C_7}$'s nonnegative two-weight Lovász kernel ($K_{\overline{C_7}} \succeq 0, \ge 0$), keeping $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. **PASS.**
- **Haemers `G_27` (`SRG(27,10,1,5)`, $\vartheta=9, \Theta\le 7$):** Verified live on uniform $p = \mathbf{1}/27 \in \mathcal{P}_1(G_{27})$: $S_{27}$ has eigenvalues `1 (x1), 0.4 (x20), 0 (x6)`; **`H_gap = 1.098612 = deph (0.284132) + D_spec (0.814481)`**, **`F_{u_1^2} = 0.466667`**, **`-ln(F_{u_1^2}) = 0.762140`**, `M/9 = 1/9`! Cleanly separates `G_27` from `C_5`! **PASS.**

### 3.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local Mac) & `wick` 32c Plan
- **Weakest lemma (`WL-T2-2`):** *"Does **$\min_{p \in \mathcal{P}_n(C_7)} \Delta_{\mathrm{spec}}(p)$** stay bounded below by a positive constant (say $\ge 0.088126$ = `H_3`!) for $n = 1..6$, and does **$\max_{p \in \mathcal{P}_n(C_7)} F_n(u_1^2)^{1/n}$** stay strictly below $1$ (say $\le 0.923962$ = `H_3`!) — OR is there a non-tensor 'low-defect' law in $\mathcal{P}_3, \mathcal{P}_4$ achieving `D_spec < 0.088126` or `F_n(u_1^2)^{1/n} > 0.9240`?"*
  - **`< 10 s` local Mac check:** Exact pure-FFT Dykstra PGA on `C_7^2` (`N=49`) and `C_7^3` (`N=343`), directly minimizing **`D_spec(p)`** (matrix-free on `supp(p)` since `supp <= 343`!) and maximizing **`G_2(p)`** and **`F_n(u_1^2)`**, plus evaluating `D_spec`, `deph`, `G_k`, and `lam_2(S)` on `C_7^3 H_3` vs `p_2* ⊗ p_1` vs random `P_3` extreme points!
  - **Honest Track M check:** On `C_7 (d=3, k=1)` and `(d=4, k=2)`, test whether `Psi_{d,k}^\infty` (`34.598` at `(3,1)`, `> 110.069` at `(4,2)`) ever forces cross-fiber active edges (`n_cross > 0`) or stays cross-fiber-free (`Thm T2-M` applicable!).
- **`wick` 32c plan:** On `C_7^{4,5,6}` (`N = 2,401; 16,807; 117,649`), use **all 32 CPU cores** (`CUDA_VISIBLE_DEVICES=""`) with **`uint8 Z/256Z` coordinates + ternary bitshift neighbor LUTs + batched $O(N\log N)$ pure-FFT Dykstra PGA** (zero dense matmul) to:
  1. Compute exact **Bernstein curves $\overline{G_0}, \dots, \overline{G_n}$** and **spectral moments $\operatorname{tr}(S^r)/\vartheta^n$** (`r = 2, 3, 4, 8`) on `C_7^{4,5,6}` extremal laws, hunting for any non-tensor law beating `H_3` on `D_spec` or `F_n(u_1^2)^{1/n}` (and specifically verifying `H_3^2` at `n=6`!).
  2. Test `S`-spectrum (`D_spec, deph, M(p), tr(S^r)`) on **Track M** minimizers at `(d, k) = (3, 1), (4, 2), (5, 2), (5, 3)` using sparse `uint8` fiber-partitioned Lanczos.
  3. **Important anti-trap follow-up:** Directly test `F_n(u_1^2)` and `G_k` on the **exact flat-corner sets** `C_7^{2..6}` (where `S_I = I_{M_n}` trivially) vs their **1-step `K_{u_1}`-smoothed** laws $\tilde{p}_I := \frac{\vartheta^n}{7^n} K_{u_1}^{\otimes n} p_I \in \mathcal{P}_n(C_7)$? *(Wait: **stop and check that!** Because $K_{u_1}^{\otimes n} \ge 0$ entrywise and kills $B_0^c$, for **ANY** $p_I \in \mathcal{F}_n(\delta_n)$, **$q_I := \frac{\vartheta^n}{7^n} K_{u_1}^{\otimes n} p_I$ IS AN EXACT MEMBER OF $\mathcal{P}_n(C_7)$** — wait, no, its Fourier modes are $\lambda_\xi \hat{p}_I(\xi)$, which is $0$ outside $B_0$ and **nonzero** inside $B_0$, so it's the *opposite* complement! Instead, testing `p_I` shifted/projected onto $\mathcal{P}_n(C_7)$ via **exact pure-FFT Dykstra PGA** gives a genuine `||q - p_I||_2` distance-to-$\mathcal{P}_n$ invariant worth measuring on `C_7^{2..6}` vs `C_5^4` keyed-flat!)*

---

## 4. Prior-Art Search Log (`AGENTS.md` Rule 2)

All queries executed with `PYTHONDONTWRITEBYTECODE=1 python3 -B`:
- `scripts/atlas_query.py --search "Markoff Markov reversible self coupling purity spectral gap component"` → `0` bucket(s), `0` open seam(s).
- `scripts/atlas_query.py --search "Track M proportional rank mixed kernel L_u1 Q_C7"` → `0` bucket(s), `0` open seam(s).
- `scripts/atlas_query.py --search "keying invariant affine coset max phat Fourier"` → `0` bucket(s), `0` open seam(s).
- `scripts/atlas_query.py --search "Bernstein dephasing Schur Horn von Neumann Radon magnitude cone"` → `0` bucket(s), `0` open seam(s).
- `scripts/archive_search.py "track M proportional rank mixed kernel L_u1 Q_C7"` → `2026-12-18_c1-sp-stress-test/README.md`, `docs/archive/PLAN_2026-12-18.md`, `2026-12-23_adversarial-theoretical-synthesis/memos/02_T2_analytic_entropic.md` (exact `M_{d,k}(\beta)` definition read & cited; no `Thm T2-M` or exact `P_4` fiber formula found).
- `scripts/archive_search.py "reversible Markov coupling S multiplicity M(p) F_u1sq"` → `Convocation 7` `T2-2a` & `Move 31C` (cited; `Thm T2-D` dephasing split & `D_spec` additivity are new).
- `scripts/archive_search.py "FLT T4-1 edge_zero max phat affine coset keying"` → `Move 31A/B` & `Convocation 8` brief (cited; `C_5^4` slope-keyed invariance check is new).
- `scripts/archive_search.py "Bernstein polynomial G_k K_s dephasing Schur Horn von Neumann S"` → unrelated matrix-Bernstein / Schur-complement hits in `gen9/gen13/gen24` (zero hits on Bernstein `G_k` of $F_n(s)$ or $\rho_p = S/\vartheta^n$ dephasing split).
- `scripts/archive_search.py "magnitude cone C_111 Radon projection q-gon conv u_1"` → `round7_galois.md` `Thm Gamma-2` (per-orbit CP Delsarte ghost — explicitly cited and escaped by `T2-1` in §2!) and Stage 21/27 Radon hits (zero hits on regular-$q$-gon $\widehat{p}(\xi)$ theorem or 8-cone $C_{\epsilon_1,\epsilon_2,\epsilon_3}$ ceilings).
