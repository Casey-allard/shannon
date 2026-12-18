# Generation 9 Phase A Proposal (`@theorist-fourier`)

**Target:** Attacking the Lovász bound $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ on $\Theta_{\mathrm{lin}}(C_7)$ via:
- **Front A (`Thm G29`):** Exact $\mathbb{Z}[\alpha]$ dual-energy obstructions, a **new 3-line Universal Hölder–Galois Active-Vector Floor**, and full 190-orbit cyclic MacWilliams LP bounds on the unique small-dimension bottleneck convergent **$(13, 8)$** ($7^{8/13} = 3.311771$, the unique record rate below $\log_7\vartheta(C_7) = 0.61629870$ for $5 < n < 86$).
- **Front B (`Thm G30`):** **100% exhaustive certification** of ALL $40{,}353{,}607$ systematic $(6, 3)$ linear independent sets in $\mathbb{F}_7^6$ (`12,413` $B_3$-orbits), **disproving** Gen 8 `Thm G27(d)`'s empirical `0.853356` ($C_7[K_{49}]$) conjecture via ONE unique sporadic formally self-dual $|E|=298$ extremal spectrum at $\vartheta = 3.3877563362$, while **rigorously proving** the true universal $(6, 3)$ ceiling **`0.87138357 < 1`** (forcing zero $(6, 3)$ subcodes in any $(13, 8)$ code and $o(n)$ disjoint $(6, 3)$ subcodes in any near-Lovász linear sequence).

All calculations and assertions are verified by [verify_gen9_phase_a.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/fourier/verify_gen9_phase_a.py) (exit 0 in `1.78s`).

---

## 1. Front A — Theorem G29: Decisive `(13, 8)` Dual-Energy Obstructions, Universal Hölder–Galois Active-Vector Floor, & MacWilliams Bounds

### Notation & Exact $\mathbb{Q}(\alpha)$ Setup
Let $\alpha_j = \frac{1}{2\cos((2j-1)\pi/7)}$ ($j = 1, 2, 3$) be the three real roots of $\alpha^3 - 2\alpha^2 - \alpha + 1 = 0$:
$$\alpha_1 \approx 0.5549581321, \qquad \alpha_2 \approx 2.2469796037, \qquad \alpha_3 \approx -0.8019377358.$$
The Lovász dual weights are $\gamma_1(\alpha) = 2\alpha - \alpha^2$ and $\gamma_2(\alpha) = -1 + 3\alpha - \alpha^2$, with exact Galois conjugates:
- $\sigma_1$: $\gamma_1 = 0.8019377358$, $\gamma_2 = 0.3568958679$;
- $\sigma_2$: $\sigma_2(\gamma_1) = -\alpha_1 = -0.5549581321 < 0$, $\sigma_2(\gamma_2) = 1 - \alpha_1^2 = +0.6920214716 \in (0, 1)$;
- $\sigma_3$: $\sigma_3(\gamma_1) = -\alpha_2 = -2.2469796037$, $\sigma_3(\gamma_2) = -4.0489173395$.

For any linear independent set $V_n = W_r^\perp \le \mathbb{F}_7^n$ of dimension $k = n - r$, Poisson summation (`Thm G11`) gives the exact identity in $\mathbb{Q}(\alpha)$:
$$1 + c(W_r) \;:=\; 1 + \sum_{w \in (W_r \setminus \{0\}) \cap \mathcal{A}_n} \gamma_1^{n_1(w)} \gamma_2^{n_2(w)} \;=\; \frac{7^r}{(1 + 2\alpha_1)^n} \;=\; \frac{\vartheta(C_7)^n}{7^{n-r}} \;=\; \rho(V_n)^{-1}, \tag{1}$$
where $\mathcal{A}_n = \{0, \pm 1, \pm 2\}^n$ is the active set and $n_j(w) = |\{i : w_i \equiv \pm j \pmod 7\}|$.

---

### Theorem G29(a) (Exact `(13, 8)` $\mathbb{Z}[\alpha]$ Target & Forbidden Active Spectrum)
*Let $V_{13} = W_5^\perp \le \mathbb{F}_7^{13}$ be any $(13, 8)$ linear independent set of $C_7^{\boxtimes 13}$ ($7^{8/13} = 3.31177126$, $\rho(V_{13}) = 0.97714195$). Then:*
1. **Exact algebraic dual energy:** With $\pi = 1 + 2\alpha$ and unit $u = \pi^3 / 7 = -1 + 2\alpha + 4\alpha^2$ ($u^{-1} = -9 + 22\alpha - 8\alpha^2$),
   $$1 + c(W_5) \;=\; u^{-5}\pi^2 \;=\; -3{,}567{,}313 + 8{,}015{,}682\,\alpha - 2{,}860{,}764\,\alpha^2 \;\in\; \mathbb{Z}[\alpha],$$
   with exact real value **$c(W_5) = 0.0233927633$** *(correcting the `#117` estimate `0.02282`)*, $\sigma_2(c(W_5)) = -0.99999595$, and $\sigma_3(c(W_5)) = -11{,}835{,}161.02$.
2. **Sharp active-vector exclusions (`42/189` cyclic classes forbidden):** Because every active $w \in (W_5 \setminus \{0\}) \cap \mathcal{A}_{13}$ pairs with $-w$ (contributing $2\gamma_1^{n_1}\gamma_2^{n_2} \le c(W_5)$) and $W_5$ is $\mathbb{F}_7^*$-invariant:
   - $2\gamma_1^{13} = 0.112841 > c(W_5) \implies W_5 \cap \{0, \pm 1\}^{13} = \{0\}$, AND **$n_1(w) \ge 1$** for every active $w$ (else $3w$ has $n_2(3w) = 0$, $n_1(3w) = n_2(w) \le 13$, giving $2\gamma_1^{n_2(w)} \ge 2\gamma_1^{13} > c(W_5)$).
   - $2\gamma_1^{12}\gamma_2 = 0.050219 > c(W_5) \implies$ **$n_2(w) \ge 2$** for every active $w$.
   - Consequently, **every active $\mathbb{F}_7^*$-line $\mathbb{F}_7^* w \subset W_5$ contains exactly ONE active antipodal pair $\pm w$** (both $2w$ and $3w$ contain $\pm 3$).
   - Only **49** $(n_1, n_2)$ types satisfy $2\gamma_1^{n_1}\gamma_2^{n_2} \le c(W_5)$ with $n_1 \ge 1, n_2 \ge 2$:
     - At $n_2 = 2$: unique allowed type $(n_0, n_1, n_2) = (0, 11, 2)$ ($2\gamma_1^{11}\gamma_2^2 = 0.022473$, at most 1 antipodal pair).
     - At $n_2 = 3$: $n_1 \ge 7$ ($\mathrm{wt}(w) \ge 10$).
     - At $n_2 = 4$: $n_1 \ge 2$ ($\mathrm{wt}(w) \ge 6$, since $2\gamma_1\gamma_2^4 = 0.02602 > c(W_5)$).
     - At $n_2 \ge 5$: $n_1 \ge 1$ ($\mathrm{wt}(w) \ge 6$).
   - Therefore, the minimum Hamming weight of any active dual codeword satisfies **$d_{\mathrm{act}}(W_5) \ge 6$**.

---

### Theorem G29(b) (Universal 3-Line Hölder–Galois Active-Vector Floor — Tier 2 Asymptotic Structural Theorem)
*Let $V_n = W_r^\perp \le \mathbb{F}_7^n$ be ANY linear independent set of $C_7^{\boxtimes n}$ with dual energy $c(W_r) = \frac{\vartheta(C_7)^n}{7^{n-r}} - 1 > 0$ and $\frac{7^r}{(1 + 2\alpha_2)^n} < 1$ (which holds for every $r/n < \log_7(1 + 2\alpha_2) = 0.876867$, i.e. $k/n > 0.123133$). Let $M_{\mathrm{odd}}(W_r) := |\{w \in (W_r \setminus \{0\}) \cap \mathcal{A}_n : n_1(w) \text{ is odd}\}|$. Define*
$$\theta \;:=\; \frac{\ln(1 / (1 - \alpha_1^2))}{\ln(1 / \gamma_2)} \;\approx\; 0.35730764 \in (0, 1), \qquad C_G \;:=\; \left(\frac{\gamma_1^\theta}{\alpha_1}\right)^{\frac{1}{1-\theta}} \;\approx\; \mathbf{2.21118987}.$$
*Then:*
$$|(W_r \setminus \{0\}) \cap \mathcal{A}_n| \;\ge\; M_{\mathrm{odd}}(W_r) \;\ge\; C_G \cdot \frac{\left(1 - \frac{7^r}{(1 + 2\alpha_2)^n}\right)^{\frac{1}{1 - \theta}}}{c(W_r)^{\frac{\theta}{1 - \theta}}} \;\approx\; \mathbf{2.211190} \cdot \frac{\left(1 - \frac{7^r}{(5.493959)^n}\right)^{1.555955}}{c(W_r)^{0.555955}}. \tag{2}$$

#### Complete 3-Line Proof
1. **Apply $\sigma_2$ to (1):** Since $\sigma_2(\gamma_1) = -\alpha_1 < 0$ and $\sigma_2(\gamma_2) = 1 - \alpha_1^2 > 0$, even-$n_1$ active terms are positive and odd-$n_1$ active terms are negative. Dropping the non-negative even-$n_1$ sum gives
   $$\sum_{w \in \mathcal{A}_n^{\mathrm{odd}}(W_r)} \alpha_1^{n_1(w)} (1 - \alpha_1^2)^{n_2(w)} \;\ge\; 1 - \frac{7^r}{(1 + 2\alpha_2)^n}.$$
2. **Pointwise bound via $\theta$:** By definition $(1 - \alpha_1^2) = \gamma_2^\theta$, and $\frac{\alpha_1}{\gamma_1^\theta} = 0.60049794 < 1$. Since every $w \in \mathcal{A}_n^{\mathrm{odd}}(W_r)$ has $n_1(w) \ge 1$, writing $p(w) := \gamma_1^{n_1(w)} \gamma_2^{n_2(w)} > 0$:
   $$\alpha_1^{n_1(w)}(1 - \alpha_1^2)^{n_2(w)} \;=\; \left(\frac{\alpha_1}{\gamma_1^\theta}\right)^{n_1(w)} p(w)^\theta \;\le\; \frac{\alpha_1}{\gamma_1^\theta}\, p(w)^\theta.$$
3. **Hölder's inequality** (exponents $1/\theta$ and $1/(1-\theta)$) plus $\sum_{w \in \mathcal{A}_n^{\mathrm{odd}}(W_r)} p(w) \le c(W_r)$:
   $$1 - \frac{7^r}{(1 + 2\alpha_2)^n} \;\le\; \frac{\alpha_1}{\gamma_1^\theta} \sum_{w \in \mathcal{A}_n^{\mathrm{odd}}(W_r)} p(w)^\theta \;\le\; \frac{\alpha_1}{\gamma_1^\theta}\, M_{\mathrm{odd}}(W_r)^{1 - \theta}\, c(W_r)^\theta.$$
Rearranging yields (2). $\blacksquare$

#### Quantitative & Asymptotic Consequences
- **On `(13, 8)`:** Closed-form (2) gives $M_{\mathrm{odd}}(W_5) \ge 17.8378 \implies \mathbf{\ge 18}$ odd-$n_1$ active vectors (**9x sharper** than Gen 7 `Thm G24'` Bose–Burton's $\ge 2$!).
- **On `(18, 11)`** ($7^{11/18} = 3.284345$, $c(W_7) = 0.19925717$): $M_{\mathrm{odd}}(W_7) \ge 5.4215 \implies \ge 6$ odd-$n_1$ active vectors.
- **On `(86, 53)`** (next record convergent below $\log_7\vartheta(C_7)$, $c(W_{33}) = 0.00328983$): $M_{\mathrm{odd}}(W_{33}) \ge 53.07 \implies \ge 54$ odd-$n_1$ active vectors.
- **Asymptotic divergence as $\rho_n \to 1$:** For any sequence of linear independent sets with $\rho_n = |V_n|/\vartheta(C_7)^n \to 1$, we have $7^r/(1 + 2\alpha_2)^n = 7^{-(0.49314 + o(1))n} \to 0$, hence
  $$|(W_r \setminus \{0\}) \cap \mathcal{A}_n| \;\ge\; M_{\mathrm{odd}}(W_r) \;=\; \Omega\!\left((1 - \rho_n)^{-0.555955}\right) \;\to\; \infty.$$

---

### Theorem G29(c) (Exact 3-Equation Galois LP & Full 190-Orbit Cyclic MacWilliams LP on `(13, 8)`)
*For any $(13, 8)$ linear independent set $V_{13} = W_5^\perp$ of $C_7^{\boxtimes 13}$:*
1. **Exact 3-equation Galois LP** over the 49 allowed $(n_1, n_2)$ active types ($n_1 \ge 1, n_2 \ge 2$) subject to $(\sigma_1, \sigma_2, \sigma_3)$ gives
   $$|(W_5 \setminus \{0\}) \cap \mathcal{A}_{13}| \;\ge\; 18.7299 \;\implies\; \mathbf{\ge 20\text{ active vectors (}\ge 10\text{ active }\mathbb{F}_7^*\text{-lines)}}.$$
2. **Full 190-orbit cyclic MacWilliams LP** over all 190 cyclic weight-composition classes of $\mathbb{F}_7^{13}$, enforcing the 42 forbidden dual classes of `Thm G29(a)` and the primal constraints ($V_{13} \cap \{0,\pm 1\}^{13} = \{0\}$ and $d(V_{13}) \ge 3$ from `Thm G27(a3)'` excluding all $(2, 1)$ subcodes):
   - Tightly brackets the active dual count inside **$[20, 282]$** (LP range $[18.7299, 282.0667]$, matching the 3-equation Galois LP lower bound to 6 digits!);
   - Proves **`d(W_5) >= 9` is LP-INFEASIBLE**, hence **$d(W_5) \le 8$** — strictly beating the Singleton bound $d(W_5) \le 13 - 5 + 1 = 9$!
3. **Exact Dual Optimization Equivalence & 3,124-Row Speedup:** By `Thm G11`, $V_{13} = W_5^\perp$ is an independent set of $C_7^{\boxtimes 13}$ **if and only if** $c(W_5) = 0.0233927633$ (the exact global minimum of $c(W_5)$ over ALL 5-dimensional subspaces of $\mathbb{F}_7^{13}$, since any edge in $V_{13}$ adds $\ge 2\alpha_1^k > 0$ to $\sum_{x \in V_{13}} \psi_1(x)$!). In systematic form $W_5 = [I_5 \mid P]$ ($P \in \mathbb{F}_7^{5 \times 8}$), ONLY the $5^5 - 1 = \mathbf{3{,}124}$ combinations with coefficients in $\{0, \pm 1, \pm 2\}^5$ (not $16{,}806$) can ever be active.
   - *First-moment diagnostic:* The naïve Poisson estimate for $(13, 8)$ is $\binom{13}{5}_7 \exp(-(3^{13}-1)/(2\cdot 7^5)) \approx 6.37\times 10^{33}\cdot e^{-47.43} \approx 1.6\times 10^{13}$ — large enough that a deep search (`G9-F1`) is genuinely essential to decide whether $(13, 8)$ exists or is obstructed by linear correlations!
   - *Initial 15-restart SA benchmark* (6,000 steps in `0.2s`): stalled at $c(W_5) = 0.335028$ (`14.32x` above target; earlier 30-restart greedy reached `0.2070`, `8.85x` above target).

---

## 2. Front B — Theorem G30: 100% Exhaustive `(6, 3)` Classification, Disproof of `0.853356`, & True Universal Ceiling `0.87138357 < 1`

### Theorem G30(a) (Complete Exhaustive Classification of All `(6, 3)` Linear Independent Sets in $\mathbb{F}_7^6$)
*Every 3-dimensional linear independent set $D \le \mathbb{F}_7^6$ of $C_7^{\boxtimes 6}$ is coordinate-permutation equivalent to systematic form $G = [I_3 \mid P]$ ($P \in \mathbb{F}_7^{3 \times 3}$, $7^9 = 40{,}353{,}607$ total matrices), and $D$ is an independent set if and only if $xP \notin \{0, \pm 1\}^3$ for all 13 nonzero antipodal pairs $x \in \{0, \pm 1\}^3$. Under the automorphism action $B_3^{\mathrm{row}} \times B_3^{\mathrm{col}}$ ($B_3 = \{\pm 1\}^3 \rtimes S_3$), 100% of all $(6, 3)$ linear independent sets partition into **exactly `12,413` unique orbits** with the following complete Lovász quotient census ($H_D = C_7^{\boxtimes 6} / D$ on $343$ vertices):*

| Class | Orbits | Share | Certification Method | $\vartheta(H_D)$ | $\rho_6(D) = \frac{7^3\vartheta(H_D)}{\vartheta(C_7)^6}$ |
|---|---:|---:|---|---:|---:|
| $H_D \cong K_{343}$ | `1,611` | `12.98%` | Exact edge count $|E| = 342$ | $1.0000000000$ | $0.2572155727$ |
| $H_D \supseteq C_7[K_{49}]$ | `10,785` | `86.88%` | Analytic witness $\ell \in \mathbb{F}_7^3\setminus\{0\}$ with $\ell(N(H_D)) \subseteq \{\pm 2, \pm 3\}$ | $\le \vartheta(C_7) = 3.3176672074$ | $\le 0.8533555519$ |
| Sporadic $|E|=306$ | `6` | `0.05%` | Exact Abelian Cayley Lovász LP | $3.01451351$ | $0.77537988$ |
| **Sporadic $|E|=298$ (Unique Extremum)** | **`11`** | **`0.09%`** | **Exact Abelian Cayley Lovász LP (1 unique complement spectrum!)** | **`3.3877563362`** | **`0.8713835669`** |
| **TOTAL (100% of $\mathbb{F}_7^6$)** | **`12,413`** | **`100%`** | **Complete Exhaustive Proof (`1.56s`)** | **$\le 3.3877563362$** | **$\mathbf{\le 0.87138357 < 1}$** |

#### Disproof of Gen 8's `0.853356` Empirical Conjecture & Anatomy of the Unique Extremum
- Gen 8 `Thm G27(d)` conjectured from 500 random samples that $C_7[K_{49}]$ ($\rho_6 = 0.85335555$) was the global $(6, 3)$ ceiling. That conjecture is **FALSE**: all `11` sporadic $|E|=298$ representatives share a single complement spectrum and attain $\vartheta(H_D) = \mathbf{3.3877563362} > \vartheta(C_7)$ ($\rho_6 = \mathbf{0.8713835669}$).
- Canonical representative:
  $$P_{\mathrm{sp}} \;=\; \begin{pmatrix} 0 & 1 & 2 \\ 2 & 1 & 0 \\ 3 & 4 & 3 \end{pmatrix}, \qquad d(D_{\mathrm{sp}}) = d(D_{\mathrm{sp}}^\perp) = 3.$$
- Remarkably, $D_{\mathrm{sp}}$ is **formally self-dual** — both $D_{\mathrm{sp}}$ and $D_{\mathrm{sp}}^\perp$ have identical Hamming weight distribution `{(3: 12), (4: 54), (5: 144), (6: 132)}` — its quotient complement $\overline{H_{D_{\mathrm{sp}}}}$ is a 44-regular Cayley graph on $\mathbb{F}_7^3$ containing **zero** $\mathbb{F}_7^*$-lines, and it exhibits strict Schrijver separation: $\vartheta'(H_{D_{\mathrm{sp}}}) = \mathbf{3.3653863896}$ ($\rho_6' = 0.86562967$).

### Theorem G30(b) (Unconditional `(6, 3)` Subcode Exclusion & Asymptotic Disjoint-Block Penalty)
*Combine `Thm G30(a)` with `Thm G27(a)` (Zero-Loss Complete-Quotient Contraction) and Lovász multiplicativity:*
1. **Exponential penalty per disjoint $(6, 3)$ subcode:** If a linear independent set $V_n \le \mathbb{F}_7^n$ of $C_7^{\boxtimes n}$ contains $m$ pairwise support-disjoint $(6, 3)$ subcodes, then
   $$\rho(V_n) \;=\; \frac{|V_n|}{\vartheta(C_7)^n} \;\le\; \left(\max_{D\text{ is }(6,3)} \frac{7^3\vartheta(H_D)}{\vartheta(C_7)^6}\right)^m \;=\; (\mathbf{0.87138357})^m.$$
2. **Immediate finite-$n$ exclusions:**
   - **NO $(13, 8)$ linear independent set can contain ANY $(6, 3)$ subcode on any 6 coordinates** (since $\rho(V_{13}) = 0.977142 > 0.871384$).
   - **NO $(18, 11)$ linear independent set can contain 2 disjoint $(6, 3)$ subcodes** (since $\rho(V_{18}) = 0.833849 > 0.871384^2 = 0.759309$).
3. **Asymptotic Tier 2 structural theorem:** Every near-Lovász sequence of linear independent sets $V_n \le \mathbb{F}_7^n$ with $|V_n| = (\vartheta(C_7) - o(1))^n$ contains at most **$o(n)$** pairwise support-disjoint $(6, 3)$ subcodes (and **zero** once $\rho(V_n) > 0.871384$).

---

## 3. Mandatory Sanity Gates (Zero False Refutations)

| Gate | Behavior of `Thm G29` & `Thm G30` | Status |
|---|---|---|
| **$C_5^{\boxtimes 2m}$ ($\Theta(C_5) = \sqrt{5}$)** | On $C_5$, $1 + 2\alpha_{5,2} = -\sqrt{5}$, so for the optimal $(2m, m)$ code, $5^m / (1 + 2\alpha_{5,2})^{2m} = 5^m / 5^m = \mathbf{1}$ identically! Thus the numerator of `Thm G29(b)` vanishes ($1 - 1 = 0$), matching $c(W_m) = 0$ with zero contradiction! By contrast, $C_7$'s cubic irrationality gives $7^r / (1 + 2\alpha_2)^n \approx 7^{-0.493 n} \to 0$. | **PASS** |
| **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$ ($\Theta = 7$)** | `Thm G29` & `Thm G30` apply strictly to linear independent sets of $C_7^{\boxtimes n}$ (single-factor $\gamma_1, \gamma_2$), not mixed products $C_7 \boxtimes C_7^c$ whose Lovász dual weights are rational ($7$ kills the cubic Galois defect). | **PASS** |
| **$V_5$ (`(5, 2)`) & $V_{10}$ (`(10, 4)`)** | Verified directly: on $V_5$, $c(W_3) = 7.2029$, `Thm G29(b)` gives $M_{\mathrm{odd}} \ge 0.6606 \implies \ge 2$ vs actual $M_{\mathrm{odd}} = 28$ ($M_{\mathrm{tot}} = 54$). On $D_{\mathrm{sp}}$ (`(6, 3)`), LB $= 1.2025 \implies \ge 2$ vs actual $M_{\mathrm{odd}} = 26$ ($M_{\mathrm{tot}} = 42$). | **PASS** |
| **$\Theta(C_7^c) \ge 2.0367$, $\Theta(C_7) \ge 3.2588$** | Both `Thm G29` (linear codes with $c(W_r) > 0$) and `Thm G30` (subcodes of $(6, 3)$) are fully compatible with $U_{8,2}$ and the non-linear Polak–Schrijver $S_5$ (`367`, rate $3.2588$). | **PASS** |

---

## 4. Concrete Numerical & Computational Probes for `@oracle-coder` (Gen 9 Phase B)

1. **`G9-F1` — Decisive `(13, 8)` (and `(18, 11)`) Dual Search & Exact Integer MacWilliams MILP:**
   - **Search:** Exploit the exact **3,124-row** dual $W_5 = [I_5 \mid P]$ evaluation (where $V_{13}$ is independent $\iff c(W_5) = 0.0233927633$) with compiled C / Numba / Tabu / Parallel Tempering SA + `Thm G29(a),(c)` structural filters ($n_1 \ge 1, n_2 \ge 2, d_{\mathrm{act}}(W_5) \ge 6, d(W_5) \le 8$, zero $(2,1)$ and zero $(6,3)$ subcodes in $V_{13}$). Target: either discover a **world-record** $(13, 8)$ code ($7^{8/13} = 3.311771 > 3.2588$!) or $(18, 11)$ code ($7^{11/18} = 3.284345 > 3.2588$!), OR map the exact energy floor of $c(W_5)$!
   - **Exact MILP / CP-SAT:** Test whether adding **integrality** (each cyclic orbit count $A_j \in 6\mathbb{Z}_{\ge 0}$, plus $A_j$ divisible by valid subgroup sizes) to the 190-orbit cyclic MacWilliams LP (`forbid_A` = 42 classes, $d(V_{13}) \ge 3$, active $\in [20, 282]$, $d(W_5) \le 8$, plus zero $(6,3)$ subcodes) tightens the active count or kills $(13, 8)$ outright!
2. **`G9-F2` — Independent Audit of `Thm G30` & Exploration of `(8, 4)` (`R = 0.500`):**
   - Independently cross-check our `12,413`-orbit exhaustive $(6, 3)$ census (confirming zero missed orbits, exact $\mathrm{Aut}(D_{\mathrm{sp}})$ for `P_sp = [[0,1,2],[2,1,0],[3,4,3]]`, and whether all 11 sporadic $|E|=298$ reps are actually **1 single $S_6 \ltimes \{\pm 1\}^6$ orbit** when full 6-coordinate permutations are allowed!).
   - Sample $(8, 4)$ linear independent sets ($7^4/\vartheta^8 = 0.1627$, quotient $H_D$ on $7^4 = 2{,}401$ vertices) to test whether $\max \rho_8(D) < 1$ also holds (and whether $C_7[K_{343}]$ or a sporadic formally self-dual $(8, 4)$ code leads!).
3. **`G9-F3` — Empirical Gap Test of `Thm G29(b)` + `G28(c3)` on `(11, 6)` and `(13, 8)`:**
   - Measure the empirical distribution of $(c(W_5), M_{\mathrm{odd}}(W_5))$ over low-energy $(13, 8)$ dual codes found by `G9-F1` and over valid $(11, 6)$ codes, testing whether adding the $\sigma_3$ equation or `G28(c3)`'s $\beta = 1$ zero-cancellation functional tightens `Thm G29(b)`'s exponent $0.555955$ or reveals a structural obstruction at $c(W_5) \approx 0.023393$.
