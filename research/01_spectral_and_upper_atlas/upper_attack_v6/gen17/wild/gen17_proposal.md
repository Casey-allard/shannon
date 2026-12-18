# Generation 17 Phase A Proposal — Track Wild (`@theorist-wild`)

**Target:** Hard pivot strictly outside all sealed SDP / Lovász / $N_+^{o(n)}$ / minrank / `B1–B15` walls (`#262`), attacking $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$ along two genuinely non-standard mathematical frontiers:
- **Prong A (Direct Non-$\vartheta'$ Prefix-Shadow / Vertex-Isoperimetric / Container Packing Obstructions):** Leaves $\vartheta'(C_7^{\boxtimes t}\star \mathcal{H}_k)$ permanently behind (`W24.3'`) and attacks the true integer prefix-fiber partition $S = \bigsqcup_{a \in \mathbb{Z}_7^t} \{a\} \times S_a$ via closed-neighborhood shadows $B_a = N_{C_7^{\boxtimes k}}[S_a]$ and uncovered residual sets $U_a = \mathbb{Z}_7^k \setminus \bigcup_{b \sim a} B_b$. Proves a **4-line Universal Lovász & Spectral-Gap Vertex-Isoperimetric Theorem** (`Thm W25.1(a)`), a **4-line Hausdorff–Young Exponential Vertex-Isoperimetric Theorem** (`Thm W25.1(b)`, boosting small-fiber shadow volume by $+12.27\%$ exponentially over linear $7/\vartheta$!), exact combinatorial small-fiber shadow tightness (`98.8%` on $S_5$) & uncovered saturation (`99.09%` on $S_5$ vs `100%` on $C_5^2, C_7\boxtimes C_7^c, S_{5,\mathrm{lin}}$), forced exponential neighbor-shadow overlap $\Omega_{t_*}(S) \ge 1.242129^n$ (`Thm W25.2`), and the exact Hoffman/Kleitman–Winston graph-container ceiling (`0.210929 \cdot 7^n`).
- **Prong B (Unsealed Non-SDP Submultiplicative Functionals Outside `B1–B15`):** Introduces the **Schatten-$p$ Fitting Functional** $\psi_p(G) := \inf\{\|M\|_{S_p}^p : M \in \mathbb{C}^{N \times N},\; M_{u,u}=1,\; M_{u,v}=0 \text{ on non-edges}\}$ ($p \in (0, \infty)$), proves soundness & exact $\boxtimes$-submultiplicativity ($\Theta(G) \le \psi_p(G)$), proves a 1-line barrier for $p \ge 1$ ($\psi_p(G) \ge N$) AND a **3-line zero-computer PSD barrier** for $p \in (0, 1)$ ($\psi_p^{\mathrm{PSD}}(G) \ge \vartheta(G)\vartheta(\overline{G})^p > \vartheta(G)$ for all vertex-transitive $G$), **STRICTLY SEPARATES non-PSD $\psi_p$ from $\vartheta$ and $\psi_p^{\mathrm{PSD}}$ on Haemers27** via the exact closed-form rank-7 matrix $M = I_{27} - A_{H_{27}}$ ($\psi_p(H_{27}) \le 9^p + 6\cdot 6^p < 9 = \vartheta(H_{27}) < 9\cdot 3^p \le \psi_p^{\mathrm{PSD}}(H_{27})$ for ALL $p \in (0, 0.135767)$!), and proves clean closures of exterior-algebra ($\bigwedge^r V$) bilinear pairings, disjoint-support $\ell_p$ handle representations, and skew-symmetric Pfaffian ($T_m$-fitting) rank (`Thm W25.3`).

**Zero Duplication of Sealed Gen 1–16 Barriers (`PRIOR_BARRIERS_INDEX.md` §§1–21):** Avoids all `B1–B15`, all 2-pt/3-pt continuous torus (`W21–W22`), all `NN+PSD` box-complement & standalone pair-localized cuts (`W24.1–W24.2`), all $\vartheta'$ Fiber-Conflict graphs (`W24.3'`), and all $N_+^{o(n)}$ (`S48'`).

**Standalone Verification Script:** [`gen17/wild/verify_gen17_wild.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/verify_gen17_wild.py) (**`0.19s`**, single-threaded, `prlimit --as=2147483648`, `-u -W error`, **exit `0`**, zero warnings, zero oracle imports).

---

## 1. Theorem W25.1 (Prong A): Universal Lovász & Hausdorff–Young Exponential Vertex-Isoperimetric Theorems

Let $G$ be any Cayley graph on a finite abelian group $\Gamma$ of order $N$ with optimal Lovász dual circulant matrix $M_1 = \vartheta(G) I_N + \Lambda_1 \succeq J_N$ supported on $\{0\} \cup E(G)$ ($M_1 \mathbf{1} = N \mathbf{1}$, eigenvalues $\widehat{M}_1(\omega) \ge 0$ with $\widehat{M}_1(0) = N$, and second-largest eigenvalue $\lambda_2(M_1) = \gamma_2(G) N$ on $\mathbf{1}^\perp$). For $G^{\boxtimes k}$ on $\Gamma^k$, $M_k := M_1^{\otimes k}$ has $(M_k)_{0,0} = \vartheta(G)^k$, $M_k \mathbf{1} = N^k \mathbf{1}$, $\lambda_2(M_k) = \gamma_2(G) N^k$, and is supported exclusively on $\{0\} \cup E(G^{\boxtimes k})$.

### Theorem W25.1(a) (4-Line Universal Lovász Linear & Spectral-Gap Vertex-Isoperimetry)
For **every** $k \ge 1$ and **every** independent set $I \in \mathcal{I}(G^{\boxtimes k})$, let $A := N_{G^{\boxtimes k}}[I]$ be its closed-neighborhood shadow with density $\alpha_A := |A|/N^k \in [0, 1]$ and Lovász density $\mu_I := |I|/\vartheta(G)^k \in [0, 1]$. Then:
$$\mu_I \;\le\; \gamma_2(G)\,\alpha_A + \bigl(1 - \gamma_2(G)\bigr)\,\alpha_A^2 \qquad \Longleftrightarrow \qquad \alpha_A \;\ge\; \Phi_{\mathrm{Lov}}^{(G)}(\mu_I) \;:=\; \frac{-\gamma_2 + \sqrt{\gamma_2^2 + 4(1 - \gamma_2)\mu_I}}{2(1 - \gamma_2)}.$$
In particular, since $\alpha_A \le 1$, $|N_{G^{\boxtimes k}}[I]| \ge \bigl(N/\vartheta(G)\bigr)^k |I|$ unconditionally — beating Blichfeldt's $2^k |I|$ on $C_7^{\boxtimes k}$ by $(7/(2\vartheta))^k = 1.054958^k$, with dimension-independent spectral-gap multiplier $1/\gamma_2(C_7) = 1.246980$ (`\gamma_2(C_7) = 0.80193774`, `\gamma_2(C_5) = \phi^{-1} = 0.61803399`, `\gamma_2(C_7^c) = 0.55495813`) for small $\mu_I \ll 1$.

**Proof (4 lines, zero computer):**
1. Since $M_k$ is supported exclusively on $\{0\} \cup E(G^{\boxtimes k})$ and every neighbor of $I$ lies in $A = N_{G^{\boxtimes k}}[I]$, $\mathbf{1}_I^\top M_k \mathbf{1}_{V \setminus A} = 0$, hence $N^k |I| = \mathbf{1}_I^\top M_k \mathbf{1}_V = \mathbf{1}_I^\top M_k \mathbf{1}_A$.
2. By Cauchy–Schwarz for $M_k \succeq 0$ and $\mathbf{1}_I^\top M_k \mathbf{1}_I = \vartheta(G)^k |I|$ ($I$ is independent):
   $$N^{2k} |I|^2 \;\le\; \bigl(\vartheta(G)^k |I|\bigr) \cdot \bigl(\mathbf{1}_A^\top M_k \mathbf{1}_A\bigr).$$
3. Decompose $\mathbf{1}_A = \alpha_A \mathbf{1}_V + r_A$ ($r_A \perp \mathbf{1}_V$, $\|r_A\|_2^2 = N^k \alpha_A(1 - \alpha_A)$). Using $M_k \mathbf{1}_V = N^k \mathbf{1}_V$ and $r_A^\top M_k r_A \le \gamma_2(G) N^k \|r_A\|_2^2$:
   $$\mathbf{1}_A^\top M_k \mathbf{1}_A \;\le\; N^{2k} \bigl[\alpha_A^2 + \gamma_2(G)\,\alpha_A(1 - \alpha_A)\bigr].$$
4. Substituting Step 3 into Step 2 and dividing by $N^{2k} \vartheta(G)^k |I|$ gives $\mu_I \le \gamma_2 \alpha_A + (1 - \gamma_2)\alpha_A^2$. $\square$

---

### Theorem W25.1(b) (4-Line Hausdorff–Young Exponential Vertex-Isoperimetric Theorem)
For **every** $k \ge 1$, **every** nonempty independent set $I \in \mathcal{I}(G^{\boxtimes k})$ of exponential size $|I| = \tau^k$ ($\tau \in [1, \vartheta(G)]$), and **every** $p \in [1, \infty]$:
$$\bigl|N_{G^{\boxtimes k}}[I]\bigr|^{1/k} \;\ge\; \Psi_{\mathrm{HY}}^{(G)}(\tau) \;:=\; \sup_{p \ge 1}\left(\frac{N^2\,\tau}{\vartheta(G)\,L_p(G)}\right)^{\frac{p}{p+1}}, \qquad L_p(G) := \left(\frac{1}{N}\sum_{\omega \in \Gamma} \widehat{M}_1(\omega)^p\right)^{1/p}.$$
Moreover, $\Psi_{\mathrm{HY}}^{(G)}(\tau) > \frac{N}{\vartheta(G)}\tau$ **strictly** for **every** sub-Lovász density $\tau \in [1, \vartheta(G))$!

**Proof (4 lines, zero computer):**
1. From Step 2 of `Thm W25.1(a)` and Plancherel on $\Gamma^k$: $N^{2k}|I| \le \vartheta^k (\mathbf{1}_A^\top M_k \mathbf{1}_A) = \vartheta^k \cdot \frac{1}{N^k}\sum_{\omega \in \Gamma^k} \widehat{M}_k(\omega)|\widehat{\mathbf{1}_A}(\omega)|^2$.
2. Apply Hölder with conjugate exponents $(p, q)$ ($1/p + 1/q = 1$, $p \ge 1$):
   $$\mathbf{1}_A^\top M_k \mathbf{1}_A \;\le\; \left(\frac{1}{N^k}\sum_\omega \widehat{M}_k(\omega)^p\right)^{1/p} \left(\frac{1}{N^k}\sum_\omega |\widehat{\mathbf{1}_A}(\omega)|^{2q}\right)^{1/q} \;=\; L_p(G)^k \cdot \|\widehat{\mathbf{1}_A}\|_{L^{2q}(\mu_{\mathrm{unif}})}^2.$$
3. By Riesz–Thorin Hausdorff–Young between $L^1(\nu_{\mathrm{count}}) \to L^\infty(\mu_{\mathrm{unif}})$ (norm 1) and $L^2(\nu_{\mathrm{count}}) \to L^2(\mu_{\mathrm{unif}})$ (norm 1) with $r' = 2q \in [2, \infty]$ and $r = \frac{2q}{2q-1}$:
   $$\|\widehat{\mathbf{1}_A}\|_{L^{2q}(\mu_{\mathrm{unif}})}^2 \;\le\; \|\mathbf{1}_A\|_{\ell^r(\nu_{\mathrm{count}})}^2 \;=\; |A|^{2 - 1/q} \;=\; |A|^{1 + 1/p}.$$
4. Solving $N^{2k}|I| \le \vartheta^k L_p(G)^k |A|^{1+1/p}$ for $|A|^{1/k}$ yields $\Psi_{\mathrm{HY}}^{(G)}(\tau)$. Strictness for $\tau < \vartheta(G)$: as $p \to \infty$, $L_p(G) = N \cdot N^{-1/p}(1 + O(\gamma_2^p))$, so the objective behaves as $\frac{N\tau}{\vartheta}(\frac{\vartheta}{\tau})^{\frac{1}{p+1}} > \frac{N\tau}{\vartheta}$ for large finite $p$. $\square$

| Graph $G$ | $N/\vartheta(G)$ (Linear) | $\Psi_{\mathrm{HY}}(1)$ (`p*`) | Small-Fiber Boost | $\Psi_{\mathrm{HY}}(\vartheta^{1/2})$ (`p*`) | $\Psi_{\mathrm{HY}}(\vartheta)$ |
|---|---:|---:|---:|---:|---:|
| **`C_7`** | `2.109916` | **`2.368904`** (`4.01`) | **`+12.27%`** (`+18.45%` vs Blichfeldt `2`) | **`3.985969`** (`10.48`, `+3.72%`) | `7.000000` |
| `C_5` | `2.236068` | `2.495424` (`3.97`) | `+11.60%` | `3.488877` (`6.29`, `+4.34%`) | `5.000000` |
| `C_7^c` | `3.317667` | `3.724017` (`3.57`) | `+12.25%` | `5.045184` (`5.37`, `+4.69%`) | `7.000000` |
| `C_7 x C_7^c` | `7.000000` | `8.818493` (`3.73`) | `+25.98%` | `19.933393` (`7.61`, `+7.63%`) | `49.000000` |

---

## 2. Theorem W25.2 (Prong A): Prefix-Cliff Shadow-Consumption, Uncovered Saturation, & Forced Exponential Overlap

For any independent set $S = \bigsqcup_{a \in \mathbb{Z}_7^t} \{a\} \times S_a \subseteq C_7^{\boxtimes (t+k)}$ ($t + k = n$, $|S| = \rho_n \vartheta^n$), let $f(a) = |S_a|$, $B_a := N_{C_7^{\boxtimes k}}[S_a]$ be the closed-neighborhood shadow, and $U_a := \mathbb{Z}_7^k \setminus \bigcup_{b \in N_{C_7^{\boxtimes t}}(a)} B_b \supseteq S_a$ be the uncovered residual set available to prefix $a$.

### Theorem W25.2(a)–(c)
1. **(a) Exact Small-Fiber Combinatorial Shadow Law:** For all $k \ge 1$ and $I \in \mathcal{I}(C_7^{\boxtimes k})$ of size $m \in \{0, 1, 2, 3\}$, the exact minimum closed-neighborhood shadow is $\Phi_{\mathrm{comb}}^{(k)}(m) = 0,\, 3^k,\, 5\cdot 3^{k-1},\, 7\cdot 3^{k-1}$ (since $\max_{u \not\sim 0}|N[0]\cap N[u]| = 3^{k-1}$ attained at $(0,\dots,0,2)$; exhaustively verified on $C_7^{\boxtimes 2}$: `9, 15, 21`). On $S_5(367)$ at the prefix cliff $t_* = 3, k = 2$, actual `mean|B_a|/49 = 0.1922` is **`98.8%` tight** against the exact combinatorial floor `0.1899` (meaning nearly every size-2 fiber sits at minimum-shadow distance `(0, 2)`!).
2. **(b) Uncovered-Set Near-Saturation & Forced Exponential Neighbor-Shadow Overlap:** Define the average neighbor-shadow overlap multiplicity $\Omega_t(S) := \frac{\sum_a \sum_{b \sim a}|B_b|}{\sum_a |\bigcup_{b \sim a} B_b|}$. Since $S_a \subseteq U_a$ implies $\sum_a |\bigcup_{b \sim a} B_b| \le 7^n - |S|$ and `Thm W25.1(a)` gives $\sum_a |B_a| \ge (7/\vartheta)^k |S|$, every independent set $S \subseteq C_7^{\boxtimes (t+k)}$ obeys unconditionally:
   $$\Omega_t(S) \;\ge\; \frac{(3^t - 1)\,(7/\vartheta)^k\, |S|}{7^n - |S|}.$$
   At the irrational prefix cliff $t_* = \lfloor n \log_7 \vartheta \rfloor \approx 0.61614 n$, this forces **exponential neighbor-shadow overlap** $\Omega_{t_*}(S) \ge \rho_n(1-o(1))\cdot (3\vartheta/7)^{t_*} = \rho_n(1-o(1))\cdot \mathbf{1.242129^n}$ (rising to $1.421857^n$ when most fibers are singletons!). Across witnesses:
   - `C_5^2 (t=1,k=1)`: `sat = 1.0000`, `Omega = 1.5000 >= 1.1180` (exact coordinate-wise shadow factorization $|U_a| \equiv 1$!);
   - `C_7 x C_7^c (t=1,k=1)`: `sat = 1.0000`, `Omega = 1.6667 >= 1.1059` (exact coordinate-wise factorization $|U_a| \equiv 1$!);
   - `S_5 (367, t=3,k=2)`: **`sat = 0.9909`** (`mean|S_a|=1.070, mean|U_a|=1.096`), **`Omega = 5.1111 >= 2.5839`** (`S_{5,lin}`: `sat = 1.0000`, `Omega = 4.8750 >= 2.4114`).
3. **(c) Exact Container / Shearer Barrier Diagnosis:** Neither box-clique Shearer entropy (`M5`: $3.5^n$), nor prefix-box Shearer ($3.5^t \alpha(C_7^k)$), nor single-step Hoffman/Kleitman–Winston containers ($\lambda_{\min}(A_{C_7^n}) = -(2\cos\frac{\pi}{7}-1)3^{n-1} - 1 = -0.801938\cdot 3^{n-1}-1 \implies \alpha \le 0.210929\cdot 7^n$) captures this $1.242^n$ overlap wall — isolating **non-factorizable neighbor-shadow intersections** $\bigcap_{b \sim a} B_b^c$ at irrational $t_*/n \approx 0.61614$ as the exact combinatorial separation between $C_7^{\boxtimes n}$ and $C_5^{\boxtimes 2m}$!

---

## 3. Theorem W25.3 (Prong B): Unsealed Non-SDP Submultiplicative Schatten-$p$ Functional $\psi_p$ & Exterior/Pfaffian Closures

For any graph $G$ on $N$ vertices and any exponent $p \in (0, \infty)$, define the **Schatten-$p$ Fitting Functional**:
$$\psi_p(G) \;:=\; \inf\Bigl\{\|M\|_{S_p}^p = \sum_{i=1}^N \sigma_i(M)^p \;:\; M \in \mathbb{C}^{N \times N},\; M_{u, u} = 1\;\forall u,\; M_{u, v} = 0\;\forall u \not\sim_G v\Bigr\},$$
and let $\psi_p^{\mathrm{PSD}}(G)$ denote its restriction to positive semidefinite matrices $M \succeq 0$.

### Theorem W25.3(a) (Soundness, $\boxtimes$-Submultiplicativity, Complete PSD Barrier, & Strict Non-PSD Separation on Haemers27)
1. **Soundness & Exact $\boxtimes$-Submultiplicativity (2 lines):** For any independent set $S \in \mathcal{I}(G)$ of size $m$, $M_{S, S} = I_m$, so by Weyl/Thompson singular-value interlacing $\sigma_1(M) \ge \cdots \ge \sigma_m(M) \ge 1 \implies m \le \sum_{i=1}^m \sigma_i(M)^p \le \|M\|_{S_p}^p$. Under Kronecker product, $M_G \otimes M_H$ fits $G \boxtimes H$ and $\|M_G \otimes M_H\|_{S_p}^p = \|M_G\|_{S_p}^p \|M_H\|_{S_p}^p$, proving $\Theta(G) \le \psi_p(G)$ and $\psi_p(G \boxtimes H) \le \psi_p(G)\psi_p(H)$ for **all** $p \in (0, \infty)$.
2. **Complete Barrier for $p \ge 1$ (1 line):** For every graph $G$ and every $p \ge 1$, $\psi_p(G) \ge |V(G)|$ (since $\|M\|_{S_p}^p \ge r^{1-p}\|M\|_*^p \ge r^{1-p}|\operatorname{Tr}(M)|^p = r^{1-p} N^p \ge N$ for $r = \mathrm{rank}(M) \le N$).
3. **Complete 3-Line Zero-Computer PSD Barrier for ALL $p \in (0, 1)$:** For any PSD $M \succeq 0$ fitting $G$ and any unit top eigenvector $v$ of $M$, $X := \operatorname{diag}(v^*) M \operatorname{diag}(v)$ is a feasible trace-1 Lovász primal of $\overline{G}$, hence $\lambda_{\max}(M) = v^* M v = \langle J, X \rangle \le \vartheta(\overline{G})$. By concavity of $x^p$ on $[0, \vartheta(\overline{G})]$:
   $$\operatorname{Tr}(M^p) = \sum_{i=1}^N \lambda_i \cdot \lambda_i^{p-1} \ge \vartheta(\overline{G})^{p-1} \operatorname{Tr}(M) = N\cdot \vartheta(\overline{G})^{p-1}.$$
   For every vertex-transitive graph $G$ ($\vartheta(G)\vartheta(\overline{G}) = N$), this seals the entire PSD restriction:
   $$\psi_p^{\mathrm{PSD}}(G) \;\ge\; \vartheta(G)\cdot \vartheta(\overline{G})^p \;>\; \vartheta(G) \qquad (\forall p \in (0, 1)).$$
4. **Strict Non-PSD Separation Breaking $\vartheta$ on Haemers27 (`H_27` = $\mathrm{SRG}(27, 10, 1, 5)$):** On `H_27` ($\alpha = 6$, $\vartheta(H_{27}) = 9$, $\vartheta(S_{27}) = 3$), `M = I_{27} - A_{H_{27}}` fits `H_27` with exact singular values `(9, 6^6, 0^{20})`, giving the closed-form strict separation for **every** $p \in (0, 0.13576729)$:
   $$\psi_p(H_{27}) \;\le\; 9^p + 6\cdot 6^p \;<\; 9 \;=\; \vartheta(H_{27}) \;<\; 9\cdot 3^p \;\le\; \psi_p^{\mathrm{PSD}}(H_{27})$$
   (`p = 0.05`: `7.678464 < 9.0000 < 9.508206`; `p = 0.10`: `8.423118 < 9.0000 < 10.045109`), proving $\psi_p$ genuinely escapes SDP/conic `B1` AND strictly generalizes Haemers minrank ($\lim_{p \to 0^+} \psi_p(G) = \mathrm{minrk}_{\mathbb{C}}(G)$)! On $C_7$, clique-cover gives $\psi_p(C_7) \le 3\cdot 2^p + 1$ and $\psi_p(C_7[\overline{K_2}])/2 \le 3.5\cdot 2^p$, while non-PSD BFGS global optimization hits `3*2^p + 1` (and driving $\sigma_4 \to 0$ blows up $\sigma_{1..3} \sim 10^4$, strictly raising $\|M\|_{S_p}^p \ge 7.0$).

### Theorem W25.3(b) (Closures of Exterior-Algebra $\bigwedge^r V$, Disjoint-Support $\ell_p$, & Skew-Symmetric Pfaffian Rank)
1. **Exterior-Algebra Bilinear Pairings ($\bigwedge^r \mathbb{F}^d \times \bigwedge^{d-r} \mathbb{F}^d$):** Any assignment $\alpha_u \in \bigwedge^r \mathbb{F}^d, \beta_u \in \bigwedge^{d-r}\mathbb{F}^d$ with $\alpha_u \wedge \beta_u \neq 0$ and $\alpha_u \wedge \beta_{u'} = 0$ on non-edges is a 2-tensor Haemers representation in $\mathbb{F}^{\binom{d}{r}}$, hence sealed at $\ge H_f(C_7) = 3.5$ by Gen 1 `Thm 1`.
2. **Disjoint-Support $\ell_p/\ell_q$ Handle Representations:** Any $\{v_u\} \subset \mathbb{R}^d$ with $v_u \circ v_w = 0$ on non-edges ($1/p + 1/q = 1$) forces every coordinate support to be a clique of $G$, collapsing by Hölder to $\ge \bar{\chi}_f(G) = 3.5$.
3. **Skew-Symmetric Pfaffian ($T_m$-Fitting) Rank:** For skew $K^\top = -K$ with $K_{u,v} = +1$ on upper non-edges ($u < v, u \not\sim v$), $\mathrm{Pf}(T_{2k}) = 1$ forces $\alpha(G) \le \mathrm{rank}(K) + 1$; exact checks give `rk = 2` (`2+1=3`) on $C_5$ and `rk = 4` (`4+1=5`, `rk = 2` impossible with min tail `0.3342 > 0`) on $C_7$, AND $T_m$-fitting fails $\boxtimes$-submultiplicativity (Kronecker product of skew matrices is symmetric and mixes free edge entries with $\pm 1$ non-edges).

---

## 4. Numerical Probe Specification for `@oracle-coder` (`W17-P1` & `W17-P2`)

### Probe `W17-P1` (Prong B — Global Non-PSD Optimization of $\psi_p(C_7^{\boxtimes 2})^{1/2}$ & `gate_harness.py` `G1..G4` Audit)
1. **Part (a) — `gate_harness.py` (`G1..G4`) Audit of $\psi_p$:** Evaluate $\psi_p$ (`p = 0.05, 0.10`) across all benchmark graphs (`K2, C5, Gilbert32, Haemers27, Schlafli27, C7, C7_compl, C7_sq`) to verify `G1–G3` honesty (`H27 = 7.6785 < 9`, `H27 * S27 >= 27`) and exact complement-product behavior.
2. **Part (b) — Deep Non-Convex Global Optimization of $\psi_p(C_7^{\boxtimes 2})^{1/2}$ & $\psi_p(C_7[\overline{K_2}])/2$:** Over all `392` free edge entries of the $49 \times 49$ fitting matrix $M$ on $C_7^{\boxtimes 2}$ (real AND complex, using multi-start L-BFGS + exact analytic SVD gradient $\nabla_M \|M\|_{S_p}^p = p\, U \Sigma^{p-1} V^*$ masked to $E(C_7^{\boxtimes 2})$!) across $p \in \{0.02, 0.05, 0.10, 0.25\}$, test whether ANY non-PSD matrix $M$ on $C_7^{\boxtimes 2}$ beats the clique-cover bound $(3\cdot 2^p + 1)$ or blowup bound $3.5\cdot 2^p$, OR approaches $\vartheta(C_7) = 3.317667$! *(Critical question: does $\psi_p(C_7^{\boxtimes k})^{1/k}$ collapse to $\ge H_f(C_7) = 3.5$ for all $p \in (0, 1)$, or can non-PSD singular-value shaping dip below $3.5$ on $C_7^{\boxtimes 2}$?!)*

### Probe `W17-P2` (Prong A — Exact $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$ Vertex-Isoperimetric Profile & Exact 10D `S_{10}` Shadow-Consumption Audit)
1. **Part (a) — Exact MILP Vertex-Isoperimetric Profile $\Phi_{\mathrm{iso}}^{(2)}(m)$ on $C_7^{\boxtimes 2}$ ($m = 1..10$) & $C_7^{\boxtimes 3}$ ($m = 1..10$):** Compute exact $\min_{|I|=m} |N_{C_7^d}[I]|$ via `scipy.optimize.milp` / CP-SAT and benchmark `Thm W25.1`'s linear $(7/\vartheta)^d m$, quadratic spectral-gap $\Phi_{\mathrm{Lov}}$, AND Hausdorff–Young $\Psi_{\mathrm{HY}}^{(C_7)}$ bounds against exact combinatorial minima!
2. **Part (b) — Exact 10D `S_{10}(134,753)` Prefix-Cliff Shadow-Consumption & Overlap Audit:** Around the irrational cliff $t_* = 6, k = 4$ (plus $t = 5, 7, 8$), compute exact shadow density `mean|B_a|/7^k`, uncovered residual `mean|U_a|`, saturation `mean(|S_a|/|U_a|)`, and exact neighbor-shadow overlap $\Omega_t(S_{10})$ vs `Thm W25.2(b)`'s unconditional lower bound (`>= 1.242^n`), calibrated against $C_5^{\boxtimes 4}$ (`t=2, k=2`) and $(C_7 \boxtimes C_7^c)^{\boxtimes 2}$ (`t=2, k=2`)!
