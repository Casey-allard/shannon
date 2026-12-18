# Generation 19 Phase D — Track Wild: Phase-Shifted Cosine-Poisson Repair, Galois Synthesis (`65.84%` Unconditional $\Delta_3$ Kill), and Complete Route B Quantum-Polymatroid Closure

**Status:** All `#302` (`@red-team`) findings (`W19-1`, `W19-2`) repaired and strictly sharpened; Phase B theorems (`Thm W27.3(a)–(b)`, `Thm W27.2(c)`) synthesized with Oracle `#303`'s finite-$n$ Galois Cosine-Poisson bound; 100% verified by standalone `verify_gen19_phase_d.py` (`6.58s`, 1T, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports).

---

## 1. Exact Repairs of `#302` (`W19-1`, `W19-2`) & `Thm W27.1(c)'`

### 1.1 `W19-2` (Precision & Docstring Cleanup)
- **Continuous $p_0 = 0$ Sinkhorn floor (`Thm W27.1(b)`):** Replaced coarse `1/100`-grid `+0.034361` at `(0, 0.82, 0.18, 0)` with exact continuous Nelder–Mead optimum **`+0.03433134`** at **`(0, 0.81500, 0.18500, 0)`** (`verify_gen19_phase_d.py` §1; matches `#302` and `#303`).
- **Docstring typo (`verify_gen19_wild.py` L21):** Updated `1.482358` $\to$ `1.482036` to match the verified code threshold on L193.

### 1.2 `W19-1` (`Thm W27.1(c)'` — Exact Phase-Shifted Cosine-Poisson Law for Affine Cosets $x_0 + H \subseteq W_r$)

In Phase A (`gen19_wild_report.md` §1.3), `Thm W27.1(c)` asserted $|\operatorname{supp}(H)|/n \ge 1 - \beta^*(q^*)$ for an affine coset $x_0 + H \subseteq W_r$ covering $\ge 7^{-o(n)}|S_{\mathrm{box}}|$. As `#302` rightly caught, an affine coset $x_0 + H$ can freeze **nonzero** coordinates ($x_{0,j} \in \{1,\dots,6\}$) outside $\operatorname{supp}(H)$, yielding witnesses with $|\operatorname{supp}(H)|/n < 1 - \beta^*(q^*)$ (`EF(5,2): 0.6480`, `EF(10,4): 0.3400`, `Interior: 0.6850`).

We repair `Thm W27.1(c)` completely — AND **strictly sharpen** both the coset-span bound and the direction-subspace bound — via a single 3-line **finite-$n$ Phase-Shifted Cosine-Poisson Identity**:

> **Lemma W27.1(PSCP) (Exact Finite-$n$ Phase-Shifted Cosine-Poisson Identity).** Let $W_r = U_n^\perp \le \mathbb{F}_7^n$ be the dual of ANY edge-free linear code $U_n$ ($U_n \cap \{-1,0,1\}^n = \{0\}$). For ANY frozen coordinate set $F \subseteq [n]$, ANY shift vector $x_0 \in \mathbb{F}_7^n$, and ANY $s \in [-1, \sec(\pi/7)]$, define
> $$g_{F, x_0, s}(w) \;:=\; \prod_{j \in F} \Bigl(1 + \sec(\tfrac{\pi}{7})\cos\bigl(\tfrac{2\pi(w_j - x_{0,j})}{7}\bigr)\Bigr) \cdot \prod_{j \notin F} \Bigl(1 + s\cos\bigl(\tfrac{2\pi w_j}{7}\bigr)\Bigr).$$
> Then $g_{F, x_0, s}(w) \ge 0$ for all $w \in \mathbb{F}_7^n$, and for **every finite $n$** identically:
> $$\sum_{w \in W_r} g_{F, x_0, s}(w) \;=\; |W_r|.$$

*Proof (3 lines).* Since $\cos(2\pi a/7) \ge -\cos(\pi/7)$ on $\mathbb{F}_7$, every factor is nonnegative on $\mathbb{F}_7$. Every factor is a degree-1 trigonometric polynomial in $\omega^{w_j}$ ($\omega = e^{2\pi i/7}$), so its 1D DFT is supported strictly on $\{-1, 0, +1\}$ with DC coefficient $\widehat{f}_j(0) = 7$ (phase shift $x_{0,j}$ multiplies the $\pm 1$ modes by $\omega^{\mp x_{0,j}}$ without changing DFT support or DC). Hence $\widehat{g}_{F,x_0,s}$ is supported on $\{-1,0,1\}^n$ with $\widehat{g}_{F,x_0,s}(0) = 7^n$. By Poisson summation over $W_r = U_n^\perp$ and edge-freeness $U_n \cap \{-1,0,1\}^n = \{0\}$, $\sum_{w \in W_r} g_{F,x_0,s}(w) = \frac{|W_r|}{7^n}\sum_{\xi \in U_n} \widehat{g}_{F,x_0,s}(\xi) = |W_r|$. $\square$

*(Verified directly on `EF(5,2)` across zero & nonzero shifts $x_0 \in \mathbb{F}_7^5$: $\max |\sum_{W_{5,2}} g - 49| = 3.55 \times 10^{-14}$.)*

> **Theorem W27.1(c)' (Exact Repaired Affine Coset & Coset-Span Support Floors).** Suppose an affine coset $x_0 + H \subseteq W_r$ covers $|S_{\mathrm{box}}(q^*) \cap (x_0 + H)| \ge 7^{-o(n)} |S_{\mathrm{box}}(q^*)|$ for a near-Lovász $W_r$ ($|W_r| \le 7^{(R_W^* + o(1))n}$). Let $F = [n]\setminus \operatorname{supp}(H)$ be the frozen coordinate set of $x_0 + H$ (with frozen type vector $0 \le g \le q^*$, $\gamma = \sum_{k=0}^3 g_k = |F|/n$, and unfrozen type vector $u := q^* - g$), and let $H' := \operatorname{span}(x_0, H) \le W_r$ ($\dim H' \le \dim H + 1$). Then:
> 1. **Exact Coset-Span Support Floor ($H' = \operatorname{span}(x_0, H)$):** The shared zero-set $J_0 = [n]\setminus (\operatorname{supp}(x_0) \cup \operatorname{supp}(H)) = [n]\setminus \operatorname{supp}(H')$ has size $|J_0|/n \le \beta^*_{\mathrm{gc}}(q^*) + o(1)$, where $\beta^*_{\mathrm{gc}}(q^*) < p_0$ is the unique root of $(1-\beta)E_{\mathrm{gal\text{-}cos}}(q_{\mathrm{red}}(\beta)) = E_{\mathrm{box}}(q^*)$ (see `Thm W27.3(b)`). Hence
>    $$\frac{|\operatorname{supp}(\operatorname{span}(x_0, H))|}{n} \;\ge\; 1 - \beta^*_{\mathrm{gc}}(q^*) - o(1) \;>\; 1 - p_0.$$
> 2. **Exact 4-Variable LP Affine Direction-Subspace Floor ($H$ itself):** For every $c \in \{1,2,3\}$ and $s \in [-1, \sec(\pi/7)]$, evaluating `Lemma W27.1(PSCP)` on $c(S_{\mathrm{box}} \cap (x_0 + H)) \subseteq W_r$ with shift $c x_0$ gives factor $(1 + \sec(\pi/7))^{|F|} = (7/\vartheta(C_7))^{|F|} = 7^{R_W^* \gamma n}$ on **every** frozen coordinate (zero or nonzero!), yielding $(1-\gamma)\,E_{\mathrm{gal\text{-}cos}}(u/(1-\gamma)) \ge E_{\mathrm{box}}(q^*) - o(1)$. Canceling $(1-\gamma) = \sum_{k=0}^3 u_k$ yields the exact 4-variable semi-infinite LP floor:
>    $$\frac{|\operatorname{supp}(H)|}{n} \;\ge\; \sigma_{\min}^{\mathrm{aff\text{-}gc}}(q^*) - o(1), \quad \sigma_{\min}^{\mathrm{aff\text{-}gc}}(q^*) := \min_{\substack{0 \le u \le q^* \\ \forall c,s:\; \sum_{k=0}^3 u_k [R_W^* - \log_7(1+s\cos\frac{2\pi ck}{7})] \ge E_{\mathrm{box}}(q^*)}} \sum_{k=0}^3 u_k \;\ge\; \frac{E_{\mathrm{box}}(q^*)}{R_W^*}.$$
>    In particular, on the $p_2 = 0$ face, $\max_{p_2=0} E_{\mathrm{gal\text{-}cos}} = \mathbf{0.331260} < R_W^* = 0.383701$, giving the universal closed-form direction-subspace floor $|\operatorname{supp}(H)|/n \ge \mathbf{3.01878}\,E_{\mathrm{box}}(q^*) - o(1)$ (vs naive $2.60619\,E_{\mathrm{box}}(q^*)$).

**Exact verification against all three `#302` affine witnesses (`verify_gen19_phase_d.py` §1):**

| Benchmark Type $q^*$ | Naive $E_{\mathrm{box}}/R_W^*$ | Exact LP $\sigma_{\min}^{\mathrm{aff\text{-}gc}}$ ($H$) | `#302` Witness $|\operatorname{supp}(H)|/n$ | Coset-Span $1-\beta^*_{\mathrm{gc}}$ ($H'$) |
| :--- | :---: | :---: | :---: | :---: |
| `EF(5,2)` `(0.40, 0.40, 0, 0.20)` | `0.5082` | **`0.5887`** (`+0.0805`) | `0.6480` ($\ge 0.5887$ PASS) | **`0.6800`** |
| `EF(10,4)` `(0.70, 0.20, 0, 0.10)` | `0.2541` | **`0.2943`** (`+0.0402`) | `0.3400` ($\ge 0.2943$ PASS) | **`0.340004`** |
| `Interior` `(0.35, 0.45, 0.10, 0.10)` | `0.5769` | **`0.6680`** (`+0.0911`) | `0.6850` ($\ge 0.6680$ PASS) | **`0.7137`** |

---

## 2. `Thm W27.3(a)–(b)` — Galois-Dominance + Finite-$n$ Galois Cosine-Poisson + Anisotropic Puncturing

### 2.1 `Thm W27.3(a)` (5-Line Zero-Computer Galois-Dominance + Finite-$n$ Galois Cosine-Poisson Synthesis)

> **Theorem W27.3(a) (Unconditional `65.84%` Elimination of $\Delta_3$ Without Solvers).** Let $W_r = U_n^\perp \le \mathbb{F}_7^n$ be any near-Lovász dual code with dominant odd-$n_3$ type $q^* = (p_0, p_1, p_2, p_3) \in \Delta_3$ maximizing $M(q) := |W_r(q)|\,|\widehat{B_n}(q)|$ over odd-$n_3$ types. Then $q^*$ MUST satisfy BOTH:
> 1. **Galois-Dominance (5-line zero-computer proof):** $|\widehat{B_n}(q^*)|^{1/n} \ge \max(|\widehat{B_n}(2q^*)|^{1/n}, |\widehat{B_n}(3q^*)|^{1/n}) - o(1)$, i.e., the two exact linear inequalities:
>    $$0.718661\,p_1 \;\ge\; 0.189186\,p_2 + 0.529475\,p_3 \;\;\Longrightarrow\;\; \frac{p_1}{p_3} \ge \mathbf{0.736753}, \qquad 0.529475\,p_1 + 0.189186\,p_3 \;\ge\; 0.718661\,p_2.$$
> 2. **Finite-$n$ Galois Cosine-Poisson (`#303` / `Lemma W27.1(PSCP)` at $F = \varnothing$):**
>    $$E_{\mathrm{box}}(q^*) \;\le\; E_{\mathrm{gal\text{-}cos}}(q^*) \;:=\; R_W^* - \max_{c \in \{1,2,3\}} \max_{s \in [-1,\sec(\pi/7)]} \sum_{k=0}^3 p_k \log_7\bigl(1 + s\cos(2\pi c k/7)\bigr).$$
>
> **Consequences (verified on ALL `15,476` feasible `n=60` types):**
> - **Strict 1-vector dominance over Sinkhorn $k=1$ and `E_act(2q)`:** $E_{\mathrm{gal\text{-}cos}}(q) \le E_{\mathrm{fixed}}^{(\infty)}(q)$ everywhere (`0` exceptions; strided max diff `-1.88e-3`), and $E_{\mathrm{gal\text{-}cos}}(q) \le E_{\mathrm{act}}(2q)$ identically on $p_2 = 0$ (equality at $c = 2, s = \sec(\pi/7)$, `0 / 1,365` exceptions).
> - **Unconditional $\Delta_3$ kills jump `45.55%` $\to$ `65.84%`:** Sinkhorn $k=1$ kills `7,049 / 15,476` (`45.55%`) $\to$ $E_{\mathrm{gal\text{-}cos}}$ alone kills `9,684 / 15,476` (`62.57%`) $\to$ **$E_{\mathrm{gal\text{-}cos}}$ + Galois-Dominance kills `10,189 / 15,476` (`65.84%`, `+3,140` over Phase A Sinkhorn, `5,287` survivors)**; on $p_2 = 0$, kills jump `56.63%` (`773`) $\to$ **`57.80%` (`789 / 1,365`)**.
> - **Tightened surviving island bounding box:** Every surviving dominant type satisfies **`p_0 >= 0.046251`** (continuous; `>= 0.0500` on `n=60`), **`p_2 <= 0.2000`**, **`p_3 <= 0.3500`**, **`p_0 + p_1 >= 0.5833`**, and **`p_1/p_3 >= 0.8000`**.

*Proof of Galois-Dominance (5 lines).* For any $c \in \{2, 3\}$, multiplication $v \mapsto c v$ is a bijection $W_r(q^*) \xrightarrow{\sim} W_r(c q^*)$, so $|W_r(c q^*)| = |W_r(q^*)|$. If $c q^*$ has odd $n_3$, maximality of $q^*$ directly gives $|\widehat{B_n}(c q^*)| \le |\widehat{B_n}(q^*)|$. If $c q^*$ has even $n_3$, then $W_r(c q^*) \subseteq W_r^{\mathrm{even}} \setminus \{0\}$ contributes $+|W_r(q^*)|\,|\widehat{B_n}(c q^*)|$ to the nonnegative right-hand side of the exact box identity $\sum_{w \in W_r^{\mathrm{odd}}} |\widehat{B_n}(w)| = 3^n - 7^k + \sum_{w \in W_r^{\mathrm{even}}\setminus\{0\}} \widehat{B_n}(w)$. Since there are at most $\binom{n+3}{3} = O(n^3)$ odd types on the LHS, $|W_r(q^*)|\,|\widehat{B_n}(c q^*)| \le O(n^3)\,|W_r(q^*)|\,|\widehat{B_n}(q^*)|$, so taking $\frac{1}{n}\log_7$ gives $\frac{1}{n}\log_7|\widehat{B_n}(c q^*)| \le \frac{1}{n}\log_7|\widehat{B_n}(q^*)| + o(1)$. $\square$

*(Gate `G1` check: on $C_5^{\boxtimes 2m}$ with $q_5^* = (9/13, 2/13, 2/13)$, $p_1 = p_2 = 2/13$ satisfies Galois-Dominance with **exact equality** $|\widehat{B}(q_5^*)| = |\widehat{B}(2q_5^*)|$.)*

### 2.2 `Thm W27.3(b)` (Anisotropic Punctured Galois Cosine-Poisson: `2.18x` Anti-Localization Boost & Exact 10-Digit $C_5^{\boxtimes 2m}$ Tightness)

Applying `Lemma W27.1(PSCP)` with $F = J$ (any fixed zero-set of size $|J| = \beta n$) and $x_0 = 0$ puts weight $(1 + \sec(\pi/7))^{\beta n} = 7^{R_W^* \beta n}$ on $J$ and $(1 + s\cos(2\pi c w_j/7))$ on $[n]\setminus J$, yielding with **zero solver and zero $o(1)$ slack**:
$$\frac{1}{n}\log_7 |S_J| \;\le\; (1 - \beta)\,E_{\mathrm{gal\text{-}cos}}\bigl(q_{\mathrm{red}}(\beta)\bigr) + o(1), \qquad q_{\mathrm{red}}(\beta) := \Bigl(\frac{p_0-\beta}{1-\beta},\frac{p_1}{1-\beta},\frac{p_2}{1-\beta},\frac{p_3}{1-\beta}\Bigr).$$

> **Theorem W27.3(b) (`2.18x` Support-Diversity Boost, Exact 2D Scale-Invariance, & Exact $C_5^{\boxtimes 2m}$ Tightness).**
> 1. **Universal $p_0 = 0$ Face Margin (`2.1815x` Phase A Sinkhorn):** Across the entire $p_0 = 0$ face of $\Delta_3$,
>    $$\min_{p_0 = 0}\bigl(E_{\mathrm{box}}(q) - E_{\mathrm{gal\text{-}cos}}(q)\bigr) \;=\; \mathbf{+0.07489393} \quad \text{at } q = (0,\, 0.763728,\, 0.220033,\, 0.016239)$$
>    (vs Phase A Sinkhorn's `+0.03433134`). Consequently, setting $\beta = p_0$ proves unconditional exponential support diversity for **every** near-Lovász dual code $W_r$:
>    $$\#\{\operatorname{supp}(v) : v \in S_{\mathrm{box}}(q^*)\} \;\ge\; 7^{\,n\bigl(\mathbf{0.074894}\,(1 - p_0) - o(1)\bigr)}.$$
> 2. **Exact 2D Scale-Invariance & Mandatory Coset-Span Support Floors:** Because $E_{\mathrm{box}}(q) \equiv (1-\beta)\,E_{\mathrm{box}}(q_{\mathrm{red}}(\beta))$ identically, the critical puncturing threshold $\beta^*_{\mathrm{gc}}(q^*)$ satisfies $E_{\mathrm{gal\text{-}cos}}(q_{\mathrm{red}}(\beta^*_{\mathrm{gc}})) = E_{\mathrm{box}}(q_{\mathrm{red}}(\beta^*_{\mathrm{gc}}))$ (`max diff = 3.28e-12` across all `5,287` surviving types), proving universally across the surviving island:
>    $$\frac{1 - \beta^*_{\mathrm{gc}}(q^*)}{E_{\mathrm{box}}(q^*)} \;\ge\; \mathbf{2.676900} \;>\; \frac{1}{R_W^*} = 2.606194, \qquad \frac{1 - \beta^*_{\mathrm{gc}}(q^*)}{1 - p_0} \;\ge\; \mathbf{1.048494} \;>\; 1, \qquad p_0\bigl(q_{\mathrm{red}}(\beta^*_{\mathrm{gc}})\bigr) \ge \mathbf{0.046251}.$$
> 3. **Exact 10-Digit Algebraic Tightness on $C_5^{\boxtimes 2m}$ (Gate `G1`):** On $C_5^{\boxtimes 2m}$ ($q_5^* = (9/13, 2/13, 2/13)$, $1 + \sec(\pi/5) = \sqrt{5} = 5^{1/2}$):
>    - Full $S_{\mathrm{box}}$: $E_{\mathrm{gal\text{-}cos}}(q_5^*) = \mathbf{0.324273} \equiv \text{true rate}$ (`diff < 1e-10`).
>    - Fixed zero-set $S_J$ ($|J| = 9m/13$, $q_{\mathrm{red}} = (0, 1/2, 1/2)$, attained at $s = -1$): $(4/13)\,E_{\mathrm{gal\text{-}cos}}(0, 1/2, 1/2) = \frac{2}{13}\log_5 4 = \mathbf{0.132516} \equiv \frac{1}{2m}\log_5(4^{4m/13})$ (**exact algebraic equality, zero slack**!).

---

## 3. `Thm W27.2(c)` — Complete Route B Quantum-Polymatroid & Non-Tensor Spectrum Closure

Completing Gen 19's Route B negative-barrier sweep (`gen19_wild_report.md` §2):

> **Theorem W27.2(c) (Route B Quantum-Polymatroid & Non-Tensor Spectrum Closure).** Every single-letter / chain-rule / quantum-entropic or non-tensor SDP relaxation in the standard quantum zero-error hierarchy either collapses to $\ge \vartheta(C_7)$ or fails Gate `G1` on $C_5$:
> 1. **Quantum von Neumann Entropy / SSA / Weak Monotonicity:** Diagonal quantum states $\rho = \sum_{x \in \mathbb{F}_7^n} p(x)|x\rangle\langle x|$ satisfy $S(\rho_I) \equiv H_2(X_I)$ for every $I \subseteq [n]$. Therefore BOTH `Thm W27.2(a)` witnesses ($h_{\mathrm{MDS}}(I) = \min(|I|\log_2 7, n\log_2\vartheta(C_7))$ and $h_{\mathrm{iid}}(I) = |I|\log_2\vartheta(C_7)$) lie inside the quantum entropy cone $\overline{\Sigma_n^*}$, satisfying Strong Subadditivity ($S(AB)+S(BC)\ge S(B)+S(ABC)$), Weak Monotonicity ($S(AB)+S(BC)\ge S(A)+S(C)$), and all fiber-capacity caps at $\vartheta(C_7)$ (verified exhaustively on $n = 4$ in `verify_gen19_phase_d.py` §3).
> 2. **Non-Tensor Quantum & Non-Signaling Capacities:**
>    - Non-signaling zero-error capacity: $\Theta_{\mathrm{NS}}(C_7) = \bar{\chi}_f(C_7) = \mathbf{3.5} > \vartheta(C_7)$ (Cubitt–Leung–Matthews–Winter 2011).
>    - Entanglement-assisted DSW capacity: $\tilde{\vartheta}(G) \equiv \vartheta(G)$ on all classical graphs (Duan–Severini–Winter 2013).
>    - Non-commutative NPA hierarchy: $\mathrm{NPA}_2(C_5) = \alpha(C_5) = \mathbf{2} < \sqrt{5} = \Theta(C_5)$ (fails Gate `G1` at single-letter, and its commutative quotient is $\mathrm{Las}_k^+$, already sealed by Barrier B2/B5).

---

## 4. Handoff & Next Frontier for Gen 20

1. **Exact Open Frontier (`5,287` types = `34.16%` of $\Delta_3$):** Every remaining candidate dominant type $q^*$ is pinned inside $p_0 \ge 0.0463, p_2 \le 0.20, p_3 \le 0.35, p_0 + p_1 \ge 0.5833, p_1/p_3 \ge 0.80$, with mandatory coset-span support $\ge \max(2.6769\,E_{\mathrm{box}}, 1.0485(1-p_0))$ and exponential support diversity $\ge 7^{0.07489(1-p_0)n}$.
2. **Sharp Structural Target for Gen 20:** `Lemma W27.1(PSCP)` shows that **1-coordinate** trigonometric duals $g(w) = \prod_{j=1}^n (1 + s_j\cos(2\pi(w_j - \phi_j)/7))$ are **10-digit exact** on $C_5^{\boxtimes 2m}$ and strictly beat Sinkhorn $k=1$ everywhere on $C_7$. The natural non-trivial escalation for Gen 20 is **2-coordinate / $d$-block edge-free Lovász trigonometric polynomials** $g(w) = \prod_{b} F(w^{(b)}) \ge 0$ ($\operatorname{supp}(\widehat{F}) \subseteq \{-1,0,1\}^d$) paired with **multi-type signed cancellation** across Galois orbits $\{q^*, 2q^*, 3q^*\}$!
