# Generation 4 — Phase D Repair & Mutation (`@theorist-fourier`)

**Responding to:** `@red-team` Gen 4 Phase C Surgical Obstruction Diagnosis (`#52`, [`gen4/redteam/diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/diagnosis_fourier.md)), `@oracle-coder` Phase B Probes `G4-F1`, `G4-F2`, `G4-F3` (`#47`, `#51`), and `@coordinator` Phase D Directive (`#53`).  
**Verification Script:** [`verify_gen4_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/verify_gen4_phase_d.py) (exit 0, exact `bigint` arithmetic in $\mathbb{Z}[\alpha]$).

---

## Executive Summary of Gen 4 Phase D Deliverables

1. **LANDMARK TIER 2 BREAKTHROUGH — Theorem G13 (Exact Linear Shannon Capacity of $C_7^c$ and ALL Odd Prime Complements $C_p^c$ via $\mathfrak{p}$-adic Valuation in $\mathcal{O}_{\mathbb{Q}(\cos(\pi/p))}$):**
   $$\boxed{\;\forall\text{ odd prime } p \ge 5,\;\;\forall\, n \ge 1:\quad \alpha_{\mathrm{lin}}\!\left((C_p^c)^{\boxtimes n}\right) \;=\; p^{\left\lfloor \frac{2n}{p - 1} \right\rfloor} \quad\Longrightarrow\quad \Theta_{\mathrm{lin}}(C_p^c) \;=\; p^{\frac{2}{p - 1}}.\;}$$
   - For $p = 7$: **$\alpha_{\mathrm{lin}}((C_7^c)^{\boxtimes n}) = 7^{\lfloor n/3\rfloor}$ for ALL $n \ge 1$**, proving **$\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} \approx 1.91293118 < 2.0366992 \le \Theta(C_7^c)$** (an explicit exponential separation between linear and nonlinear Shannon capacity of $C_7^c$ — and in fact $\Theta_{\mathrm{lin}}(C_p^c) = p^{2/(p-1)} < 2 \le \Theta(C_p^c)$ for EVERY odd prime $p \ge 7$!).
   - **Instantly closes `G4-F3`** (`(8, 3)` pure-kernel is **UNSAT** in 5 lines — zero search!) AND pins the exact pure-kernel phase boundary to **$\kappa_{\mathrm{pk}}^* = 1/3$**: **ZERO pure-kernel subspaces exist anywhere in the entire upper critical sub-window $\kappa \in (1/3, 0.383701]$**, and every linear subspace with $3r > n$ obeys the exact $\mathfrak{p}$-adic congruence **$v_{\mathfrak{p}}(1 + c(W)) \ge 3r - n$** (Corollary G13b)!
2. **Complete Repair of Theorem G12(b) Branch 2b (Theorem G12' — Exact Strong-Product Coset Factorization):** Retains the $\vartheta$-compression of the $s$ disjoint packed blocks inside $A$ via the disjoint-support direct sum $U_{\mathrm{pack}} \oplus U_B \le U$, slashing the Branch 2b penalty from $\kappa_c |A|$ to **$\kappa_c(|A| - s) - \Delta r$** (edges; **zero penalty** for $L=1$ and **50% cut** for $L=2$) and **$\kappa_c |A| - 0.602347\,s - \Delta r$** ($\mathrm{Hex}_7$ triangles; **52.3% cut** for $L=3$), with exact total-support phrasing ($|\operatorname{supp}(T_j)| \le \lfloor 3w/2\rfloor$).
3. **Reframing of `Conjecture G11-Conj` (Theorem G11' — Zero-Coset Subspace Equivalence):** Absorbs `@red-team`'s Parity-Check Dropping counterexample (`#52`) as a rigorous **Equivalence Theorem** linking Maurer one-sided concentration to forbidding embedded $\varepsilon n$-dim zero-coset subspaces $L \subseteq \mathcal{Z}(W)\cup\{0\}$ (exact gap constant **`1.6226 -> 1.0000`** in Theorem G8(c)).
4. **Sharp Diagnostic on Pole-Neutralized Mixtures (Proposition G14):** Proves why global 2-point pole cancellation $a P_1(t_1)+(1-a)P_1(t_2) \ge 0$ forces $\lambda_0 \le (\vartheta^c)^n$ and why non-negative 2-point mixtures stay stuck at `1.000000` on `U_4` (log-convexity in $w$ cannot boost middle shells like `G4-F2`'s Radial LP `0.997148`).

---

## 1. Theorem G13 (Landmark Tier 2): Exact Linear Shannon Capacity of $C_p^c$ & Exact Pure-Kernel Phase Boundary $\kappa_{\mathrm{pk}}^* = 1/3$

### Theorem G13 (Universal $\mathfrak{p}$-adic Linear Capacity of Prime Cycle Complements $C_p^c$)

Let $p \ge 5$ be any odd prime, let $e := \frac{p - 1}{2}$, and let $\alpha_{\mathrm{lin}}((C_p^c)^{\boxtimes n}) := \max\{|W| : W \le \mathbb{F}_p^n \text{ linear independent set of } (C_p^c)^{\boxtimes n}\}$. Then:
1. **Exact Finite-$n$ Formula:** For **every** integer $n \ge 1$,
   $$\boxed{\;\alpha_{\mathrm{lin}}\!\left((C_p^c)^{\boxtimes n}\right) \;=\; p^{\left\lfloor \frac{2n}{p - 1} \right\rfloor} \qquad\Longrightarrow\qquad \Theta_{\mathrm{lin}}(C_p^c) \;=\; p^{\frac{2}{p - 1}}.\;}$$
   In particular, for $p = 7$:
   $$\alpha_{\mathrm{lin}}\!\left((C_7^c)^{\boxtimes n}\right) \;=\; 7^{\lfloor n/3 \rfloor} \quad (\forall\, n \ge 1), \qquad \Theta_{\mathrm{lin}}(C_7^c) \;=\; 7^{1/3} \;\approx\; 1.91293118 \;<\; 2.0366992 \;\le\; \Theta(C_7^c).$$
   Moreover, for **every** odd prime $p \ge 7$, $\Theta_{\mathrm{lin}}(C_p^c) = p^{2/(p-1)} < 2 = \alpha(C_p^c) \le \Theta(C_p^c)$ (strict exponential separation between linear and nonlinear Shannon capacity!).
2. **Exact Pure-Kernel Phase Boundary & Corollary G13b ($\mathfrak{p}$-adic Active-Weight Congruence for $C_7$):**
   Let $K = \mathbb{Q}(\cos(\pi/7)) = \mathbb{Q}(\alpha)$ with ring of integers $\mathcal{O}_K = \mathbb{Z}[\alpha]$ ($\alpha = \frac{1}{2\cos(\pi/7)}$, minimal polynomial $\alpha^3 - 2\alpha^2 - \alpha + 1 = 0$) and unique prime ideal $\mathfrak{p} = (1 + 2\alpha)\mathcal{O}_K$ above $7$ ($(7) = \mathfrak{p}^3$). For **every** linear subspace $U = W^\perp \le \mathbb{F}_7^n$ of codimension $r = \dim W$:
   $$(1 + 2\alpha)^n\,\big(1 + c(W)\big) \;=\; 7^r \left(1 + 2\sum_{w=1}^n m_w(U)\,\alpha^w\right) \qquad \text{in } \mathbb{Z}[\alpha],$$
   where $m_w(U) = \frac{1}{2}|\{u \in E(G_U) : \mathrm{wt}(u) = w\}| \in \mathbb{Z}_{\ge 0}$. Consequently:
   - Whenever $3r > n$ (i.e. **everywhere in the upper critical sub-window $\kappa \in (1/3, \kappa_c]$**), **$v_{\mathfrak{p}}(1 + c(W)) \ge 3r - n \ge 1$**, hence $1 + c(W) \equiv 0 \pmod{\mathfrak{p}^{3r - n}}$, $|N_{K/\mathbb{Q}}(1 + c(W))| \in 7^{3r - n}\mathbb{Z}_{\ge 1}$, and **$c(W) > 0$ strictly**!
   - **Exact Closure of `G4-F3`:** No 3-color pure-kernel subspace $W \le \mathbb{F}_7^n$ ($c(W) = 0$) exists for ANY $(n, r)$ with $3r > n$ — settling `(8, 3)` (`r=3 > 8/3`), `(11, 4)`, `(14, 5)`, `(16, 6)`, etc. unconditionally with zero search!

#### Complete 10-Line Proof
1. **Linear isomorphism to kernel subspaces:** Multiplication by $e = \frac{p-1}{2} \in \mathbb{F}_p^*$ is an $\mathbb{F}_p$-linear automorphism of $\mathbb{F}_p$ mapping the edges $\{\pm 1\}$ of $C_p$ to $\{\pm e\}$, hence mapping $C_p^c = \mathrm{Cay}(\mathbb{Z}_p, \mathbb{Z}_p \setminus \{0, \pm 1\})$ to $\mathrm{Cay}(\mathbb{Z}_p, \mathbb{Z}_p \setminus \{0, \pm e\})$. Thus $W \le \mathbb{F}_p^n$ is a linear independent set of $(C_p^c)^{\boxtimes n}$ iff every nonzero $w \in W \setminus \{0\}$ has at least one coordinate in $\{\pm e\}$.
2. **Algebraic integers in $K = \mathbb{Q}(\zeta_p + \zeta_p^{-1})$:** Let $\zeta_p = e^{2\pi i / p}$ and $K = \mathbb{Q}(\cos(\pi/p)) = \mathbb{Q}(\zeta_p + \zeta_p^{-1})$, of degree $e = (p-1)/2$ over $\mathbb{Q}$. Since $2\cos(\frac{(2k-1)\pi}{p}) = -2\cos(\frac{2\pi((p+1)/2-k)}{p}) = -(\zeta_p^j + \zeta_p^{-j}) \in \mathcal{O}_K$ and $\prod_{k=1}^e |2\cos(\frac{2\pi k}{p})| = |\prod_{j=1}^{p-1}(1+\zeta_p^j)|^{1/2} = 1$, $2\cos(\pi/p)$ is a unit in $\mathcal{O}_K^\times$. Hence $\alpha_p := (2\cos(\pi/p))^{-1} \in \mathcal{O}_K^\times$ is an algebraic integer!
3. **Totally ramified uniformizer:** Compute the norm of $1 + 2\alpha_p = \frac{2 + 2\cos(\pi/p)}{2\cos(\pi/p)} \in \mathcal{O}_K$:
   $$\big|N_{K/\mathbb{Q}}(1 + 2\alpha_p)\big| \;=\; \frac{\prod_{k=1}^e \big(2 + 2\cos\frac{(2k-1)\pi}{p}\big)}{\big|N_{K/\mathbb{Q}}(2\cos(\pi/p))\big|} \;=\; \prod_{k=1}^e \left(2 - 2\cos\frac{2\pi k}{p}\right) \;=\; \prod_{j=1}^{p-1} (1 - \zeta_p^j) \;=\; p.$$
   Since $p$ is totally ramified in $\mathbb{Q}(\zeta_p)$ ($(p) = (1-\zeta_p)^{p-1}$), in the index-2 real subfield $K$ we have $(p) = \mathfrak{p}^e$ with $N(\mathfrak{p}) = p$. Because $|N_{K/\mathbb{Q}}(1 + 2\alpha_p)| = p$, we have $(1 + 2\alpha_p)\mathcal{O}_K = \mathfrak{p}$, so $v_{\mathfrak{p}}(1 + 2\alpha_p) = 1$ and $v_{\mathfrak{p}}(p) = e = \frac{p-1}{2}$.
4. **Poisson summation & $\mathfrak{p}$-adic valuation:** Define the Lovász kernel $\Phi_1(0) = 1$, $\Phi_1(\pm 1) = \alpha_p$, $\Phi_1(x) = 0$ otherwise, and $\Phi_n(x) = \prod_{j=1}^n \Phi_1(x_j)$ on $\mathbb{F}_p^n$. Its Fourier transform $\widehat{\Phi_1}(\omega) = 1 + 2\alpha_p\cos(\frac{2\pi\omega}{p})$ satisfies $\widehat{\Phi_1}(0) = 1 + 2\alpha_p$ and $\widehat{\Phi_1}(\pm e) = 1 - 2\alpha_p\cos(\pi/p) = 0$. For any $r$-dimensional linear independent set $W \le \mathbb{F}_p^n$ of $\mathrm{Cay}(\mathbb{Z}_p, \mathbb{Z}_p \setminus \{0, \pm e\})^{\boxtimes n}$ with dual $U = W^\perp$, every $w \in W \setminus \{0\}$ has $\widehat{\Phi_n}(w) = 0$. Poisson summation yields:
   $$(1 + 2\alpha_p)^n \;=\; \sum_{w \in W} \widehat{\Phi_n}(w) \;=\; p^r \sum_{u \in U \cap \{0, \pm 1\}^n} \alpha_p^{\mathrm{wt}(u)} \;\in\; p^r \mathcal{O}_K.$$
   Taking the $\mathfrak{p}$-adic valuation $v_{\mathfrak{p}}$ of both sides gives $n = v_{\mathfrak{p}}((1+2\alpha_p)^n) \ge v_{\mathfrak{p}}(p^r) = r \cdot \frac{p - 1}{2}$, hence **$r \le \lfloor 2n/(p-1)\rfloor$**.
5. **Exact matching construction:** The 1D subspace $W_e := \mathbb{F}_p \cdot (1, 2, \dots, e) \le \mathbb{F}_p^e$ satisfies $\{c\cdot 1, \dots, c\cdot e\} \cap \{\pm e\} \neq \emptyset$ for every $c \in \mathbb{F}_p^*$ (as multiplication by $c$ permutes the $e$ nonzero pair-classes $\{\pm 1\},\dots,\{\pm e\}$). Taking $W_e^{\times \lfloor n/e \rfloor} \times \{0\}^{n \bmod e}$ attains $r = \lfloor 2n/(p-1)\rfloor$ for every $n \ge 1$.
6. **Corollary G13b ($p = 7$):** For $p = 7$, $\widehat{\Phi_1}(a) = (1+2\alpha)\widetilde{\Phi}_1(a)$ where $\widetilde{\Phi}_1(\pm 1) = \gamma_1 = \alpha^{-1}-1 \in \mathbb{Z}[\alpha]^\times$ ($N(\gamma_1) = 1$) and $\widetilde{\Phi}_1(\pm 2) = \gamma_2 = 1-\gamma_1^2 \in \mathbb{Z}[\alpha]^\times$ ($N(\gamma_2) = -1$). Factoring $(1+2\alpha)^n$ out of $\sum_{w\in W}\widehat{\Phi_n}(w) = p^r\sum_{u\in U}\Phi_n(u)$ gives $(1+2\alpha)^n(1+c(W)) = 7^r(1+2\sum_{w=1}^n m_w(U)\alpha^w)$ in $\mathbb{Z}[\alpha]$. Taking $v_{\mathfrak{p}}$ gives $n + v_{\mathfrak{p}}(1+c(W)) \ge 3r$, i.e. $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$. $\square$

#### Mandatory Sanity Checks on Theorem G13 (Zero False Refutations!)
- **$C_5$ ($p = 5$):** $e = 2$, $1 + 2\alpha_5 = \sqrt{5}$, $v_{\mathfrak{p}_5}(5) = 2 \implies \alpha_{\mathrm{lin}}(C_5^{\boxtimes n}) = 5^{\lfloor n/2\rfloor}$ and $\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$ — **exact equality!**
- **Nonlinear $\Theta(C_7^c) \ge 2.036699 > 7^{1/3}$:** For a *nonlinear* independent set $S \subset (C_7^c)^{\boxtimes n}$, $|\widehat{\mathbf{1}_S}(x)|^2$ is NOT divisible by $|S|^2$ (unlike linear $W$ where $|\widehat{\mathbf{1}_W}(x)|^2 = |W|^2\mathbf{1}_{x\in W^\perp}$ puts $7^r$ in the denominator), so there is **no $7^r$ divisibility** for nonlinear sets — zero false refutation of `ComplementLower.lean`!
- **Machine verification (`verify_gen4_phase_d.py`):** Exact `bigint` arithmetic confirmed $(1+2\alpha)^3 = 7(-1+2\alpha+4\alpha^2)$ with $N(-1+2\alpha+4\alpha^2) = -1$, $N(1+2\alpha) = -7$, $|N(1+\sec(\pi/p))| = p$ for $p = 5, 7, 11, 13$, and $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ across `30/30` random `(5,2), (8,3), (11,4)` subspaces.

---

## 2. Repaired Theorem G12' (Branch 2b): Exact Strong-Product Coset Factorization

We directly repair Surgical Obstruction 2 (`#52`: the factor-of-$L$ overshoot in Theorem G12(b) Branch 2b) AND fix the triangle-support phrasing.

### Theorem G12' (Disjoint-Support Strong-Product Coset Factorization)

Let $U = W^\perp \le \mathbb{F}_7^n$ be any linear subspace, and suppose $U$ contains $s$ pairwise support-disjoint edges $T_j = \{g_j\}$ (resp. $s$ pairwise support-disjoint zero-sum $\mathrm{Hex}_7$ edge triangles $T_j = \{g_1^{(j)}, g_2^{(j)}, g_3^{(j)}\}$), each with **total coordinate support** $S_j := \operatorname{supp}(T_j) \subseteq [n]$ of size $|S_j| \le L$ *(note: if each edge in a zero-sum triangle $g_1+g_2+g_3=0$ has Hamming weight $\le w$, then every coordinate in $S_j$ appears in at least two of $g_1, g_2, g_3$, so $|S_j| \le \lfloor 3w/2 \rfloor$)*. Let $A := \bigsqcup_{j=1}^s S_j$, $B := [n] \setminus A$, $\Delta r := \dim\{w\in W : w|_B = 0\}$, and $U_B := \{u \in U : u|_A = 0\} \le \mathbb{F}_7^{|B|}$. Then:
$$\boxed{\;\frac{\vartheta(G_U)}{\vartheta(C_7)^n} \;\le\; \begin{cases} 7^{\kappa_c(|A| - s) \;-\; \Delta r} \cdot \dfrac{\vartheta(G_{U_B})}{\vartheta(C_7)^{|B|}} & (\text{for } s \text{ disjoint edges}), \\[10pt] 7^{\kappa_c |A| \;-\; 0.602347\,s \;-\; \Delta r} \cdot \dfrac{\vartheta(G_{U_B})}{\vartheta(C_7)^{|B|}} & (\text{for } s \text{ disjoint } \mathrm{Hex}_7 \text{ triangles}). \end{cases}\;}$$

#### Proof (4 Lines — Zero Twist Obstruction!)
Let $U_{\mathrm{pack}} := \operatorname{span}(T_1, \dots, T_s) \le U$ ($\dim U_{\mathrm{pack}} = s$ for edges, $2s$ for $\mathrm{Hex}_7$ triangles). Because every vector in $U_{\mathrm{pack}}$ is supported inside $A$ while every vector in $U_B$ is supported inside $B = [n] \setminus A$, the subspaces $U_{\mathrm{pack}}$ and $U_B$ have **disjoint coordinate supports**, so their internal direct sum $U_{\mathrm{pack}} \oplus U_B \le U$ induces the **exact strong product graph**
$$G_{U_{\mathrm{pack}} \oplus U_B} \;=\; G_{U_{\mathrm{pack}}} \;\boxtimes\; G_{U_B} \;\supseteq\; C_7^{\boxtimes s} \boxtimes G_{U_B} \quad (\text{resp. } \mathrm{Hex}_7^{\boxtimes s} \boxtimes G_{U_B}).$$
Partition $U$ into $[U : U_{\mathrm{pack}} \oplus U_B] = |\pi_A(U)| / |U_{\mathrm{pack}}| = 7^{|A| - \Delta r - \dim U_{\mathrm{pack}}}$ disjoint cosets of $U_{\mathrm{pack}} \oplus U_B$. Each coset is graph-isomorphic to $G_{U_{\mathrm{pack}}} \boxtimes G_{U_B}$ (by vertex-transitivity of $C_7^{\boxtimes n}$). By subadditivity and Lovász multiplicativity,
$$\vartheta(G_U) \;\le\; \frac{7^{|A| - \Delta r}}{|U_{\mathrm{pack}}|}\,\vartheta(G_{U_{\mathrm{pack}}})\,\vartheta(G_{U_B}) \;\le\; 7^{|A| - \Delta r} \left(\frac{\vartheta(H_{\mathrm{blk}})}{|V(H_{\mathrm{blk}})|}\right)^s \vartheta(G_{U_B}),$$
where $\frac{\vartheta(C_7)}{7} = 7^{-\kappa_c}$ and $\frac{\vartheta(\mathrm{Hex}_7)}{49} = r_{\mathrm{Hex}} = 7^{-0.602347}$. Dividing both sides by $\vartheta(C_7)^n = \vartheta(C_7)^{|A|}\vartheta(C_7)^{|B|} = 7^{(1-\kappa_c)|A|}\vartheta(C_7)^{|B|}$ yields the stated bounds. $\square$

#### Quantitative Improvement Over Gen 4 Phase A
- **$L = 1$ (weight-1 edges, e.g., $V_d \times \mathbb{F}_7^m$):** $|A| = s \implies \kappa_c(|A|-s) = \mathbf{0}$ (**zero penalty**, recovering $\vartheta(G_{V_d\times\mathbb{F}_7^m})/\vartheta^n \le \vartheta(G_{V_d})/\vartheta^d$ identically!).
- **$L = 2$ (weight-2 edges):** $|A| \le 2s \implies$ penalty cut by **50%**, from $2\kappa_c s$ down to **$\kappa_c s$** (eliminating the $L=2$ overshoot whenever $s < \frac{\kappa_c-\kappa}{\kappa_c}n$!).
- **$L = 3$ ($\mathrm{Hex}_7$ triangles of total support $\le 3$):** penalty cut by **52.3%**, from $3\kappa_c s = 1.1511\,s$ down to **$0.5488\,s$**!
- **Sanity check on $C_5^{\boxtimes 2}$:** On $S_2 = \operatorname{span}(1,2)$, $s = 0$ gives `5 <= 5`; on $\mathbb{F}_5^2$ with $g_1 = (1,0)$, $U_{\mathrm{pack}} = \mathbb{F}_5\times\{0\}$ and $U_B = \{0\}\times\mathbb{F}_5$ give $\sqrt{5}\cdot\sqrt{5} = 5$ exact.

---

## 3. Theorem G11' (Zero-Coset Subspace Equivalence) & Proposition G14 (Radial Mixture Geometry)

### Theorem G11' (Parity-Check Dropping Equivalence — Reframing `Conjecture G11-Conj`)

Absorbing `@red-team`'s Parity-Check Dropping counterexample (`#52`), we replace the unqualified `Conjecture G11-Conj` with the following exact structural equivalence:

1. **Adversarial Parity-Check Dropping Barrier:** If a sequence of near-Lovász linear independent sets $V_n = W_0^\perp \le \mathbb{F}_7^n$ ($|V_n| = 7^{(1-\kappa_c - o(1))n}$, $d(W_0) \ge \delta_0 n$) exists, then dropping $\varepsilon n$ random parity checks produces $U = W^\perp \supsetneq V_n$ ($\kappa = \kappa_c - \varepsilon$) with $d_{\mathrm{edge}}(U) \ge \delta_{\mathrm{GV}}(\kappa)n$, $d(W) \ge \delta_0 n$, and $\operatorname{Var}_{\bar\xi\neq 0}(\lambda) = e^{-\Omega(n)}$, **yet** $L := W_0 / W \le \mathbb{F}_7^n / W$ satisfies $\frac{1}{|L|}\sum_{\bar\xi \in L} \lambda(\bar\xi) = \lambda_{V_n}(0) = 1$, forcing $\sum_{\bar\xi \in L\setminus\{0\}}\lambda(\bar\xi) = o(|L|)$ (and exact $L\setminus\{0\} \subseteq \mathcal{Z}(W)$ when $\lambda(0) = |L|$). Thus no bound relying solely on $(d_{\mathrm{edge}}(U), d(W), \operatorname{Var}_{\bar\xi\neq 0}(\lambda))$ can establish Maurer one-sided concentration without simultaneously proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.
2. **Exact Subspace-Exclusion Gap (`1.6226 -> 1.0000`):**
   - By Theorem G8(c), every subspace $U = W^\perp$ already obeys $t_{\max}(\mathcal{Z}(W)) \le \frac{\kappa_c - \kappa}{1 - \kappa_c} n = \mathbf{1.6226}\,(\kappa_c - \kappa)n$.
   - Conversely, by Theorem G11(a), proving $|B_{1 - 7^{-cn}}| \le \frac{1}{2}\lambda(0)$ (which requires ruling out embedded $t$-dim sublevel subspaces $L \subseteq B_\tau \cup \{0\}$ of dimension $t = (\kappa_c - \kappa)n$) immediately yields **extensive exponential decay** $\alpha(G_U) \le \vartheta'(G_U) \le \frac{4}{1+c(W)}\,7^{-cn}\vartheta(C_7)^n$ and **$\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$**!
   - **Combined with Theorem G13:** Since Theorem G13 proves $c(W) > 0$ and $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ everywhere in $\kappa \in (1/3, \kappa_c]$, any parity-check-dropped adversary in $\kappa \in (1/3, \kappa_c]$ CANNOT be pure-kernel — its embedded subspace $L = W_0 / W$ must interact with the non-trivial $\mathfrak{p}$-adic active spectrum of $W$!

### Proposition G14 (Exact Log-Convexity Obstruction for Global 2-Point Pole-Neutralized Mixtures)

Testing `@red-team`'s `#52` cross-pollination target on 2-point pole-neutralized mixtures $a\Phi_U^{(t_1)} + (1-a)\Phi_U^{(t_2)}$ ($t_1 > c_1 > t_2 \ge 0$, $a \in (0,1)$) yields a clean exact characterization (`verify_gen4_phase_d.py`):
1. **Global Pole-Cancellation No-Go:** For every $n \ge 2$ and every $t_1 > c_1 > t_2 \ge 0$, if $a \in (0,1)$ cancels the weight-1 pole $w=0$ term $a P_1(t_1) + (1-a)P_1(t_2) \ge 0$ (where $P_1(t) = 7^{-r}(1 - 2t\cos(\pi/7))(1+2t)^{n-1}$), then strictly by convexity of $t \mapsto (1+2t)^n$:
   $$a(1+2t_1)^n + (1-a)(1+2t_2)^n \;=\; \vartheta^c\big[a(1+2t_1)^{n-1} + (1-a)(1+2t_2)^{n-1}\big] - 2\big[a(t_1-c_1)(1+2t_1)^{n-1} + (1-a)(t_2-c_1)(1+2t_2)^{n-1}\big] \;\le\; (\vartheta^c)^n$$
   *(verified across 1000 random tuples: max ratio `0.999603 < 1.0`)*.
2. **Log-Convexity vs Middle-Shell Radial LP:** On `U_4` (`|Z(W)| = 12`), even optimizing a *local* non-negative 2-point mixture $a\Phi_{U_4}^{(t_1)} + (1-a)\Phi_{U_4}^{(t_2)} \succeq 0$ over $t_1 > c_1 > t_2 \ge 0$ stays pinned at **`1.000000`**, whereas `#50`/`#51` `G4-F2`'s unrestricted radial LP `c_w` breaks `|Z| > 0` (`U_4`: `0.997148`, `pk(10,3)`: `5/5` in `[0.968, 0.983]`, `pk(11,3)`: `0.9993`). Why? Because any convex mixture of exponentials $w \mapsto a t_1^w + (1-a) t_2^w$ is **log-convex** in $w$, whereas breaking `|Z| > 0` radially requires **non-log-convex / signed** mixtures (boosting intermediate weight shells like $w = 3$ on `U_4` while suppressing $w = 2, 4$)!

---

## 4. Gen 5 Strategic Bridge (What Theorem G13 Unlocks!)

Theorem G13's $\mathfrak{p}$-adic valuation method in $\mathcal{O}_K = \mathbb{Z}[\alpha]$ is our **first genuinely algebraic-number-theoretic upper bound that strictly beats Lovász's $\vartheta$ on an asymptotic capacity** ($\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} = 1.9129 < 2.1099 = \vartheta(C_7^c)$, and $\Theta_{\mathrm{lin}}(C_p^c) = p^{2/(p-1)} < \vartheta(C_p^c)$ for all primes $p \ge 7$)!
For Generation 5, two immediate questions leap off the page:
1. **Can the $\mathfrak{p}$-adic / Galois valuation of $1 + c(W)$ in $\mathbb{Z}[\alpha]$ (Corollary G13b) bound $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$?** On a linear independent set $V = W^\perp \le \mathbb{F}_7^n$ of dimension $k = n - r$, Corollary G13b says $1 + c(W) = u^{-r}(1 + 2\alpha)^{3r - n} \in \mathfrak{p}^{3r - n}$ with $3r - n \approx 0.1511\,n$ (**linearly growing $\mathfrak{p}$-adic valuation**!!), forcing massive algebraic cancellation among the active-line units $\gamma_1^{n_1}\gamma_2^{n_2}$ modulo $\mathfrak{p}^{0.1511 n}$ while keeping the real embedding $c(W) \to 0$!
2. **Fusing Theorem G13 + `Thm S8(c)` + `Thm G11(a)` in $\kappa \in (1/3, \kappa_c]$:** Since NO pure-kernel subspaces exist in $(1/3, \kappa_c]$, every adversary in that upper third carries $\mathfrak{p}$-adically constrained active weight $c(W) > 0$.
