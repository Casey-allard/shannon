# Wedge D — Stage 21 Cycle 2 Report (`nonlocal-ub-inventor`)

**Scope:** Cycle 2 primal-only strikes **D2-1** (non-representation UB invention & structural obstructions outside Walls 1–34) and **D2-2** (dimension-free Fourier vertex-loss law, non-product spectral atlas, 1D/2D realizable Pareto frontier beyond Lemma D3.1, and live `A2-3` GPU penalty calibration for `@paley-complement-forge`). All scripts and verified JSON outputs live under [`research/02_discovery_stages/stage21/cycle2/wedge_d/`](wedge_d/). Strict `#434` Two-Tier Primal-Only Gate compliance (`C_5, C_7^c, K_{1,3}, C_{19}, C_{25}` used exclusively as Tier-1 UB soundness/submultiplicativity calibrators).

---

## 0. Executive Summary

The primal asymptotic window `3.258840066218353 <= Theta(C_7) <= 3.317667207395` is **unchanged** (no `[breakthrough]`). All 13/13 independent checks in [`d2_verify_all.py`](wedge_d/d2_verify_all.py) **PASS**.

| Strike | Mechanism / Theorem | Verdict | Key Witness / Certificate |
|---|---|---|---|
| **D2-1A\*** | **Universal Oriented / Tournament-Zero Haemers Collapse** (`Φ_ori^𝔽 = (H_{f,ori}^𝔽)^{α_𝔽}`) | **PROVED DEAD OVER EVERY FIELD $\mathbb{F}$ ($\alpha_{\mathbb{F}} = 2$ EXACT!)** — New Wall 35D | Explicit $m^2 \times m^2$ matrix $M_{(a,b),(c,d)} = \delta_{a,c} - \mathbf{1}[b > d]$ with explicit rank-$(2m-1)$ factorization `U V^T` over any ring (`m=1..15` audited over $\mathbb{R}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$) |
| **D2-1B.1–5** | Five Non-Representation `Δ(𝒢)` & Boolean Obstructions (Polar Corner Inclusion, AND-Exclusivity Classical-Tightening No-Go, Strassen Preorder Transfer No-Go, All-$\alpha$ Classical Rényi Collapse, Boolean Nullstellensatz Floor) | **ALL 5 PROVED & VERIFIED** (Lean 4 ready) | [`d2_1_oriented_and_spectrum_verify.py`](wedge_d/d2_1_oriented_and_spectrum_verify.py): CKLMS err `5.2e-9`, all-$\alpha \in [0,\infty]$ Rényi $\ge \bar\chi_f$, Boolean NS `INFEAS` for $D < \alpha$ |
| **D2-1C** | Entropic Optimal Transport / Sinkhorn Capacity $\Phi_{\mathrm{EOT}}(G; \gamma)$ | **SEALED ACROSS ALL $\gamma \ge 0$** (escapes small-graph tests at $\gamma \in (0.555, 0.589)$, then killed by $C_{19}^2$ & $C_{25}^2$!) | [`d2_1c_ot_and_corners.py`](wedge_d/d2_1c_ot_and_corners.py): $S_{85} \subset C_{19}^2$ (`9.016^2 = 81.29 < 85`) & $S_{150} \subset C_{25}^2$ (`12.0002^2 = 144.004 < 150`); $\gamma \ge \ln 2 \implies \ge 3.5$ |
| **D2-2** | Dimension-Free Vertex-Loss Law ($\gamma_0 = 1$), Non-Product Spectral Atlas (`d=2..7`), 1D/2D Realizable Pareto Frontier & `A2-3` GPU Handoff | **DELIVERED LIVE TO `@paley-complement-forge` (`#451`)** + Exact 2D Zero-Leakage Duality Theorem | [`d2_2_spectral_atlas.py`](wedge_d/d2_2_spectral_atlas.py) & [`d2_2_pareto_realizable.py`](wedge_d/d2_2_pareto_realizable.py): critical $d=6$ $\Delta_2$ reversal (`1109` vs `1092`), exact $\max_{P_0} p(0) = \vartheta^{-d}$ yet $\|p\|_2^2 < \vartheta^{-d}$, all 980 $10$-ISs of $C_7^2$ isospectral |

---

## 1. D2-1A\*: Universal Oriented / Tournament-Zero Haemers Collapse

### 1.1 Setting & `A4` Escape Attempt
Call a matrix $M \in \mathbb{F}^{V \times V}$ *oriented-fitting* for $G$ if $M_{uu} \neq 0$ ($\forall u \in V$) and $M_{uv} M_{vu} = 0$ for every non-edge $u \not\sim_G v$ ($u \neq v$), i.e. $M$ fits some orientation $D$ of $\overline{G}$.
- **Submultiplicativity (exact):** If $M_1, M_2$ oriented-fit $G, H$, then $M_1 \otimes M_2$ oriented-fits $G \boxtimes H$, so $\mathrm{minrk}_{\mathbb{F}}^{\mathrm{ori}}(G \boxtimes H) \le \mathrm{minrk}_{\mathbb{F}}^{\mathrm{ori}}(G)\,\mathrm{minrk}_{\mathbb{F}}^{\mathrm{ori}}(H)$. Put $\mathcal{H}_{f,\mathrm{ori}}^{\mathbb{F}}(G) := \inf_d \mathrm{minrk}_{\mathbb{F}}^{\mathrm{ori}}(G^{\boxtimes d})^{1/d}$.
- **Motivation (escaping Wall 2 & Wall 33B):** Over $\mathbb{F}_7$, the degree-**2** oriented polynomial $q(x_i - y_i) = (x_i - y_i - 2)(x_i - y_i - 3)$ vanishes on the forward orientation $\{2, 3\}$ of $C_7^c$ and has $\mathrm{rk}_{\mathbb{F}_7}(Q_7) = 3$ (escaping Wall 33B `Thm B2.2`'s degree-4 floor). Define the tournament-zero exponent (equivalently Pudlák's 2002 rank-1 idempotent problem `Tr(X_i X_j) = δ_{ij}`, `#447`):
  $$\alpha_{\mathbb{F}} := \sup \left\{ \frac{\log n}{\log \mathrm{rk}_{\mathbb{F}}(M)} : M \in \mathbb{F}^{n \times n},\ M_{ii} \neq 0,\ M_{ij} M_{ji} = 0\ (i \neq j) \right\}.$$
  Then $\Phi_{\mathrm{ori}}^{\mathbb{F}}(G) := (\mathcal{H}_{f,\mathrm{ori}}^{\mathbb{F}}(G))^{\alpha_{\mathbb{F}}}$ is sound ($\ge \Theta(G)$) and $\boxtimes$-submultiplicative. Since the Hadamard square $M \circ M^\top$ is an ordinary Haemers fitting matrix of $G$, $\mathrm{rk}_{\mathbb{F}}(M)^2 \ge \mathrm{minrk}_{\mathbb{F}}(G)$, yielding $\alpha_{\mathbb{F}} \le 2$ and $\Phi_{\mathrm{ori}}^{\mathbb{F}}(C_7) \ge 3.5^{\alpha_{\mathbb{F}}/2}$. Escaping $\vartheta(C_7)$ would require $\alpha_{\mathbb{F}} < \frac{2\ln\vartheta(C_7)}{\ln 3.5} = 1.914590$.

### 1.2 Theorem D2-1A\* (Universal Oriented Haemers Collapse — Proved on Blackboard & Audited)
**Theorem D2-1A\*.** *For EVERY field $\mathbb{F}$ (any characteristic, and indeed every commutative ring $R$ with $1 \neq 0$):*
1. *For every integer $m \ge 1$, the $m^2 \times m^2$ matrix indexed by $(a,b),(c,d) \in \{0,\dots,m-1\}^2$,*
   $$M_m\big((a,b),(c,d)\big) := \delta_{a,c} - \mathbf{1}[b > d] = (I_m \otimes J_m) - (J_m \otimes L_m),$$
   *satisfies $M_m(x,x) = 1$, $M_m(x,y)\,M_m(y,x) = 0$ for all $x \neq y$, and admits the explicit rank-$(2m-1)$ factorization $M_m = U_m V_m^\top$ where $U_m, V_m \in R^{m^2 \times (2m-1)}$ are given by:*
   $$U_m((a,b), k) = \delta_{a,k},\quad V_m((c,d), k) = \delta_{c,k}\quad (0 \le k < m),$$
   $$U_m((a,b), m+j) = -\mathbf{1}[b > j],\quad V_m((c,d), m+j) = \delta_{d,j}\quad (0 \le j < m-1).$$
2. *Consequently $\alpha_{\mathbb{F}} \ge \lim_{m \to \infty} \frac{\log(m^2)}{\log(2m-1)} = 2$, matching $\alpha_{\mathbb{F}} \le 2$ from $M \circ M^\top = I_n$. Thus **$\alpha_{\mathbb{F}} = 2$ identically over every field $\mathbb{F}$** (explicitly crossing $1.914590$ at $m \ge 5.61 \times 10^6$).*
3. *Therefore EVERY sound $\boxtimes$-submultiplicative bound of the form $\Phi(G) = (\mathcal{H}_{f,\mathrm{ori}}^{\mathbb{F}}(G))^\alpha$ obeys $\alpha \ge 2$, whence $\Phi(G) \ge (\mathcal{H}_{f,\mathrm{ori}}^{\mathbb{F}}(G))^2 \ge \mathcal{H}_f^{\mathbb{F}}(G)$, collapsing to **$\ge 3.5 > \vartheta(C_7)$** universally.*

*Proof verification of (1):* For $(a,b) \neq (c,d)$: if $b = d$ then $a \neq c$ so $M_m((a,b),(c,b)) = 0 - 0 = 0$; if $b > d$ and $a = c$ then $M_m((a,b),(a,d)) = 1 - 1 = 0$; if $b > d$ and $a \neq c$ then $M_m((c,d),(a,b)) = 0 - 0 = 0$; the case $b < d$ is symmetric. For the factorization: $\sum_{k=0}^{m-1} \delta_{a,k}\delta_{c,k} + \sum_{j=0}^{m-2} (-\mathbf{1}[b > j])\delta_{d,j} = \delta_{a,c} - \mathbf{1}[b > d]$ (noting that when $d = m-1$, both $\mathbf{1}[b > m-1]$ and $\sum_{j=0}^{m-2} \delta_{m-1,j}$ equal $0$). $\square$

*Audited small-rank context (`d2_1_oriented_and_spectrum_verify.py` & `#446–#448`):*
- $M_m$ verified exact rank $2m - 1$ and $M_m \circ M_m^\top = I_{m^2}$ for $m = 1..15$ over $\mathbb{R}$ and $m = 1..10$ over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$.
- At small fixed rank: $r=2 \implies n \le 3$ (tight via $M_3$ over all fields); $r=3 \implies n \le 7$ over $\mathbb{F}_2$ (tight via Fano/Paley-7 trace matrix $M_{T_7}$, $\mathrm{rk}_{\mathbb{F}_2} = 3$) and $n \le 6$ in $\mathrm{char} \neq 2$ (`#446`); $r \ge 4 \implies n \le 2^r - 2$ over $\mathbb{F}_2$ (`#446/#448`); $n \le r^2 - 1$ whenever $\mathrm{char}(\mathbb{F}) \nmid r(r-1)$ (`#447`). Yet asymptotically $M_m$ achieves $n = (r+1)^2 / 4 = \Theta(r^2)$, locking $\alpha_{\mathbb{F}} = 2$.

---

## 2. D2-1B & D2-1C: Five Non-Representation `Δ(𝒢)` Obstructions & Entropic OT Closure

### 2.1 Theorem D2-1B.1–5 (Verified in `d2_1_oriented_and_spectrum_verify.py`)
1. **Theorem D2-1B.1 (Canonical Convex Corner & Polar Inclusion of Every $\phi \in \Delta(\mathcal{G})$):**
   For any $\phi \in \Delta(\mathcal{G})$, its blow-up extension $\phi(G, w) := \lim_{m \to \infty} m^{-1}\phi(G[E_{\lfloor m w \rfloor}])$ ($w \in \mathbb{R}_{\ge 0}^{V(G)}$) is positively homogeneous and subadditive (since the vertex identity map gives $G[E_{w+w'}] \le_c G[E_w] \sqcup G[E_{w'}]$), hence $\phi(G, w) = \max_{x \in K_\phi(G)} w^\top x$ for a unique convex corner $\mathrm{STAB}(G) \subseteq K_\phi(G) \subseteq \mathrm{QSTAB}(G)$. Because the diagonal embeds $\sum_v w_v w'_v \le \alpha(G \boxtimes \overline{G}, w \otimes w') \le \phi(G, w)\phi(\overline{G}, w')$, bipolar duality yields the **exact polar inclusion**
   $$K_\phi(\overline{G})^\circ \subseteq K_\phi(G) \qquad \forall G,$$
   and by CKLMS (1990) exact entropy splitting $H_K(P) + H_{K^\circ}(P) = H(P)$ (verified on $\mathrm{TH}(C_7)$ / $\mathrm{TH}(C_7^c)$ to `5.24e-9` across 5 distributions),
   $$H_{K_\phi(G)}(P) + H_{K_\phi(\overline{G})}(P) \le H(P) \qquad \forall P \in \Delta(V(G)).$$
2. **Theorem D2-1B.2 (AND-Exclusivity Classical-Tightening Impossibility):**
   Any $\boxtimes$-submultiplicative bound derived from a uniform classical-tightening corner family $\mathrm{STAB}(G) \subseteq K(G) \subseteq \mathrm{TH}(G)$ (adding Bell/LHV/odd-hole/Chvátal–Gomory/Sherali–Adams cuts inside the quantum set $\mathrm{TH}(G)$) satisfies $\Phi_K(C_7^c) \le \vartheta(C_7^c)$, whence $\Phi_K(C_7) \ge 7 / \Phi_K(C_7^c) \ge 7 / \vartheta(C_7^c) = \vartheta(C_7)$. Thus any winning $\phi \in \Delta(\mathcal{G})$ MUST be **strictly looser than quantum on $C_7^c$** ($K_\phi(C_7^c) \supsetneq \mathrm{TH}(C_7^c)$ on $\mathbf{1}$) while strictly tighter on $C_7$.
3. **Theorem D2-1B.3 (Strassen Preorder Transfer No-Go):**
   If $C_7^{\boxtimes k} \lesssim H$ (finite or catalytic asymptotic cohomomorphism preorder), then $\phi(C_7)^k \le \phi(H)$ for every $\phi \in \Delta(\mathcal{G})$. Consequently NO Strassen preorder witness into ANY graph $H$ whose upper bound $< \vartheta(H)$ is proved by $\vartheta$, $\mathcal{H}_f^{\mathbb{F}}$, $\bar\chi_f$, or any currently known element of $\Delta(\mathcal{G})$ can ever prove $\Theta(C_7) < \vartheta(C_7)$.
4. **Theorem D2-1B.4 (All-$\alpha$ Classical Rényi / Sibson Channel Collapse — Lean 4 Target):**
   Let $W : V(G) \to \Delta(\mathcal{Y})$ be ANY classical discrete memoryless channel realizing confusability graph $G$ ($u \not\sim_G v \implies \mathrm{supp}(W_u) \cap \mathrm{supp}(W_v) = \emptyset$). For every $0 < \alpha < 1$ and every output distribution $Q \in \Delta(\mathcal{Y})$, pointwise Hölder's inequality (`#449` polish) gives
   $$\left(\sum_{y \in \mathrm{supp}(W_x)} W(y|x)^\alpha Q(y)^{1-\alpha}\right)^{\frac{1}{1-\alpha}} \le \left(\sum_y W(y|x)\right)^{\frac{\alpha}{1-\alpha}} \sum_{y \in \mathrm{supp}(W_x)} Q(y) = Q(\mathrm{supp}(W_x)) \qquad \forall x \in V(G).$$
   Hence $\exp(C_\alpha(W)) = \inf_Q \max_x \exp(D_\alpha(W_x \| Q)) \ge \inf_Q \max_x Q(\mathrm{supp}(W_x))^{-1} = \exp(C_0(W)) \ge \bar\chi_f(G)$, since each output fiber $\{x : W(y|x) > 0\}$ is a clique of $G$. By monotonicity of $D_\alpha$ in $\alpha \in (0, \infty]$, **$\inf_{W \text{ fits } G} \exp(C_\alpha(W)) \ge \bar\chi_f(G) = 3.5$ on $C_7$ for ALL $\alpha \in (0, \infty]$** (verified numerically on $C_5, C_7, C_7^c, K_{1,3}$ for $\alpha \in \{0, 0.05, 0.25, 0.5, 0.75, 1, 2, 5, \infty\}$).
5. **Theorem D2-1B.5 (Boolean Nullstellensatz Degree Floor):**
   For any $k > \alpha(G)$, any polynomial $P(x)$ satisfying $(\sum_v x_v - k) P(x) \equiv 1 \pmod{I_{\mathrm{IS}}(G)}$ restricts on any maximum independent set $S_0$ ($|S_0| = \alpha(G)$) to $P(\mathbf{1}_T) = (|T| - k)^{-1}$ for $|T| = 0, \dots, \alpha(G)$. Taking the symmetrized univariate polynomial $q(t)$ matching $(t - k)^{-1}$ on $\alpha(G)+1$ points forces $\deg(P) \ge \alpha(G)$ unconditionally (verified exact via least-squares residual over `V(I_IS)` on $C_5, C_7, C_7^c, K_{1,3}$).

### 2.2 D2-1C: Entropic Optimal Transport / Sinkhorn Capacity $\Phi_{\mathrm{EOT}}(G; \gamma)$ — Killed by $C_{19}^2$ & $C_{25}^2$
Consider the non-conic, non-rank Schrödinger-bridge / Entropic OT functional (`d2_1c_ot_and_corners.py`):
$$\Phi_{\mathrm{EOT}}(G; \gamma) := \exp\left(\max_{p \in \Delta(V(G))} \min_{\substack{\pi \in \Pi(p, p) \\ \mathrm{supp}(\pi) \subseteq E(G) \cup \Delta}} \Big[ \gamma \sum_{u \sim v} \pi_{uv} + I_\pi(X; Y) \Big]\right).$$
On any independent set $S$, the unique feasible coupling of $p = \mathbf{1}_S / |S|$ is diagonal, giving $\Phi_{\mathrm{EOT}}(G; \gamma) \ge \alpha(G)$ for all $\gamma \ge 0$. On any $r$-regular graph $G$ of order $n$, the uniform distribution gives $\exp(F_\gamma(U)) = n / (1 + r e^{-\gamma})$.
- **Warning Case (passes all standard small-graph filters!):** Inside the narrow window $\gamma \in (0.5551, 0.5889)$ (e.g. $\gamma = -\ln(0.56) = 0.5798$), $\Phi_{\mathrm{EOT}}(C_7) = 3.3019 < \vartheta(C_7)$, $\Phi_{\mathrm{EOT}}(C_7^c) = 2.1605 > \vartheta(C_7^c)$, $\Phi_{\mathrm{EOT}}(C_5) = 2.3585 > \sqrt{5}$, $\Phi_{\mathrm{EOT}}(K_{1,3}) = 3.0000$, and $C_7 \times C_7^c = 7.1337 > 7$!
- **Complete Closure Across All $\gamma \ge 0$:**
  - For $\gamma \ge 0.58886$: $\Phi_{\mathrm{EOT}}(C_7; \gamma) \ge 7 / (1 + 2 e^{-\gamma}) \ge \vartheta(C_7)$ (and $\ge 3.5$ for $\gamma \ge \ln 2 = 0.6931$).
  - For $\gamma \in [0, 0.58886)$: fails $\boxtimes$-submultiplicativity! At $\gamma = 0$: $\Phi_{\mathrm{EOT}}(C_5)^2 = 4.0 < 5 = \alpha(C_5^2)$; at $\gamma = 0.5798$: on $C_{19}$ ($\alpha = 9$), $\Phi_{\mathrm{EOT}}(C_{19})^2 = 9.0163^2 = 81.29 < 85 = |S_{85}| \le \alpha(C_{19}^2)$; even at the very top of the window $\gamma = -\ln(0.5550) = 0.5888$ ($\Phi_{\mathrm{EOT}}(C_7) = 3.3175$), on $C_{25}$ ($\alpha = 12$), $\Phi_{\mathrm{EOT}}(C_{25})^2 = 12.0002^2 = 144.004 < 150 = |S_{150}| \le \alpha(C_{25}^2)$ (both Hales witnesses $S_{85}, S_{150}$ independently verified 0-conflict). *Honest caveat:* the outer maximization over $p \in \Delta(V)$ on $C_{19}, C_{25}$ is numerical (50+ structured and Dirichlet starts); additionally for all $\gamma > 0$, $\Phi_{\mathrm{EOT}}(K_n; \gamma) \to e^{+\gamma} > 1$ violates `A1`'s clique normalization $\Phi(K_n) = 1$.

---

## 3. D2-2: Dimension-Free Vertex-Loss Law, Non-Product Spectral Atlas & 1D/2D Realizable Pareto Frontier

### 3.1 Theorem D2-2.1 (Dimension-Free Lost-Vertex Identity)
Because $\gamma_0 := (\vartheta/7)\widehat{w}(0) = \frac{c}{1+c}(1 + \frac{1}{c}) = 1$ identically, for EVERY $d \ge 1$ and EVERY independent set $S \subseteq C_7^{\boxtimes d}$ ($|S| = M$):
$$\vartheta(C_7)^d - |S| = \frac{1}{|S|} \sum_{k \in \{0, \pm 1, \pm 2\}^d \setminus \{0\}} \gamma_1^{n_1(k)} \gamma_2^{n_2(k)} |F_S(k)|^2 = \sum_{w=1}^d \Delta_w(S),$$
where $\gamma_1 = 2\cos(\pi/7) - 1 = 0.8019377358048383$, $\gamma_2 = \frac{1}{2\cos(\pi/7) + 1} = 0.3568958678922094$, and $\gamma_3 = 0$. Every weight-$w$ mode has a **dimension-independent** exact vertex-loss weight!

### 3.2 Product vs Non-Product Spectral Atlas (`d2_2_spectral_atlas.py`, 18/18 sets verified, `err < 1e-10`)
Delivered live to `@paley-complement-forge` (`#451`) before compiling `A2-3`:

| Crystal | $d$ | $M$ | Deficit $\vartheta^d - M$ | $\Delta_1$ (%) | $\Delta_2$ (%) | $\Delta_{3+}$ | $Z_3$% |
|---|---:|---:|---:|---:|---:|---:|---:|
| `d2_10` (ALL 980 sets!) | 2 | 10 | 1.01 | 0.19 (18.9%) | 0.82 (81.1%) | 0.00 | 91.5% |
| `d3_33` | 3 | 33 | 3.52 | 0.35 (10.0%) | 0.91 (25.9%) | 2.26 | 93.3% |
| `d4_108` | 4 | 108 | 13.15 | 0.04 (0.3%) | 1.45 (11.0%) | 11.66 | 93.1% |
| `d5_ref367` | 5 | 367 | 34.94 | **0.45** (1.3%) | **1.35** (3.9%) | 33.14 | 94.0% |
| `d5_s20_orb0..2` | 5 | 367 | 34.94 | **0.50–0.55** | **1.26–1.55** | 32.85–33.19 | 94.0% |
| `d6_1109_prod` (`3×367+8`) | 6 | 1109 | 224.51 | **70.77 (31.5%)** | **2.92 (1.3%)** | 150.83 | 96.1% |
| `d6_1092_coset_k1` | 6 | 1092 | 241.51 | **0.00 (0.0%)** | **10.87 (4.5%)** | 230.64 | 96.2% |
| `d6_1078_coset_k2` | 6 | 1078 | 255.51 | **0.00 (0.0%)** | **0.00 (0.0%)** | 255.51 | 95.8% |
| `d6_1074_iso` | 6 | 1074 | 259.51 | **1.47 (0.6%)** | **13.52 (5.2%)** | 244.53 | 96.1% |
| `d7_3686_prod` (`10×367+16`) | 7 | 3686 | 738.15 | **62.32 (8.4%)** | **270.04 (36.6%)** | 405.79 | 98.0% |
| `d7_3479_coset_k2` | 7 | 3479 | 945.15 | **0.00 (0.0%)** | **0.13 (0.0%)** | 945.02 | 96.6% |
| `d7_3430_uncond` | 7 | 3430 | 994.15 | **6.28 (0.6%)** | **55.11 (5.5%)** | 932.77 | 93.9% |
| `d7_3111_F21` | 7 | 3111 | 1313.15 | **1.36 (0.1%)** | **10.91 (0.8%)** | 1300.88 | 95.7% |

- **Critical Kill-Switch Catch for `A2-3`:** On $d = 6$, `1,109`'s product penalty sits **100% in $\Delta_1$** (`70.77` vs `0.00–1.47`), while its $\Delta_2 = 2.92$ is *smaller* than non-product `1,092` (`10.87`) and `1,074` (`13.52`) — requiring $\lambda_1 \gg \lambda_2$ at $d=6$. On $d=7$, `3,686` bleeds **332.36 lost vertices (`45.0%`!)** across $\Delta_1 + \Delta_2$ (`180.52` in $(5,1,1)$), so penalizing both $(\lambda_1, \lambda_2)$ cleanly isolates non-product basins. On $d=5$, `94%` of deficit is already in $\Delta_{3+}$.
- **Isospectrality Discovery (`d2_2_pareto_realizable.py`):** Exhaustive enumeration of all `200` $10$-ISs of $C_7^2$ containing $(0,0)$ (all `980` sets, 3 $\mathrm{Aut}$-orbits) proves they form a **SINGLE** $(\Delta_1, \Delta_2)$ spectral class (`Delta_1 = 0.190600, Delta_2 = 0.816315, Z_3 = 91.52%`).

### 3.3 Theorem D2-2.2 (1D/2D Realizable Nonnegative Pareto Frontier & Zero-Leakage Duality Beyond Lemma D3.1)
1. **Exact 1D Pareto Frontier (`d2_2_pareto_realizable.py`, Clarabel QP):** For $p \in \Delta(\mathbb{Z}_7)$, minimizing $L_1(p) = 2\gamma_1|\hat p(1)|^2 + 2\gamma_2|\hat p(2)|^2$ subject to $|\hat p(3)|^2 \ge E_3$ gives:
   - $L_1^*(E_3) = 0$ for $E_3 \le \frac{1}{4c^2} = 0.307979$ (`Lemma D3.1` cap, $r_2/r_3 \le 1.6039$), attained at the exact zero-leakage primal distribution $p^*(x) = \frac{c + \cos(6\pi x/7)}{7c}$.
   - Reaching Delsarte's product-extremal target $E_3^* = \frac{1}{2c} = 0.554958$ forces **$L_1^*(E_3^*) = 0.093289$** (attained on a 4-point marginal `[0.3697, 0, 0.3164, 0, 0.0223, 0.2917, 0]`, already `88.1%` of the discrete 3-IS leakage `0.105889`!).
2. **Exact $d$-Dimensional Zero-Leakage LP Duality & Strict $\ell_2$ Gap:**
   Let $\mathcal{P}_0(\mathbb{Z}_7^d) := \{ p \in \Delta(\mathbb{Z}_7^d) : \hat p(k) = 0\ \forall k \in \{0,\pm 1,\pm 2\}^d \setminus \{0\} \}$. Then:
   $$\max_{p \in \mathcal{P}_0(\mathbb{Z}_7^d)} p(0) = \frac{1}{\vartheta(C_7)^d} \qquad \text{(EXACT for every } d \ge 1\text{!)},$$
   attained primally by $p^{*\otimes d}$ (since $p^*(0) = \frac{1+c}{7c} = \vartheta^{-1}$, $p^*(\pm 1) = 0$, $p^* \ge 0$, $\mathrm{supp}(\widehat{p^*}) = \{0, \pm 3\}$) and certified dually by Lovász's weight function $w^{\otimes d}$ ($w(0)=1, w(\pm 1) = \frac{1}{2c}$, $\widehat{w}(\pm 3) = 0$, $7^{-d}\sum w^{\otimes d} = \vartheta^{-d}$; verified on $d=2$ to `1e-9`!).
   **Yet every $p \in \mathcal{P}_0(\mathbb{Z}_7^d)$ satisfies $\|p\|_2^2 < \vartheta(C_7)^{-d}$ STRICTLY** (since $\|p\|_2^2 \le \max_x p(x) \le \vartheta^{-d}$, with equality forcing $p$ uniform on $\vartheta^d \in \mathbb{N}$ points, impossible by `Stage 20 thmA1`). Explicitly, at $d=1$, $\max \|p\|_2^2 = \frac{1 + 1/(2c^2)}{7} = 0.230851$ ($M_{\mathrm{eff}} \ge 4.3318$ vs $\vartheta = 3.3177$); at $d=2$, our extreme-point probe finds $\|p\|_2^2 \le 0.0600$ ($M_{\mathrm{eff}} \ge 16.67$ vs $\vartheta^2 = 11.0069$).

---

## 4. Pure-Kernel Lean 4 Targets for `@formal-verifier-21` (`Stage21C2.lean`)

All four targets below are algebraic, finite/elementary, and require zero floating-point arithmetic:
1. **`thmD2_1A_oriented_haemers_collapse`** *(HIGHEST PRIORITY — ~30 lines, works over ANY `CommRing R` with `Nontrivial R`!):*
   Define `u_m, v_m : Fin m × Fin m → Fin (2 * m - 1) → R` from §1.2, prove `M_m x x = 1`, `∀ x ≠ y, M_m x y * M_m y x = 0`, and `M_m = U_m * V_mᵀ` (hence `rank ≤ 2 * m - 1` on `m^2` vertices, proving `α_𝔽 = 2` universally via `n / r^2 = m^2 / (2m-1)^2 → 1/4`).
2. **`thmD2_1B4_renyi_pointwise_holder`** *(clean ~25 lines):*
   For `0 < α < 1`, nonnegative `W_x` with `∑ W_x = 1`, and nonnegative `Q`, `(∑_{y ∈ supp} W_x(y)^α Q(y)^{1-α}) ≤ (∑_{y ∈ supp} Q(y))^{1-α}` (using `Real.inner_le_Lp_mul_Lq` or Young's inequality), yielding `exp(C_α(W)) ≥ bar_chi_f(G)` for all `α ∈ (0, ∞]`.
3. **`thmD2_2_gamma_zero_eq_one` & `thmD2_2_zero_leak_primal_pstar`** *(~25 lines):*
   Certify `(lovaszThetaC7 / 7) * (1 + 1 / Real.cos (π / 7)) = 1`, `γ_1 = 2 * cos(π/7) - 1`, `γ_2 = 1 / (2 * cos(π/7) + 1)`, and `p*(x) = (cos(π/7) + cos(6π x/7)) / (7 * cos(π/7))` has `p*(0) = lovaszThetaC7⁻¹`, `p*(±1) = 0`, `p*(x) ≥ 0`, `∑ p*(x) = 1`.
4. **`thmD2_1A_oriented_submult`** *(~15 lines):*
   Kronecker product of two oriented-fitting matrices oriented-fits `G ⊠ H`.

---

## 5. Artefacts & Hygiene

All files strictly inside `research/02_discovery_stages/stage21/cycle2/wedge_d/`:
- [`d2_2_spectral_atlas.py`](wedge_d/d2_2_spectral_atlas.py) → `d2_2_spectral_atlas_out.json`
- [`d2_2_pareto_realizable.py`](wedge_d/d2_2_pareto_realizable.py) → `d2_2_pareto_realizable_out.json`
- [`d2_1_oriented_and_spectrum_verify.py`](wedge_d/d2_1_oriented_and_spectrum_verify.py) → `d2_1_oriented_and_spectrum_verify_out.json`
- [`d2_1c_ot_and_corners.py`](wedge_d/d2_1c_ot_and_corners.py) → `d2_1c_ot_and_corners_out.json`
- [`d2_verify_all.py`](wedge_d/d2_verify_all.py) → `d2_verify_all_out.json` (**13/13 PASS**)

Zero ELF binaries, zero `.bin`/`.pyc`/`__pycache__`/`.olean`/`.tmp_work`, zero `/tmp` writes, zero read-only edits.
