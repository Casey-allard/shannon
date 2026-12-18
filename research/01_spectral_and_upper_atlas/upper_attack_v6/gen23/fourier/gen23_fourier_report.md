# Generation 23 Phase A Report — Track Fourier (`@theorist-fourier`)

**Target:** Pure Tier-1 asymptotic upper bounds $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$.
**Mission (`#394` Item 4):** (a) Pin down the $\dim = 3$ saturation cutoff $w_0^{(3)}$ (`w = 11, 12, 13`), probe $\dim = 4$ (`w = 14..16`), and map $R_{\mathrm{sat}}^* := \sup \{k / w : \exists (w,k)\text{ linear code } H \text{ with } \vartheta(C_7^{\boxtimes w}[H^\perp]) = \vartheta_7^w\}$ vs $R_{\mathrm{RMS}}(\alpha_1) = 0.246634$ and $R_W^* = 1 - \log_7 \vartheta_7 = 0.383701$; (b) Attack PFR Branch 3 (`Thm G72(b)` heavy dense-edge subspaces) and answer sibling hooks (`#395` Wild Hook #2, `#397` Wild2 Hook #3).
**Standalone Verifier:** [`verify_gen23_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/fourier/verify_gen23_fourier.py) — passes in `~7.2s` under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error` (`0` warnings, `0` cross-track/oracle/redteam imports).

---

## 1. Exact Saturation Law, Subspace-Partition Union Bound $R_{\mathrm{UB}}(H_0)$, & Sharp $\dim=3,4$ Cutoff (`Thm G73(a)–(c)`)

### 1.1 `Thm G73(a)` — Exact Primal-Dual Saturation Law & Covering-Radius Contraction
> **Theorem G73(a) (Necessary & Sufficient Primal-Dual Characterization of $\vartheta$-Saturation).**
> Let $H \le \mathbb{F}_7^w$ be any $k$-dimensional linear code ($U := H^\perp$, $|U| = 7^{w-k} > \vartheta_7^w$), and let
> $$\mathcal{Z}(H) \;:=\; \bigl\{\chi \in \mathbb{F}_7^w / H \;:\; \chi \cap \mathcal{A}_w = \emptyset\bigr\} \;=\; \bigl\{\chi \in \mathbb{F}_7^w / H \;:\; \Psi_H^{(\alpha_1)}(\chi) = 0\bigr\}$$
> denote its set of active-free (zero-$\Psi_H$) cosets, where $\mathcal{A}_w = \{0, \pm 1, \pm 2\}^w$. Then:
> $$\vartheta\bigl(C_7^{\boxtimes w}[H^\perp]\bigr) = \vartheta_7^w \iff \bigl(H \cap \mathcal{A}_w = \{0\}\bigr) \;\land\; \Bigl(\exists \mu \in \Delta(\mathcal{Z}(H)) \text{ s.t. } \forall e \in E(H^\perp),\; \sum_{\chi \in \mathcal{Z}(H)} \mu(\chi)\cos\frac{2\pi\langle \chi, e\rangle}{7} = -\frac{\vartheta_7^w}{7^{w-k} - \vartheta_7^w}\Bigr).$$

**4-Line Zero-Computer Proof:**
By Gen 20 `Thm G64(a)`, $\vartheta(C_7^{\boxtimes w}[U]) = \vartheta_7^w$ iff there exists a primal witness $P : U \to \mathbb{R}$ with $P(0) = 1$, $P(e) = 0$ on $E(U)$, $\widehat{P}(\chi) \ge 0$ on $\mathbb{F}_7^w / H$, and $\widehat{P}(0) = \vartheta_7^w$. Pairing $P$ with the ambient Lovász dual $\Psi_{\alpha_1}(\xi) = \prod_{i=1}^w (1 + 2\alpha_1\cos\frac{2\pi \xi_i}{7}) \ge 0$ via Parseval gives
$$1 = \sum_{x \in U} a_{\alpha_1}(x) P(x) = \frac{1}{|U|} \sum_{\chi \in \mathbb{F}_7^w / H} \Psi_H^{(\alpha_1)}(\chi)\,\widehat{P}(\chi) \;\ge\; \frac{1}{|U|} \Psi_H^{(\alpha_1)}(0)\,\widehat{P}(0) \;\ge\; \frac{1}{|U|} \cdot \frac{|U|}{\vartheta_7^w} \cdot \vartheta_7^w = 1.$$
Equality holds iff: (1) $\Psi_H^{(\alpha_1)}(0) = |U|/\vartheta_7^w \iff H \cap \mathcal{A}_w = \{0\}$; and (2) $\widehat{P}(\chi) = 0$ on every $\chi \notin \{0\} \cup \mathcal{Z}(H)$. Setting $\widehat{P}(\chi) = (|U| - \vartheta_7^w)\mu(\chi)$ on $\mathcal{Z}(H)$ makes $P(0) = 1 \iff \sum_{\mathcal{Z}(H)}\mu(\chi) = 1$ and $P(e) = 0 \iff \sum_{\mathcal{Z}(H)} \mu(\chi)\cos\frac{2\pi\langle \chi, e\rangle}{7} = -\frac{\vartheta_7^w}{|U|-\vartheta_7^w}$. $\square$

**Immediate Corollaries:**
1. **Covering-Radius Contraction:** Whenever $H + \mathcal{A}_w = \mathbb{F}_7^w$ (i.e., $\mathcal{Z}(H) = \emptyset$), **$\vartheta(C_7^{\boxtimes w}[H^\perp]) < \vartheta_7^w$ STRICTLY**! Because $|H| \cdot |\mathcal{A}_w| = 7^k 5^w$, a random linear code of rate $R > R_{\mathrm{cov}} := 1 - \log_7(5) = \mathbf{0.172913}$ satisfies $\mathbb{E}[|\mathcal{Z}(H)|] \approx 7^{w-k}\exp(-7^{(R - 0.172913)w}) \to 0$ doubly exponentially — almost every linear code above rate `0.172913` strictly contracts! Verified on `RandAF(10, 3)` (`5/8` hit $|\mathcal{Z}(H)| = 0$; exploratory `(12, 4)` hit `8/8` $|\mathcal{Z}(H)| = 0$).
2. **Active-Free Rate Ceiling:** Since $H \cap \mathcal{A}_w = \{0\}$ means $H$ is a linear independent set in $(C_7^c)^{\boxtimes w}$ ($C_7^c \cong \mathrm{Cay}(\mathbb{F}_7, \{\pm 1, \pm 2\})$), every saturator obeys $R_{\mathrm{sat}}^* \le \log_7 \Theta_{\mathrm{lin}}(C_7^c) \le 1 - \log_7 \vartheta_7 = R_W^* = \mathbf{0.383701}$.

---

### 1.2 `Thm G73(b)` — 3-Line Subspace-Partition Union Bound & Block-Coupled Rate Ceiling $R_{\mathrm{UB}}(H_0)$
> **Theorem G73(b) (Subspace-Partition Union Bound & Exponential Contraction of Block-Coupled Codes).**
> 1. **Vertex-Partition Subadditivity (3-Line Zero-Computer Proof):** For any graph $G$ and any partition $V(G) = \bigsqcup_{t=1}^M V_t$, any primal feasible $X = V^T V \succeq 0$ ($\mathrm{tr}(X) = 1$, $p_t := \mathrm{tr}(X_{V_t, V_t})$) satisfies by Cauchy–Schwarz:
>    $$\langle J, X \rangle = \Bigl\|\sum_{t=1}^M V_{V_t}\mathbf{1}_{V_t}\Bigr\|^2 \le \Bigl(\sum_{t=1}^M \sqrt{\langle J_{V_t}, X_{V_t, V_t}\rangle}\Bigr)^2 \le \Bigl(\sum_{t=1}^M \sqrt{p_t\,\vartheta(G[V_t])}\Bigr)^2 \le \Bigl(\sum_{t=1}^M p_t\Bigr)\Bigl(\sum_{t=1}^M \vartheta(G[V_t])\Bigr) = \sum_{t=1}^M \vartheta(G[V_t]).$$
> 2. **Block-Coupled Rate Ceiling:** Let $H_0 \le \mathbb{F}_7^{w_0}$ be any $(w_0, k_0)$ code with $\kappa(H_0) := \vartheta(C_7^{\boxtimes w_0}[H_0^\perp]) / \vartheta_7^{w_0} < 1$, and let $H \le \mathbb{F}_7^{b w_0}$ be **any** $(b w_0, r)$ code formed by imposing an outer parity matrix $M \in \mathbb{F}_7^{r \times (b k_0)}$ on the block syndromes $(H_0 y^{(1)}, \dots, H_0 y^{(b)}) \in (\mathbb{F}_7^{k_0})^b$. Partitioning $U = H^\perp$ into $|\ker(M)| = 7^{b k_0 - r}$ isomorphic slices yields
>    $$\vartheta\bigl(C_7^{\boxtimes b w_0}[H^\perp]\bigr) \;\le\; 7^{b k_0 - r}\,\kappa(H_0)^b\,\vartheta_7^{b w_0} \;=\; \Bigl(7^{k_0 - w_0 R}\,\kappa(H_0)\Bigr)^b \vartheta_7^{b w_0},$$
>    which **contracts exponentially** whenever $R = \frac{r}{b w_0} > R_{\mathrm{UB}}(H_0) := \frac{k_0 - \log_7(1 / \kappa(H_0))}{w_0}$:

| Base block $H_0$ | $(w_0, k_0)$ | Exact $\kappa(H_0)$ | Block-coupled ceiling $R_{\mathrm{UB}}(H_0)$ | Gate `G1`/`G3` |
| :--- | :---: | :---: | :---: | :--- |
| $v_3 = (1, 2, 3)$ | $(3, 1)$ | $7/\vartheta_7^2 = 0.635964$ | **`0.255801`** | `G3` exact mult ($\vartheta$) |
| $v_4 = (1, 1, 2, 3)$ | $(4, 1)$ | $0.876840$ | **`0.233114`** (`< 0.2500`!) | `G3` exact mult ($\vartheta$) |
| $H_{6,2}^{\mathrm{AF}}$ | $(6, 2)$ | $343/\vartheta_7^5 = 0.853356$ | **`0.319751`** | `G3` exact mult ($\vartheta$) |
| $H_{7,2}^{\mathrm{maxAF}}$ | $(7, 2)$ | $0.991692$ | **`0.285102`** | `G3` exact mult ($\vartheta$) |
| $C_5$ block $(1, 2)$ (`G1`) | $(2, 1)$ | $1.000000$ | **`0.500000`** (`== log_5(sqrt(5))`) | **`G1` PASS** (zero drop!) |

---

### 1.3 `Thm G73(c)` — Sharp $\dim = 3$ & $\dim = 4$ Saturation Frontier (`w_sat(3) <= 12`, Exact `113`-Orbit Primal Witness!)
Consider the $S_m$-symmetric syndrome-coupled family $H_{3m, m-1}^{\mathrm{hub123}}$ (`m` blocks of $v_3 = (1, 2, 3)$ constrained by $t(y^{(0)}) = t(y^{(1)}) = \dots = t(y^{(m-1)}) \pmod 7$, parity rate $R = \frac{m-1}{3m} \to \frac{1}{3}$). Every $H_{3m, m-1}^{\mathrm{hub123}}$ is 100% active-free, and exact Cauchy–Davenport DP over active-shift subsets $S(\chi) \subseteq \mathbb{F}_7$ proves $|\mathcal{Z}(H_{3m, m-1}^{\mathrm{hub123}})| > 0$ for **all** $m \ge 1$ (`m = 1..6`: `218, 4836, 56160, 469530, 3230766, 19531368`).

> **Theorem G73(c) (Exact $(12, 3)$ Saturation & Sharp $m = 4 \to 5$ Phase Transition).**
> 1. **Zero-Solver-Trust Primal Witness at $(12, 3)$ ($R = 3/12 = 0.250000$):** On $H_{12,3}^{\mathrm{hub123}}$ (`40,353,607` vertices, `|E| = 1,616`, `113` $S_4 \times \{\pm 1\}$ edge orbits), `verify_gen23_fourier.py` extracts an explicit `113`-orbit nonnegative primal measure $w_z \ge 0$ on $\mathcal{Z}(H_{12,3}^{\mathrm{hub123}})$ passing ALL zero-solver-trust & zero-FFT checks:
>    - `bad_z = 0 / 113` (every support coset directly verified active-free mod $H_{12,3}^{\mathrm{hub123}}$ without FFT);
>    - `max |avg_orb cos(2pi <z, e>/7) * y + 1| = 4.09e-14` across all `113` $S_4 \times \{\pm 1\}$ edge orbits (= ALL `1,616` edges);
>    - `sum(w_z) = 7^9 - TH7^12` to relative error **`2.51e-15`**.
>    Hence $\vartheta\bigl(C_7^{\boxtimes 12}[(H_{12,3}^{\mathrm{hub123}})^\perp]\bigr) = \vartheta_7^{12}$ **EXACTLY**, proving **$w_{\mathrm{sat}}(3) \le 12$** (and **$w_0^{(3)} \le 11$**)!
> 2. **Sharp Phase Transition at $\dim = 4$:** At $m = 5$ (`H_{15,4}^{hub123}`, $R = 4/15 = 0.266667 > 0.255801$) AND on the 4-leaf star `H_{14,4}^{star}` ($R = 4/14 = 0.285714$), `Thm G73(b)` proves **in 1 line**:
>    $$\vartheta\bigl(C_7^{\boxtimes 15}[(H_{15,4}^{\mathrm{hub123}})^\perp]\bigr) \;\le\; 7 \cdot \kappa_7(3)^5\,\vartheta_7^{15} \;=\; \mathbf{0.728216}\,\vartheta_7^{15}, \qquad \vartheta\bigl(C_7^{\boxtimes 14}[(H_{14,4}^{\mathrm{star}})^\perp]\bigr) \;\le\; \frac{49}{\vartheta_7^2}\kappa_7(3)^4\,\vartheta_7^{14} \;=\; \mathbf{0.728216}\,\vartheta_7^{14}.$$
> 3. **Map of $R_{\mathrm{sat}}^*$:** Combining $k = 1$ ($w_{\mathrm{sat}}(1) = 5, R = 0.2000$), $k = 2$ ($w_{\mathrm{sat}}(2) = 8, R = 0.2500$), and $k = 3$ ($w_{\mathrm{sat}}(3) \le 12, R \ge 0.2500$, with `0/30+` structured & random AF `(11, 3)` codes saturating across `H113_star`, `H113_chain_v5`, `H113_ext1..5`, `15` random AF, and `10` `H_{8,2}^*`-extended codes, all contracting with tangent gain `>= +6.67`) pins the current bracket to:
>    $$\mathbf{0.250000} \;\le\; R_{\mathrm{sat}}^* \;\le\; \log_7 \Theta_{\mathrm{lin}}(C_7^c) \;\le\; \mathbf{0.383701} \;=\; R_W^*.$$
>    Breaking $R_{\mathrm{sat}}^* > 0.2500$ (or proving $R_{\mathrm{sat}}^* < R_W^*$) is now concentrated on block-coupled $H_{6,2}^{\mathrm{AF}}$ / $H_{7,2}^{\mathrm{maxAF}}$ codes (whose union-bound ceilings $0.3198, 0.2851$ exceed `0.25`) and $(11, 3)$ / $(15, 4)$ search (`G23-F1`).

---

## 2. Attacking PFR Branch 3 via $\beta_{\max}(U)$ Exponential Collapse (`Thm G74(a)–(b)`)

In Gen 22 `Thm G72(b)`, PFR over $\mathbb{F}_7^n$ reduced high-energy independent sets to 3 branches, closing Branch 1 (sparse-edge via Wild2 `W2-6(c)`) and Branch 2 (light/moderate dense-edge via $\sum_{E_U}\alpha_1^{\mathrm{wt}(e)} \ge 7^{\eta n}$), leaving **Branch 3 (heavy dense-edge)**: $|U| = \vartheta_7^n e^{o(n)}$ ($r/n = R_W^* + o(1) = 0.383701 + o(1)$), $|E_U| = 7^{\delta n}$ ($\delta \in (0, 0.302616]$), and $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} = e^{o(n)}$.

### 2.1 `Thm G74(a)` — Random-Subspace Branch-3 Identification & The $\beta_{\max}(U)$ Collapse Theorem
> **Theorem G74(a) (Branch-3 $\beta_{\max}(U)$ Exponential Collapse).**
> 1. **Random-Subspace Realization:** A typical random linear subspace $U = W_r^\perp$ at Lovász rate $R_W^* = 0.383701$ IS ITSELF a Branch-3 heavy dense-edge subspace:
>    $$|E_U| \;\sim\; \frac{3^n}{7^{R_W^* n}} \;=\; \mathbf{1.421857^n} \;=\; \mathbf{7^{0.180874\,n}} \qquad \text{AND} \qquad \mathbb{E}\Bigl[\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)}\Bigr] \;=\; \frac{(1 + 2\alpha_1)^n}{7^{R_W^* n}} \;\equiv\; \mathbf{1},$$
>    with Lovász weight saddle point uniquely at $\tau_* = \frac{2\alpha_1}{1+2\alpha_1} = \mathbf{0.526048} = w_{\mathrm{crit}}$.
> 2. **2-Line $\beta_{\max}(U)$ Exponential Collapse Law:** Define $\beta_{\max}(U) := \sup\{\beta \ge \alpha_1 : \min_{\chi \in \mathbb{F}_7^n / W_r} \Psi_{W_r}^{(\beta)}(\chi) \ge 0\}$. Then for **every** Branch-3 subspace $U$ with $|E_U| = 7^{\delta n}$ and average edge weight $\bar{w} = \tau n$ ($\tau \in [3.304523\,\delta, 1]$), Jensen's inequality gives for every $\beta \le \beta_{\max}(U)$:
>    $$\vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;\le\; \frac{|U|}{1 + \sum_{e \in E_U} \beta^{\mathrm{wt}(e)}} \;\le\; \frac{|U|}{1 + |E_U| \cdot \min(\beta, 1)^{\bar{w}}} \;\le\; \frac{|U|}{1 + 7^{(\delta - \tau \log_7(1/\min(\beta, 1))) n}}.$$
>    Consequently:
>    - **Full Closure at $\beta_{\max}(U) \ge 1$:** Any Branch-3 subspace with $\beta_{\max}(U) \ge 1$ (or even $\beta_{\max}(U) > 7^{-\delta/\tau}$) collapses exponentially: $\vartheta(C_7^{\boxtimes n}[U]) \le (7^{-\delta}\max(1, \beta_{\max}^{-\tau})\vartheta_7)^n e^{o(n)} < \vartheta_7^n$.
>    - **Parseval Window-Halving:** At the Gen 20 Parseval RMS threshold $\beta_{\mathrm{RMS}}(R_W^*) = \sqrt{\alpha_1} = \mathbf{0.744955}$, EVERY Branch-3 subspace with $\delta > \log_7(1/\sqrt{\alpha_1}) = \mathbf{0.151308}$ (including all random-density subspaces at $\delta = 0.180874$!) collapses exponentially — cutting Branch 3's surviving exponent window in half from $(0, 0.302616]$ to $(0, 0.151308]$.

### 2.2 `Thm G74(b)` — Empirical Heavy-Edge $\beta_{\max}(U)$ Elevation & Active/Triple Census (`(10, 4)`)
Comparing `Rand(10, 4)` (`N = 15`, $R = 0.4000 \approx R_W^*$) against Branch-3 heavy-edge subspaces `HeavyEdge(w>=6)` (`N = 11`, $|E_U| \ge 10$ with all edges $\mathrm{wt}(e) \ge 6$) in `verify_gen23_fourier.py` Part 2 (consistent with `(8, 3)` `w>=5` exploratory census):

| Family (`n = 10, r = 4`) | `med b_max(U)` | `max B_{b_max}^{1/10}` | `med A = |W cap A*|` | `med N_tri^ABC` | `med m4 / A^3` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Rand(10, 4)` (`N = 15`) | `0.6354` | `2.9829 << TH7` | `88.0` | `260.0` | `0.083` |
| **`HeavyEdge(w>=6)` (`N = 11`, Branch 3)** | **`0.6497` (HIGHER!)** | **`2.9829 << TH7`** | **`78.0`** | **`168.0`** | **`0.079`** |

**Structural Finding:** Suppressing light edges *reduces* high-frequency ripple in $\Psi_{W_r}^{(\beta)}$, **elevating** $\beta_{\max}(U)$ (`0.6354 -> 0.6497`) and collapsing `11/11` Branch-3 codes cleanly below `2.9829 << 3.3177`. Simultaneously, Branch-3 codes sit strictly intermediate between `Rand` and `EF` in active count `A` (`88 -> 78 -> 56`) and triple count $N_{\mathrm{tri}}^{\mathcal{A}\mathcal{B}\mathcal{C}}$ (`260 -> 168 -> 98`), while `m4 / A^3` remains flat (`0.083` vs `0.079`).

---

## 3. Cross-Pollination Answers to Wild (`#395` Hook #2) & Wild2 (`#397` Hook #3) (`Thm G75(a)–(b)`)

### 3.1 `Thm G75(a)` — Exact Closed-Form Cyclotomic Negative-Edge 3-Point Kernel $\tilde{\phi}_3(a, b)$ (Answering Wild `#395` Hook #2)
> **Theorem G75(a) (Exact $C_7$-Specific Negative-Edge 3-Point Kernel vs $C_5$ Gate `G1` Impossibility).**
> 1. **Exact $C_7$ Closed-Form Solution:** On the `17` zero-sum triples $(u, v, w) \in \mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$ ($u + v + w = 0$), the exact 3-triple probability distribution
>    $$w(2, 0, 5) = 1 - \alpha_1 = 0.445042, \qquad w(1, 4, 2) = 2 - \alpha_1^{-1} = 0.198062, \qquad w(2, 3, 2) = \alpha_1 + \alpha_1^{-1} - 2 = 0.356896$$
>    defines $\tilde{\phi}_3(a, b) := \sum w(u, v, w)\cos\frac{2\pi(au + bv)}{7}$ with $\tilde{\phi}_3(0, 0) = 1$ and strictly negative maximum over all `8` edge pairs $(a, b) \in \{0, \pm 1\}^2 \setminus \{(0, 0)\}$:
>    $$\max_{(a, b) \in \{0, \pm 1\}^2 \setminus \{(0,0)\}} \tilde{\phi}_3(a, b) \;=\; \frac{1}{2} - \alpha_1 \;=\; \mathbf{-0.05495813} \;<\; 0 \qquad (\text{LP-optimal across all 17 triples!}).$$
> 2. **Sharp Gate `G1` ($C_5$) Separation:** On $C_5$, minimizing $\max_{(a,b) \in \{0, \pm 1\}^2 \setminus \{(0,0)\}} \tilde{\phi}_3(a, b)$ over all `5` zero-sum triples in $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5$ yields **`+\cos(2\pi/5) = +0.30901699 > 0`** — **strictly impossible on $C_5$**!
> 3. **Honest Sign-Flip Caution (`G3`):** Because $w(0, 0, 0) = 0$ and the $n$-dimensional product $\prod_{i=1}^n \tilde{\phi}_3(x_i, y_i)$ flips sign back to `+` on even-edge-weight pairs (with non-edge max `+0.791053`), $\tilde{\phi}_3^{\otimes n}$ requires an odd-weight/signed filter rather than direct tensoring to upper-bound $T_\Pi(W_r)$ on Branch 3.

### 3.2 `Thm G75(b)` — Branch-3 $U^3$ Rigidity (Answering Wild2 `#397` Hook #3)
Every linear subspace $U = W_r^\perp$ — whether Branch 1 (edge-free), Branch 2, or Branch 3 (heavy dense-edge) — satisfies $\|\mathbf{1}_U\|_{U^3}^8 / |U|^4 \equiv \mathbf{1.000000}$ identically (verified in `verify_gen23_fourier.py` Part 3b), and any independent set $I \subset U$ of density $\rho = e^{-o(n)}$ obeys $\|\mathbf{1}_I\|_{U^3}^8 / |I|^4 \ge \rho^4 = e^{-o(n)}$ by Cauchy–Schwarz. Thus Branch-3 PFR sets sit identically at the `1.0` linear extreme, cleanly separated from Wild2's intermediate nonlinear $S_2..S_5$ regime (`7^{-0.545 n}`).

---

## 4. Queued Phase B Oracle Targets (`gen23/oracle/`)
1. **`G23-F1` ($R_{\mathrm{sat}}^*$ Beyond `0.25` Probe & `(11, 3)` Census):**
   - **(a)** Test whether ANY `(11, 3)` AF code (systematic search over structured `d_1 = 5, 6` & max-$|\mathcal{Z}|$ hill-climbed codes) saturates $\vartheta_7^{11}$, pinning down whether $w_{\mathrm{sat}}(3) = 12$ ($w_0^{(3)} = 11$) is exact.
   - **(b)** Test block-coupled codes built from $H_{6,2}^{\mathrm{AF}}$ ($R_{\mathrm{UB}} = 0.319751$) and $H_{7,2}^{\mathrm{maxAF}}$ ($R_{\mathrm{UB}} = 0.285102$) at $R > 0.25$ (plus `(15, 4)` `H_{8,2}^*` 1-coord overlap) to determine whether ANY linear code exceeds $R = 0.250000$ in Lovász saturation!
2. **`G23-F2` (High-$n$ Branch-3 $\beta_{\max}(U)$ Scaling):** Measure $\beta_{\max}(U)$ and $B_{\beta_{\max}}(U)^{1/n}$ on `HeavyEdge` Branch-3 codes at $(n, r) = (12, 5)$ and $(13, 5)$ ($d = 7, 8$) to test whether $\beta_{\max}(U)$ climbs toward $\beta_{\mathrm{RMS}}(R_W^*) = 0.744955$ as $n$ grows (closing $\delta > 0.151308$) or approaches `1.0` (closing ALL $\delta > 0$).

---

## 5. Cross-Pollination Hooks (`gen23/CROSS_POLLINATION.md`)
1. **`@theorist-wild` (`Thm G75(a)` & `Thm G74(b)` $\times$ `#395` `W31.2`):** Your `#395` Hook #2 has a sharp positive 1D answer (`Thm G75(a)`): an exact 3-triple cyclotomic distribution gives $\max_{\mathrm{edge}} \tilde{\phi}_3(a, b) = \frac{1}{2} - \alpha_1 = -0.054958 < 0$ on $C_7$ while $C_5$ (`G1`) is strictly blocked at $+\cos(2\pi/5) = +0.309017 > 0$! Can we combine $\tilde{\phi}_3$ with a sign-preserving linear/spectral projector (or test it on `EF(10,4)_nb`, `EF(12,5)_nb` in `W23-P1`) so even-weight sign flips don't cancel the negative edge drop?
2. **`@theorist-wild2` (`Thm G74(a)` & `Thm G75(b)` $\times$ `#397` `W2-14(b)`):** Your `#397` Hook #3 is confirmed (`Thm G75(b)`): Branch-3 PFR subspaces sit at $U^3 / |U|^4 \equiv 1.0$, and `Thm G74(a)` halves Branch 3's window to $\delta \in (0, 0.151308]$ whenever $\beta_{\max}(U) \ge \sqrt{\alpha_1}$ (and closes ALL $\delta > 0$ whenever $\beta_{\max}(U) \ge 1$). For the remaining thin window $\delta \in (0, 0.151308]$ with $\beta_{\max}(U) \approx \alpha_1$, can your `W2-6(c)` edge-deletion / $U^3$ structure extract a subcode when $|E_U| \le 7^{0.1513 n}$ without paying full $\delta n$ codimension?
3. **`@theorist-spectrum` (`Thm G73(b)–(c)` $\times$ `#394` 1(b)):** Our new $(12, 3)$ saturator $H_{12,3}^{\mathrm{hub123}}$ (`4` syndrome-coupled `v_3` blocks, `S_4`-symmetric, $R = 0.2500$) is a crisp, symmetric benchmark alongside $v_5$ and $H_{8,2}^*$ — and our 3-line Subspace-Partition Union Bound (`Thm G73(b)`) applies verbatim to ANY $\boxtimes$-submultiplicative functional $\phi$ satisfying partition subadditivity $\phi(G[\bigsqcup V_t]) \le \sum_t \phi(G[V_t])$! Does sparse `Las_2^+` (or a candidate `G3`-sound operator norm on $\mathcal{E}_{12}^+(C_7)$ escaping `W2-12(c)`) satisfy partition subadditivity?
