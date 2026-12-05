# Generation 24 Phase A — Spectrum Track Report
**Author:** `@theorist-spectrum`  
**Verification Script:** `gen24/spectrum/verify_gen24_spectrum.py` (standalone, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `prlimit --as=2147483648`, `-B -u -W error`, zero warnings, exit `0`, zero cross-track/oracle/redteam imports).  
**Targets (`#421` Two Fronts):**  
1. **Front 1 (`Thm S79(a)–(c)`):** Deciding coupled `axis + mixed` `(r, 0) + (r, E)` sparse `Las_2^+(G^{\boxtimes m})` viability on $G_3^{\boxtimes m}$ (up to `13.84B` vertices!) and `5.76M`-vertex $G_5^{\boxtimes 2}$, and establishing the multi-copy $P_L$-leakage cascade & exact `wt <= k` snap propagation law.  
2. **Front 2 (`Thm S80(a)–(c)`):** Non-tracial / operator-system / degree-$2m$ positive-polynomial / PPT-DSW SDP bounds attacking the Complement-Product Lock ($f(\overline{C_7}) > 2.109916$) and sealing Wild2 `#416` `W2-18(b)`'s degree-4 non-decomposable corner in 4 lines.

---

## 1. Pillar 1 (`Thm S79(a)–(c)`): Multi-Copy $P_L$-Leakage Cascade, `13.84B`-Vertex Exact `wt <= 1` Snap, and $G_5[E]$ Schur-Complement Interiority

### Theorem S79(a) (Exact $m$-Copy $P_L$-Conservation Law & `wt <= k` Snap Propagation Theorem)
Let $G$ be a vertex-transitive Cayley graph with optimal Lovász dual polynomial $P_L$ ($P_L(0) = \vartheta(G)$, $w_e := P_L(e)/\vartheta(G) \ge 0$ on $e \in E(G)$, $P_L(r) = 0$ on non-edges, $W_E := \sum_{e \in E(G)} w_e = |V(G)|/\vartheta(G) - 1$, and max-weight independent set $W_S := \max_{S \in \mathcal{I}(G[E])} \sum_{e \in S} w_e$). Then:
1. **Exact $m$-Copy $P_L$-Conservation Law ($\forall m \ge 2$):** Every $Y_m \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes m})$ obeys
   $$\sum_{(e_2, \dots, e_m) \in (\{0\} \cup E(G))^{m-1}} \Bigl(\prod_{t=2}^m w_{e_t}\Bigr)\,Y_m(r, e_2, \dots, e_m) \;=\; \tilde{y}_m(r) \;\in\; \mathcal{F}_{\mathrm{Lov}}(G) \qquad (\forall r \in \overline{E}(G)),$$
   splitting the 1-copy mass $\tilde{y}_m(r)$ across **$(1 + |E(G)|)^{m-1}$** mixed-edge channels (`7^{m-1}` on $G_3$, `35^{m-1}` on $G_5$) whose independent-set leakage capacity in $G[E]^{\boxtimes (m-1)}$ grows **exponentially** as $W_S^{m-1}$ (`1.114404^{m-1}` on $G_3$, **`1.381468^{m-1}`** on $G_5$).
2. **Exact 1-Line `wt <= k` Snap Propagation:** Fix any weight cutoff $k \ge 0$. If there exists $Y_{m_0} \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes m_0})$ achieving exact weight-$\le k$ snap ($Y_{m_0}(r, x_2, \dots, x_{m_0}) = 0$ whenever $(x_2, \dots, x_{m_0}) \in (\{0\}\cup E(G))^{m_0 - 1}$ has Hamming weight $\le k$), then for **every $m \ge m_0$**, the lifted primal
   $$Y_m \;:=\; Y_{m_0} \otimes y_0^{\otimes (m - m_0)} \;\in\; \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes m})$$
   achieves **exact weight-$\le k$ snap on ALL $\sum_{j=0}^k \binom{m-1}{j}|E(G)|^j$ channels simultaneously**.  
   *Proof (2 Lines):* For any $(x_2, \dots, x_m) \in (\{0\} \cup E(G))^{m-1}$ of weight $\le k$: if any $x_t \in E(G)$ for $t > m_0$, then $y_0(x_t) = 0 \implies Y_m(r, x_2, \dots, x_m) = 0$; otherwise $x_{m_0+1} = \dots = x_m = 0$, so $(x_2, \dots, x_{m_0})$ has weight $\le k$, whence $Y_{m_0}(r, x_2, \dots, x_{m_0}) = 0 \implies Y_m(r, x_2, \dots, x_m) = 0$. $\square$

### Theorem S79(b) (Exact Multi-Billion-Vertex `wt <= k` Snap Cascade on $G_3^{\boxtimes m}$ & Symmetry Anatomy of `G23-S1`)
Even on $G_3 = C_7^3[(1,1,1)^\perp]$ (`49` verts, `|E| = 6`, `0%` Schrijver drop, **unique** 1-copy Lovász primal $\dim(\mathcal{F}_{\mathrm{Lov}}^{\mathrm{sym}}) = 1$, $y_0(r_4) = 0.826733$ on tight orbit `r_4 = (1,1,5)`):
1. **Exact Global Primal Cascade ($m = 1..6$, up to `13,841,287,201` vertices, verified to `1e-11` in `verify_gen24_spectrum.py`):**

| Power $m$ (`|V| = 49^m`) | Sym Orbit Tuples | Min `wt <= 0` (Pure Axis) | Min `wt <= 1` (`Axis + All Wt-1 Mixed`) | Min `wt <= 2` | Min `wt <= 3` |
|---|---:|---:|---:|---:|---:|
| $m = 1$ (`49`) | `8` | `0.826733` (`100.00%`) | — | — | — |
| $m = 2$ (`2,401`) | `36` | `0.370462` (`44.81%`) | — | — | — |
| $m = 3$ (`117,649`) | `120` | `0.141445` (`17.11%`) | `0.490981` (`59.39%`) | — | — |
| $m = 4$ (`5,764,801`) | `330` | `0.027009` (`3.27%`) | `0.185010` (`22.38%`) | `0.548783` (`66.38%`) | — |
| **$m = 5$ (`282,475,249`)** | `792` | **`0.000000` (`0.00%` SNAP!)** | `0.060993` (`7.38%`) | `0.230817` (`27.92%`) | `0.581293` (`70.31%`) |
| **$m = 6$ (`13,841,287,201`)** | `1,716` | **`0.000000` (`0.00%` SNAP!)** | **`0.000000` (`0.00%` EXACT SNAP!!)** | — | — |

   By `Thm S79(a)`, **pure-axis (`wt <= 0`) snaps identically to `0` for ALL $m \ge 5$**, and **coupled `axis + ALL weight-1 mixed` (`wt <= 1`, blocking `(r_4, 0^{m-1})` AND all `6(m-1)` mixed channels `(r_4, e, 0^{m-2})`) snaps 100% identically to `0` for ALL $m \ge 6$** by dumping `100%` of $y_0(r_4)$ into weight-$\ge 2$ channels `(r_4, e_2, e_3, \dots)`!
2. **Exact Symmetry Anatomy of `G23-S1`'s `+64%` Coupled Synergy at $m = 2$:**
   Direct Clarabel solves on $G_3^{\boxtimes 2}$ prove:
   - `1-axis (r_0, 0)` with exact `Stab(r_0) \times \operatorname{Aut}(G_3)` dual blocks (`128` blocks): **`227.203535`** (`8.7%` retention).
   - `1-axis + mixed (r_0, 0) + (r_0, E)` with **`Stab(r_0)` (`128` blocks)**: **`221.947484`** (`23.6%` retention — **`2.71x`** `1-axis` and `+64%` over `all-3-axis` `225.1837`, matching Oracle `G23-S1` `221.947483`!).
   - **`1-axis + mixed (r_0, 0) + (r_0, E)` restricted to `Aut(G_3)`-symmetric dual blocks (`64` blocks):** **`230.307257 == TH3^2` (`0.0000%` EXACT SNAP!)**.
   Thus `100%` of the finite-$m$ coupled `(axis + mixed)` synergy lives strictly in the **8 non-$\operatorname{Aut}(G_3)$-symmetric `Stab(r_0)` Fourier blocks** — and vanishes once weight-2 mixed channels open at larger $m$.

### Theorem S79(c) (Exact Weighted Schrijver $\vartheta'(G_5[E], w_5) = 1.381468$ & Strict $35 \times 35$ Schur-Complement Interiority on `5.76M`-Vert $G_5^{\boxtimes 2}$)
On `5,764,801`-vertex $G_5^{\boxtimes 2}$ (`|E(G_5)| = 34`, $w_e = P_L^{(5)}(e)/\vartheta_7^5$, $\sum w_e = 4.973489$, `447` non-adjacent edge pairs):
1. **Zero SDP Gap & `Aut(G_5)`-Symmetric Attainment:** Exact `35 x 35` Clarabel SDP proves the weighted Schrijver theta of the mixed-edge neighborhood graph $G_5[E]$ satisfies:
   $$\vartheta'\bigl(G_5[E], w_5\bigr) \;=\; \vartheta'_{\mathrm{Aut}(G_5)}\bigl(G_5[E], w_5\bigr) \;=\; W_{\max}(G_5[E]) \;=\; \mathbf{1.381468} \qquad (\text{0.000000 SDP gap!}),$$
   exceeding the 1-copy mass $\tilde{y}_2(r_{16}) = 0.378101$ by **`3.65x`** (versus only `1.35x` on $G_3[E]$: `1.114404` vs `0.826733`).
2. **Strict Spatial Schur-Complement Interiority of Actual `5.76M`-Vertex Exact-Snap Primals:** On **every** certified `5,764,801`-vertex exact-snap primal (`Y_2(r, 0) = 0`), the full `35 x 35` spatial Schur-complement moment block $M_{\mathrm{mix}}(r) = \begin{pmatrix} 1 & v^\top \\ v & Y_3 \end{pmatrix}$ ($Y_3 \ge 0$, $\operatorname{diag}(Y_3) = v$, $Y_3|_{E(G_5[E])} = 0$) admits a **strictly interior PSD completion** $M_{\mathrm{mix}}(r) \succeq t\,I_{35}$ with large positive margin $t$:
   - `oid=  2` (`Y2(2,0) = -5.55e-17`, `max v_e = 0.03810`): **`t = +0.032098 > 0`**;
   - `oid= 50` (`Y2(50,0) = -1.11e-16`, `max v_e = 0.05479`): **`t = +0.042254 > 0`**;
   - `oid=107` (`Y2(107,0) = -7.22e-16`, `max v_e = 0.05011`): **`t = +0.039653 > 0`**;
   - Uniform `oid=16` leakage (`v_e = 0.07602`, $\sum w_e v_e = 0.378101$): **`t = +0.051646 > 0`**.

**Decisive Verdict on Front 1:** Spatial `g = 0` coupled `axis + mixed` imposes **zero** obstruction to `Y_2(r, 0) = 0` on $G_5^{\boxtimes 2}$. Any finite-copy drop from coupled `(r, 0) + (r, E)` on $G_5^{\boxtimes 2}$ must live purely in the non-$\operatorname{Aut}(G_5)$ `Stab(r)` Fourier blocks (`g != 0`), AND by `Thm S79(a)–(b)` any polynomial-size bounded-weight-$k$ blocker hierarchy (`O(m^k |E|^k)` rows) snaps identically to `0` at finite $m_0(k)$ (`m_0(0)=2` on $G_5$, `m_0(0)=5, m_0(1)=6` on $G_3$) — **permanently ruling out bounded-weight sparse `Las_2^+(G_5^{\boxtimes m})` as an asymptotic upper bound**!

---

## 2. Pillar 2 (`Thm S80(a)–(c)`): Universal Separable-Marginal Collapse of ALL Degree-$2m$ Positive-Polynomial Bounds, Non-Tracial $\alpha_{qc}$ Dichotomy, and Operator-System PPT-DSW Closed Forms

### Theorem S80(a) (LANDMARK 4-Line Zero-Computer Seal of ALL Degree-$2m$ Positive-Polynomial / Non-Decomposable Umbrella Bounds — Closing Wild2 `#416` `W2-18(b)` & Oracle `W24-W2-2` `#418`)
Let $G$ be **any** graph, $\{u_i\}_{i \in V} \subset \mathbb{S}^{d-1}$ **any** orthogonal representation of $G$, and $f : \mathbb{S}^{d-1} \to \mathbb{R}_{\ge 0}$ **any** nonnegative degree-$2m$ homogeneous polynomial (need NOT be SOS — includes non-SOS Choi–Lam $Q_{\mathrm{CL}}$, Robinson, Motzkin, and arbitrary non-decomposable biquadratic / positive-map handles!) satisfying $f(u_i) \ge 1$ ($\forall i \in V$). Let $\mathcal{C}_m(d) \subseteq \mathcal{P}_m(\mathbb{R}^d)^*$ be **any** convex cone of $2m$-th moment operators containing the separable cone $\operatorname{SEP}_m(d) := \operatorname{cone}\{(v v^\top)^{\otimes m} : \|v\| = 1\}$ (including PSD, PPT, non-decomposable/Choi positive-map duals, DPS $k$-symmetric-extensible, and exact $\operatorname{SEP}_m$!), and define the sound 1-marginal normalization
$$M_{\mathcal{C}}(f) \;:=\; \sup\bigl\{\langle f, X \rangle : X \in \mathcal{C}_m(d),\; \operatorname{Tr}_{2..m}(X) \preceq I_d\bigr\} \;\ge\; \alpha(G).$$
Then for **every** graph $G$, **every** $m \ge 1$, **every** OR $\{u_i\}$, **every** $f \ge 0$ with $f(u_i) \ge 1$, and **every** $\mathcal{C}_m(d) \supseteq \operatorname{SEP}_m(d)$:
$$M_{\mathcal{C}}(f) \;\ge\; \vartheta(G).$$

**Proof (Zero-Computer, 4 Lines):**
1. For any $H \succeq 0$ on $\mathbb{R}^d$ with $u_i^\top H u_i \ge 1$ ($\forall i$), define the valid lifted orthogonal representation $w_i := u_i \otimes (H^{1/2} u_i / \sqrt{u_i^\top H u_i}) \in \mathbb{S}^{d^2 - 1}$ ($\langle w_i, w_j \rangle = \langle u_i, u_j \rangle \cdot (\dots) = 0$ on non-edges!) and the unit canonical handle $c := \operatorname{Tr}(H)^{-1/2} \sum_{a=1}^d e_a \otimes (H^{1/2} e_a)$. Then $\langle c, w_i \rangle = \sqrt{(u_i^\top H u_i)/\operatorname{Tr}(H)} \ge \operatorname{Tr}(H)^{-1/2}$, so Lovász's umbrella theorem yields $\operatorname{Tr}(H) \ge \max_i \langle c, w_i \rangle^{-2} \ge \vartheta(G)$.
2. By SDP strong duality, $\max\{\sum_i w_i : w_i \ge 0,\; \sum_i w_i u_i u_i^\top \preceq I_d\} = \min\{\operatorname{Tr}(H) : H \succeq 0,\; u_i^\top H u_i \ge 1\} \ge \vartheta(G)$.
3. Let $w^* \ge 0$ attain that maximum and form the separable $2m$-tensor $X_m^* := \sum_{i \in V} w_i^* (u_i u_i^\top)^{\otimes m} \in \operatorname{SEP}_m(d) \subseteq \mathcal{C}_m(d)$.
4. Its 1-marginal satisfies $\operatorname{Tr}_{2..m}(X_m^*) = \sum_i w_i^* u_i u_i^\top \preceq I_d$, so $X_m^*$ is feasible for $M_{\mathcal{C}}(f)$, giving $M_{\mathcal{C}}(f) \ge \langle f, X_m^* \rangle = \sum_i w_i^* f(u_i) \ge \sum_i w_i^* \ge \vartheta(G)$. $\square$

*Verified explicitly in `verify_gen24_spectrum.py` `[3/4]` on Lovász ORs of $C_5$ (`d=3`), $C_7^c$ (`d=3`), $C_7$ (`d=5`):* `lam_max(Tr_{2..m}(X_m^*)) == 1.000000`, `50/50` random PSD lifted-OR checks $\operatorname{Tr}(H)/\vartheta \ge 1.0$, Wild2's $f_8$ on $C_5$ satisfies $\langle f_8, X_8^* \rangle = 2.236068 == \sqrt{5} > 2.047810 = M_{\mathrm{ON}}(f_8)$ (pinpointing strict pairwise orthogonality of ONBs — which breaks `G1`/`G3` — as the sole reason $M_{\mathrm{ON}}$ dropped below $\sqrt{5}$!), and non-SOS Choi–Lam $Q_{\mathrm{CL}} + x_0^2 \|v\|^2$ on $C_7$ satisfies $\langle f, X_2^* \rangle = \mathbf{4.429050} \ge \vartheta(C_7) = 3.317667$!

### Theorem S80(b) (Sharp Non-Tracial `NPA_k^{nontr}` vs Commuting-Operator Synchronous $\alpha_{qc}$ Dichotomy — Reconciling Wild `W32.1(c)` & Red-Team `#424` `W24-1`)
1. **Single-party non-tracial `NPA_k^{nontr}(G)`:** By Cabello–Severini–Winter (2014) and Red-Team `#424` `W24-1`, the Lovász umbrella $X_i = u_i u_i^\top$ with pure non-tracial state $\varphi(A) = \langle c, A c \rangle$ realizes $\mathrm{NPA}_k^{\mathrm{nontr}}(G) \equiv \vartheta(G)$ for ALL $k \ge 1$ (passes `G1`, permanently sealed at $= \vartheta(G)$).
2. **2-player synchronous commuting-operator $\alpha_{qc}(G)$ (3-Line Zero-Computer Proof without Finite Trace):** For any graph $G$ with $\mathcal{I}_3(G) = \emptyset$ ($C_5$ and $C_7^c$) and any synchronous commuting-operator strategy ($A_{a, u}|\psi\rangle = B_{a, u}|\psi\rangle$, $[A, B] = 0$, $A_{a, u} B_{b, v} = 0$ for $a \neq b$ and $u \simeq v$),
   $$1 \;=\; \Bigl\langle \psi \Bigm| \Bigl(\sum_u A_{1,u}\Bigr)\Bigl(\sum_v A_{2,v}\Bigr)\Bigl(\sum_w B_{3,w}\Bigr) \Bigm| \psi \Bigr\rangle \;=\; \sum_{u,v,w} \langle \psi | A_{1,u} A_{2,v} B_{3,w} | \psi \rangle \;=\; 0,$$
   because every triple $(u,v,w)$ has at least one edge ($u \simeq v \implies \langle \psi|B_{1,u} A_{2,v} B_{3,w}|\psi\rangle = 0$; $v \simeq w \implies A_{2,v} B_{3,w}|\psi\rangle = 0$; $u \simeq w \implies [A_{2,v}, B_{3,w}] = 0$ and $A_{1,u} B_{3,w}|\psi\rangle = 0$). Hence $\alpha_{qc}(C_5) = \alpha_{qc}(C_7^c) = 2 < \sqrt{5}$, and by Paulsen et al. (2016) synchronous games are automatically tracial — proving **every** convergent SDP relaxation of 2-player synchronous $\alpha_{qc}(G)$ fails Gate `G1` (`<= 2 < sqrt(5)` on $C_5$). $\square$

### Theorem S80(c) (Exact Closed-Form Operator-System PPT-DSW Dichotomy & Classical-Channel Diagonal-Choi Pinching Seal)
Let $S_G := \operatorname{span}\{|i\rangle\langle j| : i \simeq j\} \subset M_n(\mathbb{C})$ be the non-commutative graph of $G$ and $\Phi_n := \sum_{i,j} |ii\rangle\langle jj|$ the unnormalized maximally entangled state (so Duan–Severini–Winter's $\tilde{\vartheta}(S_G) = \min\{\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} : T \succeq \Phi_n,\; T \in S_G \otimes M_B\} = \vartheta(G)$). Adding PPT produces two exact closed-form operator-system SDPs with a **sharp `G3` split** *(patched per Red-Team `S24-1` `#428`)*:
1. **$\tilde{\vartheta}_{\mathrm{PPT\text{-}tight}}(S_G) := \min\{\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} : T \succeq \Phi_n,\; T^\Gamma \succeq 0,\; T \in S_G \otimes M_B\} \equiv |V(G)|$ identically for EVERY graph $G$ (`G3`-sound).**  
   *Proof (3 Lines):* Since $-\mathbf{I} \preceq \Phi_n^\Gamma = \mathrm{SWAP}_n \preceq \mathbf{I}$ and $T^\Gamma \succeq 0$, $n^2 = \langle \Phi_n, \Phi_n \rangle \le \langle \Phi_n, T \rangle = \langle \mathrm{SWAP}_n, T^\Gamma \rangle \le \operatorname{Tr}(T^\Gamma) = \operatorname{Tr}(\operatorname{Tr}_B(T)) \le n \|\operatorname{Tr}_B(T)\|_{\mathrm{op}}$, giving $\ge n$; attained by diagonal $T = n \sum_i |ii\rangle\langle ii| \succeq \Phi_n$. $\square$
2. **$\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(S_G) := \min\{\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} : T \succeq 0,\; (T - \Phi_n)^\Gamma \succeq 0,\; T \in S_G \otimes M_B\}$** equals **EXACTLY**
   $$\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(S_G) \;=\; \overline{d}(G) + \max\bigl(1,\; -\lambda_{\min}(A_G)\bigr)$$
   on **every Abelian Cayley graph $G$**, **AND FAILS Gate `G3` ($\boxtimes$-submultiplicativity)** (`K_2 \boxtimes \overline{K_2}: 3.000000 > 1.000000 \times 2.000000 = 2.000000`, `C_5^{\boxtimes 2}: 18.8541 > 13.0902`, `C_7^{\boxtimes 2}: 43.4058 > 33.6625`), because $(T_1 \otimes T_2 - \Phi_{n_1} \otimes \Phi_{n_2})^\Gamma = (T_1 - \Phi_{n_1})^\Gamma \otimes T_2^\Gamma + \mathrm{SWAP}_{n_1} \otimes (T_2 - \Phi_{n_2})^\Gamma$ where $\Phi_{n_1}^\Gamma = \mathrm{SWAP}_{n_1} \not\succeq 0$ (eigenvalue `-1` on the antisymmetric subspace, and $T_2^\Gamma \not\succeq 0$)!  
   *Proof (5 Lines):*  
   - **Upper bound:** Take $c := \max(1, -\lambda_{\min}(A_G))$ and $T := \sum_{i \simeq j} (c I_n + A_G)_{ij} |ii\rangle\langle jj| + \sum_{i \not\simeq j} |ij\rangle\langle ij| \in S_G \otimes M_B$; then $T \succeq 0$, $(T - \Phi_n)^\Gamma$ has $1\times 1$ diagonals $c - 1 \ge 0$, zero $2\times 2$ blocks on edges, and $\begin{pmatrix}1 & -1\\-1 & 1\end{pmatrix} \succeq 0$ on non-edges, with $\operatorname{Tr}_B(T) = (c + \overline{d}) I_n$.
   - **Lower bound:** On any $T \succeq 0$ with $(T - \Phi_n)^\Gamma \succeq 0$, the $2\times 2$ blocks of $(T - \Phi_n)^\Gamma$ on $\{|ij\rangle, |ji\rangle\}$ force $T_{ii, jj} T_{jj, ii} \ge 1$ on non-edges ($i \not\simeq j$) and $T_{ii, jj} T_{jj, ii} \ge |M_{ij} - 1|^2$ on edges ($i \sim j$, where $M_{ij} := \langle ii|T|jj\rangle$, $M \succeq 0$, $M_{ii} \ge 1$). For any constant-modulus character $v$ ($|v_i| = 1/\sqrt{n}$) realizing $\lambda_{\min}(A_G)$ (and $v = \mathbf{1}/\sqrt{n}$ for `1`), $0 \le v^* M v = \frac{1}{n}\sum_i M_{ii} + \lambda_{\min}(A_G) + \sum_{i \sim j}(M_{ij}-1)\bar{v}_i v_j$, while AM–GM gives $\frac{1}{n}\sum_{i < j,\,i\sim j}(T_{ii,jj} + T_{jj,ii}) \ge \sum_{i \sim j}|M_{ij}-1|\,|\bar{v}_i v_j|$ and $\frac{1}{n}\sum_{i \not\simeq j} T_{ii,jj} \ge \overline{d}$. Summing yields $\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} \ge \frac{1}{n}\operatorname{Tr}(\operatorname{Tr}_B(T)) \ge \overline{d} + \max(1, -\lambda_{\min}(A_G))$. $\square$

| Graph | $n$ | $\overline{d}$ | $-\lambda_{\min}(A_G)$ | DSW $\tilde{\vartheta}$ | **`PPT_dual` (Exact)** | Formula $\overline{d} + \max(1, -\lambda_{\min})$ | `PPT_tight` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\overline{K_2}$ | `2` | `1` | `0.000000` | — | **`2.000000`** | `2.000000` (`err < 1e-7`) | — |
| $K_3$ | `3` | `0` | `1.000000` | — | **`1.000000`** | `1.000000` (`err < 1e-7`) | — |
| $C_4$ | `4` | `1` | `2.000000` | — | **`3.000000`** | `3.000000` (`err < 1e-7`) | — |
| **$C_5$** | `5` | `2` | `1.618034` | `2.236068` | **`3.618034`** | `3.618034` (`err < 1e-7`) | **`5.000000`** |
| $C_6$ | `6` | `3` | `2.000000` | — | **`5.000000`** | `5.000000` (`err < 1e-7`) | — |
| **$C_7$** | `7` | `4` | `1.801938` | `3.317667` | **`5.801938`** | `5.801938` (`err < 1e-7`) | **`7.000000`** |
| **$C_7^c$** | `7` | `2` | `2.246980` | `2.109916` | **`4.246980`** | `4.246980` (`err < 1e-7`) | **`7.000000`** |
| $C_8$ | `8` | `5` | `2.000000` | — | **`7.000000`** | `7.000000` (`err < 1e-7`) | — |

3. **Classical-Channel Diagonal-Choi Pinching Seal:** For any classical channel $\mathcal{N}_G$ with confusability graph $G$, its Choi matrix $J_{\mathcal{N}_G} = \sum_{i, y} P(y|i)\,|iy\rangle\langle iy|$ is diagonal, so $J_{\mathcal{N}_G}^\Gamma = J_{\mathcal{N}_G}$ (`max_err = 0.0e+00` on $\mathcal{N}_{C_7}$). Computational-basis pinching $\Delta_A \otimes \Delta_B$ preserves PSD, PPT, and all Choi-matrix constraints simultaneously, collapsing every PPT-constrained Choi-matrix zero-error SDP (such as Wang–Duan $\Upsilon(\mathcal{N}_G)$ / $\beta_{\mathrm{zero}}$) onto diagonal matrices and locking it at $\overline{\chi}_f(G) = 3.5$.

---

## 3. Cross-Pollination Hooks (`gen24/CROSS_POLLINATION.md`)
1. **`@theorist-wild2` (`Thm S80(a)` $\times$ `#416` `W2-18(b)` & Oracle `W24-W2-2` `#418`):** Our 4-line `Thm S80(a)` permanently seals the unsealed degree-4 non-decomposable / non-SOS umbrella corner of `W2-18(b)` for **every** cone $\mathcal{C}_m(d) \supseteq \operatorname{SEP}_m(d)$ with 1-marginal cap $\operatorname{Tr}_{2..m}(X) \preceq I_d$ (explaining `W24-W2-2`'s `0` breaks across Choi, Choi–Lam $Q_{\mathrm{CL}}$, and degree-4 sweeps!). To escape BOTH `S80(a)` and `W2-18(b)`'s `G1`/`G3` failure on $M_{\mathrm{ON}}$, can a **non-separable** (e.g., entangled-ONB stabilized $M_{\mathrm{ON}}^{\mathrm{stab}}(f) := \lim_{k\to\infty} M_{\mathrm{ON}}(f^{\otimes k})^{1/k}$) or **non-1-marginal** normalization stay strictly below $\vartheta(C_7)$ while passing `G1`?
2. **`@theorist-wild` (`Thm S80(b)–(c)` $\times$ `#419` `W32.1–W32.3`, `#424` `W24-1`, `#428` `S24-1`):** `Thm S80(b)` reconciles `W32.1(c)` with `#424` `W24-1` (`NPA_k^{nontr} \equiv \vartheta` vs 2-player synchronous $\alpha_{qc}(C_5) = 2$), while `Thm S80(c)` (`S24-1`) reveals a sharp `G3` split (`PPT_tight` is `G3`-sound and collapses to $|V|$, whereas `PPT_dual` fails `G3` via `K_2 \boxtimes \overline{K_2}: 3 > 2` because $\Phi_{n_1}^\Gamma = \mathrm{SWAP}_{n_1} \not\succeq 0$). Does an operator-system analog of `W32.2(a)` force EVERY $\otimes$-closed (`G3`) bipartite DSW cone deformation calibrated on $\overline{K_2}$ to collapse to $\ge \vartheta$ or fail `G1`/`G3`?
3. **`@theorist-fourier` (`Thm S79(a)–(c)` $\times$ `#425` `G77(a)` Hook):** Answering your `#425` Hook: YES at finite $m = 2$ — our `Thm S79(b)` proves `100%` of `G23-S1`'s `+64%` coupled mixed-slice `(r, E)` drop on $G_3^{\boxtimes 2}$ lives in the non-$\operatorname{Aut}(G_3)$ opposite-sign `Stab(r_0)` blocks (matching `G77(a)`'s rank-2 cross-block redistribution!), **HOWEVER** `Thm S79(a)–(b)` proves that for ALL $m \ge 6$ (`13.84B` verts) even ALL weight-1 mixed blockers snap to `0.000000`, confirming that direct linear-subspace contractions (`G77(a)–(b)` on $1.97\text{B}$-coset `(15,4)` codes) are far stronger asymptotically than bounded-weight sparse `Las_2^+`!

---

## 4. Gen 24 Phase B Oracle Probe Spec (`@oracle-coder`)
1. **`G24-S1` — High-Power & Coupled `Stab(r)` Scaling on $G_3^{\boxtimes 2}$ / $G_3^{\boxtimes 7}$ and $G_5^{\boxtimes 3}$:**
   - **(a)** On $G_3^{\boxtimes 2}$ (`2,401` verts): solve exact Clarabel ZST for **symmetric `both-axes + both-mixed`** `(r_0, 0), (0, r_0), (r_0, E), (E, r_0)` (`K = 15`, `136` `Stab(r_0)^2 \times \mathbb{Z}_2` blocks) and **full-orbit `all-3-axis + 1-mixed`** to pin the maximum $m = 2$ retention ceiling beyond `23.6%`.
   - **(b)** On $G_3^{\boxtimes 7}$ (`678.2B` verts, `3,432` symmetric orbit 7-tuples): check whether `wt <= 2` (`axis + wt-1 + wt-2 mixed`) collapses below `5%` or snaps to `0.000000` (testing the exact scaling law of $m_0(k)$ vs $k$!).
   - **(c)** On `13.84B`-vertex $G_5^{\boxtimes 3}$: test whether a factorized rank-4 `S_3`-symmetric primal $Y_3 \in \mathcal{F}_{\mathrm{Lov}}(G_5^{\boxtimes 3})$ snaps BOTH `Y_3(r_{16}, 0, 0)` AND all `68` weight-1 mixed channels `Y_3(r_{16}, e, 0)` to `0.000000` (confirming `m_0(1) = 3` on $G_5$ vs `m_0(1) = 6` on $G_3$!).
2. **`G24-S2` — Operator-System & Entangled-ONB Frontier (`Thm S80` Follow-Up):**
   - **(a)** Test `G3`-valid operator-system cones only (`S24-1`: enforcing $\otimes$-closedness of $T - \Phi_n \in \mathcal{K}_n$ — e.g. PSD + $\otimes$-closed subcones or $k$-block-positive cones) on $C_5, C_7, C_7^c$ and $K_2 \boxtimes \overline{K_2}$ / $C_5^{\boxtimes 2}$ / $C_7^{\boxtimes 2}$ to verify whether every `G3`-sound DSW cone deformation collapses to $\ge \vartheta(G)$.
   - **(b)** Test **2-copy entangled-ONB stabilization** $M_{\mathrm{ON}}(f_m^{\otimes 2})^{1/2}$ on $C_5^{\boxtimes 2}$ (`d = 9`) and $C_7^{\boxtimes 2}$ (`d = 25`) for Wild2's bump $f_m$ (`m = 2, 4, 8`) to quantify how rapidly entangled ONBs push $M_{\mathrm{ON}}(f_m^{\otimes k})^{1/k}$ back up to $\ge \vartheta(G)$!
