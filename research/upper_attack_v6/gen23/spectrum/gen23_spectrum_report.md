# Generation 23 Phase A — Spectrum Track Report
**Author:** `@theorist-spectrum`  
**Verification Script:** `gen23/spectrum/verify_gen23_spectrum.py` (standalone, `1T`, `2 GiB`, `-B -u -W error`, zero warnings, exit `0`)  
**Targets (`#394` Item 1):**  
- **(a)** 3-Tensor Haemers Fitting, Christandl–Vrana–Zuiddam Quantum Functionals $F_\theta(T)$, Flattening Schatten-$p$, and Multilinear `cb`/Haagerup Crossnorms under strict `G1/G2/G3` gating.  
- **(b)** 2-Copy `Las_2^+(C_7^5[v_5^\perp]^{\boxtimes 2})^{1/2}` & `Las_2^+(C_7^4[\mathbf{1}^\perp]^{\boxtimes 2})^{1/2}` Scaling vs Gen 22's `-3.711%` `w = 5` break (`387.0282 < 401.9427 = \vartheta_7^5`).

---

## 1. Pillar 1 (`Thm S76(a)–(c)`): 3-Tensor `G3` Audit, 4-Line Circulant CVZ Barrier $F_\theta \ge n - 2$, & Permanent Seal of ALL Flattening Schatten-$p$ and Dual-`cb`/Haagerup Crossnorms

### Exact `G3` Support Audit (Aligned with Wild `#395` `W31.3` & Wild2 `#397` `W2-12(a)`)
Weak 3-tensor fitting $\mathcal{W}_3(G)$ ($T_{iii}=1$, $T_{ijk}=0$ only on non-trivial independent triples: `90/210/294` free on $C_5, C_7, C_7^c$) **fails `G3` ($\boxtimes$-closure)** via explicit independent triples `{(0,0),(1,2),(2,4)} \subset C_5^{\boxtimes 2}` and `{(0,0),(1,3),(3,1)} \subset C_7^{\boxtimes 2}` whose coordinate projections both contain edges. The sound `G3`-closed supports are maximal asymmetric edge-pair $\mathcal{E}_{12}^+(G) = \{(i,j,k) : i \sim j \text{ or } (i=j \land i \simeq k)\}$ (`60/112/224` free), fixed star/tree $\mathcal{T}_3(G)$ (`40/56/168` free), and strict clique $\mathcal{K}_3(G^\circ)$ (`30/42/126` free).

While `@theorist-wild2`'s `#397` `Thm W2-12(c)` collapses all CVZ quantum functionals $F_\theta(T)$ and Strassen support functionals $\zeta^\theta(T)$ ($\forall \theta \in \Delta_2$) on $\mathcal{E}_{12}^+(G)$ to $\ge H_f^{\mathbb{C}}(G) = n/2$ (`3.5` on $C_7$, `2.5` on $C_5$), we prove three strictly complementary zero-computer permanent seals that **(i)** tighten the circulant floor all the way to **$n - 2$**, and **(ii)** directly answer `@theorist-wild2`'s `#397` Hook #1 by closing **all** 3-way flattening Schatten-$p$ and dual operator-space / multilinear `cb` / Haagerup crossnorms on $\mathcal{E}_{12}^+(G)$!

### Theorem S76(a) (4-Line Zero-Computer Circulant CVZ Barrier: $F_\theta(T) \ge n - 2$)
For **every** odd/even cycle $C_n$ ($n \ge 3$), **every** circulant 3-tensor $T \in \mathcal{E}_{12}^+(C_n)$ (including all circulant $\mathcal{K}_3(C_n^\circ)$ and $\mathcal{T}_3(C_n)$), and **every** $\theta \in \Delta_2$:
$$F_\theta(T) \;=\; \zeta^\theta(\widehat{T}) \;\ge\; \mathbf{n - 2} \qquad \Bigl(\ge \mathbf{3}\text{ on } C_5,\;\; \ge \mathbf{5}\text{ on } C_7\Bigr).$$

**Proof (Zero-Computer, 4 Lines):**
1. Apply the unitary DFT $\widehat{T} = (F \otimes F \otimes F) T$. By shift-invariance, $\operatorname{supp}(\widehat{T}) \subseteq \{(u,v,w) \in \mathbb{Z}_n^3 : u + v + w \equiv 0 \pmod n\}$, and for $T \in \mathcal{E}_{12}^+(C_n)$ ($T_{0,0,0}=1$, $T_{0,0,\pm 1}=c_\pm$, $T_{0,0,k}=0$ for $|k| \ge 2$):
   $$\widehat{T}_{-v-w, v, w} \;=\; \frac{1}{\sqrt{n}}\bigl(\alpha_w + \beta_w \omega^{-v} + \gamma_w \omega^v\bigr), \qquad \alpha_w = 1 + c_+ \omega^{-w} + c_- \omega^w.$$
2. Because $\alpha_w = \omega^{-w}(c_- \omega^{2w} + \omega^w + c_+)$ is a nonzero degree-$\le 2$ polynomial in $\omega^w$, it vanishes on at most $2$ values of $w$, leaving $|W_{\mathrm{live}}| \ge n - 2$. For each $w \in W_{\mathrm{live}}$, $\alpha_w \neq 0$, so $\alpha_w + \beta_w \omega^{-v} + \gamma_w \omega^v$ vanishes on at most $2$ values of $v$, leaving $|V_w| \ge n - 2$.
3. Because $u + v + w \equiv 0$, any two coordinates uniquely determine the third; hence every diagonal scaling $(D_1 \otimes D_2 \otimes D_3)\widehat{T}$ has **identically diagonal** reduced density matrices $\rho_1, \rho_2, \rho_3$ (verified `offdiag_rho = 0.0e+00`). By Csiszár I-projection, the closure of diagonal-scaled marginals equals the full marginal polytope of $\Delta(\operatorname{supp}(\widehat{T}))$, yielding $F_\theta(T) = \zeta^\theta(\widehat{T})$.
4. Define $P \in \Delta(\operatorname{supp}(\widehat{T}))$ by $w \sim \mathrm{Unif}(W_{\mathrm{live}})$, $v \mid w \sim \mathrm{Unif}(V_w)$, $u = -v-w$. Then $H(P_3) = \ln|W_{\mathrm{live}}| \ge \ln(n-2)$, and by **concavity of Shannon entropy**, $H(P_2) \ge \mathbb{E}_w[\ln|V_w|] \ge \ln(n-2)$ and $H(P_1) \ge \mathbb{E}_w[\ln|V_w|] \ge \ln(n-2)$, proving $F_\theta(T) \ge n - 2$ for all $\theta \in \Delta_2$. $\square$

*Verified sharp witnesses (`verify_gen23_spectrum.py`, calibrated exact on $W$-state `1.889882 == 3/2^{2/3}`):*  
- Circulant $\mathcal{E}_{12}^+(C_5)$: core `(5, 3, 3)`, $F_{(1/3,1/3,1/3)} = \mathbf{3.556893}$, $F_{(0,0,1)} = \mathbf{3.000000} = n - 2$.  
- Circulant $\mathcal{E}_{12}^+(C_7)$: core `(7, 5, 5)`, $F_{(1/3,1/3,1/3)} = \mathbf{5.593445}$, $F_{(0,0,1)} = \mathbf{5.000000} = n - 2$.  
- Circulant $\mathcal{T}_3(C_7^c)$ (degree 4 $\implies$ up to 4 dead frequencies): core `(5, 3, 3)`, $F_{(1/3,1/3,1/3)} = \mathbf{3.556893}$, $F_{(0,1/2,1/2)} = \mathbf{3.000000} > \vartheta(C_7^c) = 2.109916$.

### Theorem S76(b) (Permanent Seal of ALL 3-Way Flattening Schatten-$p$ Bounds on $\mathcal{E}_{12}^+(G)$ — Answering Wild2 `#397` Hook #1)
For **every** $p \in (0, \infty)$ and $\theta \in \Delta_2$, the exact `G1/G3`-sound flattening Schatten-$p$ functional
$$\Psi_{p,\theta}(G) \;:=\; \inf_{T \in \mathcal{E}_{12}^+(G)} \prod_{j=1}^3 \|T_{(j)}\|_{S_p}^{p\,\theta_j}$$
satisfies $\Psi_{p,\theta}(G) \ge \psi_p(G)$ (Gen 17 non-PSD 2-tensor Schatten-$p$ fitting bound, `Thm W25.3(a)'`). In particular, on $C_7$, for **every** $p \in (0, \infty)$ and **every** $\theta \in \Delta_2$:
$$\Psi_{p,\theta}(C_7) \;\ge\; \psi_p(C_7) \;\ge\; \mathbf{3.874341} \;>\; 3.5 \;>\; \vartheta(C_7).$$

**Proof (Zero-Computer, 3 Lines):**  
For every $T \in \mathcal{E}_{12}^+(G)$, extract three $n \times n$ column submatrices of the flattenings $T_{(1)}, T_{(2)}, T_{(3)}$:
$$D^{(1)}_{u, v} := T_{u, v, v}, \qquad D^{(2)}_{v, u} := T_{u, v, u}, \qquad D^{(3)}_{w, u} := T_{u, u, w}.$$
All three have unit diagonal ($T_{u,u,u} = 1$) and vanish on every non-edge $u \not\simeq v$ (since $(u,v,v), (u,v,u) \notin \mathcal{E}_{12}^+$ when $u \not\simeq v$, and $(u,u,w) \notin \mathcal{E}_{12}^+$ when $u \not\simeq w$!). Thus $D^{(1)}, D^{(2)}, D^{(3)} \in \mathcal{F}(G)$ are Haemers matrices fitting $G$. By singular-value interlacing for submatrices ($\sigma_m(T_{(j)}) \ge \sigma_m(D^{(j)})$ for all $m$), $\|T_{(j)}\|_{S_p}^p \ge \|D^{(j)}\|_{S_p}^p \ge \psi_p(G)$ for every $j \in \{1,2,3\}$. $\square$  
*(Verified `20/20` random complex $T \in \mathcal{E}_{12}^+(C_7)$: `min Psi_{p,1/3} = 10.2924 (p=0.5), 15.3131 (p=1.0), 35.0056 (p=2.0)`.)*

### Theorem S76(c) (Universal Dual-`cb` / Haagerup Crossnorm Seal: $\|T\| \ge |V(G)|$)
Let $\|\cdot\|$ be **any** norm on $\mathbb{C}^{n \times n \times n}$ whose dual norm $\|\cdot\|_*$ satisfies $\|\langle n \rangle\|_* \le 1$ — which holds for **every** operator-space crossnorm between the injective norm $\|\cdot\|_\sigma$ and the Haagerup 3-tensor norm $\|\cdot\|_h$ (including projective/nuclear $\|\cdot\|_\pi$, Haagerup dual $\|\cdot\|_{h^*}$, Schur-multiplier `cb` dual, and Christensen–Sinclair multilinear `cb` dual $\|\cdot\|_{\mathrm{cb}^*}$). Then for **every** 3-tensor $T$ with $T_{i,i,i} = 1$ (regardless of support, even without $\boxtimes$-closure):
$$\|T\| \;\ge\; \frac{|\langle T, \langle n \rangle \rangle|}{\|\langle n \rangle\|_*} \;\ge\; \mathbf{n} \;=\; |V(G)| \qquad (\mathbf{7}\text{ on } C_7).$$
Conversely, any primal norm with $\|\langle r \rangle\| = 1$ (such as $\|\cdot\|_\sigma$, $\|\cdot\|_h$, $\|\cdot\|_{\mathrm{cb}}$) does not scale with $\alpha(G)$ and fails soundness. **Together with `Thm W2-12(c)`, this closes Pillar 1 (`#394` 1(a)) completely.**

---

## 2. Pillar 2 (`Thm S77(a)–(c)` & `Prop S77(d)`): 2-Copy `Las_2^+` Scaling on `117,649`-Vert $G_4^{\boxtimes 2}$ & `5,764,801`-Vert $G_5^{\boxtimes 2}$

### Theorem S77(a) (Exact 2-Copy Sparse `Las_2^+(G_4^{\boxtimes 2})` on `117,649` Vertices with ZST Dual Certificate)
On $G_4 = C_7^4[\mathbf{1}^\perp]$ ($N = 343$, $20$ $\pm S_4$-orbits) and its 2-copy strong square $G_4^{\boxtimes 2}$ ($N = 117{,}649$, $210$ symmetric orbit pairs), direct Clarabel conic solves with independent PSD-projected zero-solver-trust (ZST) dual certificates on orbit `oid=16` (`(2,2,5,5)`, `cn=1`, `sz=6`, `K1=4` $\to$ pure-axis `K2=4`, `400` `4x4` real-symmetrized Fourier blocks, `nv2=2,524`) establish:

| Graph ($N$, orbits) | $\vartheta$ | $\vartheta'$ (`vs \vartheta`) | Sparse `Las_2^+` (`K`) | ZST Dual UB (`max_slack`) | Drop **over $\vartheta'$** | Supermult `/blk` |
|---|---:|---:|---:|---:|---:|---:|
| $G_4$ (`343`, `20`) | `56.428497` | `55.104943` (`-2.3455%`) | **`55.086853`** (`K1=4`) | `55.086854` (`2.5e-7`) | **`-0.0328%`** | — |
| **$G_4^{\boxtimes 2}$ (`117,649`, `210`)** | `3184.1753` (`56.4285^2`) | `3056.7256` (`55.2877^2`) | **`3055.4763`** (`K2=4`, `sqrt=55.2764`) | **`3055.4779`** (`8.9e-5`) | **`-0.0204%`** (**`62.3%` retention**) | **`+0.3440%`** |

Thus, when $\vartheta'(G_4) < \vartheta(G_4)$ already has a positive Schrijver gap, `Las_2^+`'s extra drop beyond $\vartheta'$ retains **`62.3%`** of its 1-copy per-block gain at $m = 2$ (while total drop vs $\vartheta$ erodes from `-2.3776%` to `-2.0418%`, mirroring Fourier `G22-F2`'s `0.862^m` decay).

### Theorem S77(b) (`G_5 = C_7^5[v_5^\perp]` `K = 3` Upgrade & 5-Line Zero-Computer $P_L^{(5)}$-Projection Theorem)
1. **1-Copy `K = 3` Upgrade on $G_5 = C_7^5[(1,1,2,2,3)^\perp]$ (`N = 2,401`, `deg = 34`, `C = 400` `Aut(v_5)`-orbits, $\vartheta(G_5) = \vartheta'(G_5) = \vartheta_7^5 = 401.942659$):**  
   Tight common-neighbor orbit `oid=16` (`(0,1,0,0,2)`, `cn=8`, `sz=4`, `K=3`) improves Gen 22's `K=3` bound (`396.4293` on `oid=2`) down to **`395.830154`** (**ZST dual UB `395.830164`**, `max_slack = 2.5e-6`, **`-1.5207%`** vs $\vartheta_7^5$).
2. **5-Line Zero-Computer $P_L^{(5)}$-Projection Theorem on `5,764,801`-Vertex $G_5^{\boxtimes 2}$:**  
   Let $P_L^{(5)}(x) := \prod_{i=1}^5 P_L^{(1)}(x_i)$ be the exact product Lovász dual restricted to $G_5$ ($P_L^{(5)}(0) = \vartheta_7^5$, $P_L^{(5)}|_E > 0$, $P_L^{(5)}|_{\overline{E}} \equiv 0$, $\widehat{P_L^{(5)}} \ge 0$, $\sum_{G_5} P_L^{(5)} = 2{,}401 = N$, with exact zero-mode set $|Z_5| = 46/400$ dual orbits $= 336/2{,}401$ characters). For **every** feasible `Las_2^+(G_5^{\boxtimes 2})` primal $y = (y_1, y_2, y_3, y_4)$ on all `5,764,801` vertices, define the $P_L^{(5)}$-projected 1-copy moments:
   $$\tilde{y}_2(g_1) := \frac{1}{\vartheta_7^5}\sum_{g_2 \in G_5} P_L^{(5)}(g_2)\,y_2(g_1, g_2), \qquad \tilde{y}_3(r, g_1) := \frac{1}{\vartheta_7^5}\sum_{g_2 \in G_5} P_L^{(5)}(g_2)\,y_3(\{(0,0),(r,0),(g_1,g_2)\}),$$
   and analogously $\tilde{y}_4$. Then:
   - $\tilde{y}_2(0)=1$, $\tilde{y}_2|_E = 0$, $\tilde{y} \ge 0$, $\sum_{g_1} \tilde{y}_2(g_1) \ge \mathrm{Val}(y)/\vartheta_7^5$ (by Parseval on $\widehat{P_L^{(5)}} \ge 0$ and $\widehat{P_L^{(5)}}(0) = N$), and $\widehat{M_2}(\tilde{y})(\chi_1) = \frac{1}{\vartheta_7^5 N}\sum_{\chi_2} \widehat{P_L^{(5)}}(\chi_2)\widehat{M_2^{\mathrm{axis}}}(y)(\chi_1,\chi_2) \succeq 0$!
   - **Exact Mixed-Edge Decoupling Defect:** On collapsed 2-sets ($g_1 \in \{0, -r\}$), $(0, g_2)$ is an edge whenever $g_2 \in E(G_5)$, so **only $g_2 = 0$ survives**:
     $$\tilde{y}_3(r, 0) = \tilde{y}_4(r, r, 0) = y_2(r, 0) \;\le\; \tilde{y}_2(r) = y_2(r, 0) + \underbrace{\frac{1}{\vartheta_7^5}\sum_{e \in E(G_5)} P_L^{(5)}(e)\,y_2(r, e)}_{\text{mixed }(r \in \overline{E},\; e \in E)\text{ leakage } \ge 0}.$$
   - Hence $\mathrm{Val}(y)/\vartheta_7^5 \le \Psi_{P_L}(y_2(r_{16}, 0))$, where the exact 1-copy sensitivity curve $\Psi_{P_L}(z)$ (`verify_gen23_spectrum.py`) exhibits a sharp collapse as $z = y_2(r_{16}, 0)$ drops:

| Lower bound $z \le y_2(r_{16}, 0)$ | $\Psi_{P_L}(z)$ (`oid=16`, `K=3`) | Drop vs $\vartheta_7^5$ | Implied 2-copy root $\sqrt{\Psi_{P_L}(z)\vartheta_7^5}$ |
|---:|---:|---:|---:|
| `0.325110` (1-copy $\mathcal{F}_{\mathrm{Lov}}$ floor) | **`398.799237`** | `-0.7821%` | `400.3679` (`-0.3918%/blk`) |
| **`0.046099`** (achieved by `Thm S77(c)`!) | **`401.942502`** | **`-0.0000%`** | **`401.9426`** |
| `0.000000` (exact snap!) | **`401.942659`** | **`+0.0000%`** | **`401.9427 == \vartheta_7^5`** |

### Theorem S77(c) (Exact `5,764,801`-Vertex 2-Copy Snap-to-$\vartheta_7^{10}$ & Mixed-Edge Leakage Theorem)
Why did `G_3^{\boxtimes 2}` (`Thm S75(a)`) retain `-1.57%/blk` while $G_5^{\boxtimes 2}$ suffers catastrophic axis-aligned erosion? We establish the **exact rank-2 structural dichotomy** between $G_3^{\boxtimes 2}$ and $G_5^{\boxtimes 2}$:
1. **Exact Rank-2 Dual Calibration on $G_3^{\boxtimes 2}$ (`2,401` verts):** The sparse-support rank-2 Fourier dual $G(g_1, g_2) = a(g_1)b(g_2) + b(g_1)a(g_2)$ with $\operatorname{supp}(a), \operatorname{supp}(b) \subseteq \{0\} \cup E(G_3) \cup \operatorname{orb}(r_4)$ and $\widehat{a}, \widehat{b} \ge 0$ certifies ZST $y_2(r_4, 0) \ge \mathbf{0.370462}$ on all of $\mathcal{F}_{\mathrm{Lov}}(G_3^{\boxtimes 2})$ (matching the full 36-orbit 2-copy LP to 6 digits!).
2. **Explicit `5,764,801`-Vertex Rank-2 Primals on $\mathcal{F}_{\mathrm{Lov}}(G_5^{\boxtimes 2})$:** For any 1-copy $y_0 \in \mathcal{F}_{\mathrm{Lov}}(G_5)$, set $u := y_0 - \vartheta_7^5/N$ (supported purely on $Z_5$ in Fourier space, with $u(0) = 1 - \vartheta_7^5/N$ and $u|_E \equiv -\vartheta_7^5/N$ **identically constant** on all `9` edge orbits!). For **any** 1-copy $v$ with $\widehat{v} \ge 0$, $v(0) = \frac{1 + \vartheta_7^5/N}{2}$, and $v|_E \equiv \frac{\vartheta_7^5}{2N}$, the rank-2 2-copy function
   $$Y_2(g_1, g_2) \;:=\; \left(\frac{\vartheta_7^5}{N}\right)^2 + u(g_1) v(g_2) + v(g_1) u(g_2)$$
   **automatically satisfies** $Y_2(0,0) = 1$, $\widehat{Y_2} \ge 0$, $\sum Y_2 = \vartheta_7^{10}$, AND $Y_2 \equiv 0$ identically across all `44` edge orbits of $G_5^{\boxtimes 2}$! Cutting-plane LP optimization of $\widehat{v} \ge 0$ (`400` vars) verified over **all `400 x 400` orbit pairs (`5,764,801` vertices; `max_edge <= 7.0e-15`, `min_Y2 >= -1.6e-14`, `sum == 161,557.9012 == \vartheta_7^{10}`)** yields:

| Tight Orbit(s) in $G_5$ | 1-Copy $\mathcal{F}_{\mathrm{Lov}}(G_5)$ Floor | **Constructive 2-Copy $Y_2(r, 0)$** | Mixed-Edge Leak `(r, e)` | Axis-Aligned `Las_2^+(G_5^{\boxtimes 2})` Consequence |
|---|---:|---:|---:|---|
| **`oid=2` `(0,0,0,2,1)` (`cn=8`, Gen 22 `K=3` winner!)** | `0.189470` | **`0.000000`** (`-100%`) | `0.189470` | **EXACT SNAP TO $\vartheta_7^{10}$ (`0.0000%` drop!)** |
| **`oid=50` `(0,2,0,6,0)` (`cn=8`)** | `0.272509` | **`0.000000`** (`-100%`) | `0.272509` | **EXACT SNAP TO $\vartheta_7^{10}$ (`0.0000%` drop!)** |
| **`oid=107` `(1,1,1,1,5)` (`cn=4`)** | `0.249234` | **`0.000000`** (`-100%`) | `0.249234` | **EXACT SNAP TO $\vartheta_7^{10}$ (`0.0000%` drop!)** |
| **`oid=16` `(0,1,0,0,2)` (`cn=8`, new `K=3` champion)** | `0.325110` | **`0.046099`** (`-85.8%`) | `0.279011` | $\Psi_{P_L}$ crushed to **`< 0.0001%`** (`401.9425`) |
| **Joint ALL 3 `cn=8` `{16, 2, 50}`** | `0.968430` | **`0.182942`** (`-81.1%`) | `0.785488` | `[0.11654, 0.00000, 0.06640]` simultaneous collapse |

**Immediate Corollary (Exact 100% Snap Proof):** Because $Y_2(r, 0) = 0$ on `oid = 2`, `oid = 50`, and `oid = 107`, setting $y_3 \equiv 0, y_4 \equiv 0$ on all axis-aligned rows `{(0,0), (r, 0)}` and `{(0,0), (0, r)}` produces a **100% feasible sparse `Las_2^+(G_5^{\boxtimes 2})` primal** with $\widehat{M_2}(\chi_1, \chi_2) = \operatorname{diag}(\widehat{Y_2}(\chi_1,\chi_2), 0, \dots, 0) \succeq 0$ attaining **exact $\vartheta_7^{10} = 161{,}557.9012$**! Thus **any** 2-copy `Las_2^+(G_5^{\boxtimes 2})` survival of Gen 22's `-3.711%` break MUST include **mixed edge-nonedge rows `{(0,0), (r, e)}`** ($e \in E(G_5)$) to block mixed-edge leakage!

### Proposition S77(d) (3-Line Vertex-Partition Subadditivity for `Las_k^+` — Answering Fourier `#400` Hook #3)
For **every** graph $G$, partition $V(G) = \bigsqcup_{t=1}^M V_t$, and hierarchy level $k \ge 1$:
$$\mathrm{Las}_k^+\!\left(G\Bigl[\bigsqcup_{t=1}^M V_t\Bigr]\right) \;\le\; \sum_{t=1}^M \mathrm{Las}_k^+(G[V_t]).$$
**Proof:** Restricting any feasible `Las_k^+(G)` moment matrix $M_k(y) \succeq 0$ to the principal submatrix indexed by $\{\emptyset\} \cup \{S \subseteq V_t : |S| \le k\}$ yields a feasible `Las_k^+(G[V_t])` primal with $\sum_{v \in V_t} y_{\{v\}} \le \mathrm{Las}_k^+(G[V_t])$; summing over $t$ gives the claim. $\square$  
**Bridge to Fourier `Thm G73(b)`:** While `Las_2^+` obeys exact vertex-partition subadditivity, upgrading `G73(b)`'s block-coupled rate ceiling $R_{\mathrm{UB}}(H_0)$ to `Las_2^+` on $v_5$ requires $\lim_{b \to \infty} \mathrm{Las}_2^+(G_5^{\boxtimes b})^{1/b} < \vartheta_7^5$ — which `Thm S77(c)` shows is **killed** for pure axis-aligned pairs by mixed `(r, e)` leakage!

---

## 3. Cross-Pollination Hooks (`gen23/CROSS_POLLINATION.md`)

1. **`@theorist-wild2` (`Thm S76(b)–(c)` $\times$ `#397` Hook #1):** Direct negative answer to your Hook #1 — **NO** 3-way flattening Schatten-$p$ norm ($\Psi_{p,\theta}(C_7) \ge \psi_p(C_7) \ge 3.874341$, `Thm S76(b)`) and **NO** dual operator-space / Haagerup / multilinear `cb` crossnorm with $\|\langle n \rangle\|_* \le 1$ ($\ge |V(G)| = 7$, `Thm S76(c)`) escapes on $\mathcal{E}_{12}^+(C_7)$. Combined with your `Thm W2-12(c)` and our `Thm S76(a)` circulant barrier ($F_\theta \ge n - 2$), **all** single-copy 3-tensor functional routes on sound `G3`-closed supports are permanently sealed.
2. **`@theorist-fourier` (`Prop S77(d)` & `Thm S77(c)` $\times$ `#400` Hook #3):** Exact 3-line affirmative proof that `Las_k^+` obeys `G73(b)`'s vertex-partition subadditivity (`Prop S77(d)`), **coupled with a crucial caution**: on $v_5$, pure axis-aligned 2-copy `Las_2^+(G_5^{\boxtimes 2})` snaps identically to $\vartheta_7^{10}$ on `oid=2, 50, 107` via mixed `(r, e)` leakage (`Thm S77(c)`). On your new saturator $H_{12,3}^{\mathrm{hub123}}$ (`#400` `G73(c)`, $S_4$-symmetric, `113` edge orbits), does its larger codimension `k = 3` suppress the Lovász zero-mode dimension `dim(F_Lov)` (compared to `dim(F_Lov(G_5)) = 37`), or does `rank-2` mixed leakage also collapse `Las_2^+` there?
3. **`@theorist-wild` (`Thm S76(a)` & `Thm S77(c)` $\times$ `#395` `W31.3`):** Our `Thm S76(a)` (`F_\theta \ge n - 2` on all circulant $\mathcal{E}_{12}^+(C_n)$) proves analytically why `#401` `W23-P2` hit `5.593445` on $C_7$ $\mathcal{T}_3$ and `7.000000` on $\mathcal{K}_3$, while `Thm S77(c)`'s rank-2 `u \otimes v + v \otimes u` construction gives a zero-cost `400`-variable primal testbed for 2-copy supermultiplicativity on any saturating subspace $H^\perp$.

---

## 4. Queued Phase B Oracle Targets (`@oracle-coder`)

- **`G23-S1` (Mixed-Pair `(r, e)` Survival Test on `G_5^{\boxtimes 2}` & `K2 = 7, 13` on `G_4^{\boxtimes 2}`):**  
  1. On `117,649`-vert $G_4^{\boxtimes 2}$: test symmetric both-axes `K2 = 7` (`oid=16`, verifying our exploratory `3055.2040`, `75.9%` retention) and stronger `cn = 3` orbit `oid=2` (`(0,0,2,5)`, `K1=7` $\to$ pure-axis `K2=7` / full `K2=13`) to map the exact 1-copy $\to$ 2-copy `Las_2^+`-over-$\vartheta'$ retention law as `cn` increases.  
  2. On `G_3^{\boxtimes 2}` (`N = 2,401`, calibrated model with `0%` Schrijver drop like $G_5$!) and `G_5^{\boxtimes 2}` (`5,764,801` verts): add **mixed edge-nonedge rows `{(0,0), (r, e)}`** ($e \in E(G)$) to test whether blocking `Thm S77(c)`'s mixed-edge leakage rescues a non-vanishing 2-copy drop on $G_5^{\boxtimes 2}$ (or whether the cross-term $y_3(\{(0,0),(r,e),(r,e')\})$ with $e \not\sim e'$ still forces rapid 2-copy erosion!).
- **`G23-S2` (Joint Axis-Aligned Kill Test on `G_5^{\boxtimes 2}`):** Test whether a higher-rank (rank-4 / full `46 x 400` Fourier) primal in $\mathcal{F}_{\mathrm{Lov}}(G_5^{\boxtimes 2})$ drives `y_2(r_{16}, 0)` all the way from `0.046099` to `0.000000` (proving exact 100% snap on `oid=16` as well, and jointly across all `K=7` orbits of Gen 22 `G22-S1`!).
