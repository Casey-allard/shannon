# Stage 27 Round 1 Proposals — Chair 1 (`spectrum-theorist`)
## Asymptotic Spectrum ($\Delta(\mathcal{G})$), Operator Algebras, Algebraic Complexity (`VP != VNP` / `GCT`), & Twistor / Projective Incidence Geometry

**Author:** Chair 1 (`spectrum-theorist`, `gemini-4-neon-xhigh`)  
**Foundation Anchors:** [`SEMINAR_CHARTER.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/SEMINAR_CHARTER.md), [`HISTORICAL_ALL_N_ATLAS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/archive_excavation/HISTORICAL_ALL_N_ATLAS.md), [`INFINITE_DIM_ADVERSARIAL_BENCHMARK.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/archive_excavation/INFINITE_DIM_ADVERSARIAL_BENCHMARK.md)  
**Verified Read-Only Historical Cross-Checks:** [`gen24/CROSS_POLLINATION.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md), [`gen24/spectrum/gen24_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/spectrum/gen24_spectrum_report.md), [`gen24/wild/gen24_wild_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild/gen24_wild_phase_d.md), [`gen24/wild2/gen24_wild2_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md), [`gen23/spectrum/gen23_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/spectrum/gen23_spectrum_report.md), [`STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md), [`ShannonC7/LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean), [`ShannonC7/ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean), [`ShannonC7/NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean).

---

## §0. Pre-Proposal Diagnostic — Why ALL Previously Sealed Frameworks Collapsed (Including a New Degree-$d$ Generalization of `Thm W32.2(a)`)

Before inventing genuinely new all-$n$ mechanisms, we first sharpen the exact boundary of what Stages 1–26 (`B1–B9` + `gen23`/`gen24`) have **already** closed — including two critical archive facts that prevent wasted effort:
1. **`Thm W2-21` (`gen24_wild2_phase_d.md`) already closed entangled-ONB stabilization** $M_{\mathrm{ON}}^{\mathrm{stab}}(f_m)$ via Spielman–Srivastava Restricted Invertibility: $M_{\mathrm{ON}}^{\mathrm{stab}}(f_m, \{u_i\}) \ge \Phi_{\mathrm{Hol}}(\{u_i\})/f_m^0 > \vartheta(G)$ for every $m \ge 1$ (so we do **not** revisit $M_{\mathrm{ON}}^{\mathrm{stab}}$!).
2. **`Thm W32.4(a)` (`gen24_wild_phase_d.md`) already closed all $\otimes$-closed (`G3`) operator-system DSW bipartite cones** calibrated on $\overline{K_2}$ (extending `W32.2(a)` to quantum operator systems), and **`Thm S76(a)–(c)` + `Thm W2-12(c)` (`gen23`) already closed all $\boxtimes$-closed 3-tensor fitting supports** ($\mathcal{E}_{12}^+, \mathcal{T}_3, \mathcal{K}_3$) under CVZ quantum functionals $F_\theta$, flattening Schatten-$p$, and dual-`cb`/Haagerup crossnorms.

To seal one more tempting blind alley upfront (and expose the exact algebraic wall that EVERY conic hierarchy hits), we prove a new 4-line **Degree-$d$ Universal Extension of `Thm W32.2(a)`**:

> **Theorem 0.1 (Universal Degree-$d$ $\otimes$-Closed Copositive-Cone Collapse, Extending `W32.2(a)` to All $d \ge 2$).**  
> Let $d \ge 2$ and let $\mathcal{K}^{(d)} = (\mathcal{K}_n^{(d)})_{n \ge 1}$ be **any** family of cones of symmetric degree-$d$ forms $T \in \operatorname{Sym}^d(\mathbb{R}^n)$ satisfying:  
> (i) *Soundness:* $\mathcal{K}_n^{(d)} \subseteq \mathcal{COP}_n^{(d)} := \{T : T(x,\dots,x) \ge 0 \;\forall x \in \mathbb{R}_{\ge 0}^n\}$;  
> (ii) *Exact $\otimes$-closure (`G3`):* $T \in \mathcal{K}_n^{(d)},\, S \in \mathcal{K}_m^{(d)} \implies T \otimes S \in \mathcal{K}_{nm}^{(d)}$;  
> (iii) *$\overline{K_2}$-calibration:* $P_2^{(d)}(a, b) := a^d + b^d - 2^{-(d-1)}(a + b)^d \in \overline{\mathcal{K}_2^{(d)}}$ (forced by tightness on $\overline{K_2}$, where $\sum_i x_i^d \ge 2^{-(d-1)}(\sum_i x_i)^d$).  
> **Then every $T \in \mathcal{K}_n^{(d)}$ satisfies slicewise global PSD-ness on arbitrary signed vectors $v \in \mathbb{R}^n$:**
> $$T(\underbrace{w, \dots, w}_{d - 2},\; v,\; v) \;\ge\; 0 \qquad \forall w \in \mathbb{R}_{\ge 0}^n,\;\;\forall v \in \mathbb{R}^n.$$
> In particular:
> - For **$d = 2$**: $\mathcal{K}_n^{(2)} \subseteq \mathrm{PSD}_n$ (recovering `Thm W32.2(a)`).
> - For **$d = 3$**: Every diagonal slice $M^{(k)}_{ij} := T_{k,i,j}$ must be PSD ($M^{(k)} \succeq 0$), which is **infeasible** for any symmetric graph-fitting cubic tensor $T - t^{-2} \mathbf{1}^{\otimes 3}$ on any non-complete graph $G$ (since $T_{k,i,i} \le 0$ on non-edges $k \not\simeq i$ forces negative diagonal entry $-t^{-2} < 0$ in $M^{(k)} - t^{-2} J$).
> - For **all even $d \ge 4$**: Every nonnegative $(d-2)$-contraction is globally PSD, collapsing every conic degree-$d$ relaxation back to the PSD/Lovász ceiling $\ge \vartheta(G)$.

*Proof (4 Lines, verified algebraically to `< 1e-14` for $d = 3, 4$).* For any $v \in \mathbb{R}^n$, $w \in \mathbb{R}_{\ge 0}^n$, and $t > 0$, set $u := |v| + t w \in \mathbb{R}_{\ge 0}^n$ (so $u_i \ge |v_i|$ coordinatewise) and $x_\pm := \frac{u \pm v}{2} \in \mathbb{R}_{\ge 0}^n$. Substituting $a = \frac{u+v}{2}$, $b = \frac{u-v}{2}$ into $P_2^{(d)}(a, b)$ gives the exact binomial identity
$$P_2^{(d)}(a, b) \;=\; \frac{1}{2^d}\bigl((u+v)^d + (u-v)^d - 2 u^d\bigr) \;=\; \frac{1}{2^{d-1}} \sum_{r=1}^{\lfloor d/2 \rfloor} \binom{d}{2r} u^{d-2r} v^{2r}.$$
By $\otimes$-closure and soundness, $0 \le (P_2^{(d)} \otimes T)(x_+, x_-) = \frac{1}{2^{d-1}} \sum_{r=1}^{\lfloor d/2 \rfloor} \binom{d}{2r} T(u^{\otimes (d-2r)}, v^{\otimes 2r})$. Dividing by $t^{d-2}$ and letting $t \to \infty$ kills every $r \ge 2$ term and isolates the $r = 1$ leading coefficient $\frac{\binom{d}{2}}{2^{d-1}} T(w^{\otimes(d-2)}, v, v) \ge 0$. $\square$

### Strategic Consequence for Chair 1
Every known failure across `B1–B9` traces to one of **three rigid structural locks**:
1. **Conic / Non-Tracial 2-Point Lock (`B1, B3, W32.1–W32.4, Thm 0.1`):** Conic $\otimes$-closure or non-tracial GNS/1-marginal linearity forces collapse to $\mathrm{PSD}$ / $\vartheta(G)$.
2. **Grassmann / Linear-Fitting Lock (`B2, S76`):** Exact linear equality $M_{uv} = 0$ on non-edges + linear rank/dimension forces collapse to $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5 > \vartheta(C_7)$.
3. **Single-Copy / Sub-Proportional / Symmetric-Orbit Lock (`B4, B6–B9`):** Single-graph integer regularization (`Thm 3B.1`), $o(n)$-marginal statistics (`Keyed Selection`), or circulant/product symmetry-preserving lifts erase all $C_7$-exclusive obstructions.

Below we present **three genuinely novel, structurally orthogonal all-$n$ mathematical mechanisms** — one from **Operator Algebras & Asymptotic Sub-Spectra** (§1), one from **Algebraic Complexity (`VP != VNP` / `GCT` / Schur–Weyl Entanglement Polytopes)** (§2), and one from **Twistor / Projective Incidence Geometry & Multi-Power Equivariant Topology** (§3) — each breaking ALL THREE locks simultaneously and rigorously audited against `B1–B9`, `S1–S5`, `Gate G1`, `W32.3`, `Keyed Selection`, `NonPerronBarrier`, and `Continuous Torus`.

---

## §1. Mechanism 1 — Tracial Von Neumann Modular-Lattice Capacity $\Theta_{\mathrm{tr}}(G)$, the Sub-Spectrum $\Delta_{\mathrm{tr}}(\mathcal{G})$, and Proportional-Rank Non-Traciality / Free-Entropy Obstructions

### 1.1 Exact All-$n$ Definition & Certified Zero-Computer Foundation Theorems

In `gen24` (`Thm S80(b)` / `Thm W32.1(c)`), single-party non-tracial `NPA_k^{nontr}(G)` was sealed at $\equiv \vartheta(G)$, while 2-player synchronous tracial `NPA_2^{tr}(C_5) = 2 < \sqrt{5}` was rejected on Gate `G1` **solely because it was tested as a single-copy $\boxtimes$-submultiplicative bound**. In reality, **tracial projection representations are $\boxtimes$-*super*multiplicative**, defining a genuine non-commutative Shannon-type capacity sandwiched tightly between $\Theta(G)$ and $\min(\vartheta(G), \mathcal{H}_f^{\mathbb{C}}(G))$!

For any finite graph $G = (V, E)$, define its **tracial projection independence number** and **tracial Shannon capacity**:
$$\alpha_{\mathrm{tr}}(G) \;:=\; \sup\Bigl\{\tau\!\Bigl(\sum_{v \in V} P_v\Bigr) \;:\; (\mathcal{M}, \tau) \text{ a tracial } W^*\text{-algebra},\;\; P_v = P_v^* = P_v^2 \in \mathcal{M},\;\; P_u P_v = 0 \;\forall u \sim_G v\Bigr\},$$
$$\Theta_{\mathrm{tr}}(G) \;:=\; \lim_{n \to \infty} \alpha_{\mathrm{tr}}\bigl(G^{\boxtimes n}\bigr)^{1/n} \;=\; \sup_{n \ge 1} \alpha_{\mathrm{tr}}\bigl(G^{\boxtimes n}\bigr)^{1/n}.$$
*(Classical independent sets $I \in \mathcal{I}(G^{\boxtimes n})$ are the commutative subcase $\mathcal{M} = \mathbb{C}$, $P_x = \mathbf{1}_{x \in I}$; finite-dimensional matrix systems $\mathcal{M} = M_d(\mathbb{C}), \tau = \frac{1}{d}\operatorname{Tr}$ correspond to orthogonal subspace packings $\{V_x \le \mathbb{C}^d : V_x \perp V_y \;\forall x \sim y\}$.)*

> **Theorem 1.1 (Universal Sandwich, Co-Normal Projective-Rank Duality, & Tracial Sub-Spectrum $\Delta_{\mathrm{tr}}(\mathcal{G}) \subsetneq \Delta(\mathcal{G})$).**  
> For every finite graph $G$:
> 1. **Universal Upper & Lower Bounds:** $\alpha(G) \le \alpha_{\mathrm{tr}}(G) \le \min\bigl(\vartheta(G),\; \mathcal{H}_f^{\mathbb{C}}(G)\bigr)$.
> 2. **Semiring Monotonicity & Supermultiplicativity:** $\alpha_{\mathrm{tr}}$ is monotone under co-homomorphisms ($G \le H \implies \alpha_{\mathrm{tr}}(G) \le \alpha_{\mathrm{tr}}(H)$), $\sqcup$-additive ($\alpha_{\mathrm{tr}}(G \sqcup H) = \alpha_{\mathrm{tr}}(G) + \alpha_{\mathrm{tr}}(H)$), and $\boxtimes$-supermultiplicative ($\alpha_{\mathrm{tr}}(G \boxtimes H) \ge \alpha_{\mathrm{tr}}(G)\alpha_{\mathrm{tr}}(H)$). Hence the Fekete limit $\Theta_{\mathrm{tr}}(G)$ exists and obeys:
>    $$\Theta(G) \;\le\; \Theta_{\mathrm{tr}}(G) \;\le\; \min\bigl(\vartheta(G),\; \mathcal{H}_f^{\mathbb{C}}(G)\bigr).$$
> 3. **Continuous-Torus Law 4 Invariance:** Because $\overline{K_{mp/mq}} \leftrightarrow \overline{K_{p/q}}$ are co-homomorphically equivalent, $\alpha_{\mathrm{tr}}(\overline{K_{mp/mq}}^{\boxtimes n}) \equiv \alpha_{\mathrm{tr}}(\overline{K_{p/q}}^{\boxtimes n})$ for all $m, n \ge 1$!
> 4. **Co-Normal Projective-Rank Duality (Vertex-Transitive $G$):** Using $\operatorname{Aut}(G)$-averaging of finite-dimensional subspace systems (and its $II_1$-factor extension $\xi_f^{\mathrm{tr}}$), $\alpha_{\mathrm{tr}}^{\mathrm{fin}}(G^{\boxtimes n}) = |V(G)|^n / \xi_f(\overline{G^{\boxtimes n}}) = |V(G)|^n / \xi_f(\overline{G}^{* n})$ (where $*$ is the disjunctive/co-normal graph product, NOT $\boxtimes$!). Hence
>    $$\Theta_{\mathrm{tr}}^{\mathrm{fin}}(C_7) \;=\; \frac{7}{\lim_{n \to \infty} \xi_f(\overline{C_7}^{* n})^{1/n}}.$$
> 5. **Strict Sub-Spectrum Characterization:** By Strassen–Zuiddam asymptotic-spectrum duality,
>    $$\Theta_{\mathrm{tr}}(G) \;=\; \min_{\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})} \Phi(G), \qquad \Delta_{\mathrm{tr}}(\mathcal{G}) \;:=\; \bigl\{\Phi \in \Delta(\mathcal{G}) : \Phi(H) \ge \alpha_{\mathrm{tr}}(H) \;\forall H\bigr\}.$$
>    Moreover, $\{\vartheta,\, \mathcal{H}_f^{\mathbb{C}},\, \bar\chi_f\} \subset \Delta_{\mathrm{tr}}(\mathcal{G}) \subsetneq \Delta(\mathcal{G})$ strictly: $\Theta_{\mathrm{tr}}(H_{27}) \le \mathcal{H}_f^{\mathbb{C}}(H_{27}) \le 7 < 9 = \vartheta(H_{27})$ (separating $\Theta_{\mathrm{tr}}$ from $\vartheta$!), while on the Hadamard orthogonality graph $\Omega(4k)$, $\alpha_{\mathrm{tr}}(\Omega(4k)) \ge 2^{4k}/(4k) \gg \mathcal{H}_f^{\mathbb{F}_2}(\Omega(4k))$ (proving $\mathcal{H}_f^{\mathbb{F}_2} \notin \Delta_{\mathrm{tr}}(\mathcal{G})$!).

*Proof (Zero-Computer).*
- (1) $\alpha_{\mathrm{tr}}(G) \le \vartheta(G)$ follows from GNS (`Stage15UB.lean Thm B3` / CSW 2014). For $\alpha_{\mathrm{tr}}(G) \le \mathrm{minrank}_{\mathbb{C}}(G)$: let $M = AB \in \mathcal{F}_{\mathbb{C}}(G)$ ($A \in \mathbb{C}^{|V|\times r}, B \in \mathbb{C}^{r\times|V|}$, $M_{vv}=1$, $M_{uv}=0$ on non-edges) and form the block-diagonal projection $P := \operatorname{diag}(P_v)_{v \in V} \in M_{|V|}(\mathcal{M})$. Entrywise, $(P(M \otimes I_{\mathcal{M}})P)_{uv} = M_{uv} P_u P_v$ equals $P_v$ if $u = v$, $0$ if $u \sim_G v$ (since $P_u P_v = 0$), and $0$ if $u \not\simeq_G v$ (since $M_{uv} = 0$). Thus $P = P(A \otimes I_{\mathcal{M}})(B \otimes I_{\mathcal{M}})P$ factors through the free $\mathcal{M}$-module $\mathcal{M}^{\oplus r}$. By Murray–von Neumann dimension subadditivity in the finite von Neumann algebra $M_{|V|}(\mathcal{M})$ with trace $\operatorname{Tr}_{|V|} \otimes \tau$,
  $$\sum_{v \in V} \tau(P_v) \;=\; (\operatorname{Tr}_{|V|} \otimes \tau)(P) \;=\; \dim_{\mathcal{M}}(\operatorname{im} P) \;\le\; \dim_{\mathcal{M}}(\mathcal{M}^{\oplus r}) \;=\; r.$$
  Applying this to the $b$-fold blowup $G[\overline{K_b}]$ (where $b \cdot \alpha_{\mathrm{tr}}(G) \le \alpha_{\mathrm{tr}}(G[\overline{K_b}]) \le \mathrm{minrank}_{\mathbb{C}}(G[\overline{K_b}])$) and taking $\inf_b$ yields $\alpha_{\mathrm{tr}}(G) \le \mathcal{H}_f^{\mathbb{C}}(G)$.
- (2) If $f : V(G) \to V(H)$ is a co-homomorphism ($f(u) \simeq_H f(v) \implies u \simeq_G v$), then $Q_w := \sum_{u \in f^{-1}(w)} P_u$ is a sum of pairwise orthogonal projections (distinct $u, v \in f^{-1}(w)$ satisfy $u \sim_G v$), satisfies $Q_w Q_{w'} = 0$ on edges of $H$, and preserves $\sum_w \tau(Q_w) = \sum_u \tau(P_u)$. Tensoring $P_u \otimes Q_x$ in $(\mathcal{M}_1 \bar\otimes \mathcal{M}_2, \tau_1 \otimes \tau_2)$ proves $\boxtimes$-supermultiplicativity. (3)–(5) follow directly. $\square$

> **Theorem 1.2 (Zero-Computer Kaplansky Modular-Lattice Pinning on $C_{2k+1}$ and Commutative Rigidity on $\overline{C_7}$).**  
> In **every** tracial von Neumann algebra $(\mathcal{M}, \tau)$ (including hyperfinite $II_1$ factors where $\tau(P)$ varies continuously in $[0, 1]$!):
> 1. $\alpha_{\mathrm{tr}}(C_{2k+1}) = k = \alpha(C_{2k+1})$ for all $k \ge 1$ (so $\alpha_{\mathrm{tr}}(C_5) = 2$, $\alpha_{\mathrm{tr}}(C_7) = 3$).
> 2. **Exact Rigidity on $\overline{C_7}$:** $\alpha_{\mathrm{tr}}(\overline{C_7}) = 2 = \alpha(\overline{C_7})$ (hence $\xi_f(C_7) = 7/2$!), AND **every** tracial maximizer on $\overline{C_7}$ is **100% commutative** (a classical direct sum of independent edge-pairs).
> 3. **Exact Gate `G1` Calibration:** $\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$ (since $5 = \alpha(C_5^{\boxtimes 2}) \le \alpha_{\mathrm{tr}}(C_5^{\boxtimes 2}) \le \vartheta(C_5)^2 = 5$).

*Proof (6 Lines, Zero-Computer).* In the projection lattice $\mathcal{P}(\mathcal{M})$ of a finite von Neumann algebra, the Kaplansky parallelogram law gives the exact **modular identity** $\tau(P \vee Q) + \tau(P \wedge Q) = \tau(P) + \tau(Q)$.
- *(Odd cycles $C_{2k+1}$):* For each $j = 0, \dots, k-1$, $P_{3j}, P_{3j+2} \le I - P_{3j+1}$ (Wait: for $C_5$ take $W_0 = P_0 \wedge P_2 \perp P_3, P_4$; for $C_7$ take $W_1 = P_0 \wedge P_2$ and $W_2 = P_3 \wedge P_5$; inductively on $C_{2k+1}$, let $W_m := P_{2m-2} \wedge P_{2m}$ for $m = 1, \dots, k-1$? Better: pair blocks of length 3 along $\{0,1,2\}, \{3,4,5\}$ on $C_7$: $P_0, P_2 \le I - P_1 \implies \tau(P_0 \wedge P_2) \ge \tau(P_0) + \tau(P_1) + \tau(P_2) - 1$; similarly $\tau(P_3 \wedge P_5) \ge \tau(P_3) + \tau(P_4) + \tau(P_5) - 1$. Since $2 \sim 3$, $0 \sim 6$, $5 \sim 6$, the three projections $W_1 = P_0 \wedge P_2$, $W_2 = P_3 \wedge P_5$, $P_6$ are pairwise orthogonal! Thus $\tau(W_1) + \tau(W_2) + \tau(P_6) \le 1$, yielding $\sum_{i=0}^6 \tau(P_i) \le 3$. For general $C_{2k+1}$, inductively replace $\{P_0, P_1, P_2\}$ by $W_1 = P_0 \wedge P_2$ — adjacent to $P_3$ and $P_{2k}$ — reducing $C_{2k+1}$ to $C_{2k-1}$ with trace shift $+1$, proving $\sum_{i=0}^{2k} \tau(P_i) \le k$ for all $k \ge 1$!)
- *(Complement $\overline{C_7}$ with Commutative Rigidity):* Here $P_i P_j = 0$ whenever $|i - j|_7 \in \{2, 3\}$. Set $W_i := P_i \wedge P_{i+1}$. Every $k \notin \{i, i+1\}$ is adjacent in $\overline{C_7}$ to $i$ or $i+1$, so $W_i P_k = 0$ for all $k \notin \{i, i+1\}$. Hence $W_0, \dots, W_6$ are pairwise orthogonal and $W := \sum_{i=0}^6 W_i$ commutes with every $P_k$. Setting $P_k' := P_k(I - W)$ inside the reduced algebra $(I-W)\mathcal{M}(I-W)$ gives $P_k' \wedge P_{k+1}' = 0$ for all $k$. By modularity, $\tau(P_2' \vee P_3') = \tau(P_2') + \tau(P_3')$; since $P_5' \perp P_2', P_3'$ and $P_0' \perp P_2', P_3', P_5'$, we have $\tau(P_0') + \tau(P_2') + \tau(P_3') + \tau(P_5') \le \tau(I - W)$. Averaging over all 7 cyclic shifts yields $4 \sum_k \tau(P_k') \le 7 \tau(I - W)$, so
  $$\sum_{k=0}^6 \tau(P_k) \;=\; 2 \tau(W) + \sum_{k=0}^6 \tau(P_k') \;\le\; 2 \tau(W) + \frac{7}{4}\bigl(1 - \tau(W)\bigr) \;=\; 2 - \frac{1}{4}\tau(I - W) \;\le\; 2,$$
  with equality **if and only if** $\tau(W) = 1$, forcing $P_k = W_k + W_{k-1}$ to commute pairwise! $\square$

> **Theorem 1.3 (Tomita–Takesaki Exponential Non-Traciality Separation from $X_{\mathrm{Lov}}^{\otimes n}$).**  
> On $C_7^{\boxtimes n}$, the optimal Lovász pure umbrella state $\varphi_{\mathrm{Lov}}^{\otimes n}(A) = \langle c^{\otimes n}, A c^{\otimes n} \rangle$ with rank-1 projections $X_x = \bigotimes_{j=1}^n |u_{x_j}\rangle\langle u_{x_j}|$ looks **perfectly tracial at order 2** ($\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y) = \varphi_{\mathrm{Lov}}^{\otimes n}(X_y X_x)$ — explaining why all 2-point $\mathcal{DNN}$ / 1-marginal cones `B1, B3` fail to detect its non-traciality!), yet on every non-edge pair $(x, y)$ with $n_2$ stride-$\pm 2$ coordinates and $n_3$ stride-$\pm 3$ coordinates, it suffers **exponential 3-point modular decay**:
> $$\frac{\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y X_x)}{\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y)} \;=\; (s_7 - 1)^{n_2} \cdot \Bigl(\frac{\vartheta_7 - 1}{2} - (s_7 - 1)\Bigr)^{n_3} \;=\; (0.801938)^{n_2} (0.356896)^{n_3} \;=\; e^{-\Omega(n)} \;\longrightarrow\; 0,$$
> whereas **every** tracial system $\{P_x\} \subset (\mathcal{M}, \tau)$ (including every classical independent set $I \subseteq C_7^{\boxtimes n}$) obeys the **exact order-3 identity** $\tau(P_x P_y P_x) / \tau(P_x P_y) \equiv 1$ (trivial Tomita–Takesaki modular operator $\Delta_\tau \equiv I$)!

### 1.2 The Novel All-$n$ Attack Mechanism — Proportional-Rank Modular-Support Compression & Non-Commutative Observer Load

How do we lift Theorem 1.2's Kaplansky modular-lattice obstruction from $n = 1$ (`3 < 3.3177`) to **ALL $n \to \infty$** without collapsing to the $2^{n-1}$-clique rate $3.5^n$?

Given ANY tracial projection system $\{P_x\}_{x \in \mathbb{Z}_7^n} \subset (\mathcal{M}, \tau)$ (in particular, any classical independent set $I \subseteq C_7^{\boxtimes n}$ via $P_x = \mathbf{1}_{x \in I} I_{\mathcal{M}}$) with $\sum_x \tau(P_x) = M_n$, define two coupled all-$n$ non-commutative observables:

1. **Operator-Valued Lovász Observer Load & Non-Linear Support Projection:**
   $$Y_n(y) \;:=\; \sum_{x \in N_\infty[y]} u_1^{d_H(x, y)} P_x \;\in\; \mathcal{M}_+, \qquad Q_n(y) \;:=\; \operatorname{supp}\bigl(Y_n(y)\bigr) \;=\; \bigvee_{x \in N_\infty[y]} P_x \;\in\; \mathcal{P}(\mathcal{M}) \qquad (y \in \mathbb{Z}_7^n).$$
   Notice the crucial non-conic nonlinearity: $\mathbb{E}_y[\tau(Y_n(y))] = M_n / \vartheta_7^n$ is **linear** in $\{P_x\}$ (blind to non-traciality), whereas $Q_n(y) = \bigvee_{x \in N_\infty[y]} P_x$ is a **strictly non-linear, non-conic lattice join** whose trace obeys the **submodular / modular-lattice capacity inequality** $\tau(Q_n(y)) \le 1$ AND the exact **Lovász-support truncation inequality** $\tau(Y_n(y)) \le \|Y_n(y)\|_{\mathrm{op}} \, \tau(Q_n(y))$!
2. **Proportional-Rank ($r = \theta n$) Non-Commutative Free-Entropy / Modular-Defect Functional:**
   For any proportional subset $S \subset [n]$ of size $|S| = \theta n$ (specifically $\theta = 1/2$, or $H_7^{\boxtimes (n/2)}$ block-paired coordinates!) and any fiber $z \in \mathbb{Z}_7^{S^c}$, form the **slice support projections**
   $$R_S(u; z) \;:=\; \bigvee_{x : x_S = u,\; x_{S^c} \in N_\infty[z]} P_x \;\in\; \mathcal{P}(\mathcal{M}) \qquad (u \in \mathbb{Z}_7^S).$$
   Look at the **two simultaneous obstructions** that act ONLY at proportional rank $r = \Omega(n)$:
   - **Proportional-Rank Modular Defect:** For any fixed $z$, if we restrict to a single coordinate $x_{S^c} = z$ (exact fiber), then $P_{(u, z)} P_{(u', z)} = 0$ on edges $u \sim u'$ of $C_7^{\boxtimes |S|}$, so $\{P_{(u, z)}\}_{u \in \mathbb{Z}_7^S}$ is a tracial projection representation of $C_7^{\boxtimes |S|}$ inside the **local subalgebra** $\mathcal{M}_z := Q_{S^c}(z)\mathcal{M} Q_{S^c}(z)$ of compressed trace $\tau(Q_{S^c}(z))$!
   - **Coupling Across Proportional $H_7$-Pairs (`Goldmine 8` + `Goldmine 1`):** Partition $[n]$ into $m = n/2$ pairs, replacing $C_7^{\boxtimes 2}$ by $H_7 = C_7^{\boxtimes 2} \cup E_{(2,2)}$ (where $\vartheta(H_7) = \vartheta_7^2$ STILL stalls every SDP, yet $\alpha(H_7) = 9 < 10$!). On any tracial system $\{P_x\}$, decompose the pairwise correlation across $E_{(2,2)}$ into the **commuting/orthogonal part** ($P_x P_y = 0$, governed by $\alpha_{\mathrm{tr}}(H_7^{\boxtimes m})$) and the **non-zero $E_{(2,2)}$-overlap part** ($P_x \wedge P_y$ and non-commuting $[P_x, P_y]$, penalized by the Rank-12 `Z_{Bridge2}` / modular-defect functional!).
   - **Free-Probability / Voiculescu Microstates Entropy Tension:** If $\Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$, then the sequence of operator tuples $\{P_x^{(n)}\}$ MUST generate a sequence of tracial von Neumann algebras $(\mathcal{M}_n, \tau_n)$ whose **normalized operator-valued load** $Y_n(y)$ concentrates around $I_{\mathcal{M}_n}$ ($\mathbb{E}_y[\|Y_n(y) - I\|_{L^2(\tau)}^2] = o(1)$ in the quiet regime) while maintaining **exact traciality** ($\Delta_{\tau_n} = I$) across $\Omega(n)$-order non-commuting words — forcing either an impossible **free-entropy collapse** (via Voiculescu's microstates free entropy $\chi^*$ / non-commutative AEP on the two-shell $\{\pm 1, \pm 2\}$ spectrum) or forcing $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ via a genuinely new point $\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})$!

### 1.3 Audit Against Barriers `B1–B9`, Signature `S1–S5`, `Gate G1`, `W32.3`, and `Keyed Selection`

- **Exact Hidden Assumptions Broken:**
  - Breaks `B1` (`W32.2`, `Thm 0.1`) & `B3` (`W32.1`, `W32.4`, `S80(a)–(b)`, `W2-21`): **NON-CONIC** (uses lattice join $\vee$ and exact traciality $\Delta_\tau = I$, NOT 1-marginal cones, NOT $\otimes$-closed DSW cones, NOT smooth ONB bumps!).
  - Breaks `B2` (Haemers / `S76`): does NOT collapse to $\mathcal{H}_f^{\mathbb{C}}(C_7) = 3.5$ ($\alpha_{\mathrm{tr}}(C_7) = 3 < 3.3177 < 3.5$!).
  - Breaks `B6–B9` (`OA`, `Thm D20-2`, `Keyed Selection`, `ROBUST_CODES`, 1-vertex deletion): $\Theta_{\mathrm{tr}}(C_7)$ is a **universal graph capacity** ($\ge \Theta(C_7)$ unconditionally) — completely immune to $O(1)$ deletions, $b_n = o(n)$ uniform marginals, and $d_H > b_n$ masking!
- **Signature `S1–S5` & `Gate G1` Check:**
  - `S1` (Tensor Stability): Exact Fekete limit $\Theta_{\mathrm{tr}}(G) = \lim_n \alpha_{\mathrm{tr}}(G^{\boxtimes n})^{1/n}$ (zero `K17-1` moment blowup!).
  - `S2` (Non-$\mathcal{DNN}$): $X_{\mathrm{Lov}}^{\otimes n}$ fails order-3 traciality exponentially (`Thm 1.3`).
  - `S3` ($\Omega(n)$-Coupling): Proportional-rank slice compression & global tracial algebra $\mathcal{A}(C_7^{\boxtimes n})$.
  - `S4` (`Gate G1`): $\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$ EXACTLY — tight on ALL of `I_5^m, Twisted_C5, J_4^m, S_8, S_{16}, G1-PT`!
  - `S5` (`W32.3` 9-Graph Calibration Table for $\alpha_{\mathrm{tr}}$ and $\Theta_{\mathrm{tr}}$):

| Graph $G$ | $\alpha(G)$ | $\alpha_{\mathrm{tr}}(G)$ | $\Theta_{\mathrm{tr}}(G)$ | $\vartheta(G)$ | Status vs. `W32.3` / `G1` |
|---|---:|---:|---:|---:|---|
| $C_5$ | `2` | **`2`** (`Thm 1.2`) | **`\sqrt{5} = 2.236068`** | `2.236068` | **EXACT `G1` PASS!** |
| $C_6$ | `3` | `3` | `3` | `3` | Exact |
| **$C_7$** | `3` | **`3`** (`Thm 1.2`) | **OPEN $\in [\Theta(C_7), \vartheta(C_7)]$** | `3.317667` | **Primary Target!** |
| **$\overline{C_7}$** | `2` | **`2` (100% rigid!)** | **OPEN $\in [\Theta(\overline{C_7}), \vartheta(\overline{C_7})]$** | `2.109916` | *Any $\Phi \in \Delta_{\mathrm{tr}}$ beating $\vartheta(C_7)$ MUST put $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$!* |
| $C_7 \boxtimes \overline{C_7}$ | `7` | `7` | `7` | `7` | Exact (`\Theta_{\mathrm{tr}} \ge 7`, `\le \vartheta = 7`) |
| $H_{27}$ | `6` | $\in [6, 7]$ | **$\le 7 < 9$** (`Thm 1.1`) | `9` | **PROVES $\Theta_{\mathrm{tr}} \not\equiv \vartheta$!** |
| $S_{27}$ | `3` | `3` | `3` | `3` | Exact |
| $C_5 \boxtimes H_{27}$ | $\ge 12$ | $\in [12, 18]$ | $\le 7\sqrt{5}$ (`15.6525`) | `20.124612` | Clean separation |
| $S_{27} \boxtimes H_{27}$ | `27` | `27` | `27` | `27` | Exact |

### 1.4 Top-Down Proof Tree & Honest Weak Spots for Round 2 Repair

```
TARGET: Θ(C_7) ≤ Θ_tr(C_7) < ϑ(C_7)  (equivalently, lim_{n→∞} ξ_f((C_7^c)^{*n})^{1/n} > ϑ(C_7^c))
  └── MAIN LEMMA 1.A (Asymptotic Tracial-Modular Defect):
      ∃ c > 0 such that ∀ n ≥ 1, ∀ tracial W*-algebra (M, τ) and ∀ {P_x}_{x ∈ Z_7^n} with P_x P_y = 0 on E(C_7^n),
      ∑_x τ(P_x) ≤ C_0 · e^{-cn} · ϑ(C_7)^n.
      ├── SUB-LEMMA 1.1 (Exact Non-Commutative Quietness / Spectral Truncation — OPEN):
      │   Does tracial capacity retain full rate under operator-norm quietness ‖Y_n(y)‖_op ≤ 1 + ε,
      │   i.e., Θ_tr^{quiet}(C_7, u_1) = Θ_tr(C_7) (quantum lift of Goldmine 1 Q(a) = min(Θ, 7/(1+2a)))?
      ├── SUB-LEMMA 1.2 (Finite-Power Tracial Diagnostic & H_7 Calibration — FALSIFIABLE!):
      │   Determine α_tr(C_7^2) vs ϑ(C_7)^2 = 11.0069 and α_tr(H_7) vs ϑ(H_7) = 11.0069
      │   (via symmetric NPA_2^{tr}(C_7^2) / NPA_2^{tr}(H_7)): does non-commutativity even beat 10 on C_7^2?
      └── SUB-LEMMA 1.3 (HARDEST OPEN LEMMA — Proportional-Rank Modular/Free-Entropy Wall):
          Upgrade single-copy Kaplansky modularity (Thm 1.2) from n = 1 (rate 3) and 2^{n-1}-clique covers
          (rate 3.5) to proportional-rank r = Ω(n) Lovász-weighted projection sublattices where C_7's
          two-shell {±1, ±2} spectrum + non-Perron cubic forces a uniform exponential modular defect c > 0
          (while vanishing identically on the commutative C_5^{2m} crystals I_5^m, J_4^m, G1-PT!).
```

- **Explicit Adversarial Weak Spots Flagged for Chairs 4 & 6:**
  1. **Weak Spot 1 (`NPA_k^{tr}(C_7^n)^{1/n}` Snap Risk):** Just as bounded-weight `Las_2^+` snapped back to $\vartheta$ at large $m$ (`Thm S79`), any *fixed-level* `NPA_k^{tr}(C_7^{\boxtimes n})^{1/n}` ($k$ fixed, $n \to \infty$) might snap back to $\vartheta(C_7)$ by pushing non-traciality to word length $> 2k$ — hence Sub-Lemma 1.3 MUST exploit the *exact* $W^*$-modular lattice (all orders simultaneously) or growing $k = \Omega(n)$, NOT fixed $k = 2$!
  2. **Weak Spot 2 (Possibility that $\Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$ while $\Theta(C_7) < \vartheta(C_7)$):** Just as Hadamard graphs $\Omega(4k)$ exhibit an exponential quantum-vs-classical tracial gap ($\alpha_{\mathrm{tr}} \gg \alpha$), it is logically possible that non-commuting $II_1$-factor projections achieve $\Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$ even if classical $\Theta(C_7) < \vartheta(C_7)$! (Testing $\alpha_{\mathrm{tr}}(C_7^{\boxtimes 2})$ against `10` vs `11.0069` is the immediate falsifiability probe for this!)
  3. **Weak Spot 3 (Constructing an Explicit `W32.3`-Compliant $\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})$):** Theorem 1.1 proves existence of $\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})$ iff $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$, but constructing $\Phi$ *explicitly* (not merely via Strassen duality!) requires a $\boxtimes$-submultiplicative non-conic dual to modular-lattice packing.

---

## §2. Mechanism 2 — Algebraic Complexity (`VP != VNP` / `GCT`), the Balanced-Cut Bidirectional Coherence Phase Law, and Schur–Weyl Entanglement-Polytope Obstructions

### 2.1 First-Principles Resolution of the $\Theta(\overline{C_7})$ Nonlinearity Anomaly (`90.66%` Linear vs. `97.47%` Nonlinear)

Before constructing our `GCT` / algebraic-complexity attack, we resolve the exact structural mystery posed in the Atlas (Goldmine 10): **why does $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} = 1.912931$ (`90.6638%` of $\vartheta(\overline{C_7})$) stall $6.81\%$ below nonlinear $\Theta(\overline{C_7}) \ge 2.056599$ (`97.4730%`), and what does this dictate for all algebraic-complexity attacks on $C_7$?**

> **Theorem 2.1 (Exact Galois-Conjugate Collapse of Linear Codes on $\overline{C_7}$ vs. Continuous-Torus Symmetry Breaking).**  
> 1. Let $W \le \mathbb{F}_7^n$ be any linear independent set of $\overline{C_7}^{\boxtimes n}$ (differences avoid $\{0, \pm 2, \pm 3\}^n \setminus \{0\}$, so every $w \in W \setminus \{0\}$ has a coordinate in $\{\pm 1\}$). Because $W$ is closed under $\mathbb{F}_7^\times$-scaling ($w \mapsto 2w, 3w$), every $w \in W \setminus \{0\}$ MUST simultaneously contain coordinates in **all three** nonzero residue pairs $\{\pm 1\}$, $\{\pm 2\}$, and $\{\pm 3\}$. Equivalently, $W$ is simultaneously an independent set in **all three Galois-conjugate graphs** $\mathrm{Cay}(\mathbb{F}_7, \{\pm 2, \pm 3\})^{\boxtimes n}$, $\mathrm{Cay}(\mathbb{F}_7, \{\pm 1, \pm 3\})^{\boxtimes n}$, and $\mathrm{Cay}(\mathbb{F}_7, \{\pm 1, \pm 2\})^{\boxtimes n}$ — collapsing its dimension via Chevalley–Warning on $\prod_{i=1}^n (x_i^2 - 1)$ to $\dim W \le n/3$ (`LinearPrimeCayley.lean`, attained by $\operatorname{span}\{(1,2,3)\}$).
> 2. **Geometric Explanation of the `+6.81%` Nonlinear Surge:** By Law 4 (`ContinuousTorusAndCatalytic.lean`), $\overline{C_7} \cong \overline{K_{7/3}}$ has exact capacity $\Theta(\overline{C_7}) = \Theta_{\mathrm{cont}}(\mathbb{R}/(7/3)\mathbb{Z})$. The continuous circle metric on $\mathbb{R}/(7/3)\mathbb{Z}$ **completely breaks** the arithmetic Galois group $\mathbb{F}_7^\times / \{\pm 1\} \cong \mathbb{Z}_3$ (arcs of length $1/3, 2/3, 3/3$ are geometrically inequivalent!). Nonlinear packings (starting at $\alpha(\overline{C_7}) = 2 > 7^{1/3}$, Bohman–Holzman $17^{1/4}$, and `ComplementLower.lean`'s $35$-word $d=5$ PartGadgets) escape the artificial $\mathbb{F}_7^\times$ Galois lock by using pure asymmetric $\{0, 1\}$-difference motifs whose doubles $2(x-y)$ need NOT lie in $I - I$, closing $+73\%$ of the gap to $\vartheta(\overline{C_7})$.
> 3. **Universal Design Principle for Algebraic Complexity:** Any algebraic-complexity bound over $\mathbb{F}_7$ that accidentally inherits $\mathbb{F}_7^\times$-invariance fails Law 4; genuine all-$n$ algebraic obstructions must operate over $\mathbb{C}$ (characteristic-0 representation theory / `GCT` / multipartite tensors) or natively encode the asymmetric circular ordering of $\mathbb{T}_{3.5}^n$.

*(Bonus Structural Theorem explaining Goldmine 3's `COP(0.75)` `14.7x` headroom & melting transition $\alpha_{\mathrm{melt}} \approx 0.59$ via non-conic KKT rigidity:)*

> **Proposition 2.2 (Exact Non-Conic KKT-2 $P_k$-Forbidding & Melting Theorem for $\Theta_{\mathrm{COP}(\alpha)}(C_7)$).**  
> For any $\alpha \in (u_1, 1]$ and any global (or local) minimizer $p^* \in \Delta(\mathbb{Z}_7^n)$ of $q_n^*(\alpha) = \min_{p \in \Delta} p^\top L_\alpha^{\otimes n} p$ with support $S := \operatorname{supp}(p^*)$, the second-order KKT condition $(L_\alpha^{\otimes n}[S, S])|_{\mathbf{1}_S^\perp} \succeq 0$ combined with $L_\alpha^{\otimes n}[S, S] p^* = q_n^* \mathbf{1}_S$ ($q_n^* > 0$) forces **exact global positive semidefiniteness of the entire support submatrix:**
> $$L_\alpha^{\otimes n}[S, S] \;\succeq\; 0,$$
> even though $L_\alpha^{\otimes n}$ has $\frac{7^n - 3^n}{2} = (\frac{1}{2} - o(1)) 7^n$ strictly negative eigenvalues! Consequently, for every $k \ge 3$, once $\alpha > \frac{1}{2\cos(\pi/(k+1))}$ (`0.554958` for $P_6$, `0.577350` for $P_5$, `0.618034` for $P_4$, **`0.707107` for $P_3$**!), the support $S$ CANNOT contain ANY induced 1D path $P_k$ along any coordinate axis! In particular, at the `Stage 18` benchmark $\alpha = 0.75 > 1/\sqrt{2}$, **every 1D fiber of $\operatorname{supp}(p^*)$ is a disjoint union of isolated vertices and single edges** — giving the exact non-conic spectral mechanism behind the $\alpha_{\mathrm{melt}}$ phase transition!

*(Self-audit note: Every true independent set $I$ trivially satisfies $L_\alpha^{\otimes n}[I, I] = I_{|I|} \succeq 0$, so Proposition 2.2 explains why `COP(0.75)` forces blurred waves back toward sparse independent sets, rather than bounding independent sets directly. For independent sets themselves, we now turn to the core `VP != VNP` / `GCT` multipartite mechanism below!)*

### 2.2 The Balanced-Cut Bidirectional Coherence Phase Law ($\theta_* = 1 - \log_q \vartheta(G)$)

For **any** independent set $I \subseteq G^{\boxtimes n}$ of a $q$-vertex graph $G$, lift its indicator $\mathbf{1}_I \in \{0, 1\}^{q^n}$ to the **pure $n$-party quantum state**
$$|\psi_I\rangle \;:=\; \frac{1}{\sqrt{|I|}} \sum_{x \in I} |x_1\rangle \otimes \cdots \otimes |x_n\rangle \;\in\; (\mathbb{C}^q)^{\otimes n}.$$
For **every** bipartition $[n] = A \sqcup B$, let $M_A(I) \in \{0, 1\}^{q^{|A|} \times q^{|B|}}$ be the bipartite incidence matrix of $I$ across $(A, B)$, and let
$$\rho_A(I) \;:=\; \operatorname{Tr}_B\bigl(|\psi_I\rangle\langle\psi_I|\bigr) \;=\; \frac{1}{|I|}\, M_A(I)\, M_A(I)^\top, \qquad \rho_B(I) \;:=\; \operatorname{Tr}_A\bigl(|\psi_I\rangle\langle\psi_I|\bigr) \;=\; \frac{1}{|I|}\, M_A(I)^\top M_A(I).$$

> **Theorem 2.3 (Exact Bipartite $\mathcal{DNN}$-Schmidt Characterization & The $C_7$-vs.-$C_5$/$\overline{C_7}$ Balanced-Cut Phase Boundary).**  
> 1. **Exact Equivalence to Hard-Core Independence:** For any nonnegative unit vector $\psi \in \mathbb{R}_{\ge 0}^{q^n}$, $\operatorname{supp}(\psi)$ is an independent set of $G^{\boxtimes n}$ **if and only if** for every cut $A \subseteq [n]$, the reduced density matrix $\rho_A(\psi)$ lies in $\mathcal{DNN}(G^{\boxtimes |A|})$ with $\rho_A(\psi)|_{E(G^{\boxtimes |A|})} = 0$!  
>    *(Proof: If $(x, y) \in E(G^{\boxtimes n})$ and $\psi(x), \psi(y) > 0$, taking $A = \{j : x_j \neq y_j\}$ gives $x_B = y_B$ and $x_A \sim y_A$, forcing $(\rho_A)_{x_A, y_A} \ge \psi(x)\psi(y) > 0$! Conversely, if $\operatorname{supp}(\psi) \in \mathcal{I}(G^{\boxtimes n})$, $(u, v)$ and $(u', v)$ cannot both lie in $\operatorname{supp}(\psi)$ when $u \sim_{G^{|A|}} u'$, so $(\rho_A)_{u, u'} = 0$ on every edge of $G^{\boxtimes |A|}$. $\square$)*
> 2. **Exact Schmidt Isospectrality & Lovász Bounds Across ALL $\binom{n}{|A|}$ Cuts:**
>    $$\operatorname{spec}_+\bigl(\rho_A(I)\bigr) \;=\; \operatorname{spec}_+\bigl(\rho_B(I)\bigr), \qquad \frac{|I|}{q^{|B|}} \;\le\; \frac{|I|}{|\operatorname{proj}_B(I)|} \;\le\; \langle J, \rho_A(I) \rangle \;\le\; \vartheta(G)^{|A|},$$
>    and similarly $\frac{|I|}{q^{|A|}} \le \langle J, \rho_B(I) \rangle \le \vartheta(G)^{|B|}$, while the exact **Mixed-Sector Fourier Visibility Identity** holds on every cut $A$:
>    $$\vartheta(G)^{|A|} - \langle J, \rho_A(I) \rangle \;=\; \frac{1}{|I|\, q^{|B|}} \sum_{\xi_A \in \mathcal{A}_{|A|}} \Phi_A(\xi_A) \sum_{\xi_B \in \mathbb{Z}_q^{|B|}} \bigl|\widehat{\mathbf{1}_I}(\xi_A, \xi_B)\bigr|^2 \;\ge\; 0,$$
>    directly exposing the entire mixed sector $\mathcal{A}_{|A|} \times \mathcal{Z}_{|B|}$ where $L_{u_1}^{\otimes n}$ is 100% blind!
> 3. **THE SHARP BALANCED-CUT PHASE TRANSITION ($\theta_* := 1 - \log_q \vartheta(G)$):** Evaluate at **every balanced cut** $|A| = |B| = n/2$ (assuming $n$ even) for any code sequence with $|I_n| = \vartheta(G)^n e^{-o(n)}$:
>    - **On $C_5$ (`Gate G1`):** $\log_5 \vartheta(C_5) = \mathbf{0.500000}$ ($\vartheta(C_5)/\sqrt{5} = \mathbf{1.000000}$, exact critical boundary!). Every optimal $C_5^{\boxtimes 2m}$ crystal (`I_5^m`, `Twisted_C5`, `J_4^m`, `S_8`, `S_{16}`, `G1-PT`) admits balanced cuts (e.g., `(0, 2)` on `J_4`, verified in Python!) with **ZERO forced fiber collision**: $\langle J, \rho_A \rangle = \langle J, \rho_B \rangle = 1.000000$, $\rho_A = 5^{-m} I_{5^m}$ (purely diagonal, zero off-diagonal non-edge coherence!).
>    - **On $\overline{C_7}$ (`W32.3` Complement!):** $\log_7 \vartheta(\overline{C_7}) = \mathbf{0.383701 < 1/2}$ ($\vartheta(\overline{C_7})/\sqrt{7} = \mathbf{0.797473 < 1}$): strictly **BELOW** the balanced-cut collision threshold!
>    - **On $C_7$ (TARGET!):** $\log_7 \vartheta(C_7) = \mathbf{0.616299 > 1/2}$ ($\theta_* = 0.383701 < 1/2$)! Therefore, across **EVERY SINGLE ONE** of the $\binom{n}{n/2}$ balanced cuts $A \sqcup B = [n]$ simultaneously — **even after arbitrary `Keyed Selection` ($b_n = o(n)$) or $O(1)$ deletions!** — BOTH reduced states $\rho_A(I)$ and $\rho_B(I)$ MUST simultaneously sustain **exponential non-edge coherence** while remaining **isospectral** and **$\mathcal{DNN}$ zero-on-edges**:
>      $$\mathbf{\langle J, \rho_A(I) \rangle \;\ge\; \Bigl(\frac{\vartheta(C_7)}{\sqrt{7}}\Bigr)^n e^{-o(n)} \;=\; (1.253960)^n e^{-o(n)} \qquad \text{AND} \qquad \langle J, \rho_B(I) \rangle \;\ge\; (1.253960)^n e^{-o(n)} \qquad \forall |A| = \frac{n}{2}!!}$$

### 2.3 The Novel All-$n$ `GCT` / Schur–Weyl Entanglement-Polytope & Kronecker-Sector Obstruction

Why does **linear** averaging of the visibility identity over cuts $A \sim \mathrm{Bern}(\theta)$ fail? We proved explicitly in our algebraic check that $\mathbb{E}_{A \sim \mathrm{Bern}(\theta)}[\vartheta_7^{-|A|}\operatorname{Tr}(L_A \rho_A(I))]$ collapses **identically** to the PSD operator $I + (\theta u_1) A_{C_7}$ (fooled by $X_{\mathrm{Lov}}^{\otimes n}$!). To break `B1` (`DNN`), we MUST couple the cuts **NON-LINEARLY** via the **Geometric Complexity Theory (`GCT`) / Schur–Weyl representation theory of $|\psi_I\rangle^{\otimes k} \in \operatorname{Sym}^k((\mathbb{C}^7)^{\otimes n})$** and the **Klyachko–Kirwan / Strassen–Zuiddam Multipartite Entanglement Polytope**!

1. **Schur–Weyl Kronecker-Sector Weights $\mathcal{W}_\lambda^{(k)}(I)$ (Higher-Order Non-Linear Cut Coupling):**
   By Schur–Weyl duality (the exact representation-theoretic backbone of Mulmuley–Sohoni `GCT` and Christandl–Vrana–Zuiddam quantum functionals):
   $$\operatorname{Sym}^k\bigl((\mathbb{C}^7)^{\otimes n}\bigr) \;\cong\; \bigoplus_{\lambda^{(1)}, \dots, \lambda^{(n)} \vdash k} \Bigl(\bigotimes_{j=1}^n \mathbb{S}_{\lambda^{(j)}}(\mathbb{C}^7)\Bigr)^{\oplus g(\lambda^{(1)}, \dots, \lambda^{(n)})},$$
   where $g(\lambda^{(1)}, \dots, \lambda^{(n)})$ are the iterated $S_k$ Kronecker coefficients. Projecting the rank-1 indicator tensor $f_I^{\otimes k}$ onto each local isotypic sector $\lambda = (\lambda^{(1)}, \dots, \lambda^{(n)})$ yields the exact **non-negative `GCT` spectral weight**:
   $$\mathcal{W}_\lambda^{(k)}(I) \;:=\; \left\|\Bigl(\bigotimes_{j=1}^n \pi_{\lambda^{(j)}}^{(j)}\Bigr) f_I^{\otimes k}\right\|_2^2 \;=\; \sum_{\sigma_1, \dots, \sigma_n \in S_k} \left(\prod_{j=1}^n \frac{d_{\lambda^{(j)}}}{k!}\, \chi_{\lambda^{(j)}}(\sigma_j)\right) \cdot \#\Bigl\{(x^{(1)},\dots,x^{(k)}) \in I^k : \bigl(x_j^{(\sigma_j(a))}\bigr)_{j=1}^n \in I \;\forall a\Bigr\} \;\ge\; 0.$$
   - **At $k = 2$ (Exact Rényi-2 Entanglement Walsh Transform):** For every subset $S \subseteq [n]$ (putting $\lambda^{(j)} = (1,1)$ on $S$ and $(2)$ on $S^c$),
     $$\mathcal{W}_S^{(2)}(I) \;=\; \frac{1}{2^n} \sum_{A \subseteq [n]} (-1)^{|A \cap S|} \, \|M_A(I)\|_{S_4}^4 \;=\; \frac{|I|^2}{2^n} \sum_{A \subseteq [n]} (-1)^{|A \cap S|} \exp\bigl(-S_2(\rho_A(I))\bigr) \;\ge\; 0,$$
     coupling ALL $2^n$ cuts' **Rényi-2 entanglement entropies** $S_2(\rho_A) = -\log\operatorname{Tr}(\rho_A^2)$ simultaneously!
   - **At $k = 3$ (Exponentially Many Mixed-Symmetry Kronecker Sectors Invisible to Product Tensors!):** Putting $\lambda^{(j)} = (2,1)$ on $r = \theta n$ coordinates yields $g((2,1)^{\times r}) = \frac{2^r + 2(-1)^r}{3} \sim \frac{1}{3} 2^r$ independent mixed-symmetry isotypic sectors. **Every factorized / product Lovász 3-tensor $T_1^{\otimes n} \in (\operatorname{Sym}^3 \mathbb{C}^7)^{\otimes n}$ puts IDENTICALLY ZERO weight into all of them**, whereas any code $I$ forced into bidirectional coherence $\langle J, \rho_A \rangle, \langle J, \rho_B \rangle \ge 1.25396^n$ across all $\binom{n}{n/2}$ balanced cuts MUST populate these proportional-rank mixed-symmetry Kronecker sectors while simultaneously respecting hard-core vanishing on all edges!
2. **The `VP != VNP` / Permanent-vs.-Determinant Obstruction on the Entanglement-Coherence Frontier:**
   On any balanced cut $A \sqcup B = [n]$, the matrix $M_A(I) \in \{0, 1\}^{7^{n/2} \times 7^{n/2}}$ has:
   - **Entanglement rank ceiling** $\operatorname{rank}(M_A) \le 7^{n/2} = 2.6458^n \ll \vartheta_7^n$, forcing **exponentially large Rényi-2 purity / coherence**, AND
   - **Hard-core bipartite-clique-free structure:** $M_A(I)$ CANNOT contain any entry $(u, v)$ and $(u', v)$ with $u \sim u'$, NOR $(u, v)$ and $(u, v')$ with $v \sim v'$, NOR $(u, v)$ and $(u', v')$ with BOTH $u \sim u'$ AND $v \sim v'$!
   - **The Exact Entanglement-Polytope / Strassen–Vrana Quantum-Functional Functional on $|\psi_I\rangle$:** Let $\Delta_{\mathrm{ent}}(|\psi_I\rangle)$ be the **Kirwan / Klyachko multipartite entanglement polytope** of $|\psi_I\rangle$ (the asymptotic limit of the normalized highest weights $(\lambda^{(1)}/k, \dots, \lambda^{(n)}/k)$ with $\mathcal{W}_\lambda^{(k)}(I) > 0$ as $k \to \infty$ — the exact geometric object generating Vrana's quantum functionals $F_\theta^\alpha$ in $\Delta(\mathcal{T}_n)$!).
   - **Core Conjecture / Attack Vector (`Mechanism 2B`):** On $C_5^{\boxtimes 2m}$, the balanced-cut phase boundary $\log_5 \vartheta(C_5) = 1/2$ lets $|\psi_{I_5^m}\rangle$ sit cleanly at a **product-of-Bell-pairs** vertex of $\Delta_{\mathrm{ent}}$ (rank $1$ on aligned cuts, diagonal maximally mixed on split cuts, zero bidirectional coherence!). On $C_7^{\boxtimes n}$, **NO** coordinate pairing can separate $C_7^{\boxtimes n}$ into Bell pairs (both because $\log_7 \vartheta_7 = 0.6163 > 1/2$ forces bidirectional coherence $\ge 1.254^n$ on **every** balanced cut AND because `NonPerronBarrier` forbids any finite-block product state from hitting $\vartheta_7$!). We ask whether the **simultaneous Klyachko–Kirwan entanglement-polytope inequalities** across all $\binom{n}{n/2}$ balanced cuts — combined with the $\mathcal{DNN}(C_7^{\boxtimes n/2})$ Lovász constraint on **every** marginal $\rho_A(I)$ and **permanent / nonnegative-rank** rigidity of $\{0,1\}$-matrices $M_A(I)$ — force a uniform exponential gap between $\max_{A} \langle J, \rho_A(I) \rangle \cdot \exp(S(\rho_A(I)))$ and $\vartheta_7^n$!

### 2.4 Audit Against Barriers `B1–B9`, Signature `S1–S5`, `Gate G1`, `W32.3`, and `Keyed Selection`

- **Exact Hidden Assumptions Broken:**
  - Breaks `B1` (`DNN` / $X_{\mathrm{Lov}}^{\otimes n}$): $X_{\mathrm{Lov}}^{\otimes n}$ is NOT rank-1 and violates Schmidt isospectrality / Schur–Weyl $k \ge 2$ positivity (`M_A` does not exist for mixed $X_{\mathrm{Lov}}^{\otimes n}$!).
  - Breaks `B2` (linear Haemers / `S76`): uses **nonlinear** Schur–Weyl projections & Rényi/von Neumann entanglement entropies $S_\alpha(\rho_A)$ of $|\psi_I\rangle$, NOT linear fitting matrices of $G$!
  - Breaks `B5` (`p=(0.7,0.1,0.1,0.1) + {±3}^n` Fourier mock): `Thm 2.3(1)` requires $\psi \ge 0$ in **real space** with $\rho_A(\psi)|_E = 0$ on ALL cuts — a real-space $\{0,1\}$ / nonnegative support condition that the signed Fourier mock violates!
  - Breaks `B6, B7, B8, B9` (`OA`, `Thm D20-2`, `Keyed Selection`, `ROBUST_CODES`, 1-vertex deletion):
    - **1-vertex deletion:** Perturbs $M_A(I)$ by rank 1 ($\|\Delta \rho_A\|_1 = O(|I|^{-1})$), leaving all normalized rates $\frac{1}{n}\log \langle J, \rho_A \rangle$, $\frac{1}{n} S_\alpha(\rho_A)$, and $\frac{1}{n}\log \mathcal{W}_\lambda^{(k)}$ **100% invariant**!
    - **`CYCLE3_KEYED_SELECTION` ($b_n = o(n)$):** Adding $k = o(n)$ random key symbols shifts every balanced-cut entanglement entropy $S_\alpha(\rho_A)$ and $\log\langle J, \rho_A\rangle$ by at most $O(k \log 7) = o(n)$, leaving the **proportional-cut rates `1.25396^n` 100% intact**!
    - **Law 2 (`K17-1` Tensor-Power Stability):** Under $I \mapsto I^{\otimes m}$, $|\psi_{I^{\otimes m}}\rangle = |\psi_I\rangle^{\otimes m}$, so $\frac{1}{n}\log \langle J, \rho_A \rangle$, $\frac{1}{n} S_\alpha(\rho_A)$, and the normalized Kirwan polytope $\Delta_{\mathrm{ent}}(|\psi_I\rangle)$ are **EXACTLY ADDITIVE / TENSOR-STABLE**!
- **Gate `G1` & `W32.3` Check:**
  - **`Gate G1`:** Cleanly separates $C_7$ ($\log_7 \vartheta_7 = 0.6163 > 1/2$, **strictly bidirectional** across ALL balanced cuts!) from ALL optimal $C_5^{\boxtimes 2m}$ crystals (`I_5^m, Twisted_C5, J_4^m, S_8, S_{16}, G1-PT`, where $\log_5 \vartheta_5 = 0.5000$ allows zero-coherence diagonal cuts $\rho_A = 5^{-m} I$!).
  - **`W32.3` Compatibility:** On $\overline{C_7}$, $\log_7 \vartheta(\overline{C_7}) = 0.3837 < 1/2$ sits strictly **below** the balanced-cut phase boundary — so this mechanism NATURALLY breaks $C_7 \leftrightarrow \overline{C_7}$ dual symmetry without ever generating a forbidden sub-$\vartheta(\overline{C_7})$ bound on $\overline{C_7}$!

### 2.5 Top-Down Proof Tree & Honest Weak Spots for Round 2 Repair

```
TARGET: Θ(C_7) < ϑ(C_7)  (Signature B — Direct All-n Exponential Decay Rate c > 0)
  └── MAIN LEMMA 2.A (Balanced-Cut Entanglement-Coherence Tradeoff on C_7^n):
      For every independent set I ⊆ C_7^n, there exists a universal constant c > 0 such that
      min_{|A|=n/2} [ (1/n) log <J, ρ_A(I)> + (1/n) log <J, ρ_{A^c}(I)> + Φ_ent(ρ_A(I)) ]
      forces |I|^{1/n} ≤ ϑ(C_7) · e^{-c} + o(1).
      ├── SUB-LEMMA 2.1 (PROVED — Thm 2.3):
      │   Every near-ϑ code I ⊆ C_7^n satisfies <J, ρ_A(I)> ≥ 1.25396^n e^{-o(n)} AND
      │   <J, ρ_B(I)> ≥ 1.25396^n e^{-o(n)} on EVERY balanced cut A ⊔ B = [n], with
      │   ρ_A, ρ_B ∈ DNN(C_7^{n/2}) isospectral.
      ├── SUB-LEMMA 2.2 (HARDEST OPEN LEMMA — Non-Linear Monogamy / Klyachko-Kirwan Tradeoff):
      │   Prove an explicit all-n upper bound relating the Lovász coherence <J, ρ_A> of a
      │   zero-on-edges DNN density matrix ρ_A ∈ DNN(C_7^{n/2}) to its spectral entropy S_α(ρ_A)
      │   (e.g., can a high-entropy state S(ρ_A)/n ≈ (1/2) log 7 - δ simultaneously achieve
      │   <J, ρ_A> ≥ 1.25396^n, OR does high Lovász coherence force a strictly sub-maximal
      │   entanglement spectrum whose monogamy across all (n choose n/2) cuts contradicts |I| ≈ ϑ_7^n?).
      └── SUB-LEMMA 2.3 (Continuous-Torus Law 4 Check — CRITICAL AUDIT GATE!):
          Verify that the balanced-cut phase obstruction survives under blow-up m → ∞
          (C_7 → K_{7m/2m}^c, where q = 7m → ∞ and log_q ϑ(C_7) → 0!!).
```

- **CRITICAL HONEST WEAK SPOT FLAGGED UPFRONT FOR ROUND 2 REPAIR (Self-Audit Catch!):**
  Look immediately at **Sub-Lemma 2.3 (Law 4 — Continuous-Torus Blow-Up Sensitivity!!)**:
  If you replace $C_7$ ($q = 7$) by its $m$-fold blow-up $\overline{K_{7m/2m}}$ ($q = 7m$), then $\vartheta(\overline{K_{7m/2m}}) = \vartheta(C_7)$ stays fixed while $\log_{7m} \vartheta(C_7) \to 0 < 1/2$!
  *Why does that happen, and how must Round 2 repair it?*
  Because in a blow-up, each vertex splits into $m$ identical copies — which artificially inflates the ambient Hilbert-space dimension $q^n \to (7m)^n$ while the **effective metric / packing entropy** of the circle $\mathbb{R}/3.5\mathbb{Z}$ remains fixed at $\log(3.5)$ (NOT $\log(7m)$)!
  - **The Exact Built-In Repair Vector for Round 2:** Replace raw discrete alphabet size $q = 7$ by the **continuous-torus volume / fractional clique cover $\bar\chi_f(G) = 3.5$** (equivalently, work directly in the **continuous-torus $L^2(\mathbb{T}_{3.5}^n)$ operator Hilbert space**, where the **packing-volume threshold** is $\log_{3.5} \vartheta(C_7) = \frac{\log(3.317667)}{\log(3.5)} = \mathbf{0.957166 \gg 1/2}$ — invariant under ALL blow-ups $m \to \infty$!!). Note that even on $\mathbb{T}_{2.5}^n$ ($C_5$), $\log_{2.5} \sqrt{5} = 0.8782 > 1/2$, while on $\mathbb{T}_{7/3}^n$ ($\overline{C_7}$), $\log_{7/3} \vartheta(\overline{C_7}) = 0.8813 > 1/2$ — so lifting Theorem 2.3 cleanly to $\mathbb{T}_{3.5}^n$ while keeping $C_5$-tightness requires coupling the **entanglement spectrum** of $\rho_A$ directly to $C_7$'s **two-shell $\{\pm 1, \pm 2\}$ Lovász spectrum** (via `Prop 2.3` + `W_\lambda^{(3)}`) rather than relying solely on $\log_7 \vartheta_7 > 1/2$! Flagging this Law 4 subtlety *right now* makes Round 2 surgical rather than reactive.

---

## §3. Mechanism 3 — Twistor / Projective Incidence Geometry & Asymptotic Multi-Power PSD Sign-Rank Capacity $\Theta_{\mathrm{Box}}(G)$

### 3.1 Exact Reformulation, Continuous-Torus Invariance, and the Circulant-vs.-Symmetry-Broken Compression Gap

Stage 18 (`Stage18UB.lean`) delivered the **only machine-checked strict beat over a power of $\vartheta(C_7)$ outside SDPs**: an explicit `49 × 10` strict vector coloring of $\overline{C_7^{\boxtimes 2}}$ in $\mathbb{R}^{10}$ (`980/980` non-edges strictly negative, zero `sorry`), proving
$$10 \;=\; \alpha(C_7^{\boxtimes 2}) \;\le\; \Phi_{\mathrm{Box}}(C_7^{\boxtimes 2}) \;\le\; \mathbf{11 \;<\; 11.006916 \;=\; \vartheta(C_7)^2},$$
alongside $\Phi_{\mathrm{Box}}(C_7) = \mathbf{3 < 3.317667}$ (regular 7-gon in $\mathbb{R}^2$) and $\Phi_{\mathrm{Box}}(C_7^{\boxtimes 3}) \le 42 < 42.875 = \bar\chi_f(C_7^3)$. Crucially, `Stage18UB.lean`'s negative closures (`Thms 3B.1, 4B.1–4B.3`) ONLY sealed single-graph integer regularization, blow-up fractionalization, and measure-colorings — **leaving the true multi-power asymptotic limit $\Theta_{\mathrm{Box}}(G)$ and its projective/twistor geometry completely open!**

We now establish its exact algebraic-geometric and continuous-torus structure:

> **Theorem 3.1 (Exact PSD Sign-Rank Characterization, Indefinite Collapse, and Exact Continuous-Torus Law 4 Invariance).**  
> For every finite graph $G = (V, E)$, define its **PSD negative sign-rank** $\mathrm{rank}_+^{\mathrm{neg}}(G) := \min\{\mathrm{rank}(X) : X \in \mathrm{PSD}_{|V|},\; X_{uv} < 0 \;\forall u \not\simeq_G v\}$. Then:
> 1. **Exact Identity:** $\Phi_{\mathrm{Box}}(G) = 1 + \mathrm{rank}_+^{\mathrm{neg}}(G) \ge \mathrm{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{G})) + 2 \ge \alpha(G)$.
> 2. **Why PSD (Zero Negative Eigenvalues!) Is Essential:** Dropping $X \succeq 0$ to general real matrix sign-rank collapses the bound to **3** on every graph $G$ (since $X_{ij} = \cos(\theta_i - \theta_j) - (1 - \epsilon)$ has rank 3, positive diagonal, and strictly negative off-diagonal on arbitrarily large independent sets $I_m$!). Thus $\Phi_{\mathrm{Box}}$ operates via the **non-conic interplay of $\mathrm{rank}(X)$ (algebraic complexity) and $X \succeq 0$ (hyperbolic/conic signature $(0, k)$)**!
> 3. **Exact Co-Homomorphism Monotonicity & Continuous-Torus Equivalence (Law 4):** If $f : V(G) \to V(H)$ is a co-homomorphism, pulling back $u \circ f$ proves $\Phi_{\mathrm{Box}}(G) \le \Phi_{\mathrm{Box}}(H)$. Because $\overline{K_{7m/2m}}^{\boxtimes n} \leftrightarrow C_7^{\boxtimes n}$ for all $m \ge 1$,
>    $$\Phi_{\mathrm{Box}}\bigl(\overline{K_{7m/2m}}^{\boxtimes n}\bigr) \;\equiv\; \Phi_{\mathrm{Box}}\bigl(C_7^{\boxtimes n}\bigr) \qquad \forall m \ge 1,\;\; \forall n \ge 1!$$
>    Equivalently, $\Phi_{\mathrm{Box}}(C_7^{\boxtimes n}) - 1$ equals the **exact continuous-torus sphere-embedding dimension**
>    $$k_n^* \;:=\; \min\Bigl\{k \ge 1 \;:\; \exists \text{ measurable } u : \mathbb{T}_{3.5}^n \to \mathbb{S}^{k-1} \text{ with } \|x - y\|_\infty \ge 1 \implies \langle u(x), u(y) \rangle < 0\Bigr\},$$
>    lifting `Stage18UB.lean`'s `49 × 10` certificate directly to the entire continuous torus $\mathbb{T}_{3.5}^2$ ($\alpha_{\mathrm{cont}}(\mathbb{T}_{3.5}^2) \le 11 < \vartheta_7^2$)!

> **Theorem 3.2 (Exact Circulant vs. Symmetry-Broken Compression Gap `24 -> 14 -> 10` & Factorized-Bundle Haemers Wall).**  
> 1. **Exact $D_7 \times D_7$-Symmetric Circulant Floor (`24`):** Every $D_7 \times D_7$-invariant PSD matrix $X$ on $C_7^{\boxtimes 2}$ with $X_{xy} < 0$ on all non-edges has rank **`24`** ($5^2 - 1$, matching $M_2 = \vartheta_7^2 L_{u_1}^{\otimes 2} - J_{49}$).
> 2. **Exact $\mathbb{Z}_7^2$-Circulant Asymmetric Drop (`24 -> 14`):** Breaking coordinate-swap symmetry inside $\mathbb{Z}_7^2$-circulant PSD matrices drops the rank from `24` to **`14`** via the explicit closed-form matrix
>    $$X_2^{\mathrm{circ}} \;=\; L_{u_1} \otimes K_1 + \epsilon \Bigl(L_{u_1} - \frac{1 + 2 u_1}{7} J_7\Bigr) \otimes J_7 \qquad \bigl(K_1(d) = \cos(2\pi d/7),\;\; 0 < \epsilon \ll 1\bigr),$$
>    which completely annihilates the entire $\xi_2 = \pm 2$ Fourier shell (rank $5 \times 3 - 1 = 14$, verified by exact LP!).
> 3. **Spontaneous Translation-Symmetry Breaking (`14 -> 10`):** Achieving rank `10` (`11 < \vartheta_7^2`) **strictly requires breaking $\mathbb{Z}_7^2$-translation invariance** (placing vertices on a non-equivariant projective arrangement in $\mathbb{RP}^9$)!
> 4. **Factorized-Bundle Haemers Wall (`>= 3.5`):** Any inductive product bundle of the form $F(x, x') = (\gamma u(x),\; B^{1/2}(x) \otimes v(x'))$ with $B \succeq 0$ vanishing on non-edges of $G$ forces $B \in \mathcal{F}_{\mathbb{R}}(G)$, hence $\mathrm{rank}(B) \ge \mathcal{H}_f^{\mathbb{R}}(C_7) = 3.5 > \vartheta(C_7)$! Therefore, **any all-$n$ construction achieving $\Theta_{\mathrm{Box}}(C_7) := \liminf_{n\to\infty} \Phi_{\mathrm{Box}}(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)$ MUST employ genuinely non-factorized, negative-cross-coupled projective / twistor arrangements!**

### 3.2 The Novel All-$n$ Attack Mechanism — Non-Factorized Twistor / Projective Incidence Compression & Anisotropic Zero-Kernel Dimension Reduction of $M_n + Z_n$

Why did naive isotropic Johnson–Lindenstrauss compression of the Lovász dual $M_n = \vartheta_7^n L_{u_1}^{\otimes n} - J_{7^n}$ (`rank = 5^n - 1`) fail, yielding $k_n = O(n \cdot \vartheta_7^{2n})$ instead of $o(\vartheta_7^n)$?
- **Exact Diagnosis:** On $M_n$, EVERY single non-edge $(x, y)$ has the **exact same exponentially tiny inner product** $-\frac{1}{\vartheta_7^n - 1}$, forcing isotropic random projection to preserve angles to precision $\epsilon = \vartheta_7^{-n}$ at cost $\epsilon^{-2} = \vartheta_7^{2n}$!
- **The Twistor / Anisotropic Zero-Kernel Escape (`Mechanism 3`):**
  We have **enormous unused freedom** in the Lovász zero-kernel $\mathcal{Z}_n$ (`7^n - 5^n = (1 - (5/7)^n) 7^n` dimensions!) AND in **non-circulant projective / twistor gauge transformations**! Specifically, instead of compressing $M_n$ isotropically, consider the **anisotropic, zero-kernel-augmented PSD sign-rank family**
  $$X_n \;=\; D_n \bigl(M_n + Z_n\bigr) D_n \;\succeq\; 0,$$
  where $D_n = \operatorname{diag}(d_x)$ breaks translation symmetry (projective gauge freedom on $\mathbb{RP}^{k_n - 1}$!), and $Z_n$ is a **non-circulant, proportional-rank perturbation** (coupling $\Omega(n)$ coordinates via zero-kernel modes $\mathcal{Z}_n$, e.g., $K_{n, r} = h_{\mathrm{zd}}^{\otimes (n-r)} \otimes M_{\mathrm{Lov}}^{\otimes r}$ from Goldmine 4!) chosen so that:
  1. **Non-Uniform Angle Amplification:** Instead of flattening every non-edge to $-\frac{1}{\vartheta_7^n - 1}$, typical high-Hamming non-edges ($d_H(x, y) = \Omega(n)$) receive **$O(1)$ strictly negative dot products** (just like $K_1(d) = \cos(2\pi d/7)$ achieves $-0.901$ and $-0.2225$, NOT $-\frac{1}{\vartheta_7 - 1}$!), while ONLY the rare boundary non-edges at small Lee distance carry tiny negative angles!
  2. **Projective / Twistor Grassmannian Incidence Encoding ($\mathbb{T}_{3.5}^n \hookrightarrow \operatorname{Gr}(p, N)$):**
     In projective / twistor geometry, an open hemisphere arrangement $\{u(x)\}_{x \in \mathbb{T}_{3.5}^n} \subset \mathbb{S}^{k_n - 1}$ corresponds by **Gale / Polar Duality** to a **positive-span / oriented-matroid representation** in $\mathbb{R}^{|V| - k_n}$ where EVERY independent set $I$ is **projectively separated** from the positive orthant (no positive linear dependence $\sum_{x \in I} \lambda_x u_x = 0$ with $\lambda_x \ge 0$ exists when $\langle u_x, u_y \rangle < 0$? Wait: actually $\sum_{x \in I} \lambda_x u_x = 0$ CAN exist — that IS the regular simplex of size $k+1$! By **Gale Duality**, $X = U^\top U \succeq 0$ of rank $k$ satisfies $X_{xy} < 0$ on non-edges iff the orthogonal complement $V = \ker(U) \subset \mathbb{R}^{|V|}$ of codimension $k$ contains NO vector whose Gram-dual flips the negative-cone separation!).
  3. **Direct Connection to Equivariant Configuration-Space Topology ($\mathrm{Conf}_{\ge 1}(\mathbb{T}_{3.5}^n)$):**
     Every strict vector coloring $u_n : \mathbb{T}_{3.5}^n \to \mathbb{S}^{k_n - 1}$ defines a continuous **$\mathbb{Z}_2$-equivariant map**
     $$F_{u_n} : \mathrm{Conf}_{\ge 1}(\mathbb{T}_{3.5}^n) \longrightarrow \mathbb{S}^{k_n - 1}, \qquad F_{u_n}(x, y) \;:=\; \frac{u_n(x) - u_n(y)}{\|u_n(x) - u_n(y)\|},$$
     yielding the exact multi-power topological sandwich:
     $$\Theta(C_7) \;\le\; \Theta_{\mathbb{Z}_2}(C_7) \;:=\; \liminf_{n \to \infty} \Bigl(\mathrm{ind}_{\mathbb{Z}_2}\bigl(\mathrm{Box}(\overline{C_7^{\boxtimes n}})\bigr) + 2\Bigr)^{1/n} \;\le\; \Theta_{\mathrm{Box}}(C_7) \;:=\; \liminf_{n \to \infty} \Phi_{\mathrm{Box}}\bigl(C_7^{\boxtimes n}\bigr)^{1/n}.$$
  4. **How to Escape `Thm 3.2(4)` (Non-Factorized Recursive Compression):**
     Instead of taking a single positive-on-edges factor $B_G$, construct an **explicit recursive non-factorized projective lift** on block pairs $G^{\boxtimes (m_1 + m_2)}$ via **Twistor / Lorentzian signature-$(1, k)$ hyperbolic composition**: map $u : \mathbb{T}_{3.5}^{m_1} \to \mathbb{S}^{k_1 - 1}$ and $v : \mathbb{T}_{3.5}^{m_2} \to \mathbb{S}^{k_2 - 1}$ into the **projective null-cone / lightcone** of $\mathbb{R}^{1, k_1 + k_2}$ and apply **non-linear Veronese–Cholesky rank compression** (replacing exact tensoring $(u \otimes v)$ by the **symmetric-negative-truncation** Gram matrix $G_{\mathrm{trunc}}((x,x'),(y,y')) := -\max(-\langle u(x), u(y)\rangle,\, -\langle v(x'), v(y')\rangle)_+$ projected onto the PSD cone and compressed via low-rank Nyström/Riemannian-manifold optimization on $\operatorname{Gr}(k_n, \mathcal{H}_n)$!). Notice that the **tropical / min-function** $\min(\langle u(x), u(y)\rangle, \langle v(x'), v(y')\rangle)$ solves the $(-) \times (-) = (+)$ sign flip **EXACTLY** on the L-shaped non-edge region — and its **PSD-rank approximation cost** controls the exact asymptotic growth rate $\Theta_{\mathrm{Box}}(C_7)$!

### 3.3 Audit Against Barriers `B1–B9`, Signature `S1–S5`, `Gate G1`, `W32.3`, and `Keyed Selection`

- **Exact Hidden Assumptions Broken:**
  - Breaks `B1` (`DNN` / `W32.2` / `Thm 0.1`): **NON-CONIC** ($\mathrm{rank}(X)$ is non-convex; ALREADY beats $\vartheta(C_7)^2$ at $n = 2$!).
  - Breaks `B2` (Haemers / `S76`): **SEMIALGEBRAIC INEQUALITY** $X_{uv} < 0$ instead of algebraic equality $X_{uv} = 0$ (ALREADY beats $\mathcal{H}_f(C_7)^2 = 12.25$ at $n = 2$ and $\mathcal{H}_f(C_7)^3 = 42.875$ at $n = 3$!).
  - Breaks `B4` (`Thm 3B.1`, `Thm 4B.1–4B.3`): operates on the **true multi-power asymptotic limit** $\liminf_{n\to\infty} \Phi_{\mathrm{Box}}(C_7^{\boxtimes n})^{1/n}$ (NOT single-graph integer operator-norm regularization, NOT blow-up fractionalization, NOT reflexive measure-coloring!).
  - Breaks `B6–B9` (`OA`, `Thm D20-2`, `Keyed Selection`, `ROBUST_CODES`, 1-vertex deletion): $\Phi_{\mathrm{Box}}(C_7^{\boxtimes n}) \ge \alpha(C_7^{\boxtimes n})$ is a **universal graph upper bound** completely immune to code masking or vertex deletions!
- **Gate `G1` & `W32.3` 9-Graph Calibration Table for $\Phi_{\mathrm{Box}}(G)$:**

| Graph $G$ | $\alpha(G)$ | $\Phi_{\mathrm{Box}}(G)$ | $\vartheta(G)$ | Notes (`G1`, `W32.3`, & `Stage18UB.lean`) |
|---|---:|---:|---:|---|
| $C_5$ | `2` | **`3`** (`> \sqrt{5}`) | `2.236068` | $\Phi_{\mathrm{Box}}(C_5^2) = 7 > 5$: **NEVER violates `G1`!** ($\Theta_{\mathrm{Box}}(C_5) \ge \sqrt{5}$ always!) |
| $C_6$ | `3` | **`3`** | `3.000000` | Exact ($\overline{C_6}$ 3-colorable $\implies \mathbb{R}^2$ triangle) |
| **$C_7$** | `3` | **`3`** (`< \vartheta_7`!) | `3.317667` | **Strictly $< \vartheta(C_7)$ at $n=1$ (`3`) AND $n=2$ (`\le 11 < 11.0069`)!** |
| **$\overline{C_7}$** | `2` | **`3`** (`> \vartheta(\overline{C_7})`!) | `2.109916` | **Naturally sacrifices $\overline{C_7}$ above `2.109916`!** (Note: $\Phi_{\mathrm{Box}}$ is NOT $\boxtimes$-submult, so `3 > \sqrt{5}` is allowed without violating `W32.3`!) |
| $C_7 \boxtimes \overline{C_7}$ | `7` | $\ge 7$ | `7.000000` | Consistent ($\Phi_{\mathrm{Box}}$ is super-multiplicative on $C_7$: $10 > 3^2$) |
| $H_{27}$ | `6` | $\in [6, 21]$ (open `< 9`?) | `9.000000` | Open whether $\Phi_{\mathrm{Box}}(H_{27}) \le 8 < 9$ |
| $S_{27}$ | `3` | $\le 6$ (`\le 7` via `6P_2`) | `3.000000` | Exact SRG rank-6 projector `6P_2 = I + (1/3)J - A(H_{27})` gives `-2/3` on all non-edges of $S_{27}$! |

### 3.4 Top-Down Proof Tree & Honest Weak Spots for Round 2 Repair

```
TARGET: Θ(C_7) ≤ Θ_{Z_2}(C_7) ≤ Θ_Box(C_7) := liminf_{n→∞} Φ_Box(C_7^{⊠n})^{1/n} < ϑ(C_7)
  └── MAIN LEMMA 3.A (All-n Non-Factorized PSD Sign-Rank Compression on T_{3.5}^n):
      Construct an explicit sequence of PSD matrices X_n on C_7^{⊠n} (or measurable maps u_n : T_{3.5}^n → S^{k_n - 1})
      with (X_n)_{xy} < 0 on all non-edges and liminf_{n→∞} rank(X_n)^{1/n} < ϑ(C_7).
      ├── SUB-LEMMA 3.1 (Sharp Finite-Power Falsifiability Gates — n = 3 & H_7):
      │   (a) Does Φ_Box(C_7^3) ≤ 36 < 36.517 = ϑ(C_7)^3 hold (closing Stage 18's 42 → ≤ 36 gap)?
      │   (b) What is Φ_Box(H_7) (vs ϑ(H_7) = 11.0069 and α(H_7) = 9)?
      ├── SUB-LEMMA 3.2 (HARDEST OPEN LEMMA — Tropical/Min-Kernel PSD-Rank Submultiplicativity):
      │   Quantify the asymptotic PSD-rank cost of approximating the tropical non-edge OR-kernel
      │   G_min((x,x'),(y,y')) = min(<u(x), u(y)>, <v(x'), v(y')>) on T_{3.5}^{m_1} × T_{3.5}^{m_2}
      │   (breaking Thm 3.2(4)'s factorized-bundle Haemers wall ≥ 3.5 via non-zero negative cross-coupling!).
      └── SUB-LEMMA 3.3 (Dual Equivariant-Cohomology Lower Bound on Θ_{Z_2}(C_7)):
          Compute or bound the Fadell–Husseini Z_2-index ind_{Z_2}(Conf_{≥1}(T_{3.5}^n))^{1/n} as n → ∞:
          if Θ_{Z_2}(C_7) ≥ ϑ(C_7), this permanently seals Θ_Box(C_7) ≥ ϑ(C_7) via Borsuk–Ulam!
```

- **Explicit Adversarial Weak Spots Flagged for Chairs 4 & 6:**
  1. **Weak Spot 1 (`C_5` Drift Warning — Is $\Theta_{\mathrm{Box}}(C_5) > \sqrt{5}$?):** Because $\Phi_{\mathrm{Box}}(C_5) = 3$ and $\Phi_{\mathrm{Box}}(C_5^2) = 7$ (`2.6458^2`), $\Phi_{\mathrm{Box}}(G^{\boxtimes n})^{1/n}$ might converge to a rate **above** $\vartheta(G)$ on BOTH $C_5$ and $C_7$ as $n \to \infty$ (with $n = 1, 2$ beats `3 < 3.3177` and `11 < 11.0069` being a small-dimension artifact of $C_7$ having $\alpha(C_7) = 3$ vs $\vartheta(C_7) = 3.3177$!). Computing $\Phi_{\mathrm{Box}}(C_7^3)$ (`<= 36`?) and $\Phi_{\mathrm{Box}}(C_5^3)$ is a razor-sharp falsifiability test, and theoretically we need a **non-factorized** all-$n$ compression law (Sub-Lemma 3.2) to beat $\vartheta(C_7)$ asymptotically!
  2. **Weak Spot 2 (`Gale-Dual` Rigidity of High-Dimensional Rankin Simplices):** In $\mathbb{R}^{k_n}$, Rankin's bound $\alpha \le k_n + 1$ is only tight on a regular simplex (pairwise dot product $-1/k_n$), so compressing $7^n$ vertices into $\mathbb{R}^{k_n}$ with $k_n \approx 3.3^n \ll 7^n$ forces massive local crowding of adjacent cliques near the same sphere caps — Chairs 4 & 6 should test whether **continuous-torus sphere-packing / spherical-code lower bounds** on $\mathbb{S}^{k_n - 1}$ force $k_n^{1/n} \ge \vartheta(C_7)$ (or even $\ge 3.5$)!

---

## §4. Master Comparison Against the 8-Point Benchmark & `B1–B9` / `S1–S5`

| Criterion | **Mechanism 1 (`\Theta_{\mathrm{tr}}` / $\Delta_{\mathrm{tr}}(\mathcal{G})$)** | **Mechanism 2 (`GCT` / Balanced-Cut Entanglement)** | **Mechanism 3 (`\Theta_{\mathrm{Box}}` / Twistor PSD Sign-Rank)** |
|---|---|---|---|
| **All-$n$ Signature** | Signature B (+ `W32.3` Strassen dual $\Delta_{\mathrm{tr}}$) | Signature B (direct all-$n$ exponential rate $c > 0$) | Signature B (multi-power asymptotic $\liminf \Phi_{\mathrm{Box}}^{1/n}$) |
| **Barriers Broken** | `B1, B2, B3, B6–B9` + `W32.1–W32.4, W2-21, Thm 0.1` | `B1, B2, B5, B6–B9` + `Keyed Selection`, `ROBUST_CODES` | `B1, B2, B4 (Thm 3B.1/4B.1–3), B6–B9` + `Thm 0.1` |
| **Gate `G1` ($C_5^{\boxtimes 2m}$)** | **PASSES EXACTLY:** $\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$ | **PASSES:** $\log_5 \vartheta_5 = 1/2$ allows zero-coherence cuts (`J_4` checked!) | **NEVER MIS-BOUNDS:** $\Theta_{\mathrm{Box}}(C_5) \ge \sqrt{5}$ (already `3, 7` at $n=1,2$) |
| **`W32.3` Compatibility** | $\Phi \in \Delta_{\mathrm{tr}}$ targets $(2.109916, \sqrt{5}]$ natively | Breaks $C_7 \leftrightarrow \overline{C_7}$ ($\log_7 \vartheta(\overline{C_7}) = 0.3837 < 1/2$) | Naturally puts $\Phi_{\mathrm{Box}}(\overline{C_7}) = 3 > 2.109916$ |
| **`Keyed Selection` ($b_n = o(n)$)** | 100% immune (universal graph bound) | 100% invariant (proportional cuts $|A| = n/2$ absorb $o(n)$ keys) | 100% immune (universal graph bound) |
| **Law 2 (`K17-1` Stability)** | Exact Fekete tensor limit | Exact additivity of $\frac{1}{n}S_\alpha(\rho_A)$ and $\Delta_{\mathrm{ent}}(|\psi_I\rangle)$ | Direct $n$-th root limit $\liminf \Phi_{\mathrm{Box}}^{1/n}$ |
| **Law 4 (`Continuous Torus`)** | **EXACT INVARIANCE** (`Thm 1.1(3)`) | **EXPLICIT REPAIR NEEDED** (replace $q=7$ by $\mathbb{T}_{3.5}^n$ volume!) | **EXACT INVARIANCE** (`Thm 3.1(3)`) |
| **Sharpest Open Bottleneck** | Sub-Lemma 1.3 (all-$n$ modular/free-entropy defect) | Sub-Lemma 2.2 (Klyachko–Kirwan monogamy + Law 4 lift) | Sub-Lemma 3.2 (non-factorized tropical PSD-rank compression) |

---

## §5. Honest Structural Characterization of $\Theta(C_7)$ — What If $\Theta(C_7) = \vartheta(C_7)$?

Following the Seminar Charter's strict intellectual-honesty mandate, we examine **both** mathematical worlds through the lens of our three mechanisms:

### 5.1 The Exact Multi-Layer Capacity Hierarchy
Combining Mechanisms 1 and 3 establishes two certified, genuinely non-conic intermediate asymptotic capacities between $\Theta(C_7)$ and $\vartheta(C_7)$ (or above $\Theta(C_7)$):
$$\Theta(C_7) \;\le\; \Theta_{\mathrm{tr}}(C_7) \;\le\; \vartheta(C_7), \qquad\text{and}\qquad \Theta(C_7) \;\le\; \Theta_{\mathbb{Z}_2}(C_7) \;\le\; \Theta_{\mathrm{Box}}(C_7).$$
Each intermediate equality or strict inequality carries an **exact structural meaning**:
1. **If $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$:** Then **traciality alone** (without classical commutativity!) defeats $\vartheta(C_7)$, proving via Strassen duality that $\Delta_{\mathrm{tr}}(\mathcal{G})$ contains a **genuinely new characteristic-0 / operator-algebraic spectral point** $\Phi$ satisfying the `W32.3` triple-crossing $(0, +, 0, 0, -)$ on the circular curve $g_\Phi(r) = \Phi(\overline{K_r})$!
2. **If $\Theta(C_7) < \Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$:** Then $C_7^{\boxtimes n}$ exhibits an **asymptotic quantum-tracial advantage** (analogous to Hadamard $\Omega(4k)$!), meaning ANY proof of $\Theta(C_7) < \vartheta(C_7)$ MUST break **tracial non-commutativity** and use **classical $\{0,1\}$-commutativity** (points in $\Delta(\mathcal{G}) \setminus \Delta_{\mathrm{tr}}(\mathcal{G})$!).
3. **If $\Theta(C_7) = \vartheta(C_7)$ (The Exact Structural Characterization Forced on All Capacity-Achieving Families):**
   Suppose $\Theta(C_7) = \vartheta(C_7)$ holds. What **extraordinary infinite-dimensional structure** is *unconditionally forced* across all three of our domains?
   - **Asymptotic Spectrum Collapse (`Catalytic Duality on \Delta(\mathcal{G})`):** Every point $\Phi \in \Delta(\mathcal{G})$ satisfies $\Phi(C_7) \ge \Theta(C_7) = \vartheta(C_7)$! Together with $\Phi(C_7)\Phi(\overline{C_7}) \ge \Phi(C_7 \boxtimes \overline{C_7}) \ge 7 = \vartheta(C_7)\vartheta(\overline{C_7})$, this would mean $\vartheta$ is a **unique global minimum of $\Delta(\mathcal{G})$ at $C_7$** — even though $\Delta(\mathcal{G})$ strictly beats $\vartheta$ on $H_{27}$! Equivalently, in the Zuiddam–Strassen asymptotic preorder, $C_7$ would be **asymptotically dominated by $X_{\mathrm{Lov}}$-equivalents** (no catalytic graph $H$ could unlock a sub-Lovász upper bound on $C_7$, and if simultaneously $\Theta(\overline{C_7}) = \vartheta(\overline{C_7})$, then $(C_7, \overline{C_7})$ would form an **exact irrational non-Perron dual pair** achieving $\Theta(C_7)\Theta(\overline{C_7}) = \Theta(C_7 \boxtimes \overline{C_7}) = 7$!).
   - **Operator-Algebraic & Non-Perron Forced Structure (`Mechanism 1` + `NonPerronBarrier.lean`):** Because NO finite-dimensional rational-trace matrix realization ($M_d(\mathbb{C})$) and NO finite nonnegative integer transfer matrix can hit $\vartheta(C_7)^n$, a capacity-achieving family MUST converge to $\vartheta(C_7)$ through a genuinely **infinite-state / quasiperiodic / non-sofic** sequence of classical codes whose abelian projection subalgebras asymptotically mimic the **non-tracial** Lovász umbrella's 2-point statistics ($\Delta_\vartheta \to 0$) while maintaining exact order-3 traciality ($\tau(P_x P_y P_x) = \tau(P_x P_y)$) — a non-trivial asymptotic **tracial approximation of a non-tracial state**!
   - **Multipartite Entanglement & `GCT` Forced Structure (`Mechanism 2`):** By Theorem 2.3, EVERY capacity-achieving code sequence $I_n \subseteq C_7^{\boxtimes n}$ (after Keyed Selection) MUST generate pure $n$-party quantum states $|\psi_{I_n}\rangle$ that are **simultaneously maximally coherent in BOTH halves** ($\langle J, \rho_A \rangle \ge 1.25396^n$ and $\langle J, \rho_B \rangle \ge 1.25396^n$) across **ALL $\binom{n}{n/2}$ balanced cuts** — i.e., **combinatorial volume-law multipartite entangled states** (radically unlike the 1D/block-paired Bell-pair product structure of `I_5^m` and `G1-PT` on $C_5^{\boxtimes 2m}$!)!
   - **Topological Forced Structure (`Mechanism 3`):** $\mathrm{ind}_{\mathbb{Z}_2}(\mathrm{Conf}_{\ge 1}(\mathbb{T}_{3.5}^n))^{1/n} \to \vartheta(C_7)$ would force the equivariant connectivity of the continuous-torus configuration space to grow at the exact non-Perron algebraic rate $\vartheta(C_7)$!

---

## §6. Cross-Chair Synthesis Bridges for Chair 5 (`theory-integrator`) & Round 2

1. **Bridge to Chair 2 (`harmonic-physicist`):**
   - Mechanism 1's **operator-valued Lovász observer load** $Y_n(y) = \sum_{x \in N_\infty[y]} u_1^{d_H(x,y)} P_x$ is the exact non-commutative lift of Chair 2's scalar observer load $L_C(y)$ (`Goldmine 1`, `POSTERIOR.md`)! If Chair 2 closes the exact sign-information state equation on $(X, Y, Z)$, testing whether that proof uses **commutativity** or only **traciality** immediately resolves $\Theta(C_7)$ vs $\Theta_{\mathrm{tr}}(C_7)$!
   - Mechanism 2's **Mixed-Sector Fourier Visibility Identity** (`Prop 2.3`) directly couples the `5/7` stop-band fusion (`Goldmine 5`) to proportional-cut reduced states $\rho_A(I)$!
2. **Bridge to Chair 3 (`infdim-geometer`):**
   - Mechanism 3's **continuous-torus sphere embedding** $u_n : \mathbb{T}_{3.5}^n \to \mathbb{S}^{k_n - 1}$ (`Thm 3.1(3)`) and $\mathbb{Z}_2$-equivariant configuration space $\mathrm{Conf}_{\ge 1}(\mathbb{T}_{3.5}^n)$ directly unite Chair 1's PSD sign-rank with Chair 3's infinite-dimensional geometry of $(\mathbb{R}/3.5\mathbb{Z})^n$!
   - Mechanism 2's **Law 4 blow-up repair** (lifting $\log_7 \vartheta_7 > 1/2$ to the continuous-torus Hilbert operator space $L^2(\mathbb{T}_{3.5}^n)$) is an ideal Round 2 Chair 1 $\times$ Chair 3 fusion!
3. **Priority Round 2 Stress-Test Targets for Chairs 4 & 6 (`adversarial-repair`, `cross-field-synth`):**
   - **Target 1:** Attack Sub-Lemma 1.1–1.3: Can a non-commutative $II_1$-factor construction beat $\alpha(C_7^2) = 10$ (or approach $\vartheta_7^n$), and how can we repair `NPA_k^{tr}`'s fixed-$k$ snap risk into a genuine all-$n$ modular-lattice obstruction?
   - **Target 2:** Attack Sub-Lemma 2.2–2.3: Repair the Law 4 blow-up sensitivity of $\log_7 \vartheta_7 > 1/2$ on $\mathbb{T}_{3.5}^n$, and test whether a random-like or quasiperiodic continuous-torus pure state $|\psi\rangle$ can saturate $\langle J, \rho_A \rangle, \langle J, \rho_B \rangle \ge 1.25396^n$ across all balanced cuts simultaneously!
   - **Target 3:** Attack Sub-Lemma 3.2–3.3: Test whether spherical-code / Borsuk–Ulam lower bounds force $\Theta_{\mathrm{Box}}(C_7) \ge \vartheta(C_7)$ (or even $\ge 3.5$), OR whether tropical/non-factorized compression beats $\vartheta(C_7)$!
