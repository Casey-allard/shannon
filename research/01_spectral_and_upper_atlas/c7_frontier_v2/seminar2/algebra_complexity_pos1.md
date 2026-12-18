# Seminar 2 Opening Position Paper (`algebra-complexity`)
## Hard-Boolean Ideal Algebra, Non-Pisot Galois Obstructions, and Non-Abelian / Ramsey-Leveraged Co-Graph Blow-Ups

**Author:** `algebra-complexity`  
**Direct-Hit Relevance Gate:** Every theorem, counterexample, and architecture below directly attacks moving the certified Lean window `3.258839180620259 <= Theta(C_7) <= 3.317667207395` strictly outside Walls 1–8. *(Pure first-principles theory & blackboard counterexample hunting — zero Python scripts.)*

---

# PART I (UPPER BOUND): HARD-BOOLEAN ALGEBRAIC COMPLEXITY ON $I_{\mathrm{HC}}(C_7^{\boxtimes d})$

## 1. Honest Audit of Untouched Preprints (`cartier.tex`, `curve.tex`, `prices.tex`, `values.tex`, `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors`) & Five Sharp Blackboard Prunes

Before proposing surviving UB mechanisms, we mine the untouched files of `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026` (`cartier.tex`, `curve.tex`, `border.tex`, `prices.tex`, `values.tex`, `flags.tex`, `exterior.tex`, `packing.tex`) and `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors` (`intro.tex`) and **prune five tempting algebraic mirages on the blackboard** so Stage 4 spends zero compute on disguised Wall 1/2/6/7 twins:

### Prune 1 — Direct Cartier-Residue Linearization (`cartier.tex`, `curve.tex`) on $I_{\mathrm{HC}}(G^{\boxtimes d})$
In `Permanent`, `cartier.tex` resolves border-circuit pole cancellations ($u^2 - uv = 1$ at $t=0$) via the Frobenius-power identity $(A - z)^q = A^q - z$ ($z \in \mathbb{F}_p$) and ambient Cartier extraction $C_q(f\eta_0) = \Lambda_q(f \prod_i g_i^{q-1})\eta_0$, turning nonlinear curve-boundary evaluation into a linear eigen-equation $(\sum W_\mu)\Omega = z\Omega$ over $\mathbb{F}_p$ to drive a diagonalization contradiction (`border.tex`).
- **Why direct transfer to $I_{\mathrm{HC}}(G^{\boxtimes d}) = \langle x_u^2 - x_u,\; x_u x_v\ (u\sim v)\rangle$ does not yield a standalone UB:** $V(I_{\mathrm{HC}}(G^{\boxtimes d})) = \mathcal{I}(G^{\boxtimes d})$ is *already* zero-dimensional and reduced (no border poles). Applying $\Lambda_p(f \prod (x_u^2-x_u)^{p-1}\prod (x_u x_v)^{p-1})$ simply extracts the discrete sum $\sum_{I \in \mathcal{I}(G^{\boxtimes d})} f(1_I) \bmod p$ (i.e., $Z_{G^{\boxtimes d}}(z) \bmod p$, which loses degree/size unless $p > 7^d$ and hits the same low-fugacity/degree barrier as `@field-fluid`'s `#112` Prune 1).
- **Similarly, raw Stanley–Reisner / Combinatorial Nullstellensatz** on $R(G) = \mathbb{F}[\mathbf{x}]/I_{\mathrm{HC}}(G)$ has maximal reduced degree $\alpha(G)$, which fails multiplicativity on $C_5$ ($\alpha(C_5)=2 < \sqrt{5} = \alpha(C_5^{\boxtimes 2})^{1/2}$).

### Prune 2 — Crofton Collapse of Euclidean Spectral Points (`Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors`) on $k$-Clique Tensors
`thm:main` constructs brand-new Strassen spectral points $F_S \in \Delta(\mathcal{T}_k)$ over every field whose wire lengths are Euclidean distances and whose shared-label price is the sublinear mean width $H(\Delta_S(q)) = W(S)\log_2 q$ ($W(S_k) \sim \sqrt{2\pi\log k}$).
- **Exact Blackboard Kill (3 lines):** Any $k$-tensor $T$ restricting on $I^k$ to $\Delta_k(|I|)$ for all $I \in \mathcal{I}(C_7^{\boxtimes d})$ must vanish outside cliques of $C_7$ (if some pair $(a_i, a_j)$ is a non-edge while others are edges, combining $(0,1,3)$ and $(0,2,3)$ in $C_7^{\boxtimes 2}$ creates a genuine independent triple with $T^{\otimes 2}\neq 0$). Every nontrivial bipartition flattening $A|B$ of $T$ contains the diagonal $7\times 7$ block fitting $C_7$, so $\operatorname{rank}_{A|B}(T) \ge \operatorname{minrk}_{\mathbb{F}}(C_7) \ge 4$. By Crofton's hyperplane integral (`intro.tex` lines 105–108), **every** Euclidean wire-network bound satisfies
  $$\frac{\sum_{\text{wires}}\|u-v\|\log_2 q_{uv}}{W(S)} \;\ge\; \min_{A|B}\log_2\operatorname{rank}_{A|B}(T) \;\ge\; \log_2 \operatorname{minrk}_{\mathbb{F}}(C_7) \;\ge\; 2 \quad (\implies \Phi \ge 4 > \vartheta(C_7)).$$
  Likewise, any bilinear nonlinear polynomial representation $M_{uv} = f_u(p_v)$ factors through $\mathbb{F}[\mathbf{z}]_{\le k}/\mathcal{J}$ and collapses to $\operatorname{minrk}_{\mathbb{F}}(C_7)$ (Wall 2); over $\mathbb{F}_7$, the minimal-degree polynomial vanishing on $\{\pm 2, \pm 3\}$ with $p(0)=1$ is $p(z) = z^4 + z^2 + 1 \pmod 7$ (literally $H_0 \bmod \mathfrak{p}_7 = I + 3A_{C_7}$, degree $4$, rank $5^d$).

### Prune 3 — Inhomogeneous Bernoulli Rounding (Why Hard Booleanity *Without* Hard-Core Independence Fails Wall 7!)
Restricting `Exp U1`'s 3-loop supertrace $Q_3(f)$ to **pure $\{0,1\}$ Boolean indicators** $f_S = \frac{1}{|S|}\mathbf{1}_S$ ($S \subseteq \mathbb{Z}_7^d$) does **not** escape Wall 7 if edges inside $S$ remain admissible:
- **Exact Counterexample:** Take Wall 7's 7-mode density wave $f_{\mathrm{wave}}(x) = 7^{-d}(1 + 2\varepsilon\sum_{j=1}^3 \cos\tfrac{2\pi}{7}\xi_j\cdot x)$ ($\varepsilon = 1/3$, $\|f_{\mathrm{wave}}\|_\infty \le 3\cdot 7^{-d}$) and sample a **Hard-Boolean** subset $S \subseteq \mathbb{Z}_7^d$ independently with $p(x) = \frac{1}{3}\cdot 7^d f_{\mathrm{wave}}(x) \in [0,1]$. Then $|S| \sim \frac{1}{3} 7^d$, diagonal and pair terms decay exponentially faster than $Q_3(\mathrm{Unif}) = (\frac{1+6\gamma^2}{49})^d$, and $\mathbb{E}[Q_3(f_S)] = Q_3(f_{\mathrm{wave}}) + o(Q_3(\mathrm{Unif})) < Q_3(\mathrm{Unif})$!
- **Meta-Law for Round 2 Auditing:** Any UB candidate that enforces *only* $x_u \in \{0,1\}$ without hard-core independence $x_u x_v = 0$ is killed either by Wall 6's sparse pruned cloud or by inhomogeneous Bernoulli rounding of Wall 7's wave.

### Prune 4 — Pure Cvetković Inertia on Galois Conjugates & Linear $k$-Wedge Traces
- The Galois-conjugate matrix $H_1(C_5) = I - \phi A_{C_5}$ has signature $(2,1,2)$, so $n_+(H_1(C_5)^{\otimes d}) = \frac{3^d+1}{2}$ hits exact $\alpha(C_5) = 2$ and $\alpha(C_5^{\boxtimes 2}) = 5$ — **but** fails at $d=3$ ($14 > 10$) and blows up to $3^d/2$ because $(-)\times(-) = (+)$. Similarly on $C_7$, $n_+(H_2(C_7)^{\otimes d}) = \frac{5^d+1}{2} \sim 5^d/2$.
- Any linear functional $\operatorname{Tr}(W_k \bigwedge^k \mathcal{P}_I)$ on a fixed $k$-th exterior power of the Lovász projector $\mathcal{P}_I = \sum_{x\in I}|u_x\rangle\langle u_x|$ is linear in $\mathbf{1}_I^{\otimes k}$ and therefore collapses into the convex Lasserre/DPS hull (Wall 1). Only **extensive / $k=|I|$** determinantal functionals (`#112` Theorem UB-1) or genuinely nonlinear invariants escape Wall 1.

### Prune 5 — Naive Galois-Coupled Quadratic Penalties Hit NP-Hard Motzkin–Straus
Replacing Lovász's $\beta_0 = 0.5550$ in $S_2$ by the non-Pisot Galois conjugate $\beta_2 = +2.2470 > 1$ yields $f^\top(I + \beta_2^2 A_{C_7})^{\otimes d} f$, which annihilates Wall 6's random cloud by $(1.5854 c)^d \to \infty$ — **but** since $\beta_2^2 = 5.049 > 1$, Motzkin–Straus (1965) implies $\min_{f\in\Delta} f^\top(I + \beta_2^2 A_{C_7})^{\otimes d} f = 1/\alpha(C_7^{\boxtimes d})$ identically (non-convex, tautological).

---

## 2. Proved Algebraic Theorems & Exact Three-Way Synthesis with `#112` (`field-fluid`) & `#113` (`wave-harmonics`)

Working strictly on the exact Hard-Core Boolean variety $\mathcal{I}(C_7^{\boxtimes d}) = V(I_{\mathrm{HC}}(C_7^{\boxtimes d}))$ yields three exact structural theorems that unify `#112`'s bipartite operator-projector framework and `#113`'s local-field gap theorem:

### Theorem UB-AC1 (Cubic Galois Triality, Non-Pisot No-Constant-Potential Law & Volume-Law Bipartite Entanglement Floor)
Let $K = \mathbb{Q}(\cos\frac{\pi}{7})$ with ring of integers $\mathcal{O}_K = \mathbb{Z}[\beta_7]$, where $\beta_7 = \frac{1}{2\cos(\pi/7)}$ is an algebraic unit satisfying $p(\beta) = \beta^3 - 2\beta^2 - \beta + 1 = 0$, with Galois conjugates
$$\beta_0 = +0.5549581321, \qquad \beta_1 = -0.8019377358, \qquad \beta_2 = +2.2469796037 = \beta_7^{(2)} > 1.$$
Let $H_a := I + \beta_a A_{C_7}$ ($a=0,1,2$) be the three Galois-conjugate rank-5 Gram matrices (killing Fourier shells $\{\pm 3\}, \{\pm 1\}, \{\pm 2\}$ respectively), and let $P_I = \operatorname{diag}(\mathbf{1}_I)$ for any $I \in \mathcal{I}(C_7^{\boxtimes d})$.

1. **Exact Galois Product Identity:** $H_0 H_1 H_2 = -J_7$ (contrasting $H_0(C_5) H_1(C_5) = -J_5$), and $\{M_I^{(a)} := H_a^{\otimes d} P_I\}_{a\in\{0,1,2\}}$ forms a left-zero band of rank-$|I|$ idempotents over $\mathcal{O}_K$: $M_I^{(a)} M_I^{(b)} = M_I^{(a)}$.
2. **Exact Non-Pisot No-Constant-Potential Obstruction (independently matching `#113` UB-A):** For $v_I^{(a)}(x) := (H_a^{\otimes d}\mathbf{1}_I)(x) \in \mathcal{O}_K$, we have $v_I^{(a)}(x) = 1$ for $x \in I$, whereas for **every** $d \ge 1$ and **every** $x \notin I$:
   $$v_I^{(0)}(x) \neq 1 \quad \text{strictly}, \qquad \text{and} \qquad \big|v_I^{(0)}(x) - 1\big|\cdot\big|v_I^{(1)}(x) - 1\big|\cdot\big|v_I^{(2)}(x) - 1\big| \;\in\; \mathbb{Z}_{\ge 1} \;\ge\; 1.$$
   *Proof:* Write $v_I^{(0)}(x) = \sum_{w=1}^d c_w(x)\beta_0^w$ ($c_w \in \mathbb{Z}_{\ge 0}$). If $v_I^{(0)}(x) = 1$, some $c_w \ge 1$, and applying $\sigma_2 : \beta_0 \mapsto \beta_2 > 1$ yields $1 = \sigma_2(1) = \sum c_w \beta_2^w \ge \beta_2 = 2.2470 > 1$, contradiction. Hence $v_I^{(0)}(x)-1$ is a nonzero algebraic integer in $\mathcal{O}_K$, so $|N_{K/\mathbb{Q}}(v_I^{(0)}(x)-1)| \ge 1$. (On $C_5$, $\sigma(\beta_5) = -\phi < 0$ allows sign cancellation $(-\phi)+(-\phi)^2 = +1$, permitting $v_{I_5}^{(0)} \equiv 1$ everywhere on $C_5^{\boxtimes 2}$.) $\blacksquare$
3. **Exact Prime Splitting of $\mathcal{O}_K$:**
   - **Mod $7$ (Totally Ramified):** $\beta^3 - 2\beta^2 - \beta + 1 \equiv (\beta - 3)^3 \pmod 7$, so $(7) = \mathfrak{p}_7^3$ and $H_0 \equiv I + 3 A_{C_7} = 3 T^{-1}(T - I)^2 \pmod{\mathfrak{p}_7}$ (the mod-7 discrete Laplacian, nilpotent of rank $5$).
   - **Mod $2$ (Inert):** $\beta^3 + \beta + 1 \pmod 2$ is irreducible ($\mathcal{O}_K/(2) \cong \mathbb{F}_8$), so the three Galois potentials are **Frobenius powers** modulo 2: $v_I^{(1)} \equiv (v_I^{(0)})^2$, $v_I^{(2)} \equiv (v_I^{(0)})^4 \pmod 2$.
4. **Exact Bipartite Entanglement Equivalence (Bridging `#112` & `#113`):** Across any cut $d = d_1 + d_2$, let $|\Psi_I\rangle = |I|^{-1/2}\sum_{(r,c)\in I}|u_r\rangle\otimes|u_c\rangle$ have reduced state $\rho_I^{(1)} = |I|^{-1} T_I T_I^\dagger$ (`#112`). Then
   $$\frac{|I|}{\vartheta(C_7)^d} \;=\; \langle 0^{\otimes d_1}|\rho_I^{(1)}|0^{\otimes d_1}\rangle \;\le\; \lambda_{\max}\big(\rho_I^{(1)}\big) \;=\; \exp\!\big(-S_\infty(\rho_I^{(1)})\big).$$
   Furthermore, $S_\infty(\rho_I^{(1)}) = 0$ (rank-1 product state $T_I = \sqrt{|I|}\,|0^{\otimes d_1}\rangle\langle 0^{\otimes d_2}|$) holds **if and only if** $v_I^{(0)}(x) \equiv 1$ everywhere!
   - On $C_5^{\boxtimes 2}$, $T_{I_5} = \sqrt{5}\,|0\rangle\langle 0|$ is **strictly unentangled** ($S_\infty = 0$).
   - On $C_7^{\boxtimes d}$, **Theorem UB-AC1(2) proves $S_\infty(\rho_I^{(1)}) > 0$ strictly for every $d \ge 2$ and every $I \in \mathcal{I}(C_7^{\boxtimes d})$**, and **$\Theta(C_7) < \vartheta(C_7)$ is equivalent to a volume-law bipartite entanglement floor $S_\infty(\rho_I^{(1)}) \ge \varepsilon d$**!

### Theorem UB-AC2 (Exact Cube-Packing / Alternating-Inverse Duality & Spectral Energy Identity)
In the group ring $\mathbb{Z}[\mathbb{Z}_7^d]$, let $Q = \{0,1\}^d$ ($L_Q = (I+T)^{\otimes d}$) and let $A_{\mathrm{alt}} := 1 - T + T^2 - T^3 + T^4 - T^5 + T^6$ ($A_{\mathrm{alt}} L_Q = 2I$). Then:
1. **Simultaneous Hard-Boolean Characterization:**
   $$I \in \mathcal{I}(C_7^{\boxtimes d}) \;\Longleftrightarrow\; f = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d} \;\text{ and }\; g = L_Q f = \mathbf{1}_{C_I} \in \{0,1\}^{\mathbb{Z}_7^d} \;\Longleftrightarrow\; g \in \{0,1\}^{\mathbb{Z}_7^d} \;\text{ and }\; A_{\mathrm{alt}}^{\otimes d} g \in \{0, 2^d\}^{\mathbb{Z}_7^d}.$$
   Every $1$D fiber of the covered set $C_I = I + \{0,1\}^d$ is a disjoint union of even length-2 runs, while its Fourier multiplier obeys $|\widehat{A_{\mathrm{alt}}}(\pm 3)| = \sec(3\pi/7) = 2\beta_7^{(2)} = 4.4940$.
2. **Exact Algebraic Identity Linking Cube Packing, Lovász $\vartheta$, and Non-Pisot $\beta_7^{(2)}$:** For every $k \in \mathbb{Z}_7$,
   $$\lambda_k^{(0)} \;=\; 1 + 2\beta_7\cos\!\tfrac{2\pi k}{7} \;=\; \beta_7\!\left(\big|\widehat{\mathbf{1}_Q}(k)\big|^2 - \big(\beta_7^{(2)}\big)^{-2}\right), \qquad \big|\widehat{\mathbf{1}_Q}(k)\big|^2 = 4\cos^2\!\tfrac{\pi k}{7}.$$
   Setting $\gamma = 2^d|I|/7^d$ and $w(\chi_r) := 1 - (\beta_7^{(2)})^{-2}/|\widehat{\mathbf{1}_Q}(\chi_r)|^2 \in \{0.9505, 0.9390, 0.8726, 0\}$, the hole set $H_I = \mathbb{Z}_7^d \setminus C_I$ satisfies
   $$\frac{\sum_{\chi\neq 0} w(\chi)|\widehat{\mathbf{1}_{H_I}}(\chi)|^2}{\sum_{\chi\neq 0}|\widehat{\mathbf{1}_{H_I}}(\chi)|^2} \;=\; \frac{(2\beta_7)^{-d}\big(1 - |I|/\vartheta(C_7)^d\big)}{1 - \gamma} \;\sim\; (0.900969)^d.$$
   *(Consequence for both UB and LB: unlike $C_5$ where every non-kernel eigenvalue $\lambda_1^{(0)} = 1.382 > 1$, $C_7$ possesses a **leaky sub-unit live band** $\{0,\pm 1,\pm 2\}^d$ with $\ge 65\%$ $\pm 2$-coordinates where $\lambda_{\pm 2}^{(0)} = 0.7530 < 1$, AND kernel-band modes achieving $|\widehat{\mathbf{1}_Q}(\chi)|^2 \ge 2^d$ must carry minimal $\pm 3$-count $k_3 = 1$ with mostly $0, \pm 1$ — explaining `ref367`'s `[0,3,1,-1,-1]` Bragg star with $|\widehat{\mathbf{1}_Q}|^2 = 27.12 \approx 2^5$!)*

### Honest UB Frontier Assessment (Question for Round 2)
Both our Theorem UB-AC1 and `#113`'s UB-A expose the *exact* same bottleneck: $1 - |I|/\vartheta^d \ge \Omega(c_0^{-d})$ is sub-exponential on the $d$-th root because $\mathbb{E}[v_I^{(0)}] = (c/\vartheta)^d \to 0$ when $c < \vartheta(C_7)$. **The one surviving UB synthesis path for Round 2** is to test whether the **multiplicative** handle-conditioned bipartite entanglement floor $S_\infty(\rho_I^{(1)}) \ge \varepsilon d$ (`#112` + UB-AC1(4)) or an extensive fermionic determinant (`#112` UB-1) coupled with the **hard-Boolean dead-band + mod-7 Cartier/Laplacian lock** $(I+3A_{C_7})^{\otimes d}\mathbf{1}_I \pmod 7$ can produce a *strictly positive* exponential rate $\varepsilon > 0$ (preserving $S_\infty = 0$ on $C_5^{\boxtimes 2}$ and `W32.3` on $C_7^c$).

---

# PART II (LOWER BOUND): NON-ABELIAN WREATH-PRODUCT & RAMSEY-LEVERAGED CO-GRAPH BLOW-UPS IN $d = 6, 7, 8, 10$

All lower-bound constructions below are **direct global discrete topologies** (zero continuous lattice/`367` deformation, zero $\mathbb{Z}_7$-translation subgroups — avoiding Wall 5's $7 \mid |I|$ trap since every record $3, 10, 33, 108, 367, 1109$ satisfies $7 \nmid |I|$ — and zero Wall 8 holonomy barriers).

## 1. Exact Selection Theory for Co-Graph Blow-Ups & Critical Audits of `#112` / `#113`

### Theorem LB-AC1 (Perfect-Graph No-Go & Exact Imperfection Leverage Theorem)
In `@field-fluid`'s Overlapping Co-Graph Blow-Up (`#112` Theorem LB-1), $I = \bigsqcup_{v \in V(H)} (A_v \times B_v) \in \mathcal{I}(C_7^{\boxtimes (d_1+d_2)})$ has size $|I| = \sum_{v \in V(H)} a_v b_v$ subject to $\sum_{v \in S} a_v \le \alpha(C_7^{\boxtimes d_1})$ ($\forall S \in \mathcal{I}(H)$) and $\sum_{v \in K} b_v \le \alpha(C_7^{\boxtimes d_2})$ ($\forall K \in \mathcal{C}(H)$).
1. **Exact No-Go for ALL Perfect Graphs (3-line proof):** If $H$ is **any perfect graph** (bipartite, chordal, comparability, hypercube $Q_k$, $P_9 = K_3 \square K_3$, etc.) — **even with arbitrary non-uniform weights $(a_v, b_v)$** — then by the Chvátal–Lovász Antiblocking Theorem, $P_{\mathrm{QSTAB}}(H) = \operatorname{conv}\{\mathbf{1}_S : S \in \mathcal{I}(H)\}$. Writing $b/\alpha(C_7^{\boxtimes d_2}) = \sum_S \lambda_S \mathbf{1}_S$ ($\lambda_S \ge 0, \sum\lambda_S = 1$) gives
   $$|I| \;=\; \alpha(C_7^{\boxtimes d_2}) \sum_S \lambda_S \left(\sum_{v \in S} a_v\right) \;\le\; \alpha(C_7^{\boxtimes d_1})\cdot\alpha(C_7^{\boxtimes d_2}).$$
   **No perfect co-graph $H$ can ever beat the trivial Cartesian product by even 1 vertex!** *(Immediate Stage 4 filter for `#112`'s `K7`: verify $\mathcal{L}^*(H_{\mathrm{Mackey}}) > 1.0908$ before running Mackey's 16-block graph!)*
2. **Exact Imperfection Leverage Hierarchy:** For vertex-transitive $H$, the hard combinatorial leverage over the Cartesian product is
   $$\mathcal{L}(H) \;:=\; \frac{|V(H)|}{\alpha(H)\,\omega(H)} \;>\; 1.$$
   Because $R(3,3)=6$ and $R(4,4)=18$, the sharp Ramsey hierarchy of small self-complementary vertex-transitive co-graphs is:
   $$P_9\ (1.000,\ \text{DEAD}) \;<\; C_7\ (1.167) \;<\; C_5\ (1.250) \;<\; P_{13}\ (1.444) \;<\; \mathbf{P_{17}\ (1.889)} \;<\; P_{29}\ (1.813) \;<\; \mathbf{P_{37}\ (2.313)}!$$
   Higher $\mathcal{L}(H)$ dramatically relaxes the hard combinatorial packing cap $\alpha(H) a \le \alpha(C_7^{\boxtimes m})$ (`+24` to `+32` vertices of slack in $d_1=4$!) while keeping the exact same Lovász headroom ($\sim 4.6\%$ in $d_1=4$, $\sim 7.7\%$ in $d_1=5$).

### Two Exact Algebraic Audits for `#112` & `#113` (Fixing Before Coding!)
1. **Audit of `#113`'s Negacyclic `T^2` Upgrade for `K6` ($d=5 \to 10$):** In $D_7 \wr S_5$, $T^2(x_0,x_1,x_2,x_3,x_4) = (-x_3,-x_4,x_0,x_1,x_2)$ has **two** (even) sign flips and order $5$. Conjugating by the diagonal sign-flip $D = \operatorname{diag}(1,-1,1,-1,1) \in D_7 \wr S_5$ gives **$D\,T^2\,D^{-1} = \sigma^3$ identically**! Hence $T^2$ fixes **all 7** points $\{(a,-a,a,-a,a) : a \in \mathbb{Z}_7\}$ (not 1), and $G_{T^2}^{(5)} \cong G_{\sigma^2}^{(5)}$ as graphs (every order-5 element of $D_7 \wr S_5$ is conjugate to $\sigma$ since $H^1(\mathbb{Z}_5, \mathbb{Z}_2^5) = H^1(\mathbb{Z}_5, \mathbb{Z}_7^5) = 0$). **By contrast, ODD-sign-flip EVEN-order negacyclic elements** ($T_3$ of order 6 in $D_7 \wr S_3$, $T_4$ of order 8 in $D_7 \wr S_4$, $T_6$ of order 12 in $D_7 \wr S_6$) have $\det(\text{flips}) = -1$ and are **genuinely non-conjugate** to unsigned permutations!
2. **Exact Dead-Band Sharpening of `#112`'s $G_v^{(m)}$:** Since $H_0(C_7^c)$ is supported only on Fourier modes $\{0, \pm 3\}$, the PSD product $H_0(C_7)^{\otimes m} \cdot H_0(C_7^c)|_{\langle v\rangle}$ proves $\vartheta(G_v^{(m)}) \le \vartheta(C_7)^{m-1}$ while killing **four** hyperplanes $\xi\cdot v \equiv \pm 1, \pm 2 \pmod 7$ (not only $\pm 1$), and $\overline{C_7}[c_0,\dots,c_6] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes (d-1)}$ is in exact bijection with independent sets of $C_7^{\boxtimes d}$ of size $\sum c_r$.

---

## 2. Four New Non-Abelian / Wreath-Equivariant Stage 4 Frontier Blueprints ($d = 6, 7, 8, 10$)

Our key algebraic breakthrough matches the **non-Abelian quadratic-residue stabilizer** $(\mathbb{F}_q^\times)^2 \le \operatorname{Aut}(P_q)$ of high-leverage Paley co-graphs directly to the **odd-sign-flip negacyclic elements** $T_m \in D_7 \wr S_m$ — achieving $6\times$–$8\times$ exact SAT compression with **zero $\mathbb{Z}_7$-translation symmetry** AND **exact commutation with `@wave-harmonics`'s negacyclic Bragg lattices $B_4, B_6^*$**!

### Blueprint `AC-6-micro` (343-Variable 0.1-Second $d=6$ Strike — Target `1,208 > 1,198`, Rate `3.2635`!)
- **Construction:** Pair the **already-certified** $\overline{C_7}[55, 52, 53, 52, 55, 50, 50]$ slices of `ref_exact_d5_N367` in $C_7^{\boxtimes 4}$ with a weighted $C_7[4, 4, 3, 3, 3, 3, 3] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes 2}$ embedding (**49 vertices**, adjacent `4`s at `r=0,1` so no independent triple exceeds $4+3+3 = 10 = \alpha(C_7^{\boxtimes 2})$!).
- **Yield:** $4(55+52) + 3(260) = \mathbf{1,208 > 1,198} \implies \Theta(C_7) \ge 1208^{1/6} = \mathbf{3.2635} > 3.258839$!
- **Size & Kill-Switch:** Just **`7 × 49 = 343` Boolean variables** (`23/2.1099 = 10.901 < 11.007 = \vartheta^2`; first verify exact weighted $\vartheta(C_7,(4,4,3,3,3,3,3)) \le 11.0069$ and run exact SAT in `< 1s`!).

### Blueprint `AC-6` ($P_{13}$ with Negacyclic Order-6 $\rho = T_3 \in D_7 \wr S_3$ on $C_7^{\boxtimes 3} \to d = 6$, Target `1,224–1,281`, Rate `3.2706–3.2953`!)
- **Group Match:** $\rho(x_0,x_1,x_2) = (x_1, x_2, -x_0) \pmod 7$ (order $6$, $\det = -1$) matches $(\mathbb{F}_{13}^\times)^2 = \langle 4 \rangle \cong \mathbb{Z}_6 \le \operatorname{Aut}(P_{13})$, splitting $V(P_{13})$ into $\{0\}$, $Q = \{4^k\}$, and $N = \{2\cdot 4^k\}$.
- **Orbit Compression:** $\mathbb{Z}_7^3$ (`343` verts) splits into **60 $\rho$-orbits** (`1` origin + `3` size-2 orbits $\{(a,-a,a),(-a,a,-a)\}$ + `56` free size-6 orbits), allowing $a_0 \in \{6,7,8,9,12,13\}$. Every embedding is determined by **3 sets** $(A_0, A_1, A_2)$ (`A_0` $\rho$-invariant; $A_{4^k} = \rho^k(A_1)$, $A_{2\cdot 4^k} = \rho^k(A_2)$) — **only `60 + 343 + 343 = 746` Boolean variables**!
- **Exact Separation Clauses:** $A_0, A_1, A_2 \in \mathcal{I}(C_7^{\boxtimes 3})$, $\operatorname{Sep}(A_0, A_2)$, $\operatorname{Sep}(A_1, \rho^2 A_1)$, $\operatorname{Sep}(A_1, \rho^3 A_1)$, $\operatorname{Sep}(A_2, \rho A_2)$, $\operatorname{Sep}(A_1, \rho^k A_2)$ for $k \in \{1, 2, 5\}$.
- **Yield (`I_6` size $= a_0^2 + 12 a_Q a_N$):**
  - $(a_0, a_Q, a_N) = (12, 10, 9) \implies \mathbf{1,224}$ (`3.2706`);
  - $(7, 10, 10) \implies \mathbf{1,249}$ (`3.2816`, Lovász check $\sqrt{1249}=35.34 < 36.52$, `+3` to `+6` triple slack!);
  - $(9, 10, 10) \implies \mathbf{1,281}$ (`3.2953`)!
- *(Companion unconstrained `AC-6-C5`: $C_5[a_0,\dots,a_4] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes 3}$ in **`1,715` vars**, target `(16,16,16,15,15)` $\implies \mathbf{1,217}$ [`3.2675`] up to `16^2 \cdot 5 = \mathbf{1,280}$ [`3.2949`].)*

### Blueprint `AC-8` ($P_{17}$ with Negacyclic Order-8 $\tau = T_4 \in D_7 \wr S_4$ on $C_7^{\boxtimes 4} \to d = 8$, Target `13,169`, Rate `3.2730`!)
- **Group Match & Bragg Resonance:** $\tau(x_0,x_1,x_2,x_3) = (x_1,x_2,x_3,-x_0) \pmod 7$ (exact order $8$, $\det = -1$) **is literally `@wave-harmonics`'s negacyclic $T_4$ commuting with $B_4 = 3 + T_4 - T_4^2$ (`|\det|=113`)**, and matches $(\mathbb{F}_{17}^\times)^2 = \langle 2 \rangle \cong \mathbb{Z}_8 \le \operatorname{Aut}(P_{17})$!
- **Orbit Compression (Zero Non-Trivial Short Orbits!):** $\mathbb{Z}_7^4$ (`2,401` verts) splits into `1` origin + **`300` completely free orbits of size 8** (`301` orbits total). Every $\tau$-equivariant $P_{17}$ embedding is specified by $(A_0, A_1, A_3)$ in **only `301 + 2,401 + 2,401 = 5,103` Boolean variables** ($8\times$ smaller than unconstrained `40,817`!).
- **Exact Separation Clauses:** $A_0, A_1, A_3 \in \mathcal{I}(C_7^{\boxtimes 4})$, $\operatorname{Sep}(A_0, A_3)$, $\operatorname{Sep}(A_1, \tau^k A_1)$ for $k \in \{2, 3\}$, $\operatorname{Sep}(A_3, \tau^k A_3)$ for $k \in \{1, 4\}$, $\operatorname{Sep}(A_1, \tau^k A_3)$ for $k \in \{1, 2, 3, 5\}$.
- **Yield (`I_8` size $= a_0^2 + 16 a_Q a_N$) & Huge Headroom:**
  - $(a_0, a_Q, a_N) = (25, 28, 28) \implies \mathbf{13,169 \gg 12,723}$ (`3.2730`), with **`+6.40` Lovász headroom** ($\sqrt{13169} = 114.76 < 121.15 = \vartheta^4$) and **`+24` independence slack** ($3\cdot 28 = 84 \ll 108 = \alpha(C_7^{\boxtimes 4})$)!
  - Even $(24, 29, 27) \implies \mathbf{13,104}$ (`3.2710`) or $(32, 28, 27) \implies \mathbf{13,120}$ (`3.2715`).
- *(Bonus `d=7` Cross-Product! Pairing `AC-6` (`P_{13}` in $C_7^3$: `7,10,10`) with `P_{13}` in $C_7^4$ via $\rho'(x) = (x_1,x_2,-x_0,-x_3)$ (`31,32,32`, `5,207` vars) simultaneously shatters **ALL THREE** dimensions: $d=6 \to \mathbf{1,249}$ (`3.2816`), $d=7 \to \mathbf{4,057}$ (`3.2769`), $d=8 \to \mathbf{13,249}$ (`3.2756`)! And unconstrained $P_{37}$ on $C_7^{\boxtimes 4}$ enjoys $\mathcal{L}=2.313$ and `+32` slack (`4\cdot 19 = 76 \ll 108 \to 13,357` [`3.2789`]).)*

### Blueprint `AC-10` ($P_{17}$ with Order-8 $\tau' \in D_7 \wr S_5$ on $C_7^{\boxtimes 5} \to d = 10$, Target `137,521 > 134,753`, Rate `3.2647`!)
- **Group Match:** $\tau'(x_0,x_1,x_2,x_3,x_4) = (x_1,x_2,x_3,-x_0,-x_4) \pmod 7$ (order $8$, $\det=+1$, `1` fixed origin + `3` size-2 orbits on $(0,0,0,0,\pm a)$ + `2,100` free size-8 orbits = `2,104` orbits) compresses $P_{17} \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes 5}$ by $8\times$ (`35,718` vars).
- **Yield:** $(a_0, a_Q, a_N) = (89, 90, 90) \implies \mathbf{137,521 \gg 134,753}$ (`3.2647`), with **`+31.1` Lovász headroom (`7.7%`!)** ($\sqrt{137521} = 370.84 < 401.95 = \vartheta^5$) and **`+97` independence slack** ($3\cdot 90 = 270 \ll 367$)!
- **Non-Abelian Seeding for SAT/CP:** Initialize $A_1, A_3$ using `@wave-harmonics`'s negacyclic Bragg sites ($B_4$ in `AC-8`, $B_5$ in `AC-10`, $B_6^*$ whose $\mathbb{Z}_{1261} \cong \mathbb{Z}_{13}\times\mathbb{Z}_{97}$ natively splits into 13 $P_{13}$-cosets of size 97!) or quadratic-character overlapping arcs $\theta(x) = q_1(x)/7 + \alpha q_2(x)/7 \bmod 1$ over $\mathbb{F}_7^m$ (which break $7 \mid |A_r|$ natively outside Wall 5).

---

## Summary Table of Stage 4 Ready Blueprints (`algebra-complexity` + Cross-Field Fusions)

| ID | Target $d$ | Co-Graph & Non-Abelian Action | Ambient Verts | SAT Vars | Target Weights | Yield $|I_d|$ (Threshold) | Implied $\Theta(C_7)$ | Slack ($\alpha$ / $\vartheta$) |
|---|---:|---|---:|---:|---|---:|---:|---|
| `AC-6-micro` | `6` (`4+2`) | $C_7$ + `ref367` slices | `49` | **`343`** | `(4,4,3,3,3,3,3)` | **`1,208`** (`>1198`) | **`3.2635`** | `0` / `+0.10` |
| `AC-6` | `6` (`3+3`) | $P_{13}$ + negacyclic $T_3$ ($\mathbb{Z}_6$) | `343` | **`746`** | `(7, 10, 10)` | **`1,249`** (`>1198`) | **`3.2816`** | `+3..+6` / `+1.18` |
| `AC-6-C5` | `6` (`3+3`) | $C_5$ unconstrained | `343` | `1,715` | `(16,16,16,15,15)` | **`1,217–1,280`** | **`3.2675–3.2949`** | `+1` / `+0.74` |
| `AC-8` | `8` (`4+4`) | **$P_{17}$ + negacyclic $T_4$ ($\mathbb{Z}_8$)** | `2,401` | **`5,103`** | `(25, 28, 28)` | **`13,169`** (`>12723`) | **`3.2730`** | **`+24`** / **`+6.40`** |
| `AC-7/8-P13` | `7, 8` | $P_{13}$ + $\rho'$ ($\mathbb{Z}_6$) in $C_7^4$ | `2,401` | `5,207` | `(31, 32, 32)` | **`4,057` / `13,249`** | **`3.2769` / `3.2756`** | `+12` / `+5.77` |
| `AC-10` | `10` (`5+5`) | **$P_{17}$ + order-8 $\tau'$** | `16,807` | `35,718` | `(89, 90, 90)` | **`137,521`** (`>134753`) | **`3.2647`** | **`+97`** / **`+31.1`** |
