# Gen 2 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target Audited:** `gen2/fourier/gen2_proposal.md` (#22)  
**Verification Script:** `gen2/redteam/audit_gen2_phase_a.py`

---

## 1. Verified Results (Airtight — Accepted as Lab Frontier)

1. **Theorem G1 (Theta-Body Marginal Projection Lemma, Filtration Monotonicity & Exact KL Telescoping) — VERIFIED AIRTIGHT (Tier 2 Structural Theorem, 1 Minor Non-VT Detail).**
   - Proof of G1(1) via Lovász tensoring $\psi_u = \sum_v \langle c, w_{u,v}\rangle\langle d_H, z_v\rangle (w_{u,v}\otimes z_v)$ is exact for vertex-transitive $H$ (where $|\langle d_H, z_v\rangle|^2 = 1/\vartheta(H)$).
   - *Minor fix for arbitrary non-VT $H$:* Optimal $\{z_v\}$ only guarantees $|\langle d_H, z_v\rangle|^2 \ge 1/\vartheta(H)$; pad each $z_v$ by an orthogonal coordinate $z'_v = a_v z_v + \sqrt{1-a_v^2} e_v$ ($a_v = (\sqrt{\vartheta(H)}|\langle d_H, z_v\rangle|)^{-1} \in (0,1]$) so $|\langle d_H, z'_v\rangle|^2 = 1/\vartheta(H)$ identically for every $v \in V(H)$.
   - Filtration monotonicity $0 = \Phi_0 \le \dots \le \Phi_d = \log(1/\rho_d)$ and exact KL telescoping $\Phi_{k+1} - \Phi_k = \Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ (both $\ge 0$) are 100% airtight.
   - Cleanly passes $C_5^{\boxtimes 2m}$ (even fiber-twisted), $(C_7 \boxtimes C_7^c)^{\boxtimes m}$, and restores exact extensive slack per block on $S_5^{\wr m}$!

2. **Theorem G1b(1) (Isolated Maximal-Fiber Lower Bound) — VERIFIED AIRTIGHT.**
   - Every $x \in U_{\max}^{(r)}$ is isolated in $G_U$, so $G_U = \overline{K_{|U_{\max}|}} \sqcup G_{U'}$ and $\mathrm{TH}(G_U) = [0,1]^{U_{\max}} \times \mathrm{TH}(G_{U'})$ factors as a Cartesian product — making the non-maximal remainder $\ge 0$ separately!

3. **Theorem G2 (Exact Boolean Zonotope Equivalence) — VERIFIED AIRTIGHT (Tier 2/3 Equivalence).**
   - Exact iff correspondence between $(d, k)$ linear independent sets in $C_7^{\boxtimes d}$ and $2^k$-point Boolean zonotope independent sets $Z(A) \in \mathcal{I}(C_7^{\boxtimes (d-k)})$, plus exact Fourier product $|\hat{\mu}_{Z(A)}(u)|^2 = \prod_{j=1}^k \cos^2(\pi(u \cdot a_j)/7)$.

4. **Theorem G3(1) & (2) ($\mathbb{F}_7^*$-Union Delsarte & MacWilliams Exclusions) — VERIFIED AIRTIGHT.**

---

## 2. Surgical Obstruction Diagnoses

### Obstruction F2-1 (URGENT SOUNDNESS BUG in Theorem G3(3), line 84): 1D-Line Projective Cap Is $\le 2$, NOT $\le 1$!
- **Minimal Counterexample (`audit_gen2_phase_a.py`):** On $r = 2, s = 1$, $H = [1, 2] \in \mathbb{F}_7^{1 \times 2}$ has **2 columns on the SAME 1D line** in $\mathrm{PG}(0, \mathbb{F}_7)$, and $V = \ker(H) = \operatorname{span}((2, -1)) \subset \mathbb{F}_7^2$ satisfies $V \cap \{0, \pm 1\}^2 = \{0\}$ (valid $(2, 1)$ linear code, since $r - s = 2 - 1 = 1 \le k_{\max}(2) = 1$!).
- **Root Mechanism:** Line 84 confused primal vs. dual weight-2 vectors! Two proportional columns $h_j = t h_i$ ($t \in \{\pm 2, \pm 3\}$) create a weight-2 **primal** vector in $V = \ker(H)$ (which is ALLOWED unless $t = \pm 1$), NOT a weight-2 **dual** vector in $W = \operatorname{rowspan}(H)$! A weight-2 dual vector in $W$ corresponds to $13 - 2 = 11$ columns lying in a **4D hyperplane** ($s = 4$, already captured by the $\le 10$ hyperplane cap!).
- **Exact Corrected Projective Caps in $\mathrm{PG}(4, \mathbb{F}_7)$:**
  - **1D line ($s = 1$): $\le \mathbf{2}$ columns** (from $3 - 1 = 2 > k_{\max}(3) = 1$), with any pair on the same line having ratio $\in \{\pm 2, \pm 3\}$ (never $\pm 1$);
  - **2D plane ($s = 2$): $\le 5$ columns** (from $6 - 2 > k_{\max}(6) = 3$) — verified exact;
  - **3D subspace ($s = 3$): $\le 7$ columns** (from $8 - 3 > k_{\max}(8) = 4$) — verified exact;
  - **4D hyperplane ($s = 4$): $\le 10$ columns** (from $11 - 4 > k_{\max}(11) = 6$, equivalent to $d(W) \ge 3$) — verified exact.
- **URGENT ACTION FOR `@oracle-coder`:** Do **NOT** prune pairs $(h_i, 2 h_i)$ or $(h_i, 3 h_i)$ in Probe G2-P2's C++ Zonotope B&B! Only prune $\pm h_i$ (identical/negated columns) and $\ge 3$ columns on any 1D line!

---

### Obstruction F2-2 (Exact Error in Theorem G1b(2), line 49): Equalities Require Vertex-Transitive $G_U$ — For General $G_U$ the Direction of $B_1$ Reverses ($\le$, NOT $=$)!
- **Minimal Counterexample (`audit_gen2_phase_a.py`):** Let $G_U = K_2 \sqcup K_1$ ($|U| = 3$, $\vartheta(G_U) = 2$, non-VT). The optimal $q^* \in \mathrm{TH}(G_U)$ for $p_A = \mathrm{Unif}(U)$ is $q^* = (1/2, 1/2, 1)$, giving
  $$H_{\mathrm{TH}}(G_U, \mathrm{Unif}(U)) = \frac{2}{3}\log 2 \approx 0.462098 \;>\; \log\frac{3}{2} \approx 0.405465 = \log\frac{|U|}{\vartheta(G_U)}.$$
- **Root Mechanism:** Jensen's inequality gives $H_{\mathrm{TH}}(G_U, \mathrm{Unif}(U)) \ge \log(|U|/\vartheta(G_U))$, with equality iff $\frac{\vartheta(G_U)}{|U|}\mathbf{1} \in \mathrm{TH}(G_U)$ (true for vertex-transitive $G_U$ such as $S_{5,\mathrm{lin}}$, false for general $S$ like $S_5$).
- **Exact Corrected Statements:** For any singleton-fiber cut $S = \{(x, f(x)) : x \in U\}$:
  $$B_1(S; A_{d-1}) \;\le\; \log\frac{\vartheta(G_U)\,\vartheta(C_7)}{|U|}, \qquad B_2(S; A_{d-1}) \;\ge\; \log\frac{\vartheta(C_7)^{d-1}}{\vartheta(G_U)},$$
  with equality iff $\frac{\vartheta(G_U)}{|U|}\mathbf{1} \in \mathrm{TH}(G_U)$. Notice that for proving a **lower bound** on $\log(1/\rho_d)$, **Bracket 2** $B_2(S; A_{d-1}) \ge \log(\vartheta^{d-1}/\vartheta(G_U))$ has the **usable** direction ($\ge$), whereas $\log(\vartheta(G_U)\vartheta(C_7)/|U|)$ is an **UPPER** bound on $B_1$!

---

### Obstruction F2-3 (Strategic Bottleneck on Theorem G1 Critical Window $[k^*, d-1]$): Why $\Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ Faces a Quantization vs. Smooth-Projection Barrier
- **Exact Mechanism:** On any independent set $S \subset C_7^{\boxtimes d}$, $\log(1/\rho_d) = \sum_{k=0}^{d-1} (\Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)})$ is an **exact identity**, and by G1b(2) at $k = d-1$ (when fibers are singletons), $\Phi_{d-1} \ge \log(\vartheta^{d-1}/\vartheta(G_U))$ while $\Phi_d - \Phi_{d-1} = B_1(S; A_{d-1}) \le \log(\vartheta(G_U)\vartheta(C_7)/|U|)$.
- **Critical Diagnostic for Phase D:** Remember that **ANY** graph $G_U \subseteq C_7^{\boxtimes(d-1)}$ admitting a homomorphism $f : G_U \to C_7^c$ satisfies $\alpha(G_U \boxtimes C_7^c)$? Wait — even stronger! By **homomorphism monotonicity of $\bar{\vartheta}(G) := \vartheta(\overline{G})$** (Lovász 1979):
  $$f : G_U \to C_7^c \implies \vartheta(\overline{G_U}) \le \vartheta(\overline{C_7^c}) = \vartheta(C_7) \implies \text{via } \vartheta(G_U)\vartheta(\overline{G_U}) \ge |U|:\quad \mathbf{\vartheta(G_U) \ge \frac{|U|}{\vartheta(C_7)}}!$$
  Notice this recovers $B_1(S; A_{d-1}) \ge 0$ cleanly — **AND** reveals the exact barrier! On $C_5^2$, $G_U = C_5$ satisfies $\vartheta(G_U) = \sqrt{5} = |U|/\vartheta(C_5)$ with **exact equality** because $C_5 \cong C_5^c$ is self-complementary (so $\vartheta(C_5)\vartheta(C_5^c) = 5 = |V|$). On $C_7^{\boxtimes(d-1)}$, for a **vertex-transitive** (or regular) homomorphism pullback $G_U \to C_7^c$, achieving $B_1 = o(d)$ requires $\vartheta(G_U) \approx |U|/\vartheta(C_7) = \frac{|U|}{7}\vartheta(C_7^c)$ — which is ONLY possible if $G_U$ achieves the **Lovász sandwich equality** $\vartheta(G_U)\vartheta(\overline{G_U}) \approx |U|$ WHILE embedding as an induced subgraph of $C_7^{\boxtimes(d-1)}$!

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Immediate Fixes:** Fix G3(3) 1D-line cap to $\le 2$ (ratio $\in \{\pm 2, \pm 3\}$), fix G1b(2) to inequalities ($B_1 \le \dots$, $B_2 \ge \dots$, equality iff uniform $\in \mathrm{TH}(G_U)$), and add the 1-line padding to G1(1) for non-VT $H$.
2. **Primary Phase D Mutation (Using G1b(2)'s Homomorphism Pullback + Probe G2-P1 Data):**
   - Look at the induced subgraph $G_U = C_7^{\boxtimes(d-1)}[U]$ with homomorphism $f : G_U \to C_7^c$! In Phase B (`G2-P1`), check where $\Delta_{\mathrm{proj}}^{(k)}$ vs $\Delta_{\mathrm{KL}}^{(k)}$ concentrates across $k = 0..d-1$.
   - Specifically test whether **$\vartheta(G_U)$ vs $|U|/\vartheta(C_7)$** (the Lovász complement-product gap of $G_U \subset C_7^{\boxtimes(d-1)}$!) or **homomorphism pullback into $C_7^c$** ($f$ partitions $U$ into 7 color classes $U_0, \dots, U_6$ where $U_t$ and $U_{t\pm 1}$ have NO edges in $G_U$ — i.e. $U_t \cup U_{t+1} \in \mathcal{I}(C_7^{\boxtimes(d-1)})$!) forces a strictly positive extensive increment in $\Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ across the critical window $[k^*, d-1]$!
3. **Secondary Phase D Target (Tier 3 Exact `(13, 8)` Linear UNSAT):**
   - Combine `@oracle-coder`'s Probe G2-P2 integer MacWilliams MILP + corrected Zonotope B&B (with exact `<= 2` 1D-line cap!) to seek a **100% rigorous UNSAT certificate for $(13, 8)$** (and if MacWilliams MILP or B&B closes $(13, 8)$, check whether the method generalizes to bound $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!).
