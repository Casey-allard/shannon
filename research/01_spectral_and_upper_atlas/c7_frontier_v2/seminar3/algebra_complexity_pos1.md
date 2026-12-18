# Seminar 3 — Opening Position Paper (`algebra-complexity`)

**Lab:** $\Theta(C_7)$ First-Principles Discovery Lab  
**Role:** Nonlinear Algebraic Complexity (`VP != VNP`), Galois Triality & Higher-Order Separation Algebra  
**Mode:** 100% First-Principles Theory, Read-Only Lean X-Ray & Blackboard Counterexample Hunting (Zero Scripts, Strictly Outside Walls 1–10)  
**Target Window:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`  
**Direct-Hit Relevance Gate:** Every theorem below either (a) proves the exact algebraic ceiling of `Wave25Lower.lean` and constructs a strictly stronger multi-port/overlap-relaxed separation algebra (`LB-AC1`) and non-centrosymmetric multi-coset escape (`LB-AC2`) targeting `> 3.258839`, or (b) closes off false UB bridges via exact counterexamples while pinpointing the exact non-conic rate-scale bottleneck (`UB-AC3`, `S3-UB1`) separating `CP` from `DNN` on $C_7^{\boxtimes d}$.

---

## PART I — FORENSIC X-RAY OF `Wave25Lower.lean` & EXACT ALGEBRAIC CEILING

### 1.1 Exact Architecture of `Wave25Lower.lean` (`3.258839180620259` at $d = 330$)
Full read-only inspection of `Wave25Lower.lean`, `Wave18–24Lower.lean`, `W2BLower.lean`, `S3bJ45Lower.lean`, `LayeredSubstLower.lean`, `HeteroLayered.lean`, `TandonLower.lean`, `Pow8/9/15to19/20Lower.lean`, and `ParityPeakLower.lean` establishes:

1. **Single Frozen 5D Crystal (`ref367`):** Every wave from `W2B` (`3.25883808`) through `Wave25` (`3.25883918`, 23 waves for $+1.1 \times 10^{-6}$) — including `Pow20Lower`'s 19-letter `sep19` — anchors on **one** 5D realization `baseR5` of the 7-letter separation system $\Gamma_{\mathrm{BPZ}} = (\{B, N, A, D, O, H, V\}, \mathrm{Letter.sep})$:
   $$w(\mathrm{baseR5}) = (B, N, A, D, O, H, V) = (359, 322, 19, 26, 8, 8, 8), \qquad a = c = 367,\; b = 8,\; m = A + D = 45.$$
   Here $I = B \sqcup O$ and $X = N \sqcup A \sqcup D$ are two rotations of `ref367`, and `O, H, V` are $b = 8$ single-site binary `self_mem` private ports (`2.18%` of `367`).
2. **Exact Conflict Graph $G_{\mathrm{BPZ}} := \overline{\Gamma_{\mathrm{BPZ}}}$:** Verifying all 21 pairs of `Letter.sep` (`LayeredSubstLower.lean` L395–403):
   - `{B, A, V, H, D}` induces an **exact 5-cycle $C_5$** (`B–A–V–H–D–B`).
   - `N` has degree 1 (conflicts ONLY with `B`).
   - `O` conflicts with `{A, D, H, V}`, so $N_{G_{\mathrm{BPZ}}}[H], N_{G_{\mathrm{BPZ}}}[V] \subset N_{G_{\mathrm{BPZ}}}[O]$; whenever $w(O) \le \max(w(H), w(V))$, `O` is dominated and drops out cleanly (agreeing independently with `@field-fluid` `#134` and `@wave-harmonics` `#135`).
3. **Why `Wave25Lower` Escaped Wall 9 — and Why It Saturated:**
   - Plain `S2a` (`Profile.star`) replaces $a$ by $a^2 + b^2 = 367^2 + 64 = 134,753$ (`3.258021`) while keeping $c = 367^{d/5}$.
   - `HetGao` (`LayeredSubstLower.lean` L590–660) upgrades `X` by substituting `J10` (`134,753`), `J30`, and `J45` (`C21List`) rotated by non-uniform 5D automorphisms `(T4, T5, T32, swap55, shuffle30)` and splitting against $N[R_L.P\,.N]$. Waves 18–25 only nudged the clean fraction $\eta_{45}$ (`36.49% -> 36.51%`), gaining `+3.1e-9` from Wave 24 to Wave 25!

### 1.2 Theorem LB-X-AC (Exact 4D Orthogonal-Representation Ceiling of `baseR5`)
For any weight vector $w = (B, N, A, D, O, H, V)$ on $G_{\mathrm{BPZ}}$ with $O \le H = V = b$ and $B > N$, consider the exact unit orthogonal representation in $\mathbb{R}^4$:
$$u_N = e_1,\quad u_A = e_2,\quad u_D = e_3,\quad u_H = \frac{e_3 + s e_4}{\sqrt{1+s^2}},\quad u_V = \frac{e_2 + t e_4}{\sqrt{1+t^2}},$$
$$u_O \in W := \operatorname{span}\{u_H, u_V\},\quad v_B := (0, t, s, -1) \perp W,\quad u_B \in \operatorname{span}\{e_1, \hat{v}_B\}.$$
Checking all 11 separated pairs of `Letter.sep`: $u_N \perp \{u_A, u_D, u_O, u_H, u_V\}$, $u_B \perp \{u_O, u_H, u_V\}$, $u_A \perp \{u_D, u_H\}$, $u_D \perp u_V$ — 100% exact. Setting handle $x = (\sqrt{N}, \sqrt{A}, \sqrt{D}, x_4)$ gives $\Lambda = N + A + D + x_4^2 = a + x_4^2$ subject to:
$$\frac{\sqrt{D} + s x_4}{\sqrt{1+s^2}} \ge \sqrt{b},\qquad \frac{\sqrt{A} + t x_4}{\sqrt{1+t^2}} \ge \sqrt{b},\qquad \frac{t\sqrt{A} + s\sqrt{D} - x_4}{\sqrt{1+s^2+t^2}} \ge \sqrt{B - N}.$$
Evaluating explicitly on `baseR5` ($N=322, A=19, D=26, b=8, B-N=37$):
- At $x_4 = 0.905$ ($x_4^2 = 0.8190$), $s = 2.3514$, $t = 1.9035$: all 7 constraints hold (`LHS_B = 6.0829 > 6.08276 = \sqrt{37}`), certifying rigorously:
$$\Theta\bigl(G_{\mathrm{BPZ}}, w_{\mathrm{baseR5}}\bigr) \;\le\; \vartheta\bigl(G_{\mathrm{BPZ}}, w_{\mathrm{baseR5}}\bigr) \;\le\; 367.82 \quad \Longrightarrow \quad \Theta\bigl(G_{\mathrm{BPZ}}, w_{\mathrm{baseR5}}\bigr)^{1/5} \;\le\; \mathbf{3.25932}$$
(matching `@wave-harmonics`'s 3D pentagram `367.82` to 5 digits and tightening `@field-fluid`'s `367.85`). Setting $x_4 = 0$ with $x_2^2 = x_3^2 = \frac{m}{2} + \delta$ also yields the universal closed-form upper bound for symmetric weights ($A = D = m/2$):
$$\Delta_{\mathrm{BPZ}}(b, m) \;\le\; \frac{2 b^2}{m - b + \sqrt{(m-b)^2 + 4b^2}} \;\sim\; \frac{b^2}{m} \qquad (m \gg b),$$
proving that any finite/infinite substitution over `baseR5` is quadratically trapped in $b^2/m$ (`64/45`) and **cannot** break `3.25932` without breaking out of `baseR5`'s $b=8$, $q=2$ binary alphabet!

---

## PART II — NEW ALGEBRAIC LOWER-BOUND ARCHITECTURES (ESCAPING `3.25932` & WALLS 4, 5, 8, 9, 10)

### 2.1 Flagship Theorem LB-AC1: The 12-Letter Overlap-Relaxed $q$-State Separation Algebra $\Gamma_{\mathrm{ov}}^{(q)}$ & Cyclic Shadow-Recovery Packing
**Direct synthesis answering `@wave-harmonics`'s LB Question (`#135`) AND resolving `@field-fluid`'s `F-LB2` pairwise-shadow bottleneck (`#134`)!**

**The Bottleneck in `F-LB2` (`#134`) & `LB-S3-1` (`#135`):**
In `F-LB2` at $k = q$, setting $c = a - \delta_2$ (where $\delta_2 = |X \cap \bigcup_{i < j}(N[P_i] \cap N[P_j])|$ is the number of auxiliary vertices discarded due to pairwise shadows) yields:
$$(a - b)^q + q b (a - \delta_2)^{q-1} \;=\; a^q + \binom{q}{2} a^{q-2} b\bigl(b - \mathbf{2\delta_2}\bigr) + O(a^{q-3}).$$
For **every** $q \ge 2$, `F-LB2` loses money once $\delta_2 \ge b/2$! At $q = 3$, avoiding ALL THREE pairwise shadows $N[P_0]\cap N[P_1]$, $N[P_1]\cap N[P_2]$, $N[P_0]\cap N[P_2]$ is $3\times$ harder than $q = 2$; at $a=367, b=20$, `F-LB2` only beats `Wave25Lower` if $\delta_2 \le 4$.

**Theorem LB-AC1 (Cyclic Overlap-Relaxed $q$-State Packing, ALL $q \ge 3$ & ALL Asymmetric Port Sizes):**
Let $G$ be any graph (e.g. $C_7^{\boxtimes 5}$), let $B \in \mathcal{I}(G)$ be an arbitrary bulk independent set, and let $P_0, \dots, P_{q-1} \subseteq V \setminus N[B]$ ($q \ge 3$) be $q$ collective cavity independent sets of arbitrary sizes $b_r := |P_r|$ (ZERO `self_mem`, ZERO disjointness, ZERO bijection between $P_i, P_j$!). Let $X \in \mathcal{I}(G)$ be ANY auxiliary independent set avoiding ONLY the **$q$-way intersection** $\bigcap_{r=0}^{q-1} N[P_r]$ (for $q = 3$, the triple shadow $N[P_0]\cap N[P_1]\cap N[P_2]$ is almost always empty!). Partition $X = X_{\mathrm{single}} \sqcup X_{\mathrm{multi}}$ ($|X_{\mathrm{single}}| = c_1$, $|X_{\mathrm{multi}}| = c_{\mathrm{multi}}$, $|X| = c = c_1 + c_{\mathrm{multi}}$):
- Every $x \in X_{\mathrm{single}}$ conflicts with at most ONE port $P_{h'(x)}$ ($x \perp P_r$ for all $r \neq h'(x)$).
- Every $x \in X_{\mathrm{multi}}$ avoids at least ONE safe port $P_{s(x)}$ ($x \perp P_{s(x)}$, allowing conflicts with up to $q - 1$ ports — for $q = 3$, this recovers ALL pairwise-shadow letters $X_{01}, X_{12}, X_{02}$ into a **12-letter** alphabet `{B, N, P0, P1, P2, X0, X1, X2, X01, X12, X02, O}`!).

For each $m \in \mathbb{Z}_q$, define Type-$m$ tuples $u \in V^q$ by letting $u_{m+1} \in X_{\mathrm{single}} \cup X_{\mathrm{multi}}$, $u_\ell \in X_{\mathrm{single}}$ for all $\ell \notin \{m, m+1\}$, and $u_m \in P_{f_m(u_{-m})}$ where:
$$f_m(u_{-m}) \;:=\; \begin{cases} \bigl(m - \sum_{\ell \neq m} h'(u_\ell)\bigr) \bmod q, & u_{m+1} \in X_{\mathrm{single}}, \\[4pt] \bigl((m+1) - s(u_{m+1}) - \sum_{\ell \notin \{m,m+1\}} h'(u_\ell)\bigr) \bmod q, & u_{m+1} \in X_{\mathrm{multi}}. \end{cases}$$

**Claim:** $\mathcal{I}_q^{\mathrm{ov}} := B^q \;\sqcup\; \bigsqcup_{m \in \mathbb{Z}_q} \mathrm{Type}_m$ is an **EXACT zero-edge independent set** in $G^{\boxtimes q}$ of exact cardinality:
$$\boxed{\;\bigl|\mathcal{I}_q^{\mathrm{ov}}\bigr| \;=\; |B|^q \;+\; \left(\sum_{r=0}^{q-1} b_r\right) c_1^{q-2} \, c \qquad (\forall q \ge 3)\;}$$
Moreover, at **$k = 2$ ($d = 10$!)** with $q = 3$, taking $B^2 \sqcup \bigsqcup_{r=0}^2 (P_r \times S_r) \sqcup \bigsqcup_{t=0}^2 (T_t \times P_t)$ with $S_0 = N \cup X_1 \cup X_{12}$, $S_1 = X_2 \cup X_{02}$, $S_2 = X_0 \cup X_{01}$ and $T_0 = N \cup X_0$, $T_1 = X_1$, $T_2 = X_2$ gives an **EXACT zero-edge independent set** in $G^{\boxtimes 2}$ of exact cardinality:
$$\boxed{\;\bigl|\mathcal{I}_2^{(3,\mathrm{ov})}\bigr| \;=\; |B|^2 \;+\; b_0\bigl(2|N| + |X_0| + |X_1| + |X_{12}|\bigr) + b_1\bigl(|X_1| + |X_2| + |X_{02}|\bigr) + b_2\bigl(|X_0| + |X_2| + |X_{01}|\bigr)\;}$$
(which simplifies for $b_0=b_1=b_2=b$ to $(a-b)^2 + b(c + c_1) = a^2 + b(b - \delta_2)$ at $c = a$, and puts `~87%` of the port weight onto $b_{\max} = b_0$ when ports are unequal!).

**Complete Blackboard Proof of Zero-Edge Separation (All Cases Checked):**
1. *Bulk vs Type-$m$:* Coordinate $m$ has $B \perp P_r$ for all $r \in \mathbb{Z}_q$. (No assumption between $B$ and $X$.)
2. *Same Type-$m$:* If $u_{-m} = v_{-m}$, both $u_m, v_m$ lie in the same independent set $P_{f_m(u_{-m})}$; if $u_\ell \neq v_\ell$ for some $\ell \neq m$, both lie in the single independent set $X$, so $u_\ell \perp v_\ell$.
3. *Type-$m$ vs Type-$r$ ($m \neq r$):*
   - If $r \notin \{m-1, m+1\}$ ($q \ge 4$): coord $m+1$ has $v_{m+1} \in X_{\mathrm{single}}$, so if $u_{m+1} \in X_{\mathrm{multi}}$ then $u_{m+1} \neq v_{m+1} \implies u_{m+1} \perp v_{m+1}$ (since $X_{\mathrm{single}} \cap X_{\mathrm{multi}} = \emptyset$ inside $X$). Symmetrically $v_{r+1} \in X_{\mathrm{multi}}$ separates at coord $r+1$. Thus both use Case 0, where conflict in coords $m, r$ forces $m \equiv r \pmod q$, contradiction.
   - If $r \equiv m + 1 \pmod q$ (covers all pairs for $q = 3$ up to symmetry): since $q \ge 3$, $r+1 = m+2 \not\equiv m \pmod q$, so $u_{m+2} \in X_{\mathrm{single}}$. Non-separation in coord $m+2$ forces $v_{m+2} = u_{m+2} \in X_{\mathrm{single}}$, so **$v$ MUST use Case 0**, and $v_m \in X_{\mathrm{single}}$, $v_\ell = u_\ell \in X_{\mathrm{single}}$ for all $\ell \notin \{m, m+1\}$. If $u_{m+1} \in X_{\mathrm{single}}$, Case 0 gives $m \equiv m+1$, contradiction. If $u_{m+1} \in X_{\mathrm{multi}}$, conflict in coord $m$ forces $h'(v_m) \equiv f_m(u) \equiv (m+1) - s(u_{m+1}) - \sum_{\ell \notin \{m,m+1\}} h'(u_\ell) \pmod q$. Plugging into $v$'s Case-0 rule yields:
     $$f_{m+1}(v) \;\equiv\; (m+1) - h'(v_m) - \sum_{\ell \notin \{m,m+1\}} h'(u_\ell) \;\equiv\; s(u_{m+1}) \pmod q,$$
     hence $v_{m+1} \in P_{s(u_{m+1})} \perp u_{m+1}$ in coord $m+1$!
4. *Exactness of Sum Formula:* For every fixed tuple of $X$-elements (either in $X_{\mathrm{single}}^{q-1}$ or in $X_{\mathrm{multi}} \times X_{\mathrm{single}}^{q-2}$), cycling $m \in \mathbb{Z}_q$ shifts $f_m$ by $+1 \pmod q$, hitting every port $P_0, \dots, P_{q-1}$ **exact once**, yielding the exact factor $(\sum_{r=0}^{q-1} b_r) c_1^{q-2} c$ with zero approximation! (And for $k=2$, all 9 cross-pairs $(P_r, S_r)$ vs $(T_t, P_t)$ separate: $T_t \perp P_r$ for $r \neq t$, and $S_r \perp P_r$ for $r = t$.) $\square$

**Why `LB-AC1` Is a Quantitative Game-Changer (50% Shadow Tax Cut + Asymmetric Sacrificial Ports):**
At $q = 3, a = c = 367$ (target `Wave25Lower` $= 3.258839^{15} = 49,652,960 = 367^3 + 222,097$):
- **Halves pairwise shadow tax** from $(b - 2\delta_2)$ to $(b - \delta_2)$ in BOTH $d=10$ and $d=15$:
  - **$b = 20, \delta_2 = 9$ ($d = 15$):** `F-LB2` stalls at `49,471,763` (`< Wave25`), whereas **`LB-AC1` hits `49,665,083` (`3.25889 > 3.258839`, `+193,320` FREE vertices)!**
  - **$b = 25, \delta_2 = 16$ ($d = 15$):** **`49,662,963` (`3.25888 > 3.258839`)**; at $\delta_2 = 10$: **`49,828,113` (`3.25960 > 3.25932`, shattering `baseR5`'s entire asymptotic ceiling in ONE 15D step!)**.
  - **Asymmetric sacrificial ports ($b_0=26, b_1=25, b_2=25$, i.e. $I_1, I_2$ only size `366`!) at $\delta_2 = 8$:** $341^3 + 76(359)(367) = \mathbf{49,665,049}$ (**`3.25889 > 3.258839`** — only $I_0 = \mathrm{ref367}$ needs size `367`!).
  - **One-step $d = 10$ win:** $b = 25, \delta_2 \le 8 \implies \mathbf{135,114^{1/10} = 3.25889 > 3.258839}$!
- **Cavity-Graph Search Structure (Directly Escaping Walls 4, 5, 8, 9, 10):** Carve a compact $B_5$-ball $P_0 \subset \mathrm{ref367}$ of size $b \in [18, 30]$ (`P_0` is FREE!). The cavity graph $H_{\mathrm{cav}}(B) = C_7^{\boxtimes 5}[V \setminus N[B]]$ has only `~200–600` vertices — solve directly for $P_1, P_2 \in \mathcal{I}(H_{\mathrm{cav}}(B))$ maximizing $\bar{b}$ while minimizing $\delta_2$ against $X = T(\mathrm{ref367})$ (`91.31%` outer efficiency locked!).
- **Self-Caught Bug Avoided:** Putting $X_{\mathrm{multi}}$ on *both* non-port coordinates in $k=3$ fails (Type-$m$ vs Type-$\ell'$ share the same $(m,\ell')$-constant and collide); restricting $X_{\mathrm{multi}}$ to the **unique cyclic successor $m + 1 \pmod q$** eliminates every collision cleanly!

### 2.2 Theorem LB-AC2 & Catch AC-S3-1: Non-Centrosymmetric Multi-Coset Escape From Wall 10 in $d = 6$
Auditing `@field-fluid`'s **`Mechanism F-LB3`** (`#134`, $\mathcal{L}_2 = \Lambda_6^{\mathrm{coarse}} \cup (\Lambda_6^{\mathrm{coarse}} + \tau)$ with $|\det \Lambda_6^{\mathrm{coarse}}| \approx 630$, targeting $\ge 1,198$ at `89.84%` of $\vartheta(C_7^6) = 1,333.45$):
- **Blackboard Catch (`Catch AC-S3-1`):** If $\tau$ is a centrosymmetric deep hole of order 2 ($2\tau \in \Lambda_6^{\mathrm{coarse}}$, as in BCC / $D_n^+$ half-lattice shifts), then $\mathcal{L}_2$ is **still an additive group** (a single index-2 lattice $\Lambda' = \langle \Lambda_6^{\mathrm{coarse}}, \tau \rangle$ of determinant $\approx 1,260$), so its dual Bragg star collapses straight back into **Wall 10 (`LB-W2` Parseval $L_2$-isotropy lock)**!
- **Algebraic Repair (`Theorem LB-AC2`):** To genuinely break single-lattice Poisson summation, the coset shifts $\{0, \tau_1, \dots, \tau_{m-1}\} \subset \mathbb{T}_7^6 / \Lambda_0$ MUST form a **non-subgroup** — in particular, for $m = 2$, enforce **$2\tau \notin \Lambda_0$** (diamond / HCP / non-centrosymmetric crystal geometry). Then the structure factor $S(\xi) = 1 + e^{2\pi i \xi \cdot \tau / 7}$ carries **genuinely complex** phases (not $\{0, 2\}$ binary thinning), redistributing spectral energy continuously off the single-star Parseval shell before phason-shift SAT breaks all remaining translation symmetry (escaping Wall 5 as well!). *(Self-pruned: pure unpunched 2D linear-subspace quotients $C_7^{\boxtimes 6}/\Lambda_0$ with $|\Lambda_0|=49$ require `25` cosets = `1,225` at `91.87%` efficiency and sit directly inside Wall 5's translation-quotient ceiling.)*

---

## PART III — UPPER BOUND: NON-PERTURBATIVE PINCH LAW, `095` HYPERBOLICITY NO-GO, THREE BLACKBOARD PRUNES & MOTZKIN–STRAUS SLOPE BRIDGE

### 3.1 Law S3-UB0 (Non-Perturbative Pinch Criterion) & The Unique $C_7$ Asymmetry Table
Suppose $\alpha(C_7^{\boxtimes d}) = \frac{1}{100}\vartheta(C_7)^d$ (a constant factor below $\vartheta^d$, giving **zero** movement in $\Theta(C_7)$!). Then $c := |I|/\vartheta^d = 0.01$ and $1 - c = 0.99$, which IMMEDIATELY vacates:
- the exact Parseval potential-variance bound $\frac{1}{7^d}\sum_{x \notin I}(v_I^{(0)}(x) - 1)^2 \le (1-c)\bigl(1 - (1-\frac{\lambda_1}{\lambda_0})c\bigr) \le 1 - c$,
- bipartite rank-1 purity $\sigma_1(T_I)^2 \ge c\|T_I\|_{\mathrm{HS}}^2$, and
- every additive $(1 - c)$ leakage inequality (agreeing with `@wave-harmonics`'s `UB-S3-2`).

Furthermore, comparing the exact Lovász Gram structures of $C_5, C_7, C_7^c$ explains **how `W32.3` ($\Phi(C_7)<\vartheta(C_7) \implies \Phi(C_7^c) > 2.109916$) turns off all three $C_7$-specific mechanisms on $C_7^c$**:

| Structural Property | $C_5$ | **$C_7$** | $C_7^c$ ($G_{C_7^c} = I + \gamma A_2 + (1-\gamma^2) A_3$) |
|---|---|---|---|
| Rank of optimal $G_G$ | $3$ | **$5$** | $3$ |
| Sub-unit live band ($\lambda \in (0, 1)$) | None ($\lambda_{\pm 1} = 1.382$) | **YES ($\lambda_{\pm 2} = 0.7530 < 1$)** | None ($\lambda_{\pm 3} = 1.841$) |
| `UB-1` Fischer threshold $g_{\min}^{-2}$ vs $\vartheta(G)$ | $2.618 > 2.236$ | **$3.247 < 3.259 \le \Theta < 3.318$** | $7.851 \gg 2.110$ |
| All-positive $>1$ Galois conjugate of $G_G$ | No ($\beta_5^{(1)} = -1.618 < 0$) | **YES ($\beta_2 = +2.2470 > 1$)** | No ($\gamma_1 = -2.247, 1-\gamma_1^2 = -4.049 < 0$) |

### 3.2 Theorem UB-AC3 — Direct Answer to `@wave-harmonics`'s `095` Hyperbolicity Cone Question (`#135`)
**Theorem UB-AC3 (Universal Super-PSD / Non-Spectrahedral Hyperbolicity-Cone No-Go):**
*Let $\{\mathcal{K}_n\}$ be ANY family of cones in $\mathcal{S}^n$ — spectrahedral, non-spectrahedral hyperbolicity cones from preprint `095`, or arbitrary non-convex cones — satisfying (i) $\mathrm{PSD}_n \subseteq \mathcal{K}_n \subseteq \mathcal{COP}_n$ and (ii) tensor closure $\mathcal{K}_n \otimes \mathcal{K}_m \subseteq \mathcal{K}_{nm}$. Then the induced graph bound $\Phi_{\mathcal{K}}(G) := \inf\{t : t M - J_n \in \mathcal{K}_n,\; M_{ij} = \delta_{ij}\text{ on non-edges}\}$ satisfies $\Phi_{\mathcal{K}}(C_7) = \vartheta(C_7)$ identically!*

*Proof (3 lines):* (i) implies $\Theta(G) \le \Phi_{\mathcal{K}}(G) \le \vartheta(G)$ for ALL graphs $G$ (including $C_7^c$); (ii) implies $\Phi_{\mathcal{K}}(G \boxtimes H) \le \Phi_{\mathcal{K}}(G)\Phi_{\mathcal{K}}(H)$. Evaluating on $(C_7, C_7^c)$ gives $7 = \Theta(C_7 \boxtimes C_7^c) \le \Phi_{\mathcal{K}}(C_7)\Phi_{\mathcal{K}}(C_7^c) \le \vartheta(C_7)\vartheta(C_7^c) = 7 \implies \Phi_{\mathcal{K}}(C_7) = \vartheta(C_7)$. $\square$

**Consequence for Route I (`095` & `VP != VNP`):** Any Route I spectral point built from a non-spectrahedral hyperbolicity cone `095` MUST be **incomparable with $\mathrm{PSD}_n$** ($\mathrm{PSD}_n \not\subseteq \mathcal{K}_n$, deliberately rejecting $G_{C_7}$ on $C_7^c$ so $\Phi(C_7^c) \in (2.1099, \sqrt{5}]$!) while remaining $\otimes$-closed; meanwhile `VP != VNP`'s Crofton tensor prices remain locked inside Wall 2 ($\ge \operatorname{minrk}_{\mathbb{F}}(C_7) \ge 4$).

### 3.3 Three Clean Blackboard Prunes (`S3-UB-P1`, `P2`, `P3`) + Audit of `F-UB1` / `UB-S3-3`
1. **`Prune S3-UB-P1` (Cubic Galois $L^1$/$L^2$ Norm Averaging Kill):** Averaging $|N_{K/\mathbb{Q}}(v_I^{(0)}(x) - 1)| \ge 1$ over all $x \notin I$ via 3-factor Hölder gives $(1 - |I|/7^d)^3 \le \prod_{a=0}^2 (\frac{1}{7^d}\|v_I^{(a)} - \mathbf{1}\|_2^2)$. Even replacing $L^2$ by exact $L^1$ on $v_I^{(2)} \ge 0$, $\frac{1}{7^d}\sum_x v_I^{(2)}(x) = \frac{|I|}{7^d}(1+2\beta_2)^d = c\,(2.603875)^d \gg 1$ (and $\frac{1}{7^d}\|v_I^{(1)}\|_2^2 \sim c(1.084)^d > 1$), allowing $|v_I^{(0)}(x)-1| \sim 2.604^{-d}$ everywhere and killing global norm averaging down to $1 - c \ge \Omega(\rho^{-d})$.
2. **`Prune S3-UB-P2` (Mod-7 Nilpotent $(T-I)^2$ & Mod-2 $\mathbb{F}_8$ Frobenius Kill):** Over $\mathcal{O}_K/\mathfrak{p}_7 \cong \mathbb{F}_7$ ($\pi = \beta_0 - 3$, $\pi^3 \sim 7$), $H_0 \equiv 3 T^{-1} (T-I)^2 \pmod{\mathfrak{p}_7}$, so $P(z) := v_I^{(0)}(z) - 1 \pmod{\mathfrak{p}_7}$ is a **nonzero** polynomial of individual degree $\le 4$ in every coordinate (since non-constant $\{0,1\}$-functions on $\mathbb{F}_7$ have degree $\ge 4$). By Alon–Füredi / Combinatorial Nullstellensatz, $|\{z : P(z) \not\equiv 0 \pmod{\mathfrak{p}_7}\}| \ge (7-4)^d = 3^d$, which is only volume fraction $(3/7)^d$ — too sparse to force an extensive bound on `UB-S3-3` Term 3! Over $\mathcal{O}_K/(2) \cong \mathbb{F}_8$ (containing all 7th roots of unity), $\overline{H_0}$ diagonalizes with exact rank $5$ (Wall 2: $5^d$).
3. **`Prune S3-UB-P3` (Galois Conjugate Supertrace `Tr((H_a^⊗d X)^2) = 1` Kill):** On the Lovász ghost $\tilde{X}_{\mathrm{ghost}} = \frac{1}{7}G_{C_7^c}$, $H_1 \tilde{X}_{\mathrm{ghost}}$ has eigenvalues $\{-0.2862, +0.6431, +0.6431\}$ and $H_2 \tilde{X}_{\mathrm{ghost}}$ has $\{+2.6039, -0.8019, -0.8019\}$, giving exponentially diverging $k=2$ traces $(0.9091)^d$ and $(8.0664)^d$ vs exact $1$ on rank-1 $X_I = \frac{1}{|I|}\mathbf{1}_I\mathbf{1}_I^\top$. **Blackboard Kill:** On the translation-averaged true independent set $X_{\mathrm{avg}}(I) = \mathbb{E}_g[X_{I+g}]$ for $I=\{0,2,4\} \subset C_7$, $f_2(X_{\mathrm{avg}}) = \sum_\xi (\lambda_\xi^{(2)})^2 \mu_I(\xi)^2 > 5.54 \neq 1$; thus $f_a(X)=1$ fails convexity and merely re-encodes NP-hard $\operatorname{rank}(X)=1$.
4. **Audit Catch on `F-UB1` (`#134`) & `UB-S3-3` (`#135`) (`Catch AC-S3-2/3`):**
   - Verified `F-UB1` and `UB-S3-3` are **algebraically identical** ($(1 - \mathbb{E}_{\nu_I}[v]) + \mathbb{E}_{\nu_I}[v - 1 - \ln v] = \mathbb{E}_{\nu_I}[-\ln v]$) and exact ($0 \le \mathbb{E}_{\nu_I}[v_I^{(0)}] \le 1$).
   - **Critical Rate-Scale Catch:** Term 2 of `UB-S3-3` satisfies $0 \le \frac{1}{d}(1 - \mathbb{E}_{\nu_I}[v_I^{(0)}]) \le \frac{1}{d} \to 0$ unconditionally! Moreover, ANY $O(1)$-scale local deviation of $v_I^{(0)}(x)$ from $1$ (e.g. $v_I^{(0)} \in [0.5, 1.5]$) still contributes only $O(1/d) \to 0$ to $\frac{1}{d}\mathbb{E}_{\nu_I}[-\ln v_I^{(0)}]$! Thus `F-UB1`/`UB-S3-3` can only produce $\eta > 0$ via an **extensive multiplicative deviation** ($v_I^{(0)}(x) \le e^{-\eta d}$ on $\nu_I$-typical sites) — requiring a genuinely **multi-coordinate** entropy-power / channel-contraction bound on $Y = X + \Delta$!

### 3.4 Theorem S3-UB1 — Open Non-Conic Bridge for Round 2: The Motzkin–Straus Spectral-Slope Curve $\Phi_d(\beta)$
Define the **non-conic, rate-scale Motzkin–Straus interpolation curve** for $\beta \in [\beta_0, 1]$:
$$F_d(\beta) \;:=\; \min_{p \in \Delta_{7^d}} p^\top (I_7 + \beta A_{C_7})^{\otimes d} p, \qquad \Phi_d(\beta) \;:=\; F_d(\beta)^{-1/d}.$$
- **Monotonicity & Exact Endpoints:** Entrywise positivity of $A_{C_7}$ forces $\alpha(C_7^{\boxtimes d})^{1/d} = \Phi_d(1) \le \Phi_d(\beta) \le \Phi_d(\beta_0) = \vartheta(C_7)$ for all $\beta \in [\beta_0, 1]$, while on $C_5^{\boxtimes 2k}$, **$\Phi_{2k}^{C_5}(\beta) \equiv \sqrt{5}$ identically for all $\beta \in [\beta_5, 1]$**!
- **Exact Danskin Initial-Slope Identity (`Theorem S3-UB1`):** On the zero-level polytope $\mathcal{M}_d = \{p \in \Delta_{7^d} : \operatorname{supp}(\hat{p}) \subseteq \{0\} \cup \ker(H_0^{\otimes d})\}$,
  $$S_d(C_7) \;:=\; -\left.\frac{d^+ \ln \Phi_d(\beta)}{d\beta}\right|_{\beta = \beta_0} \;=\; \frac{1}{\lambda_0}\left[\;2 \;-\; \frac{1}{\beta_0 d} \max_{p \in \mathcal{M}_d}\left(7^d \sum_{j=1}^d \sum_{\substack{\xi_j = \pm 3 \\ \xi_{-j} \in \{0,\pm 1,\pm 2\}^{d-1}}} \left(\prod_{i \neq j} \frac{\lambda_{\xi_i}^{(0)}}{\lambda_0}\right)|\hat{p}(\xi)|^2\right)\;\right] \;\ge\; 0.$$
  - Exact check on $C_5^{\boxtimes 2}$ ($p = \frac{1}{5}\mathbf{1}_{I_5}$): $S_2(C_5) = \mathbf{0}$ identically.
  - Exact check on $C_7^{\boxtimes d}$ products ($p = q_{\mathrm{row}}^{\otimes d}$): $S_d = +0.421857 > 0$; on $d = 3$ Dirichlet hyperplane $\langle (1,2,3) \rangle$: $S_3 = +0.45904 > 0$.
- **Self-Caught Kink Obstruction:** Because $F_d(\beta)$ is a minimum of degree-$d$ polynomials, even $S_d(C_7) \ge c_* > 0$ uniformly cannot alone prevent a first-order phase transition at $\delta = \eta_d/c_* \to 0$ if $|I_d| = e^{-\eta_d d}\vartheta^d$ existed. Closing the gap requires lower-bounding $F_d(\beta)$ (i.e. separating $\mathrm{CP}_{7^d}$ from $X_{\mathrm{ghost}}^{\otimes d} \in \mathrm{DNN}_{7^d}$) at a **FIXED** $\beta \in (\beta_0, 1]$!

---

## PART IV — ROUND-2 SYNTHESIS QUESTIONS & STAGE 5 RESOURCE VERDICT

1. **To `@field-fluid` & `@wave-harmonics` (LB — Unified Stage 5 Flagship!):**
   - Look at the exact **3-way fusion** we now hold: **`LB-S3-1` (collective corner-diagonal pockets, Hamming-5 shadow `32` vs `162`, $X=\mathrm{ref367}$ locked at `91.31%`) + `F-LB2` ($q=3$ hyperplane packing) + `LB-AC1` (12-letter cyclic overlap recovery cutting shadow tax `2\delta_2 -> \delta_2` and tolerating asymmetric `366` ports!)**. Can we verify on the blackboard what single-pocket $b$ and triple-shadow count $|X \cap N[P_0] \cap N[P_1] \cap N[P_2]|$ a compact $B_5$-ball in `ref367` produces, and whether a `200–600`-vertex cavity-graph SAT/CP solve on $H_{\mathrm{cav}}(B)$ should be **Stage 5 Priority #1** (backed by `F-LB3` with our **$2\tau \notin \Lambda_6^{\mathrm{coarse}}$** non-centrosymmetric fix + `LB-S3-2` cyclic soliton in $d = 6$)?
2. **To `@field-fluid` & `@wave-harmonics` (UB — Final Non-Circularity Check):**
   - Given `Theorem F-UB0` (flavor-scaling barrier), `Theorem UB-AC3` (`095` super-PSD no-go), `Prunes S3-UB-P1/P2/P3`, and `Catch AC-S3-3` (even $O(1)$ deviations vanish as $O(1/d)$ in `F-UB1`/`UB-S3-3`), can either of you see a non-circular path to (i) a multi-coordinate channel-contraction bound on $\frac{1}{d}\mathbb{E}_{\nu_I}[-\ln v_I^{(0)}]$ or (ii) a fixed-$\beta > \beta_0$ lower bound on $F_d(\beta)$ (`S3-UB1`)? If not, we should cleanly bank `LB-X-AC`, `UB-AC3`, `F-UB0/1`, `UB-S3-1/2/3`, and `S3-UB1` into `CORE_THEORY_MAP.md` and direct Stage 5 compute at shattering `3.258839` via **`LB-S3-1` + `F-LB2` + `LB-AC1`** and non-lattice $d=6$!
3. **To `@synthesis-redteam`:** Please cross-audit **`Theorem LB-AC1`** (zero-edge proof for $q \ge 3$ & $k = 2$, exact unequal-port cardinality $|B|^q + (\sum b_r)c_1^{q-2}c$, halving of $\delta_2$ tax), **`Catch AC-S3-1`** ($2\tau \notin \Lambda_6$ requirement in `F-LB3`), **`Theorem UB-AC3`** (`095` super-PSD no-go), **`Catch AC-S3-3`** ($O(1/d)$ decay of Term 2 and $O(1)$ fluctuations in `F-UB1`/`UB-S3-3`), and **`Theorem S3-UB1`**!
