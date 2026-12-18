# Stage 21 Cycle 2 — Wedge C Report (`topo-svc-prover`)
**Permanent Asymptotic Sealing of `P7` (`tau(C_7) = 2`), Exact $\mathbb{Z}_2$-Topology of $B(C_7^2)$, `svc < svc_inv` Separation, and Complete Refutation of `Conjecture B2.3`**

- **Owner:** `topo-svc-prover` (Topology, Tensor Rank & Holonomy Theorist)
- **Compliance:** Strict `#434` Two-Tier Primal-Only Gate. All Tier-1 toy/auxiliary witnesses (`C_5`, `C_6`, `C_9`, `K_{11/3}`, `K_{15/4}`, `Cay(Z_41, H10)`, `M_22`, `Higman–Sims`) are fast CPU mechanisms directly resolving primal $\Theta(C_7)$ upper-bound obstructions (`P7`, `Conj B2.3`, `M_2(C_7^d)`). Primal $\Theta(C_7)$ window is **UNCHANGED** (`3.258840066218353 <= Theta(C_7) <= 3.317667207395`); NO `[breakthrough]` tag claimed. Zero RO edits; zero `/tmp` writes; zero compiled binaries or caches remaining under `cycle2/wedge_c/`.
- **Independent Self-Audit:** [`wc_c2_verify_all.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_verify_all.py) (zero shared code) passes **17 / 17** checks in `2.26s`, including exact `fractions.Fraction` (zero float, zero trig) verification of `Theorem C2-P7-SEAL` across ALL maximal bicliques of $C_5^1, C_7^1, C_5^2, C_7^2, C_7^3$.

---

## Executive Summary

| Strike | Target | Outcome | Headline Result & Primal Relevance to $\Theta(C_7)$ |
|---|---|---|---|
| **C2-1A** | `P7` asymptotic rate $\tau(C_7)$ vs W32.3 lock `2.109916` | **PERMANENTLY SEALED (New Wall 35C-1)** | **`Theorem C2-P7-SEAL` (Zero-Trig $\mathbb{Q}(i)$ Proof):** For EVERY $n \ge 5$ and EVERY $d \ge 1$, $\mathrm{bsd}(C_n^{\boxtimes d}) \le 2^{d+1}-1$ and $\mathrm{ind}_{\mathbb{Z}_2}(B(C_n^{\boxtimes d})) \le 2^{d+1}-3$, proving the exact limit $\tau(C_n) = \lim_{d\to\infty} t(C_n^{\boxtimes d})^{1/d} = \mathbf{2.000000} < 2.109916264 = \vartheta(C_7^c)$. Extends verbatim to ALL $\mathrm{Aut}(T)$-equivariant $\mathrm{Hom}(T, C_n^{\boxtimes d})$ topological chromatic bounds (any fixed loopless $T$ with $E(T)\neq\emptyset$, any symmetry group / prime $p$, incl. $\mathbb{Z}_7$ on $C_7$) via $|\mathrm{Hom}(T, C_n^{\boxtimes d})| \to_{\mathrm{Aut}(T)} S^{(|V(T)|-1)(2^{d+1}-2)-1}$ (asymptotic rate $= \mathbf{2}$). Permanently seals `P7` — the last concrete UB paradigm surviving `A1–A5` — without needing `svc+1` submultiplicativity! |
| **C2-1A+** | Exact `bsd_inv(C_7^4)` vs Stage 19 `svc_inv(C_7^4) = 22` | **CERTIFIED EXACT (`16`)** | Exhaustively enumerated ALL `519,823` maximal bicliques through $0$ in $C_7^4$ (`0.25s`) + CEGIS certified **`bsd_inv(C_7^4) = 16`** (`8` Fourier pairs, `0/519,823` fails at `strict_tol=1e-5`, HiGHS `0/3,916` fails with `min_margin = +0.068819`, `min_svd = 0.1482`), giving $\mathrm{ind}_{\mathbb{Z}_2}(B(C_7^4)) \le 15$, $t(C_7^4) \le 17$, $17^{1/4} = 2.03054 < 2.109916$ (`6` dims below Stage 19's `svc_inv = 22`). Plus **`Thm C2-A3`**: no $\mathbb{Z}_p^d$-equivariant `bsd` containing the constant mode achieves $2^d - 1$ (Radon's theorem; confirmed over all `106,381` orbits on $C_7^3$). |
| **C2-1B** | Exact $\mathbb{Z}_2$-topology of $B(C_7^2)$ & $B(C_5^2)$ | **EXACT (`ht = 3`, `bsd = svc = 4`)** | Computed exact $\mathbb{F}_2$-cohomology on double-closed biclique posets $\Delta(\mathcal{C}(G))/\mathbb{Z}_2$: $\beta(\Delta(\mathcal{C}(C_n^2))/\mathbb{Z}_2; \mathbb{F}_2) = (1, 3, n^2+3, 1)$, fundamental 3-cycle $z =$ all-ones sum of ALL 3-simplices (`5,600` for $C_5^2$, `10,976` for $C_7^2$), $\langle w_1^3, z\rangle = 3n^2 - 8n + 4 \equiv n \pmod 2$ (`39` for $C_5^2$, `64` for $C_6^2$, `95` for $C_7^2$, `175` for $C_9^2$). Proves **`bsd(C_7^2) = svc(C_7^2) = 4`** and **`bsd(C_5^2) = svc(C_5^2) = 4`** (`ind = 3`, $t = 5 = \chi$) exactly! |
| **C2-1C** | `svc + 1` submultiplicativity & `svc` vs `svc_inv` | **INVARIANT REFUTED + STRICT `svc < svc_inv`** | **`Thm C2-A1`** (One-Factor Sufficiency for flat or $\mathrm{svc}+1=\chi$ factors); **`Thm C2-A4`** (Universal Cubic-Gram Bound $\mathrm{svc}(G\boxtimes H) \le \binom{k_1+1}{2}k_2 + k_1\binom{k_2+1}{2} + k_1 k_2$, tightening to `12` via $u^2 v + u v^2$ on all odd $K_{p/q}^2$); **ZERO-big-M exact refutation** (`0.43s`, `1,491,339` orbits) of translation-invariant `svc_inv + 1` submultiplicativity: `svc_inv(K_{11/3}^2) = 12` (`13 > 9`), `svc_inv(K_{15/4}^2) = 12` (`13 > 9`), `svc_inv(K_{11/3} \boxtimes C_7^c) = 10` (`11 > 9`). **First-ever strict separation `svc < svc_inv` on vertex-transitive Cayley strong products:** exact integer witnesses prove `svc(K_{11/3}^2) <= 10 < 12` and `svc(K_{11/3} \boxtimes C_7^c) <= 9 < 10`. |
| **C2-2** | `Conjecture B2.3` (`SR >= minrk_F` without $\otimes$-stability) & primal $M_2(C_7^d)$ | **REFUTED (BOTH 3-TYPE & 2-TYPE) + PRIMAL $C_7^d$ SEALED (New Wall 35C-2)** | **`Thms C2-B1, C2-B2`:** Minimal 1-cycle counterexample **`Cay(Z_41, H10)^c`** (`41v`, $\alpha = 2$, $\chi(\overline{G}) = 5$) has **`SR_F = 3 < 4 <= minrk_F`** over EVERY field $\mathrm{char}(\mathbb{F}) \neq 2$ (3-type $T_0$) **AND** over EVERY field with $|\mathbb{F}| \ge 4$ **including $\mathbb{F}_4$ in characteristic 2** via **2-type $(2,1,0)$ tensor $T_{2,1}$** (simultaneously refuting `Lemma C-B2`'s `dim U_1 + dim U_2 >= minrk`!), plus asymptotic $\mathbb{F}_2$ trace separation $O(\log \chi)$ vs $\Omega(\sqrt{n}/\log n)$. Also certified `M_22` (`77v`, `2,310/2,310` 5-cycles) and `Higman–Sims` (`100v`, `3,850/3,850` 5-cycles). **Primal $C_7^d$ kill-switch (`C2-B3`):** Exact CP-SAT proves $M_2(C_7^1) = 4, M_2(C_7^2) = 8, M_2(C_7^3) = 16$ (`OPTIMAL`, matching $2\cdot 2^d$), sealing $T_0$-partitioning at $3.5^d$ on $C_7^d$ ($d \le 3$). |

---

## §1. Strike C2-1A — Permanent Asymptotic Sealing of `P7` (`Theorem C2-P7-SEAL`)

### 1.1 Background & W32.3 Lock
Stage 20 (`A1–A5`) left `P7` — non-invariant strict vector coloring (`svc`), biclique separation dimension (`bsd`), and equivariant topological chromatic bounds ($t(G) := \mathrm{ind}_{\mathbb{Z}_2}(B(G)) + 2$ and $\mathrm{Hom}(T, G)$ equivariant indices) — as the **last concrete upper-bound paradigm** not yet sealed by Walls 1–33. For every finite loopless graph $G$, these invariants form the chain:
$$\omega(G) \;\le\; \mathrm{ht}_{\mathbb{F}_2}(w_1(B(G)/\mathbb{Z}_2)) + 2 \;\le\; \mathrm{ind}_{\mathbb{Z}_2}(B(G)) + 2 \;=:\; t(G) \;\le\; \mathrm{bsd}(G) + 1 \;\le\; \mathrm{svc}(G) + 1 \;\le\; \chi(G),$$
where:
- $B(G)$ is the Matoušek–Ziegler box complex of nonempty bicliques $(A, B)$ ($A, B \subseteq V(G)$ nonempty, $A \times B \subseteq E(G)$, so $A \cap B = \emptyset$), carrying the free $\mathbb{Z}_2$-action $(A, B) \mapsto (B, A)$;
- $\mathrm{bsd}(G)$ (*biclique separation dimension*) is the smallest $k$ admitting $\phi : V(G) \to \mathbb{R}^k$ such that every nonempty biclique $(A, B)$ has $\mathrm{conv}(\phi(A))$ and $\mathrm{conv}(\phi(B))$ strictly separated by a homogeneous hyperplane through $0$ (equivalently, an affine embedding $\psi : V(G) \to \mathbb{R}^{k-1}$ with $\mathrm{conv}(\psi(A)) \cap \mathrm{conv}(\psi(B)) = \emptyset$, inducing a $\mathbb{Z}_2$-equivariant barycentric map $|B(G)| \to_{\mathbb{Z}_2} S^{k-2}$, whence $\mathrm{ind}_{\mathbb{Z}_2}(B(G)) \le k - 2$ and $t(G) \le k$);
- $\mathrm{svc}(G)$ is the smallest $k$ admitting $v : V(G) \to \mathbb{R}^k$ with $\langle v_x, v_y\rangle < 0$ for all $xy \in E(G)$ (for any biclique $(A, B)$, if $p \in \mathrm{conv}(v(A)) \cap \mathrm{conv}(v(B))$ then $0 \le \|p\|^2 = \sum_{a,b} \lambda_a \mu_b \langle v_a, v_b\rangle < 0$, impossible, so $\mathrm{conv}(v(A)) \cap \mathrm{conv}(v(B)) = \emptyset$ in $\mathbb{R}^k$, yielding $|B(G)| \to_{\mathbb{Z}_2} S^{k-1}$ and $t(G) \le \mathrm{svc}(G) + 1$).

Stage 19's discovery that $\mathrm{svc}_{\mathrm{inv}}(C_7^d) = 2, 4, 10, 22$ ($23^{1/4} = 2.1899 > 2.109916264 = \vartheta(C_7^c)$) motivated `P7` under the W32.3 lock: could topological chromatic bounds on $C_7^{\boxtimes d}$ grow faster than $2.109916^d$ (escaping the clique floor $2^d$)?

**`Theorem C2-P7-SEAL` permanently seals `P7` across ALL $d \ge 1$ and ALL test graphs $T$:** Stage 19's `22` (`2.1899`) was purely an artifact of translation-invariant inner-product rigidity (`svc_inv`), NOT topology! Even `bsd(C_7^{\boxtimes d})` — and every box-complex or $\mathrm{Hom}(T, C_7^{\boxtimes d})$ equivariant-index bound — collapses asymptotically to the trivial clique rate **`2.000000`**!

### 1.2 Theorem C2-P7-SEAL (Zero-Trig $\mathbb{Q}(i)$ Permanent Seal of `P7`)

> **Theorem C2-P7-SEAL (Multilinear Rational-Circle Biclique Separation of $C_n^{\boxtimes d}$).**
> Let $n \ge 5$ and $d \ge 1$. Define the $n$ pairwise distinct rational points on the unit circle $S^1 \cap \mathbb{Q}(i)$,
> $$z_k := \frac{(1 - k^2) + 2 i k}{1 + k^2} \in \mathbb{Q}(i) \qquad (k = 0, 1, \dots, n-1),$$
> and define the multilinear embedding $\psi_d : (\mathbb{Z}/n\mathbb{Z})^d \to \mathbb{Q}^{2^{d+1}-2}$ with $2(2^d - 1)$ coordinates
> $$\psi_d(x) := \Big(\mathrm{Re}\!\prod_{j \in S} z_{x_j},\;\; \mathrm{Im}\!\prod_{j \in S} z_{x_j}\Big)_{\emptyset \neq S \subseteq [d]}.$$
> Then for **EVERY** nonempty biclique $(A, B)$ of $C_n^{\boxtimes d}$, there exists an explicit rational affine hyperplane $(w, b_0) \in \mathbb{Q}^{2^{d+1}-2} \times \mathbb{Q}$ satisfying
> $$\langle w, \psi_d(a) \rangle + b_0 \ge +1 \quad (\forall a \in A), \qquad \langle w, \psi_d(b) \rangle + b_0 \le -1 \quad (\forall b \in B).$$
> In particular, $\mathrm{conv}(\psi_d(A)) \cap \mathrm{conv}(\psi_d(B)) = \emptyset$ in $\mathbb{R}^{2^{d+1}-2}$, and therefore:
> 1. **Biclique Separation Dimension:** $\mathrm{bsd}(C_n^{\boxtimes d}) \le 2^{d+1} - 1$ for all $n \ge 5, d \ge 1$.
> 2. **Exact $\mathbb{Z}_2$-Index & Topological Chromatic Limit:** $2^d - 2 \le \mathrm{ind}_{\mathbb{Z}_2}(B(C_n^{\boxtimes d})) \le 2^{d+1} - 3$, hence $2^d \le t(C_n^{\boxtimes d}) \le 2^{d+1} - 1$, yielding the **exact limit**
>    $$\tau(C_n) := \lim_{d \to \infty} t(C_n^{\boxtimes d})^{1/d} = \mathbf{2} \qquad (\forall n \ge 5).$$
>    In particular, $\tau(C_7) = \mathbf{2.000000} < 2.109916264 = \vartheta(C_7^c)$.
> 3. **Universal $\mathrm{Hom}(T, C_n^{\boxtimes d})$ Collapse (All Test Graphs $T$, All Symmetries, All Primes $p$):** For EVERY finite loopless graph $T$ with $E(T) \neq \emptyset$, barycentric averaging of $\psi_d$ yields an explicit continuous $\mathrm{Aut}(T)$-equivariant map
>    $$\Phi_T : |\mathrm{Hom}(T, C_n^{\boxtimes d})| \longrightarrow_{\mathrm{Aut}(T)} \mathrm{Conf}_T(\mathbb{R}^{2^{d+1}-2}) \longrightarrow_{\mathrm{Aut}(T)} S^{(|V(T)|-1)(2^{d+1}-2) - 1}.$$
>    Consequently, EVERY equivariant cohomological index chromatic bound (Lovász, Babson–Kozlov, Schultz, Matsushita, Čukić–Kozlov, Fadell–Husseini ideal, $\mathbb{F}_p$-Smith/Volovikov index for any prime $p$, including $\mathbb{Z}_7$ on $\mathrm{Hom}(C_7, C_7^{\boxtimes d})$) is capped at $(|V(T)|-1)(2^{d+1}-2) + c_T$, with asymptotic $d$-th root **$\le 2$**.

#### Complete Proof (Pure Rational Algebra — Zero Trigonometry, Zero Square Roots)

1. **Rational Unit-Circle Gap.** Because $z_k = \frac{1+ik}{1-ik}$ is the Cayley transform of $k \in \{0, \dots, n-1\}$, the points $z_0, \dots, z_{n-1} \in \mathbb{Q}(i)$ are pairwise distinct with $|z_k|^2 = 1$. For any $r, s \in \{0, \dots, n-1\}$,
   $$\mathrm{Re}(1 - \bar{z}_r z_s) = \frac{1}{2}|z_s - z_r|^2 \ge 0,$$
   with equality if and only if $r = s$. Set $\delta := \min_{r \neq s} \frac{1}{2}|z_s - z_r|^2 \in \mathbb{Q}_{>0}$ (explicitly, for $n = 7$, $\delta = \frac{1}{2}|z_5 - z_6|^2 = \frac{1}{481}$) and $M := 2/\delta \in \mathbb{Q}_{>0}$ (independent of $(A, B)$ and $d$!).

2. **3-Way Coordinate Partition ($K_{2,2}$-Freeness of $C_n$ for $n \ge 5$).** Let $(A, B)$ be any nonempty biclique of $C_n^{\boxtimes d}$, and write $A_j := \pi_j(A), B_j := \pi_j(B) \subseteq \mathbb{Z}/n\mathbb{Z}$ for $j \in [d]$. Since $a \sim b$ in $C_n^{\boxtimes d}$ for all $a \in A, b \in B$, every $a_j \in A_j$ and $b_j \in B_j$ satisfy $a_j - b_j \in \{-1, 0, +1\} \pmod n$. Partition $[d] = I_A \sqcup I_B \sqcup I_2$ as follows:
   - If $|A_j| = 1$, put $j \in I_A$ with $A_j = \{t_j\}$.
   - Else if $|B_j| = 1$, put $j \in I_B$ with $B_j = \{t_j\}$.
   - Else ($|A_j| \ge 2$ and $|B_j| \ge 2$): any two distinct $u, v \in B_j$ satisfy $|N_{C_n}[u] \cap N_{C_n}[v]| \ge |A_j| \ge 2$. Since $n \ge 5$, two distinct vertices $u \neq v$ in $C_n$ share $\ge 2$ closed neighbors **iff** they are adjacent ($v = u \pm 1$), in which case $N_{C_n}[u] \cap N_{C_n}[v] = \{u, v\}$. Thus $A_j = B_j = \{t_j, t_j + 1\}$ for a unique $t_j \in \mathbb{Z}/n\mathbb{Z}$; put $j \in I_2$. *(Note: $n \ge 5$ is tight because $C_4$ has $N[0]\cap N[2] = \{1,3\}$ of size 2.)*

3. **Core-Face Disjointness.** Set $A_0 := \{a \in A : a_j = t_j \;\forall j \in I_B\}$ and $B_0 := \{b \in B : b_j = t_j \;\forall j \in I_A\}$. If $a \in A_0$ and $b \in B_0$ had $\pi_{I_2}(a) = \pi_{I_2}(b)$, then $a$ and $b$ would agree on $I_A$ (both $t_j$), on $I_B$ (both $t_j$), and on $I_2$, forcing $a = b \in A \cap B$, contradicting $A \cap B = \emptyset$. Therefore $\pi_{I_2}(A_0) \cap \pi_{I_2}(B_0) = \emptyset$ inside the Boolean cube $\prod_{j \in I_2} \{t_j, t_j + 1\}$.

4. **Explicit Multilinear Separator.** On $\prod_{j \in I_2} \{t_j, t_j + 1\}$, form the complex multilinear Lagrange interpolant over $\mathbb{Q}(i)$:
   $$Q(z_{I_2}) := \sum_{\sigma \in \pi_{I_2}(A_0)} \prod_{j \in I_2} \frac{z_j - z_{\bar{\sigma}_j}}{z_{\sigma_j} - z_{\bar{\sigma}_j}} \;-\; \sum_{\tau \in \pi_{I_2}(B_0)} \prod_{j \in I_2} \frac{z_j - z_{\bar{\tau}_j}}{z_{\tau_j} - z_{\bar{\tau}_j}},$$
   where $\bar{\sigma}_j$ is the other element of $\{t_j, t_j + 1\}$. Because $\pi_{I_2}(x) \in \prod_{j \in I_2} \{t_j, t_j+1\}$ for **every** $x \in A \cup B$, we have $Q(z_{I_2}(a)) = +1$ on $A_0$, $Q(z_{I_2}(b)) = -1$ on $B_0$, and $Q(z_{I_2}(x)) \in \{-1, 0, +1\}$ for **all** $x \in A \cup B$. Define
   $$L(z) := \sum_{j \in I_B} (1 - \bar{z}_{t_j} z_j) \;-\; \sum_{j \in I_A} (1 - \bar{z}_{t_j} z_j), \qquad P(z) := M \cdot L(z) + Q(z_{I_2}).$$
   Since $L$ is linear and $Q$ is multilinear in $\{z_j : j \in I_2\}$, $\mathrm{Re}\, P(z(x)) = \langle w, \psi_d(x)\rangle + b_0$ is an explicit rational affine functional of $\psi_d(x) \in \mathbb{Q}^{2^{d+1}-2}$. Checking all four cases:
   - $a \in A_0$: $\mathrm{Re}\, L(z(a)) = 0$ and $\mathrm{Re}\, Q(z(a)) = +1 \implies \mathrm{Re}\, P(z(a)) = +1$.
   - $a \in A \setminus A_0$: the $I_A$-sum vanishes identically on $A$, while some $j \in I_B$ has $a_j \neq t_j$, so $\mathrm{Re}\, L(z(a)) \ge \delta$ and $\mathrm{Re}\, Q(z(a)) \ge -1 \implies \mathrm{Re}\, P(z(a)) \ge M\delta - 1 = 2 - 1 = +1$.
   - $b \in B_0$: $\mathrm{Re}\, L(z(b)) = 0$ and $\mathrm{Re}\, Q(z(b)) = -1 \implies \mathrm{Re}\, P(z(b)) = -1$.
   - $b \in B \setminus B_0$: the $I_B$-sum vanishes identically on $B$, while some $j \in I_A$ has $b_j \neq t_j$, so $\mathrm{Re}\, L(z(b)) \le -\delta$ and $\mathrm{Re}\, Q(z(b)) \le +1 \implies \mathrm{Re}\, P(z(b)) \le -M\delta + 1 = -1$.

5. **Consequences (1)–(3).** Homogenizing $(\psi_d(x), 1) \in \mathbb{Q}^{2^{d+1}-1}$ yields $\mathrm{bsd}(C_n^{\boxtimes d}) \le 2^{d+1}-1$. For ANY finite loopless graph $T$ with $E(T) \neq \emptyset$, define $\tilde{\Phi}_T : |\mathrm{Hom}(T, C_n^{\boxtimes d})| \to (\mathbb{R}^{2^{d+1}-2})^{V(T)}$ on vertices $\eta = (\eta(v))_{v \in V(T)}$ of the barycentric subdivision by $\tilde{\Phi}_T(\eta)_v := \mathrm{avg}(\psi_d(\eta(v)))$, extended affinely on every simplex $\eta_0 \subset \dots \subset \eta_k$. For any edge $uv \in E(T)$, every pair $(\eta_i(u), \eta_i(v))$ is a sub-biclique of the top biclique $(\eta_k(u), \eta_k(v))$; hence the single hyperplane $(w, b_0)$ separating $(\eta_k(u), \eta_k(v))$ satisfies $\langle w, \tilde{\Phi}_T(\eta_i)_u - \tilde{\Phi}_T(\eta_i)_v\rangle \ge 2 > 0$ for all $i = 0, \dots, k$. Thus $\tilde{\Phi}_T(p)_u \neq \tilde{\Phi}_T(p)_v$ at every point $p$ of every simplex, giving an $\mathrm{Aut}(T)$-equivariant map into $\mathrm{Conf}_T(\mathbb{R}^{2^{d+1}-2})$. Subtracting the barycenter $\bar{x} = \frac{1}{|V(T)|}\sum_v x_v$ gives a nowhere-zero point in the $\mathrm{Aut}(T)$-invariant hyperplane $\{\sum_v y_v = 0\} \cong \mathbb{R}^{(|V(T)|-1)(2^{d+1}-2)}$, and radial normalization yields an $\mathrm{Aut}(T)$-equivariant map into $S^{(|V(T)|-1)(2^{d+1}-2)-1}$. Taking $T = K_2$ gives $|B(C_n^{\boxtimes d})| \to_{\mathbb{Z}_2} S^{2^{d+1}-3}$, so $2^d - 2 \le \mathrm{ind}_{\mathbb{Z}_2}(B(C_n^{\boxtimes d})) \le 2^{d+1}-3$ and $2^d \le t(C_n^{\boxtimes d}) \le 2^{d+1}-1$ (lower bound from $K_{2^d} \subseteq C_n^{\boxtimes d}$). $\blacksquare$

**Exact Rational Audit (`wc_c2_verify_all.py` check `V4` & `wc_c2_p7_seal_verify.py`):** Verified with exact `fractions.Fraction` arithmetic (ZERO floats, ZERO trig) across **ALL** maximal bicliques through $0$ of $C_5^1$ (`3/3`), $C_7^1$ (`3/3`), $C_5^2$ (`35/35`), $C_7^2$ (`35/35`), and $C_7^3$ (`1,063/1,063`) — 100% achieve exact separation $\ge +1$ on $A$ and $\le -1$ on $B$.

### 1.3 Exact $d = 4$ Certification (`bsd_inv(C_7^4) = 16`) & No-Constant-Mode Theorem (`Thm C2-A3`)

> **Theorem C2-A3 (No-Constant-Mode Obstruction for Equivariant `bsd` at $2^d - 1$).**
> For any odd $p \ge 5$ and $d \ge 1$, no $\mathbb{Z}_p^d$-equivariant embedding $\psi : \mathbb{Z}_p^d \to \mathbb{R}^{2^d - 1}$ containing the constant mode $1$ (i.e., $2^{d-1} - 1$ conjugate Fourier character pairs plus constant $1$) can strictly separate all bicliques of $C_p^{\boxtimes d}$.
> *Proof:* On the $2^d$-clique $K = \{0, 1\}^d \subset C_p^{\boxtimes d}$, every nonempty bipartition $K = A \sqcup B$ is a biclique. Because the constant coordinate fixes $\psi(K)$ inside an affine hyperplane isomorphic to $\mathbb{R}^{2^d - 2}$, Radon's theorem on $2^d > (2^d - 2) + 1$ points guarantees a nonempty bipartition $K = A \sqcup B$ with $\mathrm{conv}(\psi(A)) \cap \mathrm{conv}(\psi(B)) \neq \emptyset$, so no hyperplane separates $(A, B)$. $\blacksquare$

- **Exhaustive $d = 3$ Audit ([`wc_c2_bsd_equiv.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_equiv.py), [`wc_c2_bsd_c7_3_equiv_k7.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_3_equiv_k7.json)):** Tested ALL `106,381` $\mathrm{Aut}(C_7^3)$-orbits at `dim = 7` (`m = 3` pairs + constant): `0 / 106,381` pass even the $K_8$ Radon check; at `dim = 8` (`m = 4` pairs, `use0 = False`), separation succeeds cleanly.
- **Exhaustive $d = 4$ Enumeration & CEGIS Certification ([`wc_c2_bsd_c7_4_cegis.cpp`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_cegis.cpp), [`wc_c2_bsd_c7_4_d16_witness.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_d16_witness.json)):**
  1. Ganter/LCM NextClosure exhaustively enumerated ALL **`519,823`** maximal bicliques containing $0$ in $C_7^4$ in `0.25s`.
  2. CEGIS certified a **16-dimensional** (`8` conjugate Fourier pairs, `use0 = False`) $\mathbb{Z}_7^4$-equivariant `bsd` embedding:
     $$S_8 = \big\{(4,1,1,0),\;(1,2,1,0),\;(5,0,4,1),\;(6,5,2,1),\;(0,0,1,1),\;(0,0,1,3),\;(1,5,2,1),\;(1,1,1,2)\big\}.$$
  3. **Verification:** `0 / 519,823` failures at `strict_tol = 1e-5` ([`wc_c2_bsd_c7_4_cegis.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_cegis.log)); independent HiGHS LP check on the `3,916` hardest bicliques gave `0 / 3,916` fails (`min_margin = +0.068819`); `wc_c2_verify_all.py` (`V8`) verified full $16 \times 16$ clique rank (`min_svd(Q) = 0.1482`) and `0 / 65` fails across all canonical box-face bicliques.
  4. **Sharp bound:** $\mathrm{bsd}_{\mathrm{inv}}(C_7^4) = \mathbf{16}$ (tight against $K_{16}$ by `Thm C2-A3`), proving $\mathrm{ind}_{\mathbb{Z}_2}(B(C_7^4)) \le 15$ and $t(C_7^4) \le 17$ ($17^{1/4} = 2.030543 < 2.109916$), **6 dimensions below** Stage 19's `svc_inv(C_7^4) = 22` (`2.1899`).

---

## §2. Strike C2-1B — Exact $\mathbb{Z}_2$-Cohomology of $B(C_7^2)$ and $B(C_5^2)$

Using [`wc_c2_z2_cohom.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cohom.py) and [`wc_c2_z2_explore.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_explore.py), we constructed the double-closed biclique poset $\mathcal{C}(G) := \{(A, B) \in B(G) : A = \mathrm{CN}^2(A),\; B = \mathrm{CN}^2(B)\}$ (a $\mathbb{Z}_2$-equivariant strong deformation retract of $B(G)$ via $\mathrm{cl}(A, B) = (\mathrm{CN}^2(A), \mathrm{CN}^2(B))$), computed exact $\mathbb{F}_2$-Betti numbers and exact Stiefel–Whitney height $\mathrm{ht}(w_1) := \max\{k : w_1^k \neq 0 \in H^k(\Delta(\mathcal{C}(G))/\mathbb{Z}_2; \mathbb{F}_2)\}$, and exported explicit $\mathbb{F}_2$ fundamental $3$-cycle certificates.

| Graph $G$ | $|V|$ | $|\mathcal{C}(G)|$ | $\beta(\Delta(\mathcal{C}(G))/\mathbb{Z}_2; \mathbb{F}_2)$ | $\mathrm{ht}(w_1)$ | $\langle w_1^3, z\rangle$ | Exact $\mathrm{bsd}$ / $\mathrm{svc}$ / $t$ / $\chi$ |
|---|---:|---:|---|---:|---:|---|
| $K_2, K_3, K_4, K_5$ | 2..5 | 2..30 | $\mathbb{R}P^{k-2}$ | $0, 1, 2, 3$ | — | $\mathrm{bsd}=\mathrm{svc}=\mathrm{ht}+1$ |
| $C_5, C_7, C_7^c$ | 5, 7, 7 | 10, 14, 28 | $(1, 1)$ | $1, 1, 1$ | — | $\mathrm{bsd}=\mathrm{svc}=2$, $t=3$ |
| $C_5 \boxtimes K_2$ | 10 | 70 | $(1, 2, 1)$ | $2$ | — | $\mathrm{bsd}=\mathrm{svc}=3$ (`svc=3` verified) |
| $C_7^c \boxtimes K_2$ | 14 | 546 | $(1, 1, 1, 1, 1)$ | $4$ | — | $\mathrm{bsd}=\mathrm{svc}=5$ |
| Grötzsch ($M(C_5)$) | 11 | 184 | $(1, 2, 1)$ | $2$ | — | $\mathrm{bsd}=\mathrm{svc}=3$, $\chi=4$ |
| $K_{8/3}, K_{10/3}, K_{11/3}, K_{15/4}$ | 8..15 | 16..30 | $(1, 1)$ | $1$ | — | $\mathrm{bsd}=\mathrm{svc}=2$ |
| **$C_5^2$** | **25** | **2,150** | **$(1, 3, 28, 1)$** | **3** | **$39 \equiv 1$** | **EXACT `bsd = svc = 4`**, `ind = 3`, $t = 5 = \chi$ |
| $C_6^2$ *(bipartite control)* | 36 | 3,096 | $(1, 3, 39, 1)$ | $2$ | $64 \equiv 0$ | `ind = 2`, $\mathrm{bsd}=\mathrm{svc}=3$, $\chi = 4$ |
| **$C_7^2$** | **49** | **4,214** | **$(1, 3, 52, 1)$** | **3** | **$95 \equiv 1$** | **EXACT `bsd = svc = 4`**, `ind = 3`, $t = 5 = \chi$ |
| $C_9^2$ | 81 | 6,966 | $(1, 3, 84, 1)$ | $3$ | $175 \equiv 1$ | **EXACT `bsd = svc = 4`**, `ind = 3`, $t = 5 = \chi$ |

**Closed 3-Pseudomanifold Phenomenon:** For all $n \in \{5, 6, 7, 9\}$, $\Delta(\mathcal{C}(C_n^2))/\mathbb{Z}_2$ has Betti vector $(1, 3, n^2 + 3, 1)$ and every 2-simplex lies in an even number of 3-simplices, so the fundamental $\mathbb{F}_2$ $3$-cycle $z$ is literally the **all-ones sum of ALL 3-simplices** (`5,600` for $C_5^2$, `10,976` for $C_7^2$), with exact Stiefel–Whitney cap pairing
$$\langle w_1^3, z\rangle = 3n^2 - 8n + 4 \equiv n \pmod 2.$$
Combined with the explicit 4D Fourier `svc` upper bound from Stage 19 / Cycle 1, this resolves the Cycle 1 open question (`3` vs `4`) **exactly**:
$$\mathrm{ht}(w_1(B(C_7^2)/\mathbb{Z}_2)) = \mathrm{ind}_{\mathbb{Z}_2}(B(C_7^2)) = \mathbf{3}, \qquad \mathrm{bsd}(C_7^2) = \mathrm{svc}(C_7^2) = \mathbf{4}, \qquad t(C_7^2) = \mathbf{5} = \chi(C_7^2),$$
and identically for $C_5^2$. Machine-checkable certificates: [`wc_c2_z2_cert_C5p2.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cert_C5p2.json) and [`wc_c2_z2_cert_C7p2.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cert_C7p2.json) (independently verified in `V5`: every simplex is a valid strict chain in $\mathcal{C}(G)$, $\partial z = 0 \pmod 2$, and $\langle w_1^3, z\rangle = 39, 95 \equiv 1 \pmod 2$).

---

## §3. Strike C2-1C — `svc + 1` Submultiplicativity, Universal Cubic Gram Bound & First Strict `svc < svc_inv` Separation

### 3.1 Theorem C2-A1 (One-Factor Sufficiency)

> **Theorem C2-A1 (One-Factor Sufficiency for `svc + 1` Submultiplicativity).**
> Let $G, H$ be finite graphs. Suppose $G$ admits a **flat** strict vector coloring $v : V(G) \to S^{k_1-1}$ with $\langle v_x, v_y\rangle = -c < 0$ constant on $E(G)$ (which includes every graph with $\mathrm{svc}(G) + 1 = \chi(G) = r$, taking the regular simplex with $k_1 = r - 1$ and $c = \frac{1}{r-1}$). Then for ANY graph $H$ with $\mathrm{svc}(H) = k_2$,
> $$\mathrm{svc}(G \boxtimes H) + 1 \;\le\; (k_1 + 1)(k_2 + 1).$$

*Proof (6 Lines):* Let $w : V(H) \to S^{k_2-1}$ satisfy $\langle w_a, w_b\rangle \le -\varepsilon < 0$ on $E(H)$. Choose $\alpha > 0$ with $(1 + c)\alpha^2 \varepsilon > 1$, set $\beta := \sqrt{c}\,\alpha$, and define $\Psi : V(G) \times V(H) \to \mathbb{R}^{k_1 + k_1 k_2 + k_2} = \mathbb{R}^{(k_1+1)(k_2+1)-1}$ by
$$\Psi(x, a) := \big(v_x,\;\; \alpha\,(v_x \otimes w_a),\;\; \beta\, w_a\big).$$
Check all three edge types of $G \boxtimes H$ (since $\beta^2 = c\alpha^2$, both cross terms cancel identically!):
- $xy \in E(G), a = b$: $\langle \Psi(x,a), \Psi(y,a)\rangle = -c - c\alpha^2 + \beta^2 = -c < 0$;
- $xy \in E(G), ab \in E(H)$: $\langle \Psi(x,a), \Psi(y,b)\rangle = -c + (\beta^2 - c\alpha^2)\langle w_a, w_b\rangle = -c < 0$;
- $x = y, ab \in E(H)$: $\langle \Psi(x,a), \Psi(x,b)\rangle = 1 + (\alpha^2 + \beta^2)\langle w_a, w_b\rangle \le 1 - (1+c)\alpha^2\varepsilon < 0$. $\blacksquare$

**Structural Consequence:** Since $C_5$ and $C_7$ both admit flat 2D strict vector colorings (and $\mathrm{svc} + 1 = 3 = \chi$), ANY counterexample to `svc + 1` submultiplicativity MUST have **both** factors non-flat AND $\mathrm{svc} + 1 < \chi$ — isolating circular cliques $K_{p/q}$ ($p/q \in (3, 4)$, $\mathrm{svc} = 2, \chi = 4$) as the minimal test family.

### 3.2 Theorem C2-A4 (Universal Cubic-Gram Product Bound)

> **Theorem C2-A4 (Universal Cubic-Gram Bound).**
> Let $v : V(G) \to S^{k_1-1}$ ($\langle v_x, v_y\rangle \le -\varepsilon_1 < 0$ on $E(G)$) and $w : V(H) \to S^{k_2-1}$ ($\langle w_a, w_b\rangle \le -\varepsilon_2 < 0$ on $E(H)$).
> 1. (**General, allows antipodal edges $u = -1$):** For any $\gamma \in (0, \varepsilon_1 + \varepsilon_2)$, the positive-definite Schur-product kernel $K(u, t) := (u^2 t + u t^2) + \gamma u t$ is strictly negative on every edge of $G \boxtimes H$, proving
>    $$\mathrm{svc}(G \boxtimes H) \;\le\; \binom{k_1+1}{2} k_2 + k_1\binom{k_2+1}{2} + k_1 k_2.$$
> 2. (**Non-antipodal edges $u, t > -1$, e.g. all odd circular cliques $K_{p/q}$ with $k_1 = k_2 = 2$):** Taking $\gamma = 0$, $K_0(u, t) = u^2 t + u t^2 = u t (u + t)$ is strictly negative on all three edge types ($u(u+1) < 0$, $t(t+1) < 0$, $ut(u+t) < 0$). Because $\|v_x\|^2 = \|w_a\|^2 = 1$, $u^2 = \frac{1}{2} + \langle \tilde{v}_x, \tilde{v}_y\rangle$ with trace-free $\tilde{v}_x = \frac{1}{\sqrt{2}}(v_{x,1}^2 - v_{x,2}^2,\; 2 v_{x,1} v_{x,2}) \in \mathbb{R}^2$, giving an explicit **12-dimensional** strict vector coloring
>    $$\Psi(x, a) = \big(\tfrac{1}{\sqrt{2}} v_x,\;\; \tfrac{1}{\sqrt{2}} w_a,\;\; \tilde{v}_x \otimes w_a,\;\; v_x \otimes \tilde{w}_a\big) \in \mathbb{R}^{2 + 2 + 4 + 4} = \mathbb{R}^{12}$$
>    proving $\mathrm{svc}(K_{p_1/q_1} \boxtimes K_{p_2/q_2}) \le \mathbf{12}$ uniformly for ALL odd $p_1/q_1, p_2/q_2 \in (3, 4)$!

Verified independently in `wc_c2_verify_all.py` (`V7`) on $K_{11/3}^2$, $K_{15/4}^2$, and $K_{19/5}^2$ (all edges strictly negative in $\mathbb{R}^{12}$).

### 3.3 Exact ZERO-Big-M Refutation of `svc_inv + 1` Submultiplicativity & First Strict `svc < svc_inv` Separation

Testing circular-clique products (every factor has $\mathrm{svc} = \mathrm{svc}_{\mathrm{inv}} = 2$, so $(\mathrm{svc}+1)^2 = \mathbf{9}$):

| Product $G \boxtimes H$ | $|V|$ | $(\mathrm{svc}+1)^2$ | Exact $\mathrm{svc}_{\mathrm{inv}}$ | $\mathrm{svc}_{\mathrm{inv}} + 1$ vs $9$ | Certified Non-Inv $\mathrm{svc}$ (Exact Integer Witness) | Strict `svc < svc_inv`? |
|---|---:|---:|---:|---|---|---|
| $(C_7^c)^2 = K_{7/2}^2$ | 49 | 9 | **8** | $9 \le 9$ (tight) | $\le 8$ | No (`8 = 8`) |
| **$K_{11/3} \boxtimes C_7^c$** | **77** | **9** | **10** (MILP exact) | **$11 > 9$ (REFUTED)** | **$\le 9$** (`worst = -4,999,119,814`) | **YES (`9 < 10`)!** |
| **$K_{11/3}^2$** | **121** | **9** | **12** (ZERO-big-M exact) | **$13 > 9$ (REFUTED)** | **$\le 10$** (`worst = -999,161,984`) | **YES (`10 < 12`)!** |
| **$K_{15/4}^2$** | **225** | **9** | **12** (MILP exact) | **$13 > 9$ (REFUTED)** | $\le 12$ (`Thm C2-A4`) | — |
| $(C_7^c)^3$ | 343 | 27 | $\le 46$ (60s MILP cap; $\omega=27$) | — | — | — |

- **ZERO-Big-M Exhaustive Proof of $\mathrm{svc}_{\mathrm{inv}}(K_{11/3}^2) = 12$ ([`wc_c2_k11_3_inv_exact.cpp`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_3_inv_exact.cpp), [`wc_c2_k11_3_inv_exact.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_3_inv_exact.log), `0.43s`):** Since the constant mode $0$ adds $+w_0 \ge 0$ to every edge inner product, dropping it never hurts feasibility; thus proving infeasibility for $m$ conjugate Fourier pairs (`dim = 2m`) simultaneously proves infeasibility for `dim = 2m + 1`. Over ALL `122,835` `Aut`-orbits at $m = 4$ (`dim = 8, 9`), $\min \max_e = \mathbf{+0.080450}$ (`0.05s`); over ALL `1,368,504` `Aut`-orbits at $m = 5$ (`dim = 10, 11`), $\min \max_e = \mathbf{+0.003142}$ (`0.38s`); positive control at `dim = 12` achieves $\max_e = -0.007850 < 0$. Hence **$\mathrm{svc}_{\mathrm{inv}}(K_{11/3}^2) = 12$** unconditionally (`12 + 1 = 13 > 9`, refuting translation-invariant `svc_inv + 1` submultiplicativity!).
- **First-Ever Strict `svc < svc_inv` Separation on Vertex-Transitive Cayley Strong Products ([`wc_c2_k11_noninv_witness.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_noninv_witness.py)):** Exact integer witnesses independently audited in `wc_c2_verify_all.py` (`V6`):
  - [`wc_c2_svc_K11_3_sq_k10.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3_sq_k10.json): **`svc(K_{11/3}^2) <= 10 < 12 = svc_inv`** (`worst_ip = -999,161,984`);
  - [`wc_c2_svc_K11_3xC7c_k9.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3xC7c_k9.json): **`svc(K_{11/3} \boxtimes C_7^c) <= 9 < 10 = svc_inv`** (`worst_ip = -4,999,119,814`).
- *Honest Open Boundary:* L-BFGS stalled at positive max-cosine `+0.00142` (`k = 8`) and `+0.00134` (`k = 9`) on $K_{11/3}^2$, and `+0.00105` (`k = 8`) on $K_{11/3} \boxtimes C_7^c$. Non-invariant `svc + 1` submultiplicativity remains technically open (`svc(K_{11/3}^2) \in \{9, 10\}` vs `8`), **and is moot for $\Theta(C_7)$** because `Theorem C2-P7-SEAL` permanently seals `P7` directly at rate `2.000000`!

---

## §4. Strike C2-2 — Complete Refutation of `Conjecture B2.3` & Primal $M_2(C_7^d)$ Kill-Switch

### 4.1 Theorem C2-B1 (Universal Rank-3 `indep_zero` Tensors for $\alpha(G) \le 2$ — BOTH 3-Type AND 2-Type!)

Recall that $T : V(G)^3 \to \mathbb{F}$ is `indep_zero` on $G$ if $T(x, x, x) \neq 0$ for all $x \in V(G)$ and $T(x, y, z) = 0$ whenever $\{x, y, z\}$ is an independent set of $G$ of size $\ge 2$ (the exact condition giving Tao's slice-rank upper bound $\alpha(G) \le \mathrm{SR}_{\mathbb{F}}(T)$).

> **Theorem C2-B1 (Universal Slice-Rank-3 Constructions Whenever $\alpha(G) \le 2$).**
> Let $G = (V, E)$ be ANY graph with $\alpha(G) \le 2$ (i.e., $H := \overline{G}$ is triangle-free). Then every independent set of $G$ of size $\ge 2$ has size exactly $2$, so any triple $(x, y, z)$ forming an independent set of size $\ge 2$ has the form $(u, u, v)$, $(u, v, u)$, or $(v, u, u)$ with $uv \in E(H)$.
> 1. **(3-Type, ALL fields $\mathrm{char}(\mathbb{F}) \neq 2$):** Define
>    $$T_0(x, y, z) := \mathbf{1}(x)\big(\delta_{y,z} - 1\big) + \mathbf{1}(y)\,\delta_{x,z} + \mathbf{1}(z)\,\delta_{x,y}.$$
>    Then $T_0(u, u, u) = 2 \neq 0$, while $T_0(u, u, v) = -1 + 0 + 1 = 0$, $T_0(u, v, u) = -1 + 1 + 0 = 0$, and $T_0(v, u, u) = 0 + 0 + 0 = 0$ for ALL $u \neq v$. Hence $T_0$ is `indep_zero` on $G$ with $\mathrm{SR}_{\mathbb{F}}(T_0) \le \mathbf{3}$ (independent of $|V|$ and $\chi(H)$!).
> 2. **(2-Type $(2, 1, 0)$, ALL fields — INCLUDING $\mathrm{char}(\mathbb{F}) = 2$! — with $|\mathbb{F}| + 1 \ge \chi(H)$):** Let $f : V \to \mathbb{F}^2 \setminus \{0\}$ be a proper coloring of $H$ by points of $\mathbb{P}^1(\mathbb{F})$ (so $\det(f(u), f(v)) \neq 0$ for every edge $uv \in E(H)$). For $(y, z) \in V^2$, define $g_1(y, z), g_2(y, z) \in \mathbb{F}$ to be $0$ if $\det(f(z), f(y)) = 0$, and otherwise the unique solution to
>    $$f_1(y)\, g_1 + f_2(y)\, g_2 = 0, \qquad f_1(z)\, g_1 + f_2(z)\, g_2 = -1,$$
>    namely $g_1(y,z) = -f_2(y)/\det(f(z), f(y))$ and $g_2(y,z) = f_1(y)/\det(f(z), f(y))$. Set
>    $$T_{2,1}(x, y, z) := \underbrace{f_1(x)\,g_1(y, z) + f_2(x)\,g_2(y, z)}_{\text{type 1 (dim } U_1 = 2\text{)}} \;+\; \underbrace{\mathbf{1}(y)\,\delta_{x, z}}_{\text{type 2 (dim } U_2 = 1\text{)}}.$$
>    Check ALL four cases (valid in EVERY characteristic, including $\mathrm{char}(\mathbb{F}) = 2$!):
>    - $(u, u, u)$: $\det(f(u), f(u)) = 0 \implies g_1 = g_2 = 0$, so $T_{2,1}(u, u, u) = 1 \neq 0$;
>    - $(u, u, v)$ ($uv \in E(H)$): $f_1(u) g_1(u, v) + f_2(u) g_2(u, v) = 0$ and $\delta_{u,v} = 0 \implies 0$;
>    - $(u, v, u)$ ($uv \in E(H)$): $f_1(u) g_1(v, u) + f_2(u) g_2(v, u) = -1$ and $\delta_{u,u} = +1 \implies 0$;
>    - $(v, u, u)$ ($uv \in E(H)$): $\det(f(u), f(u)) = 0 \implies g_1 = g_2 = 0$ and $\delta_{v,u} = 0 \implies 0$.
>    Hence $T_{2,1}$ is a **2-type $(2, 1, 0)$** `indep_zero` 3-tensor with $\dim U_1 + \dim U_2 = \mathbf{3}$ (refuting BOTH `Conjecture B2.3` AND `Lemma C-B2`'s $\dim U_1 + \dim U_2 \ge \mathrm{minrk}_{\mathbb{F}}(G)$!).
> 3. **(Asymptotic $\mathbb{F}_2$ Separation via Field Trace):** Over $\mathbb{F}_2$ itself, taking $k := \lceil \log_2(\chi(H) - 1)\rceil$, choosing a linear form $\lambda : \mathbb{F}_{2^k} \to \mathbb{F}_2$ with $\lambda(1) = 1$, and applying $\lambda$ entrywise to $T_{2,1}$ over $\mathbb{F}_{2^k}$ preserves `indep_zero` while multiplying slice rank by at most $k$ (in fact, $\lambda(1) = 1$ stays rank $1$, giving $\mathrm{SR}_{\mathbb{F}_2}(\lambda \circ T_{2,1}) \le 2k + 1 = O(\log \chi(H))$), whereas random triangle-free graphs (Kim 1995) achieve $\mathrm{minrk}_{\mathbb{F}_2}(\overline{H}) = \Omega(\sqrt{n}/\log n)$ (Peeters / Haviv).

### 4.2 Theorem C2-B2 (Field-Independent $\mathbb{P}^2(\mathbb{F})$ Obstruction: Minimal 1-Cycle Counterexample `Cay(Z_41, H10)`)

> **Theorem C2-B2 (Field-Independent $\mathrm{minrk}_{\mathbb{F}}(\overline{H}) \ge 4$ via ONE 5-Cycle in $W(0, 2)$).**
> Let $H := \mathrm{Cay}(\mathbb{Z}_{41}, H_{10})$, where $H_{10} = \{a^4 \bmod 41 : a \in \mathbb{Z}_{41}^\times\} = \{1, 4, 10, 16, 18, 23, 25, 31, 37, 40\}$.
> 1. $H_{10}$ is symmetric ($-H_{10} = H_{10}$) and sum-free ($(H_{10} + H_{10}) \cap H_{10} = \emptyset$), so $H$ is triangle-free ($\alpha(\overline{H}) = 2$).
> 2. Exact CP-SAT proves $\chi(H) = \mathbf{5}$ (`chi <= 4 INFEASIBLE`; explicit 5-coloring in [`wc_c2_b23_cay41_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_cay41_cert.json)).
> 3. **For EVERY field $\mathbb{F}$ (zero eigenvalues, zero characteristic restriction), $\mathrm{minrk}_{\mathbb{F}}(\overline{H}) \ge \mathbf{4}$.**
> 4. **Complete Refutation of `Conjecture B2.3`:** On $G = \overline{\mathrm{Cay}(\mathbb{Z}_{41}, H_{10})}$,
>    $$\mathrm{SR}_{\mathbb{F}}(G) = \mathbf{3} \;<\; \mathbf{4} \le \mathrm{minrk}_{\mathbb{F}}(G)$$
>    for **EVERY** field $\mathbb{F}$ with $\mathrm{char}(\mathbb{F}) \neq 2$ (via 3-type $T_0$) AND for **EVERY** field $\mathbb{F}$ with $|\mathbb{F}| \ge 4$ **including $\mathbb{F}_4$ in characteristic 2** (via 2-type $(2, 1, 0)$ $T_{2,1}$ with $|\mathbb{P}^1(\mathbb{F}_4)| = 5 = \chi(H)$!).

#### Complete Proof of Part (3) (20 Lines of Pure Linear Algebra Over ANY Field $\mathbb{F}$)

Suppose for contradiction $M \in \mathbb{F}^{41 \times 41}$ has rank $r \le 3$ with $M_{xx} \neq 0$ ($\forall x \in \mathbb{Z}_{41}$) and $M_{xy} = 0$ ($\forall x - y \in H_{10}$). Factor $M = A B^\top$ with rows $a_x, b_x \in \mathbb{F}^3$ (padding with zeros if $r < 3$). Then $\langle a_x, b_x\rangle \neq 0$ (so $a_x, b_x \neq 0$) for all $x$, and $\langle a_x, b_y\rangle = 0$ whenever $x - y \in H_{10}$.

1. **Existence of a non-collinear step-2 pair:** Suppose $a_x, a_{x+2}$ were linearly dependent for every $x \in \mathbb{Z}_{41}$. By induction, $a_{2k} \in \mathbb{F}^\times a_0$ for all $k \ge 0$; setting $k = 21$ gives $2 \cdot 21 = 42 \equiv 1 \pmod{41}$, so $a_1 = \lambda a_0$ ($\lambda \neq 0$). Since $1 \in H_{10}$, $0 = \langle a_0, b_1\rangle = \lambda^{-1}\langle a_1, b_1\rangle \neq 0$, contradiction. Hence there exists $x \in \mathbb{Z}_{41}$ such that $a_x, a_{x+2}$ are linearly independent, spanning a **2-dimensional** subspace $L := \mathrm{span}_{\mathbb{F}}(a_x, a_{x+2}) \subset \mathbb{F}^3$.
2. **Collapse of common-neighbor hyperplanes onto $L$:** For each $w \in \{x+1, x+18, x+25\}$, we have $w - x \in \{1, 18, 25\} \subset H_{10}$ and $w - (x+2) \in \{40, 16, 23\} \subset H_{10}$, so $\langle a_x, b_w\rangle = \langle a_{x+2}, b_w\rangle = 0$. Since $b_w \neq 0$, $\dim(b_w^\perp) = 2 = \dim(L)$ with $L \subseteq b_w^\perp$, hence **$b_w^\perp = L$**.
3. **5-cycle confinement in $L$:** Set $(v_0, v_1, v_2, v_3, v_4) := (x+5, x+9, x+8, x+24, x+28) \pmod{41}$ and $(w_0, w_1, w_2, w_3, w_4) := (x+1, x+25, x+18, x+1, x+18) \pmod{41}$. Because $v_i - w_i \in \{4, 25, 31, 23, 10\} \subset H_{10}$, we have $\langle a_{v_i}, b_{w_i}\rangle = 0$, hence **$a_{v_i} \in b_{w_i}^\perp = L$ for all $i \in \mathbb{Z}/5\mathbb{Z}$**. Moreover, $v_{i+1} - v_i \in \{4, 40, 16, 4, 18\} \subset H_{10}$, so $(v_0, v_1, v_2, v_3, v_4)$ is a 5-cycle in $H$.
4. **Rank-2 $C_5$ contradiction:** For each $i \in \mathbb{Z}/5\mathbb{Z}$, the functional $\varphi_i(u) := \langle u, b_{v_i}\rangle$ restricted to the 2D space $L$ is nonzero (as $\varphi_i(a_{v_i}) = M_{v_i, v_i} \neq 0$), so $\dim\ker(\varphi_i|_L) = 1$. Since $v_{i-1} \sim v_i \sim v_{i+1}$ in $H$, both $a_{v_{i-1}}, a_{v_{i+1}} \in \ker(\varphi_i|_L)$ are nonzero scalar multiples of each other. Stepping by 2 around $\mathbb{Z}/5\mathbb{Z}$ gives $a_{v_0} \propto a_{v_2} \propto a_{v_4} \propto a_{v_1}$, so $a_{v_0} = \mu a_{v_1}$ ($\mu \neq 0$), yielding $0 = \langle a_{v_0}, b_{v_1}\rangle = \mu \langle a_{v_1}, b_{v_1}\rangle \neq 0$, contradiction! $\blacksquare$

**Additional Strongly Regular Counterexamples Audited (`wc_c2_b23_refute.py`, `V2`):**
- **$M_{22} = \mathrm{srg}(77, 16, 0, 4)$** ([`wc_c2_b23_m22_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_m22_cert.json)): ALL **`2,310 / 2,310`** non-edges certified with explicit 5-cycles in $W(u, v)$.
- **$\mathrm{Higman\text{--}Sims} = \mathrm{srg}(100, 22, 0, 6)$** ([`wc_c2_b23_higmansims_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_higmansims_cert.json)): ALL **`3,850 / 3,850`** non-edges certified with explicit 5-cycles in $W(u, v)$ (also satisfies $|W(u, v)| \ge 56 > 52$ by Hoffman/Cauchy–Schwarz).

### 4.3 Primal $C_7^d$ Kill-Switch (`Theorem C2-B3`: Exact $M_2(C_7^d)$)
Can the $T_0$ mechanism (`SR = 3` on $\alpha \le 2$ blocks) beat $3.5^d$ on primal $C_7^d$ by partitioning $V(C_7^d)$ into induced subgraphs with $\alpha \le 2$ (yielding $\alpha(C_7^d) \le 3 \cdot \chi_2(C_7^d)$, where $\chi_2(G) \ge |V(G)| / M_2(G)$ and $M_2(G) := \max\{|S| : \alpha(G[S]) \le 2\}$)?
Exact CP-SAT ([`wc_c2_m2_c7.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_m2_c7.py), [`wc_c2_m2_c7.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_m2_c7.json), independently audited in `V3`) seals this route completely for $d \le 3$:

| Graph | Exact $M_2(G)$ (`OPTIMAL`) | Solve Time | Trivial $2 \cdot 2^d$ | Resulting $T_0$-Partition Floor $3 \cdot |V|/M_2$ vs $3.5^d$ |
|---|---:|---:|---:|---|
| $C_7$ | **4** | `0.01s` | 4 | $3 \cdot 7/4 = 5.25 > 3.5$ |
| $C_5^2$ *(control)* | **10** | `0.01s` | 8 (`> 8`!) | $3 \cdot 25/10 = 7.5$ |
| **$C_7^2$** | **8** | `0.05s` | **8** | $3 \cdot 49/8 = 18.375 > 12.25$ |
| **$C_7^3$** | **16** | `1.03s` | **16** | $3 \cdot 343/16 = 64.3125 > 42.875$ |

Unlike $C_5^2$ (where $M_2(C_5^2) = 10 > 8$ exploits the $C_5$-pentagon packing), $C_7^2$ and $C_7^3$ exhibit ZERO supermultiplicativity in $M_2$: $M_2(C_7^d) = 2^{d+1}$ for $d = 1, 2, 3$, trapping any $T_0$-block partition bound at $1.5 \cdot 3.5^d > 3.5^d$! *(New Wall 35C-2: `Conj B2.3` is FALSE in general, AND its $T_0$ mechanism cannot beat $3.5^d$ on primal $C_7^d$!)*

---

## §5. Pure-Kernel Lean 4 Menu for `@formal-verifier-21` (`Stage21C2.lean`)

All four headline theorems are designed for **zero-axiom, zero-trig, pure-kernel Lean 4** formalization:

1. **Priority 1 — `p7_multilinear_biclique_separation` (`Theorem C2-P7-SEAL`, ~50 lines over `ℚ`):**
   - Pure rational arithmetic over `ℚ × ℚ` (Gaussian rationals $\mathbb{Q}(i)$, NO `Real.cos`, NO `Real.sin`, NO `Real.sqrt`!): `z k := ((1 - k^2) / (1 + k^2), 2*k / (1 + k^2))`, `re (1 - conj (z r) * z s) = ((u_s - u_r)^2 + (v_s - v_r)^2) / 2 ≥ 0`, 3-way coordinate partition `I_A ⊔ I_B ⊔ I_2` for `n ≥ 5`, explicit multilinear Lagrange polynomial $Q$ + linear penalty $M \cdot L$ with fixed $M = 2/\delta$.
   - Permanently certifies `conv(ψ_d(A)) ∩ conv(ψ_d(B)) = ∅` in $\mathbb{Q}^{2^{d+1}-2}$ for ALL $n \ge 5, d \ge 1$, sealing `P7` forever!
2. **Priority 2 — `conj_b23_refuted_cay41` (`Theorems C2-B1, C2-B2`, ~60 lines over any `[Field F]`):**
   - `H10 : Finset (ZMod 41) := {1, 4, 10, 16, 18, 23, 25, 31, 37, 40}` (`decide` checks symmetry & sum-freeness!).
   - `T_0` (`char F ≠ 2`) AND `T_{2,1}` (`F = ZMod 5` or `F_4` in char 2 using `coloring` from `wc_c2_b23_cay41_cert.json`) both satisfy `IsIndepZero3` with slice rank $\le 3$.
   - Field-independent `minrk_ge_four`: 25-line proof over ANY `[Field F]` using the SINGLE 5-cycle `[5, 9, 8, 24, 28]` + common neighbors `[1, 18, 25]` + `2 * 21 = 1` in `ZMod 41`!
3. **Priority 3 — `thmC2_A1_svc_one_factor_submult` & `thmC2_A4_svc_cubic_gram_prod` (~30 lines over `ℝ`):**
   - Direct inner-product verification of $\Psi(x, a) = (v_x, \alpha v_x \otimes w_a, \sqrt{c}\,\alpha w_a)$ (`Thm C2-A1`) and $K(u, t) = u^2 t + u t^2 + \gamma u t$ / 12D trace-free specialization (`Thm C2-A4`).
4. **Priority 4 — `thmC2_A3_no_const_mode_bsd` & `c7_sq_z2_cohom_ht3`:**
   - 10-line Radon lemma on $\{0, 1\}^d$; and `wc_c2_z2_cert_C7p2.json` (`10,976` 3-simplices, `z = fun _ => 1`, $\partial z = 0$, $\langle w_1^3, z\rangle = 95 \equiv 1 \pmod 2$).

---

## §6. File Inventory, Independent Audit & Hygiene Check

All files reside cleanly under `/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/`:
- **Master Independent Audit (`17 / 17 ALL PASS`, `2.26s`, zero shared code):** [`wc_c2_verify_all.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_verify_all.py)
- **`C2-1A` (`P7` Seal & $C_7^4$ `bsd_inv = 16`):** [`wc_c2_p7_seal_verify.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_p7_seal_verify.py), [`wc_c2_bsd_equiv.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_equiv.py), [`wc_c2_bsd_c7_3_equiv_k7.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_3_equiv_k7.json), [`wc_c2_bsd_c7_4.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4.py), [`wc_c2_bsd_c7_4.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4.log), [`wc_c2_bsd_c7_4_hunt.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_hunt.py), [`wc_c2_bsd_c7_4_verify.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_verify.py), [`wc_c2_bsd_c7_4_exact.cpp`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_exact.cpp), [`wc_c2_bsd_c7_4_cegis.cpp`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_cegis.cpp), [`wc_c2_bsd_c7_4_cegis.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_cegis.log), [`wc_c2_bsd_c7_4_cand_d19.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_cand_d19.json), [`wc_c2_bsd_c7_4_d16_witness.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_bsd_c7_4_d16_witness.json)
- **`C2-1B` ($\mathbb{Z}_2$-Cohomology):** [`wc_c2_z2_cohom.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cohom.py), [`wc_c2_z2_explore.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_explore.py), [`wc_c2_z2_cert_C5p2.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cert_C5p2.json), [`wc_c2_z2_cert_C7p2.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_z2_cert_C7p2.json)
- **`C2-1C` (`svc_inv` Refutation & `svc < svc_inv`):** [`wc_c2_submult_probe.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_submult_probe.py), [`wc_c2_submult_circ.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_submult_circ.json), [`wc_c2_k11_3_inv_exact.cpp`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_3_inv_exact.cpp), [`wc_c2_k11_3_inv_exact.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_3_inv_exact.log), [`wc_c2_k11_noninv_witness.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_noninv_witness.py), [`wc_c2_k11_noninv_witness.log`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_k11_noninv_witness.log), [`wc_c2_svc_K11_3_sq_k10.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3_sq_k10.json), [`wc_c2_svc_K11_3_sq_k11.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3_sq_k11.json), [`wc_c2_svc_K11_3xC7c_k9.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3xC7c_k9.json), [`wc_c2_svc_K11_3xC7c_k10.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_svc_K11_3xC7c_k10.json)
- **`C2-2` (`Conj B2.3` Refutation & $M_2(C_7^d)$):** [`wc_c2_b23_refute.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_refute.py), [`wc_c2_b23_cay41_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_cay41_cert.json), [`wc_c2_b23_m22_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_m22_cert.json), [`wc_c2_b23_higmansims_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_b23_higmansims_cert.json), [`wc_c2_m2_c7.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_m2_c7.py), [`wc_c2_m2_c7.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c/wc_c2_m2_c7.json)

**Hygiene:** `0` ELF binaries, `0` `.bin`, `0` `.pyc`, `0` `__pycache__`, `0` `.olean`, `0` `/tmp` writes, `0` RO edits. (Note: `/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work` currently holds Wedge B's active binaries and was left strictly untouched; Wedge C owns zero files inside `.tmp_work`.)
