# S4 (`B131` Regime III, `LOCAL_CHECKS`) & S3 Global Non-PSD Vrana Functional Synthesis

**Campaign:** Move 103 (`2026-12-31_move103-s1-s3-s4-cross-seam-push`) · **Milestone:** 3 · **Seams:** `S4` (Equality, $\Theta = \vartheta$) & `S3` (Upper, $\Theta < \vartheta$)  
**Source Baseline:** `a3444cc7d7953dc0a06e4b88ef3ac6c77d73b61e` (`origin/main`)  
**Builds on:** [`S4_PHYSICAL_AND_SUBSTITUTIONS.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S4_PHYSICAL_AND_SUBSTITUTIONS.md), [`01_T1_conv10_algebraic_frey.md`](../../2026-12-24_convocation10-flt-contradiction-frey-object-review-board/memos/01_T1_conv10_algebraic_frey.md), [`beta_inverse_cone/REPORT.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/beta_inverse_cone/REPORT.md), [`CHUNK9_SYNTHESIS.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk9/CHUNK9_SYNTHESIS.md)  
**Standalone Verifier:** [`checks/check_s4_and_s3.py`](../checks/check_s4_and_s3.py)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

### 1.1 Dual Prior-Art Lookup & Broken Assumption Statement
- **Queried:** `atlas_query.py --open-seams`, `atlas_query.py --search`, and `archive_search.py` for `"B131"`, `"LOCAL_CHECKS"`, `"non-PSD"`, `"B16 B38 B39"`, `"beta_inverse_cone"`, `"sandwich"`, `"positive-map"`, `"tracial"`, `"Regime III"`, `"S29-A2"`, `"Theta_tr"`, and `"FitzGerald"`.
- **Prior-Art Hits:**
  - `S4` (`B131`, `B164`, `B165`, `POOLS.md`, `ANNEAL.md`, `THINNING.md`, `BOUNDARY.md`, `INTERPOLATION.md`, `LOCAL_CHECKS.md`, Move 102 `Thm B2` & `Thm B4`).
  - `S3` (`B16`, `B37` $P_6 \equiv \overline{H_8} \equiv \overline{K_3}$, `B38`, `B39`, `B43` $H_8 \le C_7$, `B48` $Q_H$, `B49` $\alpha_{qc}$, `Stage 29 S29-A2`, `M95` $G_{27}^3$ continuous NPA-2 refutation, and `beta_inverse_cone` Chunks 1–16 including `beta_mixed_cop` and Chunk 6's $\mathcal{K}_m^\otimes = \mathcal{PSD}_m \cup \mathcal{NN}_m$ theorem).
- **Broken Assumption Statement:**
  1. **`S4` `B131` Regime III:** Breaks Move 102's assumption that `B165` only supplies single-block $\alpha(G_1) \le 7^{3m'} e^{-c m'}$ decay without a tensor-power $\Theta(G_1)$ bound — `INTERPOLATION.md`'s dual $\mathbb{F}_7[X]$-multiplication matrix $M_j$ ALREADY upgrades `B165` to $\Theta(G_1) \le \mathrm{minrk}_{\mathbb{F}_7}(G_1) \le 7^{3m'} e^{-c' m'}$.
  2. **`S4` `LOCAL_CHECKS`:** Tests dropping `Thm B4`'s isolated $W_1^{n-r}$ + star-of-triangles decoupling to couple $\Omega(n)$ holonomy triangles ($T_\Delta$, $\chi = 9 > 7$) directly into full-rate $t^{n - o(n)}$ coordinates.
  3. **`S3` Global Vrana Functional:** Tests escaping `B16 + B38 + B39 + S29-A2` without violating `beta_inverse_cone`'s three axioms, `Chunk 6`'s conic-subcone collapse, `P_6 \equiv \overline{H_8} = 3`, `H_8 \le 3.301694`, `W32.3`, `C_5 = \sqrt{5}`, `C_5^4` KF, or `G_27 \le 7`, while guarding against the single-copy `alpha_qc` ($d=1$) trap (`alpha_qc(C_5)=2 < \sqrt{5}`).

### 1.2 Implication Challenges & Adversarial Audit (`Adversarial Implication Auditor`, `self`/`flash`, `8c440a3a`)
*(Note: `agy` hung inside the subagent shell and was cancelled; an independent `self` (`flash`) adversarial auditor stress-tested all three implications without touching workspace files, and every claim below incorporates both the auditor's objections and our direct verification against `LOCAL_CHECKS.md` / `INTERPOLATION.md`.)*

1. **`S4` `B131` Regime III ($q \to \infty$, $m' = m/q \to \infty$):**
   - **Quantifiers & Costs:** Splitting $M = B_1 \sqcup \dots \sqcup B_q$ into balanced locally tree-like `B131` blocks of size $m' = m/q \to \infty$ with total inter-block boundary rows $r_{\mathrm{bd}} = o(m)$ and block partition mass $Z_{\mathrm{all}}(B_j) = e^{o(m')}$.
   - **What Each Outcome Changes:** Closing `B131` Regime III is strictly a **one-way S4 ansatz closure** (`alpha_phys(f) <= 7^{3m} e^{-Omega(m)}`): it yields **no** upper bound on $\Theta(C_7)$. Conversely, constructing a Regime III block family with $\Theta(G_1) = 7^{3m'} e^{-o(m')}$ would break `B165` at tensor powers.
   - **Adversarial Audit Catch:** For *general* abelian Cayley graphs (e.g., Frankl–Rödl $G_{\mathrm{FR}}$), $\alpha(G_1) \le N e^{-c m'}$ does NOT force $\vartheta(\overline{G_1}) \ge e^{c' m'}$ (`vartheta(G_1) = N e^{-o(m')}` can survive), and 1-coordinate fiber averaging only kills $G_1^{\boxtimes t}$ up to $t = O(m')$. Therefore closing Regime III **cannot** go through $\vartheta(G_1)$ or fiber averaging alone — it succeeds specifically because `INTERPOLATION.md` constructs an **$\mathbb{F}_7$-Haemers matrix $M_j$** (which tensors multiplicatively across ALL $q$ blocks!).
2. **`S4` `LOCAL_CHECKS` Full-Rate Holonomy Coupling:**
   - **Quantifiers & Costs:** Constructing $S \subseteq Q^n$ with vertex-dependent 2-dim checks $V_x = \langle h, b_D \rangle$ ($r_x \le 2$, no zero-shift edges, $\exists v \in V_x \cap V_y$ separating $s_{xy} = \nu(y-x)$) achieving $\sum_{x \in S} 7^{-r_x} = t^{n - o(n)}$ ($t = T^3/7 \approx 5.2167554$) with $\Omega(n)$ coupled holonomy triangles $T_\Delta$.
   - **What Each Outcome Changes:** Achieving $\sum_{x \in S} 7^{-r_x} = t^{n - o(n)}$ with $r_x = o(n)$ gives $A_{3n} \ge 7^n \sum 7^{-r_x} = T^{3n - o(n)}$ (`LOCAL_CHECKS.md` (1)), proving $\Theta(C_7) = \vartheta(C_7)$ directly. Proving an obstruction only closes this `LOCAL_CHECKS` route (one-way).
   - **Adversarial Audit Correction (Caught Category Error):** Fixing a single lift parameter $y_0 \in \mathbb{F}_7^n$ gives slice $S(y_0)$ whose induced graph is $Q_{\nu=0}^n \cong C_7^{\boxtimes 2n}$ ($\alpha = 10^n \gg t^n$, since $\nu = \pm 1$ edges shift $y_0$), **not** $C_7^{\boxtimes n}$. Thus fiber averaging over $y_0$ does NOT kill `LOCAL_CHECKS`; the true obstructions are the **Pigeonhole/Davenport shift collapse** ($m=3$ on $T_\Delta^m$, $m=7$ on $\{0,1\}^m$, Control 2 $6 r_x \ge m$) and **Control 3's bounded-rank reduction + `B56` exterior separation bottleneck**.
3. **`S3` Global Non-PSD / Non-PM / Non-Rank Vrana Point:**
   - **Quantifiers & Costs:** Any global functional $\Phi$ satisfying Vrana's axioms (monotone under $G \le H$, $\sqcup$-additive, $\boxtimes$-submultiplicative, $\Phi(\overline{K}_m) = m$) and the Calibration Quartet (`W32.3`, `C_5 = \sqrt{5}`, `C_5^4` KF `= 25`, `G_27 <= 7`, `P_6 === Hbar_8 = 3`, `H_8 <= 3.301694`).
   - **What Each Outcome Changes:** Exhibiting a certified Vrana functional $\Phi$ with $\Phi(C_7) < \vartheta(C_7)$ proves $\Theta(C_7) < \vartheta(C_7)$ directly.
   - **Adversarial Audit Verdict:** `Chunk 6` + `beta_mixed_cop` collapse ALL conic matrix families satisfying `beta_inverse_cone` Axioms (i) & (iii) to `PSD U NN` (`B38`). Single-copy `alpha_qc` fails `C_5 = \sqrt{5}` (`2 < \sqrt{5}`). Fixed-level continuous `NPA-2` (`k*`) already fails `G_27 <= 7` (`505.2 > 7^3` at $d=3$). Thus only an all-$d$ upper envelope on $\Theta_{\mathrm{tr}}$ or a genuinely non-conic/non-quadratic submultiplicative functional can survive.

### 1.3 Calibration Quartet Summary (`scripts/calibration_suite.py`)
`calibration_suite.run_selftest()` passes: $\vartheta(C_5) = 2.2360679793$, $\vartheta(C_7) = 3.3176672104$, $\vartheta(\overline{C_7}) = 2.1099162676$, $\vartheta(G_{27}) = 9.0000000924$, $\mathrm{rank}(I - G_{27}) = 7$ (also verified exact over $\mathbb{F}_7$: `rank_{F_7}(I - G_27) = 7`), nonlinear keyed-flat $C_5^4$ size `25`, `W32.3` window `[2.1099162642, 2.2360679775]`.

---

## 2. `S4` `B131` Regime III ($q \to \infty$, $m' = m/q \to \infty$) — **CLOSED (`proved (written)`)**

### 2.1 Exact Constants & Why `Z_all` + Lovász $\vartheta$ Are Inconclusive on $G_1$
Let $\rho = \frac{3\log 7}{\log T} - 3 \approx 1.8677695069$, $a = \rho - 5/3 \approx 0.2011028402$, and $r_* = 1/a - 4 \approx 0.9725801922$. For a linear map $f : \mathbb{F}_7^{3m} \to \mathbb{F}_7^k$, $G_{\mathrm{phys}}(f)$ is the Cayley graph on $\mathbb{F}_7^{3m}$ with edge set $S_f = \{d \in J^{3m} \setminus \{0\} : f(d) \in J^k\}$ ($J = \{-1, 0, 1\}$, heuristic degree ratio $27(3/7)^\rho \approx 5.547125^{m'}$ per block).
- On a single `B131` block $B_1$ of size $m'$ with $k' = \rho m' - O(1)$, the product kernel $M_{\mathrm{phys}}(d) = \prod_b L^{\otimes 3}(d_b) \prod_e L(f_e(d))$ has $\widehat{M}_{\mathrm{phys}} \ge 0$ and row sum $Z = \exp(o(m'))$ (`POOLS.md` + `ANNEAL.md`), yielding only $\vartheta(G_1) \le 7^{3m'}/Z = 7^{3m'} e^{-o(m')}$ — **no** exponential decay from the `B131` Lovász witness!
- Similarly, on the toy `m'=1` physical graph $G_{\mathrm{phys}}(u+v+w,\, u+2v+4w)$ (`343` vertices, `|S_phys| = 6`), exact Fourier Cayley LP (`HiGHS`) gives $\vartheta(G_{\mathrm{phys}}) = 162.565693$.

### 2.2 Closure Theorem via `INTERPOLATION.md`'s $\mathbb{F}_7$-Haemers Tensor Rank (`proved (written)`)
**Theorem 2.1 (`B131` Regime III Closure).** *Let $f : \mathbb{F}_7^{3m} \to \mathbb{F}_7^k$ split as $M = B_1 \sqcup \dots \sqcup B_q$ ($q \to \infty$, $m' = m/q \to \infty$) into balanced locally tree-like `B131` blocks (`1/34` expansion up to $\tau m'$, $Z_{\mathrm{all}}(B_j) = e^{o(m')}$) with total inter-block boundary rows $r_{\mathrm{bd}} = o(m)$. Then:*
1. *(Single-block tensor-power decay):* Every good block $G_j = G_{\mathrm{phys}}(f_{\mathrm{in}}(B_j))$ (having $d_j = o(m')$ boundary rows removed, so $Z_{\mathrm{all}}(G_j) \le T^{d_j} Z_{\mathrm{all}}(B_j) = e^{o(m')}$) satisfies
   $$\Theta(G_j) \;\le\; \mathrm{minrk}_{\mathbb{F}_7}(G_j) \;\le\; 2 \cdot 7^{3|B_j|} e^{-\kappa |B_j|},$$
   where $\kappa > 0$ is an absolute constant independent of $m'$ and $q$.
2. *(Global physical kill):* $\alpha_{\mathrm{phys}}(f) \le 7^{3m} e^{-\Omega(m)}$.

**Proof.**
1. Because `B131` unconditionally certifies $Z_{\mathrm{all}}(B_j) = e^{o(m')}$ (`POOLS.md` + `ANNEAL.md`), `THINNING.md` (`B164`) and `BOUNDARY.md` (`B165`) produce on each good block $G_j$ (once $m' \ge m'_0$, and absorbing the $d_j = o(m')$ deleted boundary incidences into mandatory seeds) an explicit sample $x$ and closed-set family $\mathcal{C}$ of nonzero missed differences $D_{\mathrm{miss}}(G_j) \subseteq E(G_j)$ such that every function $P : \mathbb{F}_7^{3|B_j|} \to \mathbb{F}_7$ reading $\le h = \lfloor s_0 |B_j| / R \rfloor$ boards (`s_0, R` absolute constants!) and vanishing on $D_{\mathrm{miss}}(G_j)$ satisfies $P(0) = 0$.
2. By `INTERPOLATION.md`'s dual truncated-polynomial-ring argument ($\mathbb{F}_7[\mathbb{F}_7^{3|B_j|}] \cong \mathbb{F}_7[t_1, \dots, t_{3|B_j|}]/(t_i^7)$ via $e_d \mapsto \prod_i (1 + t_i)^{d_i}$), there exists $u_j = e_0 - \sum_{d \in D_{\mathrm{miss}}(G_j)} \lambda_d e_d \in \mathfrak{m}^{h+1}$. Its multiplication matrix $M_j \in \mathbb{F}_7^{N_j \times N_j}$ ($N_j = 7^{3|B_j|}$) has $(M_j)_{x,x} = 1$ and $(M_j)_{x,y} = 0$ on all non-edges of $G_j$ (so $M_j$ is an $\mathbb{F}_7$-Haemers matrix fitting $\overline{G_j}$!). Since multiplication by $u_j \in \mathfrak{m}^{h+1}$ maps every monomial of degree $\ge 18|B_j| - q_j$ (`q_j = floor(9|B_j| + h/2)`) into degree $> q_j$ (dimension $b_j \le N_j e^{-h^2/(216|B_j|)} = N_j e^{-\kappa |B_j|}$), and inputs of degree $< 18|B_j| - q_j$ also have dimension $b_j$ by reflection $\alpha \mapsto 6 - \alpha$, we get $\mathrm{rank}_{\mathbb{F}_7}(M_j) \le 2 b_j \le 2 N_j e^{-\kappa |B_j|}$. By tensor multiplicativity of matrix rank over $\mathbb{F}_7$, $\alpha(G_j^{\boxtimes t}) \le \mathrm{rank}_{\mathbb{F}_7}(M_j^{\otimes t}) = \mathrm{rank}_{\mathbb{F}_7}(M_j)^t$, giving $\Theta(G_j) \le \mathrm{rank}_{\mathbb{F}_7}(M_j) \le 7^{3|B_j|} e^{-(\kappa - o(1))|B_j|}$.
3. On the full $q$-block graph, applying the 4-clique cover $\{\{0,1\},\{2,3\},\{4,5\},\{6\}\}$ to the $r_{\mathrm{bd}} = o(m)$ boundary rows partitions any physical IS into $4^{r_{\mathrm{bd}}} = e^{o(m)}$ boxes, each an IS of $\boxtimes_{j=1}^q G_j$. Since at most $o(q)$ blocks can have $d_j \neq o(m')$ (using identity matrices of rank $N_j$ on those $o(q)$ blocks) and $(1 - o(1))q$ blocks have $\mathrm{rank}_{\mathbb{F}_7}(M_j) \le N_j e^{-(\kappa/2)|B_j|}$, tensoring $\bigotimes_{j=1}^q M_j$ over $\mathbb{F}_7$ yields $\alpha_{\mathrm{phys}}(f) \le 4^{o(m)} \cdot 7^{3m} e^{-(\kappa/2)m(1 - o(1))} = 7^{3m} e^{-\Omega(m)}$. $\square$

- **Finite Verification (`check_s4_and_s3.py`, `computer-assisted (exact arithmetic)`):** Exact $\mathbb{F}_7$ Gaussian elimination confirms the `INTERPOLATION.md` multiplication matrix rank bound on $\mathbb{F}_7^1$ ($u = -t^3 \in \mathfrak{m}^3$, $h=2$: $\mathrm{rank}_{\mathbb{F}_7}(M_1) = 4 \le 2b_1 = 4$, $\mathrm{rank}_{\mathbb{F}_7}(M_1^{\otimes 2}) = 16 = 4^2$) and $\mathbb{F}_7^2$ ($u = t_1^3 t_2^3 \in \mathfrak{m}^6$, $h=5$: $\mathrm{rank}_{\mathbb{F}_7}(M_2) = 16 \le 2b_2 = 20$ out of $49$).
- **Scope & Quantifier Boundary:** If $r_{\mathrm{bd}} = \Theta(m)$ (linear inter-block coupling), the 4-clique cover costs $4^{\Theta(m)}$ and the map is no longer a block-split of `B131` blocks. And as an S4 closure, Theorem 2.1 gives **no** upper bound on $\Theta(C_7)$.

---

## 3. `S4` `LOCAL_CHECKS` Full-Rate Holonomy Coupling — Exact Obstructions

Recall `LOCAL_CHECKS.md`: on $Q = \mathbb{F}_7^2$, $\pi(J^3 \setminus \{0\})$ partitions into $B_0$ ($\nu=0$, size $8$), $B_{+1}$ ($\nu=+1$, size $9$), $B_{-1}$ ($\nu=-1$, size $9$), giving $G_Q = Q_H$ (`49v`, $\alpha(Q_H) = 4$, $\alpha(Q_H^2) = 21$, $\vartheta(Q_H) = t = T^3/7 \approx 5.2167554$). Vertex-dependent 2-dim checks $V_x = \langle h, b_D \rangle$ (`h` pinned, $b_D \in \mathcal{B}_D$ per component $D$ of $G_h$) require $A_{3n} \ge 7^n \sum_{x \in S} 7^{-r_x}$ with target $\sum 7^{-r_x} = t^{n - o(n)}$.

1. **Exact Pigeonhole & Davenport Obstructions on Coupled Holonomy Triangles (`proved (written)` + `computer-assisted (exact arithmetic)`):**
   - For $T_\Delta = \{(0,0),(4,5),(2,3)\} \subset Q$ (all directed edges $\nu = +1$):
     - $T_\Delta^1$: `3` vertices, `2` distinct shifts, $|\mathcal{B}_D| = 6$.
     - $T_\Delta^2$: `9` vertices ($K_9$), `8` distinct shifts, $|\mathcal{B}_D| = 24$ (`168` in $\mathbb{F}_7^3$ with $h=(1,0,0)$).
     - **$T_\Delta^3$: `27` vertices ($K_{27}$), `26` distinct shifts (all of $\{-1,0,1\}^3 \setminus \{0\}$), $|\mathcal{B}_{T_\Delta^3}| = 0$ identically!** Proof: $|{\{0,1\}^3}| = 8 > 7 = |\mathbb{F}_7|$, so by the Pigeonhole Principle any $b \in \mathbb{F}_7^3$ maps two distinct $u, v \in \{0,1\}^3$ to $b(u) \equiv b(v) \pmod 7$, forcing $u - v \in \{-1,0,1\}^3 \setminus \{0\}$ into $\ker b$.
   - Even for **one-sided** star shifts $\{0,1\}^m \setminus \{0\}$, single-functional separation (`r_x <= 2` with $h$ pinned) exists for $m \le 6$ (`b=(1,1,1,1,1,1)`) and **collapses at $m = 7$** by Davenport's constant $D(\mathbb{Z}_7) = 7$.
   - By `LOCAL_CHECKS.md` Control 2, coupling $m$ independent triangles at any vertex $x$ forces $6 r_x \ge m$ (via Olson's Davenport constant $D(\mathbb{Z}_7^{r_x}) = 6 r_x + 1$, so $r_x = \Omega(m)$). Thus **no Cartesian/product coupling of $\Omega(n)$ holonomy triangles can keep $r_x = o(n)$ (let alone $r_x \le 2$)**.
2. **Exact Sidon & Exterior-Separation Gap for Star-Like Gadgets (`proved (written)` + exact check):**
   - Full shift cube $\{-1,0,1\}^n \setminus \{0\}$ fails single-$b$ separation already at $n = 3$ (`13` canonical shifts, vs `4` at $n = 2$), while $\ker(1^n) \cap \{-1,0,1\}^n$ passes through $n = 4$ (`9` canonical shifts) and fails at $n = 5$ (`25` canonical shifts).
   - Consequently, keeping $r_x \le 2$ with $\Omega(n)$ holonomy triangles forces a **non-product, star-like component geometry** $D_u$ (as in `Thm B4`) AND forces $|S| \le 49 \cdot t^n$ (`LOCAL_CHECKS.md` Control 3 additionally bounds $\chi_f(G_Q[S]) \le L_1(n)^8 L_2(n)^1$).
   - **Why `Thm B4` cannot reach $t^{n - o(n)}$:** `Thm B4` separates star components across $h(s_{xy}) \neq 0$ using $W_1^{n-r}$ (`4` per coord, $\alpha(Q_H) = 4 < t$), losing $(4/t)^{n-r} t^{-r}$. Replacing $W_1^{n-r}$ by a full-rate $t^{(1-\delta)n}$ exterior support detected by $h$ presupposes solving `B56` ($\Theta(Q_H) = \vartheta(Q_H)$ with a shared 1-dim check), while replacing the $2^{r+1}-1$-vertex star $D_u$ on the $r = \delta n$ holonomy coordinates by a $t^{r-o(r)}$ component with $\mathcal{B}_{D_u} \neq \emptyset$ presupposes a shared 2-dim check $\langle h, b_{D_u} \rangle$ achieving rate $t$ inside $Q_H^r$ (`alpha(Q_H^2) = 21 < 27.21 = t^2`!).
   - **One-way discipline:** This obstruction closes linear-fiber full-rate holonomy coupling inside `LOCAL_CHECKS`, without upper-bounding $\Theta(C_7)$.

---

## 4. `S3` Global Non-PSD / Non-PM / Non-Rank Vrana Functional (`B16 + B38 + B39 + S29-A2`)

### 4.1 Exact Verification of $H_8$, $\overline{H_8} \equiv P_6$, and `W32.3`
Constructing $H_8 = \overline{\mathrm{Paley}(17)}[S_8]$ ($S_8 = [0, 1, 3, 4, 5, 8, 13, 16]$) and $P_6 = \mathrm{build\_path}(6)$ (`computer-assisted (exact arithmetic)` + `CLARABEL`):
- **Exact co-homomorphisms ($G \le H \iff \overline{G} \to \overline{H}$):**
  - $P_6 \le \overline{H_8}$: `[1, 1, 6, 6, 5, 5]` (`verified`)
  - $\overline{H_8} \le P_6$: `[0, 4, 4, 2, 2, 0, 2, 0]` (`verified`, establishing $P_6 \equiv \overline{H_8} \equiv \overline{K_3}$ and forcing $\Phi(P_6) = \Phi(\overline{H_8}) = 3$ for every Vrana point $\Phi$)
  - $H_8 \le C_7$: `[0, 4, 6, 3, 1, 5, 5, 2]` (`verified`, forcing $\Phi(H_8) \le \Phi(C_7)$)
- **Exact invariants:** $\vartheta(H_8) = 3.301694342465$ (`CLARABEL`: `3.3016943763`), $\vartheta(\overline{H_8}) = \vartheta(P_6) = 3.0$, $\alpha(H_8) = 3$, $\alpha(H_8^{\boxtimes 2}) = 10$, $\alpha(H_8 \boxtimes \overline{H_8}) = 9$.

### 4.2 Complete `beta_inverse_cone` 3-Axiom & Conic Closure Verdict (`proved (written)`)
A matrix-cone family $\{K_n\}$ escaping `B38` via `beta_inverse_cone` must satisfy:
1. **(Axiom i):** $K_m^* \subseteq \mathcal{COP}_m$,
2. **(Axiom ii):** $K_m^* \otimes \mathcal{CP}_n \subseteq K_{mn}^*$,
3. **(Axiom iii):** $M_1 \in K_m^*, M_2 \in K_n^* \implies M_1 \otimes M_2 \in \mathcal{COP}_{mn}$.

By `beta_inverse_cone` Chunk 6's **Universal Classification Theorem** (`proved (written)` in `chunk6/beta_incomparable_cop/REPORT.md`), **Axioms (i) and (iii) together force either $K_m^* \subseteq \mathcal{PSD}_m\;\forall m$ or $K_m^* \subseteq \mathcal{NN}_m\;\forall m$** ($\mathcal{K}_m^\otimes = \mathcal{PSD}_m \cup \mathcal{NN}_m$):
- **Case $K_m^* \subseteq \mathcal{PSD}_m$:** collapses to $K_m \supseteq \mathcal{PSD}_m \implies \phi_K(G) \ge \vartheta(G)$ (`B38`, cannot beat $\vartheta(C_7)$).
- **Case $K_m^* \subseteq \mathcal{NN}_m$:** collapses to $K_m \supseteq \mathcal{NN}_m \implies \phi_K(G) = +\infty$ for non-cliques (or if restricted to $S_n^{(2)} = \mathrm{cone}\{X \ge 0 : X^{\circ 2} \succeq 0\}$ on the primal side, breaks `C_5 = \sqrt{5}` at $2.57230276$ and `C_7` at $3.98581997$).
- **Explicit non-PSD witness check (`W_d(3.30)`):** Exact 127-subset KKT optimization gives $y_{\min,\mathrm{cop}}(3.30) = 1.87368670$, $W_d(3.30) \in \mathcal{COP}_7$ (Axiom i PASS, $\lambda_{\min} = -0.07626676$), $\langle W_d(3.30), X_{\mathrm{lov}}(C_7)\rangle = -0.01766721 < 0$, yet **fails** Axiom (ii) / `beta_mixed_cop` against rank-1 $P_{\mathrm{rk1}} = [1,-1]^\top[1,-1] \in \mathcal{PSD}_2$ (`-0.01328127 < 0`) and **fails** Axiom (iii) on $\Delta_{48}$ (`min(W_d^{\otimes 2}) = -0.01751209 < 0`).

### 4.3 Non-Conic / Higher-Tensor / Operator-Algebraic Candidate Audit

| Candidate Functional | Escapes `B16+B38+B39`? | `C_5 = √5` & `C_5^4` KF | `G_27 <= 7` | `P_6 = Hbar_8 = 3` | `H_8 <= 3.301694` | `W32.3` | $\boxtimes$-Submult. / 3-Axioms | Exact Verdict |
|---|---|---|---|---|---|---|---|---|
| **Mixed-Cone `W_d(3.30)`** | Fails Ax (ii),(iii) | `—` | `—` | `—` | `3.300` | `—` | **FAIL** (`-0.0133`, `-0.0175`) | **REFUTED** (`Chunk 6` + `beta_mixed_cop`) |
| **`S_n^{(2)}`** (`M>=0, M^{o2}>=0`) | Yes (inside $\mathcal{NN}$) | **FAIL** (`2.5723`) | **FAIL** | **FAIL** (`3.560`) | **FAIL** (`4.025`) | **FAIL** (`2.490`) | Pass 3-Ax; **FAIL** `C_5^2` (`8.972`) | **REFUTED** (`Calibration Quartet` fail) |
| **Parrilo `K_n^{(1)}`** ($\vartheta^{(1)}$, deg-4/6 SOS) | Non-quadratic | **FAIL** (`2.0000`) | **FAIL** (`<=7`?) | PASS (`3.000`) | PASS (`3.000`) | **FAIL** (`3*2 < 7`) | **FAIL** (`C_5^2=5`, `C_7^2=10.269`) | **REFUTED** (kills `C_5`, fails $\otimes$) |
| **FitzGerald–Horn `H_n^{(1.50)}`** | Non-conic sandwich | PASS (`sqrt(5)`) | PASS (`<=9`) | PASS (`3.000`) | PASS (`3.301694`) | **FAIL** (`3.3019*2.1099=6.967`) | **FAIL** (`C_7^2 >= 3.3078^2`) | **REFUTED** (`W32.3` + $\otimes$-supermult.) |
| **Shifted-Lovász** (`Chunk 9`) | Shifted `M-J in COP` | PASS | `—` | PASS | `—` | **FAIL** | **FAIL** (`sup_H y_7 = +inf`) | **REFUTED** (`Chunk 9`) |
| **Finite-$d$ `NPA-2` `k*(G)`** (`B49` / `M95`) | Non-conic at $d\ge 2$ | `d=1: 2.0` (`d=2: 5.0`) | **FAIL** (`d=3: 505.2 > 7^3`) | PASS (`3.000`) | `d=1: 3.0`; `H_8 x C_7 < 10.95` | N/A (supermult.) | **FAIL** (`d=1` trap & $d\ge 2$ supermult.) | **Finite-$d$ scaling probe ONLY** |
| **True $\Theta_{\mathrm{tr}}(G) = \lim_d \alpha_{\mathrm{tr}}(G^{\boxtimes d})^{1/d}$** | **YES** (`II_1` trace) | PASS (`sqrt(5)`) | PASS (`<= 7`) | PASS (`3.000`) | PASS (`<= 3.3017`) | **Dual $\Delta_{\mathrm{tr}}$** | Supermult. ($\inf_{\Phi \in \Delta_{\mathrm{tr}}} \Phi$) | **OPEN** (needs all-$d$ upper envelope) |

- **New `H_8 \boxtimes C_7` (`56v`) `NPA-2` Scaling Probe (`numerical`, exact $\mathbb{Z}_2 \times D_7$ Slater-reduced all-root `w_free` SDP):** Solving the full all-orbit `w_free` `NPA-2` SDP on `H_8 \boxtimes C_7` ($\alpha(H_8 \boxtimes C_7) = 10$, $\vartheta(H_8)\vartheta(C_7) = 10.953924$) via `CLARABEL` (`status=optimal`, `0` warnings) gives **`s = +5.19612e-4` (`k = 10.0`, FEASIBLE)**, **`s = -1.14015e-3` (`k = 10.6`, INFEASIBLE)**, and **`s = -2.31943e-3` (`k = 10.95`, INFEASIBLE strictly below $\vartheta(H_8)\vartheta(C_7)$)** (matching the full $\mathbb{Z}_7$-reduced 8-root `w_free` check) — mirroring `C_7^2`'s finite-$d$ `k*(C_7^2) \approx 10.304 < 11.007` scaling, while `M95`'s `G_27^3` (`505.2 > 7^3`) confirms fixed-level `NPA-2` cannot bound $\Theta_{\mathrm{tr}}$ asymptotically. (Note: imposing `w = 1` artificially on non-vertex-transitive `H_8` or `H_8 \boxtimes C_7` is invalid and was strictly avoided.)
- **Note on Quartic Matricized SOS:** Any degree-4 form $(x \otimes x)^\top M (x \otimes x)$ with $M \succeq 0$ over $S^2(\mathbb{R}^n)$ collapses to $\vartheta(G^{\boxtimes 2})^{1/2} = \vartheta(G)$ (`B38`), while adding $\mathcal{NN}_{n^2}$ collapses to Parrilo $\mathcal{K}_n^{(1)}$ (`C_5 = 2.0 < \sqrt{5}`).

### 4.4 Honest S3 Conclusion
1. **Conic matrix cones are completely sealed:** `Chunk 6` + `beta_mixed_cop` prove no matrix cone family satisfying `beta_inverse_cone` Axioms (i)–(iii) escapes `B38`.
2. **Simple non-quadratic/Hadamard escapes fail calibration:** `S_n^{(2)}`, `Parrilo K_n^{(1)}`, `FitzGerald–Horn H_n^{(1.50)}`, and `Shifted-Lovász` all fail `C_5`, `W32.3`, or $\boxtimes$-submultiplicativity.
3. **Only remaining non-conic `S3` target:** Asymptotic $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ via a genuinely new all-$d$ upper bound on $\alpha_{\mathrm{tr}}(C_7^{\boxtimes d})$ (escaping fixed-level `NPA-2`'s `G_27^3` blowup), OR an unexploited non-conic $\boxtimes$-submultiplicative functional outside matrix/quartic SOS cones.
