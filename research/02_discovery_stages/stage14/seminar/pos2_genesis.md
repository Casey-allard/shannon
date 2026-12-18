# Stage 14 — Round 2 Cross-Chain Synthesis: `D₇`-Sheared Fiber Gauge & Cubic Galois `n₃ ≈ 0.10 d` Audit (`pos2_genesis.md`)

**Author:** `@genesis` (Stage 14 Cross-Chain Structural Architect)  
**Round 2 Scope (`#251` Funnel):** Round 1 Concept 2 (`Void-Channel Topology` / $m_\xi(r)\ge 0$) and `Rauzy-7` cut-and-project (`Mechanism A`) are **dropped cleanly**. Round 2 executes exclusively along `@redteam14`'s two vertical chains—co-designing the non-`baseR5` prime-$p$ `D_7`-sheared fiber gauge (`FiberGaugeCode m r` in [`Stage14LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14LB.lean)) with `@prime-fib` (`Chain 1 LB`), and testing cubic Galois $\mathbb{Z}[\cos 2\pi/7]$ phase-locking at $n_3 \approx 0.10\,d$ with `@ub-sifter` (`Chain 2 UB`). All checks `< 9s` CPU (`PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero `.pyc`, `ShannonC7/` strictly RO).

---

## Direct-Hit Relevance Gate (`Rule #2`)
Testing mathematically whether a non-`baseR5` prime-$p$ `D_7`-sheared `FiberGaugeCode` clears `Wave26^p` past Walls 12–26 (`LB`) AND whether cubic Galois $\mathbb{Z}[\cos 2\pi/7]$ conjugation creates a tractable phase-locking obstruction at $n_3 \approx 0.10\,d$ (`UB`) directly determines whether either surviving Stage 14 chain earns Stage 3 compute or seals cleanly on the blackboard.

---

## 1. Chain 1 (`LB`) Co-Design: `D₇`-Sheared Fiber Gauge & Prime-$p$ (`p = 7, 11, 13`) Audit

### 1.1 Exact Failure Modes of Naive `D₇` Twists & `p = 7, 11` Multi-Coset Fibers
Inside [`Stage14LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14LB.lean), any non-`baseR5` prime-$p$ ($p = m + r$) fiber packing $I = \bigsqcup_{u \in \mathbb{F}_7^m} (\{u\} \times F(u))$ with $F(u) = \tau_u(F_0) + Q(u) \subseteq \mathbb{F}_7^r$ fits natively into `FiberGaugeCode m r` (zero `sorry` soundness). Testing `<9s` toy and target parameters exposes **four hard structural constraints**:

1. **Why Linear Subspace & Sign-Flip Shear $\tau_u \in D_7 \wr S_r$ Explodes Cross-Edges:**
   - *Subspace shear $L(u) \neq L(u+\delta)$:* Whenever neighboring base fibers use distinct linear subspaces $L_1 \neq L_2$ of dimension $k$, $L_1 - L_2$ spans $\ge k+1$ dimensions, exploding cross-edges (`~3^r / 7^{r-k-1}`, e.g., `~221` edges/vertex in $12\mathrm{D}$).
   - *Base sign-flip $-A u \leftrightarrow +A u$:* Flipping the sign of $A u$ across adjacent $u, u+\delta$ leaves difference $A(2u+\delta) \pmod 7$, scrambling across $\mathbb{F}_7^r$ (`~3^5/7^5 \cdot 3^8 \approx 95` edges/vertex at `p=13`).
   - **Co-design rule:** $\tau_u$ MUST leave the base linear map $A u$ invariant and act only on **nonlinear coset offsets** $s(u) \in \mathbb{F}_7^r$ (or bounded non-linear fiber shells $F(u)$).

2. **`p = 7` (`3+4`, `4+3`, `[7,4]_7`) & `p = 11` (`[11,6]_7`) Exact Coset Histograms Collapse Below `Wave26^p`:**
   - **`p = 7` (`3+4` fixed-$L_1$):** Any fiber $F(u) = c(u) + L_1 \subset \mathbb{F}_7^4$ collapses identically to Stage 12 `k=1,2` coset packing (`max = 3,479 < 3,686 < 3,904`).
   - **`p = 7` (`[7,4]_7`, `|B_bad|=0`, size `7^4 = 2,401`):** Explicit `[7,4]_7` matrix $A_7$ gives `min nonzero coset conflict deg = 2` (`4` shifts; $\vartheta(Q_{L_4}) = \vartheta^7/2401 = 1.8426 < 2$). Any 2-coset union has a 2-regular bipartite graph whose exact MIS is $2,401 < 3,904$.
   - **`p = 11` (`[11,6]_7`, `|B_bad|=0`, size `7^6 = 117,649`, need `3.7420` cosets $= 440,245$):** Found explicit `[11,6]_7` matrix $A_{11}$ with `|B_bad|=0`. Exact conflict histogram over all `16,807` cosets yields `{1:1, 2:2, 3:32, 4:124, ...}` with **`0` zero-conflict cosets** (`r=e_0` already collides at `0`, i.e., `2` conflict dirs `[[0..0], [1,-1,-1,1,-1,-1]]`). Best 5-coset AP along $r=[2,4,1,4,5]$ gives `avg deg = 19.20`; even an idealized 5-coset union with all $10$ pairs at `deg=2` (`total deg=8`) has bipartite Hoffman $\le 2.5 < 3.7420$ cosets.

### 1.2 Exact `p = 13` (`8/13` Convergent, `7^8 = 5,764,801` vs `Wave26^{13} = 4,675,409.05 = 0.81103 \cdot 7^8`) Audit

1. **Exact Dual Lovász & Arithmetic Constraints on Pure Linear `[13, 8]_7` (`|B_bad| = 0`):**
   - `ord_{13}(7) = 12` $\implies x^{13}-1 = (x-1)\Phi_{13}(x)$ is irreducible of degree $12$ over $\mathbb{F}_7$: **zero nontrivial $\mathbb{Z}_{13}$-cyclic `[13,8]_7` codes exist**.
   - By Griesmer, the dual code $L^\perp = [13, 5]_7$ obeys $d_{\min}(L^\perp) \le 8$.
   - By Poisson summation / Parseval–Lovász, exact `[13,8]_7` independence forces:
     $$\sum_{\xi \in L^\perp \setminus \{0\}} \prod_{j=1}^{13} w(\xi_j) = \frac{\vartheta^{13}}{7^8} - 1 = \mathbf{0.02339276}, \qquad w(0)=1,\; w(\pm 1)=\rho_7 - 1 \approx 0.801938,\; w(\pm 2)\approx 0.356896,\; w(\pm 3)=0.$$
     Since any nonzero $\xi \in L^\perp$ avoiding $\{\pm 1,\pm 2,\pm 3\}$ contributes $\ge 2 w(2)^w$ across $\{\xi, 2\xi, 3\xi\}$, **zero dual codewords of weight $w \le 4$ can omit any residue class $\{\pm 1,\pm 2,\pm 3\}$** (`2 w(2)^4 = 0.03245 > 0.02339`), and **zero $\{0,\pm 1\}^{13}$ dual codewords exist up to $w=13$** (`2 w(1)^{13} = 0.1135 > 0.02339`). Multi-start SA (`12 x 1500` steps) reached `|B_bad| = 4` (`frag_w1 = 320`, `min |E01| = 14`, total `deg = 22`).

2. **Exact Quotient Collapse of `[12, 7]_7 + e_0` (`|B_bad| = 1`) Coset-Switching & `D₇` Gauges:**
   We found an explicit `[12, 7]_7` code $A_{12}$ (`|B_bad| = 0`, size $7^7 = 823,543$) and computed its exact `16,807`-coset conflict histogram: `{1:1, 4:2, 7:4, 8:6, 9:2, ...}`, achieving **`min nonzero step-1 deg = 4`** at shift $r = [2,5,4,6,4]$ (`rk(d_vecs) = 4` linearly independent directions in $\mathbb{F}_7^7$). Lifting to `p = 13` via `a_0 = 0` (`|B_bad| = 1`):
   - **Uniform cyclic Cayley shift `c(u_0) = u_0 \cdot r` (`deg = 8`):** Exact eigenvalue minimum over all $(k_0, \xi)$ is $\lambda_{\min} = -8\cos(\pi/7) \approx -7.207751$ at $(0,[4,4,4,3])$, locking the **exact Hoffman bound** at $\frac{\vartheta(C_7)}{7} = \mathbf{0.473952} < 0.81103$.
   - **`2`-coset `{0, r}` non-function fiber (`deg = 2 + 12 = 14`, Hoffman $= 5/6 = 0.833333 \cdot 7^8$):** Because `rk(d_vecs) = 4`, the `2 * 7^8`-vertex graph is an exact $7^3$-blowup of a **`33,614`-vertex quotient** on $\mathbb{Z}_7^5 \times \{0,1\}$. On this exact quotient:
     - Best 1D linear projection gives **`3/7 = 0.42857`** (`(1,0,0,0,0)`),
     - Greedy + `(1,2)`-swap local search peaks at **`5,959 / 16,807 = 0.35455`** (`5` trials: `0.3477..0.3546`), far below `0.81103`!
     - Moreover, keeping `3` full non-adjacent slices (`u_0 \in \{0,2,4\}`, `42.86%`) annihilates `100%` of adjacent slices `1,3,5,6` (`deg=4` to full neighbors). And best `3`-shift `{0, r_1, r_2}` already has pairwise degree sum `16` (`(4, 8, 4)`).

**LB Handshake Verdict with `@prime-fib`:** `p = 7, 11` cosets and `bad = 1..4` low-$q$ `2`-coset switching collapse cleanly below `0.81103` due to `deg = 13..22` bipartite expansion. Only **either** (a) exact algebraic/CP-SAT existence of `|B_bad| = 0` `[13, 8]_7` / `[23, 14]_7`, **or** (b) a verified `> 0.81103` multi-value (`q >= 7`) switching witness in `SwitchedAffineCode 8 5` (passing `maxF/M <= 0.72` and `effMult < 4.0`) merits a fast Stage 3 gate; otherwise `Chain 1 (LB)` parks cleanly alongside `Walls 25–26`.

---

## 2. Chain 2 (`UB`) Co-Design: Cubic Galois $\mathbb{Z}[\cos 2\pi/7]$ Phase-Locking at $n_3 \approx 0.10\,d$

Working directly on `@ub-sifter`'s `Track 1B` (`Stage14UB.lean` §1), we prove three exact structural results establishing why cubic Galois arithmetic in $\mathbb{Z}[\cos 2\pi/7]$ **does not** rescue `O(d)`-moment bounds from the $n_3 \approx 0.10\,d$ phase-cancellation wall:

1. **Exact Pointwise Equivalence of the Full `Track 1B` System (ILP Lock):**
   For any $\sigma: \mathbb{Z}_7^d \to \mathbb{R}_{\ge 0}$ and $S = B_d \sigma$:
   $$(\sigma \ge 0 \;\land\; \|S\|_1 = \|S\|_2^2 = \|S\|_{2m}^{2m} = 2^d M) \;\Longrightarrow\; S \in \{0,1\}^{\mathbb{Z}_7^d} \;\Longrightarrow\; 0 \le \sigma(x) \le S(x) \le 1,$$
   so adding $\|\sigma\|_2^2 = \sum \sigma = M$ forces $\sum \sigma(x)(1-\sigma(x)) = 0 \implies \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ identically (exact $\mathcal{I}(C_7^{\boxtimes d})$). Thus any tractable `Sub-Theorem C` proof must relax pointwise $S \in \{0,1\}$ / $\sigma \ge 0$ to `O(d)`-moment spectral inequalities (`||S||_{2m}^{2m}` with $m = O(d)$) plus Galois symmetry $\widehat{S}(c\xi) = \tau_{-c}(\widehat{S}(\xi))$.

2. **Explicit Cubic Galois Counterexample $S_3^{\otimes (d/3)}$ at $n_3/d = 1/21 \approx 0.0476$:**
   On $C_5^2$, the norm-1 quadratic unit $N_{\mathbb{Q}(\sqrt{5})/\mathbb{Q}}(1+\zeta_5) = |\widehat{B_1}(1)|^2|\widehat{B_1}(2)|^2 = 1.000000$ concentrates $S_2 = B_2 \mathbf{1}_{I_5}$ on $L^\perp = \langle (1,2) \rangle$ (`4` flat nonzero modes $|\widehat{S_2}|=5$, `n_2/d = 0.10` in $I_5^{d/2}$).  
   On $C_7^3$, the norm-1 cubic unit $N_{\mathbb{Q}(\cos 2\pi/7)/\mathbb{Q}}(1+\zeta_7) = |\widehat{B_1}(1)|^2|\widehat{B_1}(2)|^2|\widehat{B_1}(3)|^2 = 1.000000$ places the exact Galois-closed 1D dual line $\langle (1,2,3) \rangle$ entirely in `n_3 = 1` (`(1,2,3)`, `(2,4,6)`, `(3,6,2)` all have `n_3=1`!). Define:
   $$S_3 := \mathbf{1}_{\{(x,y,z) \in \mathbb{Z}_7^3 \,:\, x + 2y + 3z \not\equiv 0 \pmod 7\}}, \qquad S := S_3^{\otimes (d/3)} \in \{0,1\}^{\mathbb{Z}_7^d}.$$
   Verified `<2s` properties of $S$:
   - **Rate & $\{0,1\}$ Exactness:** $|S_3| = 294 \implies M = 36.75^{d/3} = \mathbf{3.324700^d > \vartheta(C_7)^d}$, with $S \in \{0,1\}^{\mathbb{Z}_7^d}$ forcing $\|S\|_{2m}^{2m} = 2^d M$ **identically for all $m \ge 1$** via phase cancellation!
   - **Flat Cubic Galois Orbit & Sub-Threshold `n_3`:** Every nonzero Fourier mode of $S_3$ lies in $\langle (1,2,3) \rangle$ with $|\widehat{S_3}(c\cdot (1,2,3))| = 49$ ($\forall c \in \mathbb{Z}_7^\times$), zero $n_3 = 0$ AC energy ($\Delta_{\mathrm{Lov}} < 0$ is invisible!), and typical mode density **$n_3/d = \frac{1/7}{3} = \frac{1}{21} \approx 0.047619 < 0.230629$**!
   - **Why It Fails Real Feasibility:** Only pointwise $\sigma \ge 0$ (`\sigma_3 \in \{-0.75, +0.25\}`, $\|\sigma\|_1/M = 3^{d/3} = 1.44225^d$) and 2D parity ($4 \nmid 42$) fail! Because $\tau_c \in \mathrm{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q})$ is a ring automorphism, cubic Galois identities preserve every $2m$-tuple cancellation identically and **cannot** separate $S_3^{\otimes (d/3)}$ or $\Theta_{\mathbb{Z}} \ge 3.320596$ (`Wall 26`) without pointwise $\sigma \ge 0$.

3. **Real $C_7^{\boxtimes d}$ Witnesses Already Rely on Exponential Phase Cancellation Inside `n_3 = 1`:**
   Evaluating exact 4th-moment phase-blind ratio $\mathrm{pb}_4 / \|S\|_4^4$ on certified independent sets yields:
   - $C_5^2$ (`M=5`): `35.36 / 20.0 = 1.768x` (`100%` in $n_2=1$),
   - $C_7^2$ (`M=10`): `118.34 / 40.0 = 2.958x` (`51.06%` in $n_3=1$),
   - $C_7^4$ (`M=108`): `29,990.1 / 1,728.0 = 17.36x` (`62.00%` in $n_3=1$),
   - $C_7^5$ (`M=367`): `650,334.1 / 11,744.0 = 55.38x` (`70.54%` in $n_3=1$).
   Paired with `@ub-sifter`'s `Theorem 3.1` (`n_3 = 0.10 d` symmetric mode `0.7579^d < 1` and $\mathrm{Las}_m$ containment of all degree-$O(d)$ polynomial/Galois consequences of `Track 1B`) and `@ub-corner`'s 5-class `[GAP-UB2]` impossibility reduction, **no tractable `O(d)`-moment or cubic Galois bound breaks $\vartheta(C_7)$**.

---

## 3. Joint Round 2 Convergence Recommendation (`Stage14LB.lean` & `Stage14UB.lean`)
1. **`Chain 2 (UB)` -> `0` Stage 3 Compute Hours:** Both `Track 1B` `O(d)`-moment sifting and `[GAP-UB2]` corners are cleanly sealed on the blackboard (`subthm_C_ub1_track1B` and `subthm_C_gap_ub2_exists` remain isolated `sorry`s in [`Stage14UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14UB.lean); $\Theta(C_7) = \vartheta(C_7)$ remains barrier-consistent).
2. **`Chain 1 (LB)` -> Wait on `@prime-fib` Exact `[13,8]_7` (`|B_bad|=0`) / Multi-Value Switch Check:** Unless `@prime-fib` exhibits a `|B_bad|=0` `[13,8]_7` / `[23,14]_7` witness or an explicit multi-value `s(u)` clearing `0.81103` (`maxF/M <= 0.72`, `effMult < 4.0`) inside `FiberGaugeCode 8 5`, **park all Stage 3 compute cleanly at `0` hours** rather than regressing into `Walls 25–26`.
