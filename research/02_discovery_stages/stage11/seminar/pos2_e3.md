# Stage 2B Round 2 Cross-Examination & Mutation — E3 (Cubic Pisot $\mathcal{R}_7$, Discrepancy & Phason Catalysis)

**Theorist:** E3 (Aperiodic Quasicrystals, Cut-and-Project Harmonic Geometry & Pisot Discrepancy Theorist)  
**Inputs Audited:** [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/redteam_round1.md), [`pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md), [`pos1_e2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e2.md), [`pos1_e3.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e3.md), [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md), [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md), [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean)  
**Certified Benchmarks:** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$; $\Theta(C_7^c) \in [2.036699207167477, 2.109916264]$; $\Theta(C_7 \boxtimes C_7^c) = 7$.

---

## Executive Round 2 Verdict

1. **Clean Concessions (`E3-UB1`, `E3-LB1`, `P2-B / MAQ_d`):** We formally concede Red-Team's mathematical refutations of `E3-UB1` ($r_2^{n_3}$ cancels identically on $S = B_d \sigma$, leaving $H_S \in \{0, 2^d\}$ tautological), `E3-LB1` (`208` $\nmid 7^7 \pm 1$; index-`226` gives $3{,}644 < 3{,}686$; rank-1 $m \mid 7^7+1$ closed by Wall 13; unspecified $W_{\mathcal{R}}$ hits Weil crash), and `P2-B / MAQ_d` (odd-parity $A^7 = -I$ conjugates all 64 patterns to $\mathrm{diag}(-1,1^6)P_\pi$, a Wall 5 orbifold with $3^7 = 2{,}187$ self-conflicts per harmonic).
2. **Joint `UB-1` & `UB-2` Verdict (Concede & Park Stage 3 Compute):** Across `E1 + E2 + E3 + E4`, every current projection of $(\sigma, S = B_d \sigma) \in \{0,1\}^2$ either collapses to `p^*` (`H1–H4`, 2D-plaquette), loses to `Trap 2` ($7^{0.92d}$ high-shell $\mathcal{Z}_7^d$ dephasing), fails against `Bernoulli`, or (if reduced mod 2 via $W(x) = (-1)^{S(x)}$) is defeated by E4's $\frac{6}{7} \cdot 3.5^d$ counterexample $S(u) = 1 - \mathbf{1}_{\sum u_j \equiv 0 \pmod 7}$. **No current `E1–E4` formulation yields a rigorous $\eta_0 > 0$ upper-bound separator.** We recommend **parking both `UB-1` and `UB-2` Stage 3 compute** until an explicit non-quadratic, non-$\mathbb{F}_2$-collapsible mechanism survives all five spoilers on the blackboard.
3. **Sole Surviving Stage 3 Target (`LB` Mutation: `S1-A* + S1-B` Catalytic Multi-Letter Architecture):** We prove cleanly on the blackboard why `E5`'s unstructured `GLC_d` (`P2-A`) cannot suppress $\bar{d} \approx 44.6..94.9$ to $< 3$ / $< 1$ without collapsing into `LinearPrimeCayley.lean`, confirm Red-Team's `Letter.sep` domination of `O` with a 3-line proof reducing 7-letter `Code`s to 6 letters `{B, N, A, D, H, V}`, and fuse `E3-LB2` into `E5`'s **`S1-A*` (6-letter asymmetric $q=4..6$ `Code` directly on `(R40_w26, R75_w26, R55_w26)` + native `inp.J0_N` re-splitting) + `S1-B` (two-sided $N/B > 1/2$ self-sustaining `hetGao`)**.

---

## 1. Explicit Concessions to Red-Team Round 1 Audit

1. **Concession on `E3-UB1` ([`pos1_e3.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e3.md#L66-L85)):**
   - As Red-Team proved, for **any** $\sigma$ and $S = B_d \sigma$, $\widehat{S}(\xi) = \widehat{B_d}(\xi)\hat{\sigma}(\xi)$ cancels $|\widehat{B_d}(\xi)|^{-1} \propto r_2^{n_3(\xi)}$ identically, giving $\|\sigma\|_2^2 = M$.
   - Every `Bernoulli` $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ satisfies $H_S(x) = 2^d \sigma(x) \in \{0, 2^d\}$ automatically (failing only $S \in \{0,1\}$), while any valid $I \in \mathcal{I}(C_7^{\boxtimes d})$ satisfies $H_V(x) \in \{1, 1 - 2^d\}$ identically.
   - While our Round 1 refutations `R1–R4` remain sound, `E3-UB1` does **not** supply an extensive $\eta_0 > 0$ upper bound on $\alpha(C_7^{\boxtimes d})$ and is **retired from Stage 3**.
2. **Concession on `E3-LB1` ([`pos1_e3.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e3.md#L93-L94)):**
   - Verified `208` does not divide $7^7 \pm 1$ ($7^7+1 = 8 \times 113 \times 911$; $7^7-1 = 6 \times 29 \times 4733$), index `226` yields $3{,}644 < 3{,}686$, and all rank-1 cyclic lattices $m \mid 7^7+1$ are closed by `Wall 13`.
   - Unspecified trace-quadratic syndrome cuts $H(x)+Q(x) \in W_{\mathcal{R}}$ hit the same Weil equidistribution wall ($\bar{d} = 44.61$ at $d=7$) as `E5`'s `GLC_d`. `E3-LB1` is **retired completely**.

---

## 2. Peer Cross-Examination: Why Current `UB-1` (`E1–E4`) and `UB-2` (`E4`) Must Park Compute

### 2.1 Auditing `E1 + E2 + E3 + E4` on `UB-1` Against All Five Red-Team Spoilers

Let $\mathcal{S}_5 := \{\text{p}^*,\ \text{Bernoulli}((\vartheta/7)^d),\ \text{Trap 2 }(7^{0.92d}\ \mathcal{Z}_7^d\text{-band}),\ \text{Hoffman }(0.2109\cdot 7^d),\ S_{\mathrm{E4}}(u):=1-\mathbf{1}_{\sum u_j \equiv 0 \pmod 7}\}$. Testing every surviving `UB-1` idea from [`pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md), [`pos1_e2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e2.md), and [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md) yields four clean blackboard verdicts:

1. **Check on `E4`'s Counterexample $S_{\mathrm{E4}}$ (`E3` $\times$ `E2` $\times$ `E4`):**
   Notice why $S_{\mathrm{E4}}(u) = 1 - \mathbf{1}_{\sum u_j \equiv 0 \pmod 7} \in \{0,1\}^{\mathbb{Z}_7^d}$ defeats **ALL** $\mathbb{F}_2$ Wilson-loop inequalities on $W(x) = (-1)^{S(x)}$ (`E2` Mandate 2) simultaneously:
   - Because $S_{\mathrm{E4}}$ has sum $6 \equiv 0 \pmod 2$ on every 7-line, $S_{\mathrm{E4}} \in \mathrm{im}_{\mathbb{F}_2}(B_d)$, so **every** loop product $\prod_{x \in L} W(x) = +1$ for $L \in \ker_{\mathbb{F}_2}(B_d^T)$ holds identically on $S_{\mathrm{E4}}$ at rate $\frac{6}{7} \cdot 3.5^d$!
   - **Where $S_{\mathrm{E4}}$ actually breaks (`E3` diagnostic):** Over $\mathbb{R}$ (not $\mathbb{F}_2$), $\sigma = B_d^{-1} S_{\mathrm{E4}}$ satisfies
     $$\sigma(x) = 2^{-d} - \frac{1}{7}\sum_{k=0}^6 \frac{\omega_7^{k \sum x_j}}{(1+\omega_7^k)^d},$$
     whose $k = \pm 3$ terms blow up exponentially as $\pm \frac{1}{7} r_2^d \approx \pm \frac{1}{7}(2.24698)^d$! Already at $d=2$, $(B_2^{-1} S_{\mathrm{E4}})(0,0) = +1.5$ and $(B_2^{-1} S_{\mathrm{E4}})(0,1) = -0.5 \notin [0,1]$. Thus **nonnegativity $\sigma \in [0,1]$ over $\mathbb{R}$** (NOT $\mathbb{F}_2$ loops of $W(x)$!) is what kills $S_{\mathrm{E4}}$—yet `p^*` and `E2`'s $\mathcal{C}_{\mathrm{slab}}$ (`Trap 1`) **both** satisfy $\sigma = B_d^{-1}S \in [0,1]$!

2. **Check on Real-Space $+2$-Bridge Boundary Coupling (`E1` $\times$ `E2` $\times$ `E3`):**
   Consider the real-space face-touching sum between disjoint $2^d$-boxes $S = B_d \sigma \in \{0,1\}$ and void $V = 1 - S$ along axis $j$. A boundary cell $z \in x + \{0,1\}^d$ ($x \in I$) satisfies $z + e_j \in y + \{0,1\}^d$ ($y \in I$) iff $(x, y)$ is a $+2$ bridge ($y_j - x_j \equiv +2 \pmod 7$ and $|y_k - x_k|_{\mathbb{Z}_7} \le 1\ \forall k \ne j$). Hence the exact `S-to-V` boundary density $\sum_z S(z)(1 - S(z + e_j)) = 2^d M - \langle \sigma, B_d^T T_{-e_j} B_d \sigma \rangle$ is a **purely quadratic autocorrelation functional** supported on $\{-1,0,1\}^d$-adjacent shifts—already constrained by `H1–H3`, which collapsed to $\vartheta(C_7)^d$ at $d=4$ (`Wall 20`)!

3. **Check on `E1*` & `E2` Pure Fourier / Wilson-Holonomy:**
   - Red-Team's correction to `E2` Prop. 2 ($\|B_d(\sigma_{\mathcal{Z}}-\sigma_0)\|_2^2 \le (1+o(1))2^d M$) eliminates the last spectral-band blowup claim, while `Trap 2` kills pure $\mathcal{A}_7^d$-vs-$\mathcal{Z}_7^d$ uncertainty (`0.474^d, 0.711^d \to 0`).
   - Meanwhile `E1`'s `O1–O5` proves that at rate $c \in (3.26, \vartheta)$, box volume $(2c/7)^d \to 0$ and $3^d$-ball multiplicity $(3c/7)^d \to \infty$ deprive Pirogov–Sinai void contours $V = 1 - S$ of any dilute Peierls surface gap, and finite $2\times 2$ plaquette `{0,1}` realizations already collapsed (`Wall 20`: `2D-Plaquette + WH-2 = \vartheta^4`).

4. **Honest `UB-1` Convergence Recommendation:**
   Rather than inventing a cosmetic patch that fails one of $\mathcal{S}_5$, **we formally concede that no current `E1/E2/E3/E4` combination produces a rigorous $\eta_0 > 0$ upper bound on $\alpha(C_7^{\boxtimes d})$.** Stage 3 compute on `UB-1` should be **parked** (avoiding a repeat of `Wall 20–21` null sweeps) until a genuinely non-quadratic, non-$\mathbb{F}_2$-collapsible invariant survives $\mathcal{S}_5$ on paper.

### 2.2 Endorsing `UB-2` (`E4`) Park Status
We concur with Red-Team and [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md) (§2.1–2.4): E4's Blackboard Lemma 1 (`Complement-Sacrifice`), Blackboard Theorem 1 ($\mathrm{GR}_m(T) \ge 3.5^d$ via `fitting_block_diag`), `Vrana–Sion` collapse, and `Lozanovskii` $C_5^2$ kill seal all algebraic rank and minimax `UB-2` paths (`Wall 19`). Zero `UB-2` Stage 3 compute should run.

---

## 3. Cross-Examining `E5` (`LB`): Closing `GLC_d`/`MAQ_d` & Consolidating `S1-A* + S1-B`

### 3.1 Blackboard Proof Closing Unstructured `GLC_d` (`P2-A`) & `MAQ_d` (`P2-B`)
1. **Why `GLC_d` (`P2-A`) Cannot Achieve $\bar{d}_{\mathrm{eff}} < 3$ ($d=7$) or $< 1$ ($d=11,13$) Without Linear Collapse:**
   In $\mathcal{V}_d = \{x \in \mathbb{F}_7^d : H^* x \equiv \phi(x) \pmod 7\}$, $x$ and $x+e$ ($e \in \{-1,0,1\}^d \setminus \{0\}$) collide iff $\Delta_e\phi(x) := \phi(x+e)-\phi(x) \equiv H^* e \pmod 7$. Partitioning by the algebraic structure of $\phi : \mathbb{F}_7^d \to \mathbb{F}_7^r$:
   - *Linear ($\deg \phi \le 1$):* $\mathcal{V}_d$ is an affine subspace, capped by `LinearPrimeCayley.lean` / Pigeonhole at $\le 343 \ll 3{,}904$ ($d=7$).
   - *Coordinate-Additive Cubic $\phi_m(x) = \sum c_{m,j} x_j^3$ + Trace-Quadratic:* Even though $(x_j+1)^3 - x_j^3 \bmod 7 \in \{0, +1, +2, -2\}$ misses three residues in $1$D, $> 95\%$ of $e \in \{-1,0,1\}^d$ have Hamming weight $w \ge 3$ ($w_{\mathrm{typ}} \approx \frac{2}{3}d$). Summing $w \ge 3$ independent $\Delta_{e_j}(x_j)$ terms (plus any non-degenerate Trace-quadratic form $\mathrm{Tr}(\alpha_m x^{1+7^m})$) drives $\Delta_e\phi(x)$ rapidly to uniform $7^{-r}$, locking $\bar{d} \approx (3^d - 1)/7^r = 44.61$ ($d=7$), $73.78$ ($d=11$), $94.86$ ($d=13$) and capping random $\alpha(\mathcal{V}_d)$ at $\sim 2{,}862 / 96{,}019 / 553{,}311$ (Red-Team check). Moreover, `Rank #2` (`Wall 22`) already ran $5\times 10^9$ `11 TOPS` GPU moves over **all** $823{,}543$ vertices of $C_7^7$ and stalled at `3,362 < 3,686`, proving heuristic pruning cannot rescue a $\bar{d} = 44.6$ graph.
   - *Factored $\phi(x) = \psi(\Pi x)$ ($\Pi : \mathbb{F}_7^d \to \mathbb{F}_7^k$):* At $d=7$, if $\dim(\ker \Pi \cap \ker H^*) \ge 4$, Pigeonhole ($(3^7-1)/2 = 1{,}093 > 343$) forces $\ker\Pi \cap \ker H^*$ to contain an edge $e \in \{-1,0,1\}^7\setminus\{0\}$, pairing every $x \in \mathcal{V}_7$ with $x+e \in \mathcal{V}_7$. If $\dim(\ker \Pi \cap \ker H^*) = 3$, $\mathcal{V}_7$ is a coset union of a single 3D subspace (`Wall 5`), already killed in [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md#L93) ($\alpha \lesssim 6.4 \times 343 \approx 2{,}195 \ll 3{,}904$).
   **Conclusion:** Retire `P2-A / GLC_d` unless E5 exhibits a specific non-Weil construction analytically proving $\bar{d}_{\mathrm{eff}} < 3$ ($d=7$).
2. **Exact Conjugacy Proof Killing `P2-B / MAQ_d`:**
   For any $A = \mathrm{diag}(\epsilon_0,\dots,\epsilon_6) P_\pi$ with $\prod_{i=0}^6 \epsilon_i = -1$, setting $D = \mathrm{diag}(\eta_0,\dots,\eta_6)$ via $\eta_0 = 1, \eta_{i+1} = \eta_i \epsilon_i$ yields $D A D^{-1} = \mathrm{diag}(-1,1,1,1,1,1,1) P_\pi$. Because $\lambda^7+1 \equiv (\lambda+1)^7 \pmod 7$, $I - A^k$ is invertible mod $7$ for all $k=1..6$, so $(I - A^k)u \in \{-1,0,1\}^7$ deletes $3^7 = 2{,}187$ self-conflicting vertices per $k$ ($A^7 = -I$ deletes $u \in \{\pm 3, 0\}^7$), leaving a `Wall 5` orbifold without constructive `K_3` escape from `719`. Retire `P2-B`.

### 3.2 Repairing `S1-A` (`O`-Elimination Proof) & Merging `E3-LB2` into `S1-A* + S1-B`
1. **3-Line Proof Confirming Red-Team's `Letter.sep` Domination of `.O`:**
   In [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L395-L403), `sep .O X = true` iff $X \in \{B, N\}$, whereas `sep .H X = true` for $X \in \{B, N, A\}$ and `sep .H .O = false`. Let $\tau : \mathcal{L} \to \mathcal{L}\setminus\{O\}$ map $O \mapsto H$ and fix all other letters. For any valid `Code` $C \subseteq \mathcal{L}^q$ and distinct $u \neq v \in C$:
   - $\tau(u) \neq \tau(v)$ (otherwise $u, v$ differ only at positions with $\{O, H\}$, where `sep .O .H = false`, contradicting separation of $u, v$);
   - Any coordinate $j$ separating $u_j, v_j$ has `sep(\tau(u_j), \tau(v_j)) = true` (since `sep .O X => sep .H X`).
   Since `R40_w26, R55_w26, R75_w26` have $w(.O) = w(.H) = w(.V)$, $\tau(C)$ is a valid **6-letter `{B, N, A, D, H, V}` `Code`** with weight $\ge$ original. Thus `.O` adds **zero** `Code` capacity unless `.O` is explicitly re-split inside `hetGao` (`inp.J0_N`).
2. **Surviving Mutated `LB` Architecture (`S1-A* + S1-B`):**
   - **Pre-Flight CPU Gate (`< 1s`):** Bound the maximum asymptotic rate of any `Code` over `(R40_w26, R75_w26, R55_w26)` by the weighted Lovász/fractional-clique bound $\vartheta(G_{\mathrm{non-sep}}, w)$ on `{B, N, A, D, H, V}` (checking whether asymmetric $A \ne D$ lifts the ceiling past $3.258840066218353$).
   - **Stage 3 Track `S1-A*`:** (i) Solve exact $q \in \{4, 5, 6\}$ weighted `Code` MIP/CP-SAT over the 6 effective letters `{B, N, A, D, H, V}` on `(R40_w26, R75_w26, R55_w26)` (exploiting $A \ne D$ asymmetry where `K4a` failed under $H=V, A=D$); and (ii) directly re-split the true `inp.J0_N` sets inside `R40_w26, R55_w26, R75_w26` (using `E3-LB2` $B_5(\phi)$-type phason splits ONLY at the native `hetGao` `.N` level, never blindly lifting `baseR5`'s `sep19` per `hetGao_P_O_eq`).
   - **Stage 3 Track `S1-B`:** Upgrade `J_d` ($d \in \{50, 60, 75\}$) and `R_R` via two-sided self-sustaining `hetGao` ($N/B > 1/2$, preserving `H, V`) prior to a single terminal `S3b -> C2_s3b` harvest.

---

## 4. Direct-Hit Relevance Gate & Stage 3 Verification Spec (Sole Surviving Candidate: `S1-A* + S1-B`)

| Direct-Hit Gate Criterion | Specification for `S1-A* + S1-B` (All Other E3/UB Tracks Parked) |
|---|---|
| **1. Primary Target Link** | An explicit weighted `Code` ($q \in \{4,5,6\}$) or upgraded `hetGao -> S3b -> C2_s3b` realization lifting the certified independent-set rate strictly above `3.258840066218353` (`Wave26Lower.lean`) directly advances the $\Theta(C_7)$ lower bound. |
| **2. Wall Escape** | Bypasses `Wall 5` (no quotient/orbifold), `Wall 12/17` (`m=63` `q=2,3` on `baseR5`), `Wall 13/14` (no $d=6$ Korobov or continuous shifts), and `Wall 22` (`Vec16` fixed-tree `F`-loss and 2-port non-`H_705` ceiling `3.257911`), while fixing `E5`'s `hetGao_P_O_eq` and `O`-domination errors. |
| **3. Sharpness (`C_5 / W32.3 / Soundness`)** | Every `Code` tuple and `HetLeftInput` split must pass exact `Letter.sep` and standalone integer `C_7^{\boxtimes d}` edge-freeness checks; resulting rate stays strictly below $\vartheta(C_7) \le 7/\Theta(C_7^c)$. |
| **4. Falsifiable Kill-Switches** | **(a) CPU LP Gate (`< 10s`):** Prune 6-letter `S1-A*` immediately if weighted $\vartheta(G_{\mathrm{non-sep}}, w)$ on `(R40_w26, R75_w26, R55_w26)` gives asymptotic rate $\le 3.258840066218353$. **(b) CP-SAT/MIP Gate:** Prune `q=4..6` `Code` if exact optimum yields $\le 1.10708 \times 367^{68}$ (at $d=340$-equivalent) or equivalent rate $\le 3.258840066218353$. **(c) `S1-B / J0_N` Gate:** Prune if upgraded `J_{50..75}` + self-sustaining `R_R` ($N/B > 1/2$) or native `inp.J0_N` re-splits fail to beat `3.258840066218353` after terminal `S3b -> C2_s3b`. |
