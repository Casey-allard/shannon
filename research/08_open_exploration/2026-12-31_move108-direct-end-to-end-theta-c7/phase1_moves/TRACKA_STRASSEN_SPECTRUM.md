# Track A — Inventing a 4th Family in Strassen's Asymptotic Spectrum $\Delta(\mathcal{G})$ (Move 108)

> **Scope & Status Summary:** Track A attacked Targets **A1–A3** via three structured cross-family adversarial duel rounds (`claude-opus-5-5-high` vs `gemini-4-neon-medium`, plus deterministic verification in `checks/check_trackA_spectrum.py`). **No concrete, computable finite-$N$ functional outside the 3 known families (`Lovász $\vartheta$`, `fractional clique cover $\bar\chi_f$`, and `Haemers fractional minrank $H_f^{\mathbb{F}}$`) passes the full strict A3 Calibration Gauntlet.** Every candidate proposed in Rounds 1–3 either collapsed to a known wall ($\ge \vartheta$, $\ge R_{\mathrm{submod}}$ / $\ge H_f^{\mathbb{C}}$, or $\ge \bar\chi_f$), failed $\alpha$/submultiplicativity, or failed the `W32.3` / $G_{27} \le 7$ simultaneous gauntlet. However, the campaign proved sharp structural equivalences (**Opus Theorem A**), collapsed trace-approximate ultraproduct rank (**$H_\approx(G) \ge R_{\mathrm{submod}}(G)$, matching $H_f^{\mathbb{C}}$ on $C_5, C_7, \overline{C_7}$**), refuted **Krein–Schur** (`Step 14 Thm 14-3A.2`) as a proof of Theorem A or source of $\boxtimes$-submultiplicative points, and isolated the single sharpest open crack for a non-PSD, non-modular 4th family.

---

## 0. Prior-Art Lookup & Broken Assumptions

1. **Prior-art queries executed:** `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "<primitives>"`, and `scripts/archive_search.py` across:
   - **Stage 29 White Space 3:** 3 known families on $\Delta(\mathcal{G})$: $\{\vartheta\}$ (PSD/Hilbert), $\{H_f^{\mathbb{F}}\}$ (field minrank), $\{\bar\chi_f\}$ (fractional clique cover).
   - **Stage 37–38 & Gen23 Wild2:** `Thm 3.3` (single 4-cycle MPS collapse), `Thm D2-3(4)` (Kaplansky parallelogram law / modularity in every $\mathrm{II}_1$ factor), `Thm D2-4` (2-quasitrace collapse), `Thm W2-12(c)` (sealing all 9 3-tensor Strassen/CVZ functionals on $\mathcal{E}_{ab}^+(G) \supseteq \mathcal{T}_3(G)$ at $\ge H_f^{\mathbb{C}}(G)$).
   - **Stage 39 & Stage 41:** `Thms CS39-T2-1..7` and cracks `R1–R3`; `CS41-All-s-PR` and `CS41-Cross-All-s`.
   - **Step 14 & Move 106–107:** `Thm 14-3A.2` (Krein–Schur formulation on $C_5 \boxtimes G_{27}$), `constantterm/gln` Engine 1 (`Classes × R` / cost-complexity / Hahn–Banach ultralimit), and Move 107 collapses (`Ref(Q)` / `CR_{0,2}`, autocorrelation `CatZeroCone`, `ANTI` `G0`).
2. **Broken assumptions targeted in Track A (one-sentence diagnosis per direction):**
   - *(A1)* Replace exact `constantterm/gln` rank/PSD cost-complexity (`Classes × R`) with a **non-submodular, non-2-cut, ultraproduct trace-approximate** morphism valuation $H_\approx$ and **library-envelope closure** $\Phi_1$, breaking exact lattice modularity.
   - *(A2.1)* Replace Move 107's collapsed **autocorrelation** `CatZeroCone` with a **pointwise** graph-support mutual-information cone (`I(\kappa_u; \kappa_v) \ge 0`).
   - *(A2.2)* Replace 2-factor PSD/rank functionals with **trilinear clique-complex CVZ 3-tensors** ($\mathcal{T}_3(G)$) and **asymmetric 3-tensor dual operator norms**, avoiding the $2$-tensor PSD sandwich.
   - *(A2.3)* Replace all-$H$ spectral positivity with **indefinite Krein–Schur fitting** (`Step 14 Thm 14-3A.2`, $M_{G_{27}} = I - A_{G_{27}}$ with inertia $(p,q)=(6,1)$) tested over $C_5^{\boxtimes k} \boxtimes G_{27}$.

---

## 1. Strict A3 Calibration Gauntlet & Cross-Pollination Anchors

Every candidate $\Phi$ is required to satisfy all 16 checks in `checks/check_trackA_spectrum.py` (within `tol = 1e-4`), plus **Track C cross-pollination floors** (`alpha(C7^2 x C5) = 23` and `alpha(C7^3 x C5^2) >= 166`):

| Check / Target | Required Range or Equality | Lovász $\vartheta$ (`numerical`) | $\bar\chi_f$ (`computer-assisted`) | Obstruction / Notes |
|---|---|---|---|---|
| $K_1$ | $\Phi(K_1) = 1$ | `1.0` (PASS) | `1.0` (PASS) | Normalization |
| $C_5$ | $\Phi(C_5) = \sqrt{5} \approx 2.23606798$ | `2.23606798` (PASS) | `2.5` (FAIL) | Breaks modular/classical walls |
| $P_6$ | $\Phi(P_6) = 3$ | `3.00000001` (PASS) | `3.0` (PASS) | Co-homomorphism check: $P_6 \equiv_{\mathrm{co}} \overline{K_3}$ |
| $G_{27}$ | $\Phi(G_{27}) \in [6, 7]$ | `9.00000009` (FAIL) | `9.0` (FAIL) | Breaks PSD/trace positivity wall ($\vartheta = 9$) |
| $\overline{C_7}$ | $\Phi(\overline{C_7}) \in (2.1099162642, \sqrt{5}]$ | `2.10991627` (FAIL) | `2.33333333` (FAIL) | `W32.3` window + $\Phi(C_7)\Phi(\overline{C_7}) \ge 7$ |
| $H_8$ | $\Phi(H_8) \le 3.3016943425$ | `3.30169438` (PASS) | `3.5` (FAIL) | $H_8 \le_{\mathrm{co}} C_7$ witness checked |
| $C_7$ | $\Phi(C_7) < 3.3176672074$ | `3.31766721` (FAIL) | `3.5` (FAIL) | Primary separation target |
| $\sqcup$-additivity | $K_1\sqcup K_1 = 2$, $C_5\sqcup\overline{C_7}$ | PASS | PASS | Exact additivity |
| $\boxtimes$-submult. | $C_5^2, C_7^2, C_5\boxtimes C_7, H_8\boxtimes \overline{H_8}$ | PASS | PASS | Exact submultiplicativity |
| **Track C floor 1** | $\alpha(C_7^2 \boxtimes C_5) = 23$ | $\Phi(C_7^2) \ge 10.2859127$ | $\implies \Phi(C_7) \ge 3.20716584$ | Coupling if $\Phi(C_5)=\sqrt{5}$ |
| **Track C floor 2** | $\alpha(C_7^3 \boxtimes C_5^2) \ge 166$ | $\Phi(C_7^3) \ge 33.2$ | $\implies \Phi(C_7) \ge 3.21400115$ | Tighter Track C floor if $\Phi(C_5)=\sqrt{5}$ |

Exact co-homomorphism witnesses verified in `data/trackA_spectrum.json`:
- $P_6 \equiv_{\mathrm{co}} \overline{K_3}$: forward `[0, 0, 1, 1, 2, 2]`, backward `[0, 2, 4]` (`computer-assisted (exact arithmetic)`).
- $H_8 \le_{\mathrm{co}} C_7$: `[0, 3, 1, 4, 6, 2, 2, 5]` (`computer-assisted (exact arithmetic)`).

---

## 2. Structural Equivalence & Coupling Laws (New Theorems)

### Theorem A (Opus R2/R3 — `proved (written proof, independently reviewed)`)
Let $r_k := \Theta(C_5^{\boxtimes k} \boxtimes G_{27}) \cdot 5^{-k/2}$. Then:
$$\sup_{k \ge 1} r_k \le 7 \iff \exists\,\Phi \in \Delta(\mathcal{G}) \text{ such that } \Phi(C_5) = \sqrt{5} \text{ and } \Phi(G_{27}) \le 7.$$
**Proof:**
- ($\Leftarrow$) By Strassen duality, $\Theta(C_5^{\boxtimes k}\boxtimes G_{27}) \le \Phi(C_5)^k \Phi(G_{27}) \le 5^{k/2}\cdot 7$, so $\sup_k r_k \le 7$.
- ($\Rightarrow$) Since $\Theta(H) = \min_{\Psi \in \Delta(\mathcal{G})} \Psi(H)$ (`Zuiddam 2019`), pick a minimizer $\Phi_k \in \Delta(\mathcal{G})$ achieving $\Phi_k(C_5^{\boxtimes k}\boxtimes G_{27}) = \Theta(C_5^{\boxtimes k}\boxtimes G_{27}) \le 7 \cdot 5^{k/2}$. Multiplicativity gives $\Phi_k(C_5)^k \Phi_k(G_{27}) \le 7 \cdot 5^{k/2}$. Because $\Phi_k(G_{27}) \ge \alpha(G_{27}) = 6$, we obtain $(\Phi_k(C_5)/\sqrt{5})^k \le 7/6$, forcing $\Phi_k(C_5) \to \sqrt{5}$ (using $\Phi_k(C_5) \ge \Theta(C_5) = \sqrt{5}$). By compactness of $\Delta(\mathcal{G})$ (`Zuiddam 2019`), passing to a convergent subsequence yields a limit point $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(G_{27}) \le 7$. $\blacksquare$

### Complement-Tilting Coupling Constraints (`proved (written proof, independently reviewed)`)
Using $\Phi(G)\Phi(\overline{G}) \ge \alpha(G \boxtimes \overline{G}) \ge |V(G)|$ (the diagonal $\{(v,v)\}$ is independent in $G \boxtimes \overline{G}$), any $\Phi \in \Delta(\mathcal{G})$ passing the A3 gauntlet must satisfy:
1. $\Phi(G_{27}) \le 7 \implies \Phi(\overline{G_{27}}) = \Phi(\mathrm{Schl\ddot{a}fli}) \ge 27/7 \approx 3.85714286 > \vartheta(\mathrm{Schl\ddot{a}fli}) = 3$.
2. $\Phi(C_7) < \vartheta(C_7) = 3.31766721 \implies \Phi(\overline{C_7}) > 7/\vartheta(C_7) = 2.1099162642 = \vartheta(\overline{C_7})$ (`W32.3`), and Track C forces $\Phi(C_7) \ge 3.21400115$ whenever $\Phi(C_5) = \sqrt{5}$.
3. $\Phi(C_5) = \sqrt{5} < 2.5 = H_f^{\mathbb{F}}(C_5)$, ruling out $\Phi \ge H_f^{\mathbb{F}}$ globally.

Hence **any passing $\Phi$ is strictly incomparable with $\vartheta$** ($\Phi/\vartheta$ takes values both $>1$ on $\mathrm{Schl\ddot{a}fli}, \overline{C_7}$ and $<1$ on $G_{27}, C_7$, while matching $\vartheta(C_5)=\sqrt{5}$) and **not $\ge H_f^{\mathbb{F}}$**.

---

## 3. Target A1 — `constantterm/gln` Engine-1 Adaptations Evaluated

Every candidate below opens with the mandatory 5-line end-to-end skeleton from $\Delta(\mathcal{G})$ / $\mathcal{S}(\mathcal{G})$ axioms to $\Theta(C_7) < \vartheta(C_7)$.

### Candidate A1.1: Static Library Closure $\Phi_1$ and Coherent Envelope $\Phi_1^{\mathrm{coh}}$ (Opus R1)
**Mandatory 5-line end-to-end proof skeleton:**
1. Define $\Phi_1(G)$ via `gln` Engine-1 optimal convex/conic decomposition over a base graph library $\mathcal{B}$ (initially $\mathcal{B}_0 = \{C_5, G_{27}, \text{cliques}\}$ with cost vector $c = (\sqrt{5}, 7, \dots)$), normalized at $\Phi_1(K_1)=1$ and monotone under $\overline{G} \to \overline{H}$.
2. Force $\sqcup$-additivity via subadditive/superadditive hull over disjoint unions $\Phi_1(G \sqcup H) = \Phi_1(G) + \Phi_1(H)$.
3. Force $\boxtimes$-submultiplicativity by closing the decomposition lattice under tensor products $\mathcal{B}^{\boxtimes}$.
4. Then $\alpha(C_7^{\boxtimes n}) \le \Phi_1(C_7^{\boxtimes n}) \le \Phi_1(C_7)^n$, so $\Theta(C_7) \le \Phi_1(C_7)$ (`Zuiddam 2019`).
5. Evaluating $\Phi_1(C_7) < \vartheta(C_7)$ would imply $\Theta(C_7) < \vartheta(C_7)$.

**Diagnosis & Verdict (`refuted`, `numerical`):**
- **Static $\mathcal{B}_0 = \{C_5, G_{27}\}$ fails $\Phi \ge \alpha$:** Mixing $\Phi_1(\mathrm{Schl\ddot{a}fli}) = \vartheta(\mathrm{Schl\ddot{a}fli}) = 3$ with $\Phi_1(G_{27}) = 7$ yields $\Phi_1(\mathrm{Schl\ddot{a}fli} \boxtimes G_{27}) \le 21.0 < 27 \le \alpha(\mathrm{Schl\ddot{a}fli} \boxtimes G_{27})$ (`data/trackA_spectrum.json`: `Phi1_violates_alpha_on_Sch_x_G27: true`).
- **Coherent Repair $\Phi_1^{\mathrm{coh}}$ fails `W32.3` and $C_7 < \vartheta(C_7)$:** Closing $\mathcal{B}$ under co-homomorphic duality and enforcing $\Phi(G)\Phi(\overline{G}) \ge |V|$ prevents the `Schl\ddot{a}fli x G27` violation by forcing $\mathrm{Schl\ddot{a}fli} \ge 27/7$, but without a new primal certificate on $C_7$ or $\overline{C_7}$ the envelope defaults to $\vartheta$ on $(C_7, \overline{C_7})$, yielding `C7_bar = 2.10991627` (`C7bar_in_W32_3: false`) and `C7 = 3.31766721` (`C7_lt_vartheta: false`).

### Candidate A1.2: Ultraproduct Trace-2-Norm Approximate Haemers Rank $H_\approx(G)$ (Opus R2)
**Mandatory 5-line end-to-end proof skeleton:**
1. Embed $G$ into matrix blocks $Y_{uv} \in M_d(\mathbb{C})$ (with $Y_{uu} \approx I_d$, $Y_{uv} \approx 0$ on non-edges in normalized Frobenius/trace-2 norm $\|\cdot\|_2$, bounded $\|Y_{uv}\|_2 \le C$) and define $H_\approx(G)$ via normalized limit rank $\mathrm{rk}/d$ as approximation error $\epsilon \to 0$.
2. Direct sum $Y \oplus Y'$ proves $\sqcup$-additivity on disjoint unions (with careful error scaling) and normalization $H_\approx(K_1)=1$.
3. Kronecker product $Y \otimes Y'$ aims for $\boxtimes$-submultiplicativity $H_\approx(G \boxtimes H) \le H_\approx(G)H_\approx(H)$.
4. By monotonicity and $\alpha(G) \le H_\approx(G)$ (if exact ultraproduct fit holds), $\Theta(C_7) \le H_\approx(C_7)$.
5. If $H_\approx(C_7) < \vartheta(C_7)$ and $H_\approx(C_5)=\sqrt{5}$, then $\Theta(C_7) < \vartheta(C_7)$.

**Collapse Theorem (`proved (written proof, independently reviewed)` + `numerical`):**
**$H_\approx(G) \ge R_{\mathrm{submod}}(G)$ for every finite graph $G$, and in particular $H_\approx(G) = H_f^{\mathbb{C}}(G)$ on $C_5, C_7, \overline{C_7}$.**
- **Proof:** Passing to the tracial ultraproduct $(R^\omega, \tau)$ of $(M_d(\mathbb{C}), \frac{1}{d}\mathrm{tr})$, uniform $L^2$-bounds $\|Y_{uv}\|_2 \le C$ ensure $S := \sum_{u,v} Y_{uv}^* Y_{uv}$ has finite expectation $\tau(S) \le C^2 n^2$. By Markov's inequality on the spectral projections $P_k = \mathbf{1}_{[0, C^2 n^2 / \delta]}(S)$, we have $\tau(I - P_k) \le \delta$ and uniform operator-norm bound $\|P_k Y_{uv} P_k\|_\infty \le C n / \sqrt{\delta}$. Compressing to the corner $\mathrm{II}_1$ factor $P_k R^\omega P_k$ turns the trace-approximate fit into an **exact** fitting representation over $P_k R^\omega P_k$ at $\tau$-rank $(1+O(\delta)) H_\approx(G)$. By Kaplansky's theorem (`Thm D2-3(4)`), the projection lattice of a $\mathrm{II}_1$ factor is a **modular lattice** with continuous dimension $\tau$; taking $\delta \to 0$ recovers the Bucket 16 submodular rank lower bound $\tau\text{-rank} \ge R_{\mathrm{submod}}(G)$ (via `Thm CS38-Submod-Wall`). Because $R_{\mathrm{submod}}(G) = H_f^{\mathbb{C}}(G)$ on $C_5, C_7, \overline{C_7}$ (`2.5` on $C_5 > \sqrt{5}$, `3.5` on $C_7$, `7/3` on $\overline{C_7}$), $H_\approx$ fails the A3 gauntlet at $C_5$.
- **Numerical Confirmation (`check_trackA_spectrum.py`):** Alternating projections confirm strictly positive violation strictly below $R_{\mathrm{submod}}(G) = H_f^{\mathbb{C}}(G)$ on $C_5, C_7, \overline{C_7}$: `C5 (d=2, r=4): 0.08914591` vs `r=5: 0.0`; `C5 (d=4, r=9): 0.07859536` vs `r=10: 0.0`; `C7 (d=2, r=6): 0.18867722` vs `r=7: 0.0`; `C7_bar (d=3, r=6): 0.08758923` vs `r=7: 0.0`.

### Candidate A1.3: `gln` Engine-1 Rank-Metric (`Lemma R`) & Twisted Group Algebra (`Lemma T`) Variants (Opus R2)
**Mandatory 5-line end-to-end proof skeleton:**
1. Associate to $G$ a cost-complexity valuation over rank-metric approximations (`Lemma R`: bounded rank perturbations of a fitting matrix) or twisted group-algebra representations $\mathbb{C}^\sigma[\Gamma]$ (`Lemma T`).
2. Establish co-homomorphism monotonicity and $\sqcup$-additivity via block direct sums.
3. Establish $\boxtimes$-submultiplicativity via Kronecker tensoring of algebra modules.
4. Conclude $\Theta(C_7) \le \Phi(C_7)$ by Strassen's dual characterization.
5. Evaluate $\Phi(C_7) < \vartheta(C_7)$ to separate capacity from Lovász $\vartheta$.

**Collapse Lemmas (`proved (written proof, independently reviewed)`):**
- **Lemma R (Rank-metric closeness collapses to $H_f$):** Any perturbation $M + E$ with $\mathrm{rk}(E) \le \epsilon n$ in $M_n(\mathbb{F})$ only changes normalized rank by $\epsilon$, so $\liminf \mathrm{rk}/d \ge H_f^{\mathbb{F}}(G)$.
- **Lemma T (Twisted group algebras collapse to $H_f^{\mathbb{C}}$):** Every finite-dimensional twisted group algebra $\mathbb{C}^\sigma[\Gamma]$ embeds into a direct sum of matrix algebras $\bigoplus_i M_{d_i}(\mathbb{C})$, whose normalized rank functional is bounded below by $H_f^{\mathbb{C}}(G)$ ($\ge 2.5$ on $C_5$).

---

## 4. Target A2 — Non-Conic, Geometric (`CAT(0)`), Entropic & Tensor Candidates Evaluated

### Candidate A2.1: Pointwise `CAT(0)` / `EntropyCone` on Graph Vertex Supports
**Mandatory 5-line end-to-end proof skeleton:**
1. Assign to each vertex $u \in V(G)$ a local probability/exponential measure $\kappa_u$ satisfying the pointwise `CAT(0)` curvature inequality $I(\kappa_u; \kappa_v) \ge 0$, vanishing on non-edges of $G$, normalized at $K_1 \mapsto 1$.
2. Enforce disjoint-union additivity via product/independent coupling on $G \sqcup H$.
3. Enforce $\boxtimes$-submultiplicativity via tensor coupling on $G \boxtimes H$.
4. Conclude $\Theta(C_7) \le \Phi(C_7)$ via monotonicity and independence lower bound $\alpha(G) \le \Phi(G)$.
5. Separate $\Phi(C_7) < \vartheta(C_7)$ on the strict gauntlet.

**Collapse Result (`proved (written proof, independently reviewed)` + `numerical`):**
- On discrete vertex supports, requiring $I(\kappa_u; \kappa_v) \ge 0$ globally and $=0$ on non-edges reduces the normalized overlap matrix $X_{uv} = \mathbb{E}[f_u f_v]$ to a **doubly nonnegative ($\mathcal{DNN}$) Gram matrix** ($X \succeq 0$, $X \ge 0$, $X_{uv}=0$ for $uv \in E(G)$, $\mathrm{tr}(X)=1$).
- Maximizing $\sum_{u,v} X_{uv}$ yields exactly **Schrijver's $\vartheta'(G)$**, which matches $\vartheta(G)$ on every vertex-transitive / gauntlet graph (`data/trackA_spectrum.json`: `K1: 1.0`, `C5: 2.23606799`, `P6: 3.00000001`, `G27: 9.00000007`, `C7_bar: 2.10991626`, `H8: 3.30169435`, `C7: 3.31766721`). Fails $G_{27} \le 7$, $\overline{C_7} > 2.1099162642$, and $C_7 < \vartheta(C_7)$.
- Similarly, classical Körner/Rényi graph entropies satisfy $2^{H_\kappa(G)} = \bar\chi_f(G)$ on vertex-transitive graphs (Wall 3: `2.5` on $C_5$, `9` on $G_{27}$), while quantum entropic functionals require PSD density matrices (Wall 1: $\ge \vartheta$, `9` on $G_{27}$).

### Candidate A2.2: Trilinear Clique-Complex 3-Tensor $\mathcal{T}_3(G)$ CVZ Functional & Asymmetric Dual Operator Norm
**Mandatory 5-line end-to-end proof skeleton:**
1. Embed each graph $G$ into a 3-tensor $T_G \in \mathbb{C}^{V\times V\times V}$ supported on $E(\overline{G})$-cliques (or $M_{ab}\delta_{bc}$) and evaluate a 3-tensor Strassen/CVZ spectral point $F^\theta(T_G)$ or asymmetric dual operator norm $\Phi_{\mathrm{op}}^{(3)}(T_G)$.
2. Co-homomorphism maps $G \le_{\mathrm{co}} H$ induce tensor restrictions $T_G \le T_H$, giving monotonicity and normalization $K_1 \mapsto 1$.
3. Direct sum gives $\sqcup$-additivity on disjoint unions.
4. Tensor Kronecker product $T_{G \boxtimes H} = T_G \otimes T_H$ gives $\boxtimes$-submultiplicativity on $\Delta(\mathcal{T}_3)$.
5. Applying $F^\theta(T_{C_7}) < \vartheta(C_7)$ would prove $\Theta(C_7) < \vartheta(C_7)$.

**Diagnosis & Verdict (`refuted`, `computer-assisted (exact arithmetic)` / `numerical`):**
- **Symmetrized 3-tensor $\mathcal{T}_3(G)$:** By `Gen23 Thm W2-12(c)`, $\mathcal{T}_3(G) \subseteq \mathcal{E}_{ab}^+(G)$, sealing all 9 3-tensor Strassen/CVZ functionals at $\ge H_f^{\mathbb{C}}(G)$ (`2.5` on $C_5 > \sqrt{5}$).
- **Corner-only $M_{ab}\delta_{bc}$ on $G_{27}$:** Flattening ranks are `(7, 27, 27)` (`G27_corner_only_7: true`), showing non-symmetric rank $7$ in one mode only, not all three.
- **Asymmetric 3-tensor dual operator norm:** Evaluates on $C_5$ to `2.0824716` (`< \sqrt{5}`!), predicting `4.33668796` on $C_5^2$ if multiplicative, which **violates $\alpha(C_5^2) = 5$** (`asym_3tensor_breaks_submult_on_C5_sq: true`).

### Candidate A2.3: Krein–Schur Indefinite Matrix Fitting (`Step 14 Thm 14-3A.2`) on $C_5^{\boxtimes k} \boxtimes G_{27}$
**Mandatory 5-line end-to-end proof skeleton:**
1. Represent $G_{27}$ via the indefinite fitting matrix $M_{G_{27}} = I - A_{G_{27}}$ with inertia $(p,q)=(6,1)$ ($M = A - B$, $B = \frac{1}{3}J_{27}$, $\mathrm{rk}(A)=6$), and form mixed Krein products $G_H \otimes M_{G_{27}}$ on $H \boxtimes G_{27}$.
2. Monotonicity and normalization come from fitting matrix restrictions along independent sets $I \subseteq V(H \boxtimes G_{27})$.
3. Direct sum gives $\sqcup$-additivity when $(p,q)$ are tracked linearly.
4. If the negative-inertia $q$-correction were bounded uniformly by $5^{k/2}$ as $k \to \infty$ for $H = C_5^{\boxtimes k}$, Theorem A would yield $\sup_k \Theta(C_5^{\boxtimes k} \boxtimes G_{27}) 5^{-k/2} \le 7$.
5. That would imply existence of $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5)=\sqrt{5}, \Phi(G_{27}) \le 7$, breaking the $\vartheta=9$ wall and opening a non-PSD family toward $\Theta(C_7) < \vartheta(C_7)$.

**Exact Refutation (`proved (written proof, independently reviewed)` + `numerical`):**
Krein–Schur is **refuted** both as a proof of Theorem A and as a source of $\boxtimes$-submultiplicative spectral points:
1. **Finite-$k$ SDP test (`check_trackA_spectrum.py`):**
   - On $C_5 \boxtimes G_{27}$, uniform $|I|=15$ is refuted (`LHS = 13.891957 > RHS = 13.416408`), while $|I|=14$ is feasible (`12.958756 <= 13.416408`).
   - On $C_5^2 \boxtimes G_{27}$, uniform $|I|=35$ ($7 \cdot 5$) is feasible (`29.662508 <= 30.0`), while $|I|=36.25$ is refuted (`30.756554 > 30.0`).
2. **Non-uniform subcube fiber blowup (`Neon R3`, `proved` + `numerical`):** On $H = C_5^{\boxtimes k}$, clique-feasibility allows subcube indicator fibers $S = V(C_5^{\boxtimes r}) \times \{0\}^{k-r}$ with $m_x = 6 \cdot 2^{-r}$ and $r = \lfloor \frac{\ln 5}{2\ln(5/2)}k\rfloor \approx 0.878 k$ so $|I| = 6(5/2)^r = \Theta(5^{k/2})$. Then $V_- V_-^T = \frac{1}{3}\sum_x m_x v_x v_x^T$ has eigenvalue along $w = c^{\otimes r} \otimes v_0^{\otimes(k-r)}$ equal to:
   $$\lambda_{\max}(V_- V_-^T) \ge 2\left(\frac{\sqrt{5}}{2}\right)^r = \Omega(1.103^k) \to \infty.$$
   Verified numerically (`r=1: 2.23606798`, `r=2: 2.5`, `r=3: 2.79508497`, exact `r=4: 3.125`, `r=8: 4.8828125`). Thus the attenuation $(1 + \lambda_{\max})^{-1} \to 0$ and the Krein–Schur bound degrades to $\Omega(5^{k/2} \cdot 1.103^k)$ (while rank-bounded $q$-terms scale as $\Theta(2.5^k) \gg 5^{k/2}$, and $\vartheta$ overtakes from $k \ge 3$).
3. **Tensor-power signature algebra (`Opus R3`, `proved` + `computer-assisted (exact arithmetic)`):** Signatures combine as $(p,q)\otimes(p',q') = (pp'+qq', pq'+qp')$. For $(6,1)$ on $G_{27}$, the $k$-th power has exact inertia:
   $$p_k = \frac{7^k + 5^k}{2}, \qquad q_k = \frac{7^k - 5^k}{2}.$$
   (Verified `k=1..5`: `(6,1), (37,12), (234,109), (1513,888), (9966,6841)`). The only $\otimes$-multiplicative combinations are $p_k + q_k = 7^k$ (Wall 2: $H_f^{\mathbb{F}}$) and $\sigma_k = p_k - q_k = 5^k < 6^k \le \alpha(G_{27}^{\boxtimes k})$ (invalid outside $\Delta(\mathcal{G})$).
4. **Mixed-bound counterexample (`Opus R1/R3`):** No mixed bound $\alpha(H \boxtimes G) \le \Phi_1(H)\Psi(G)$ can pair $\vartheta$ with Haemers, since $\alpha(\mathrm{Schl\ddot{a}fli} \boxtimes G_{27}) \ge 27 > 3 \cdot 7 = 21$.

---

## 5. Honest Frontier Closure Map & Surviving Open Implications

### The Four Structural Walls Closing Every Explicit Candidate Tested
1. **Wall 1 — Positivity / Trace ($\ge \vartheta$):** Any tracial state on a PSD (`SDP` or `R^\omega`) Gram object (including pointwise `CAT(0)` $\mathcal{DNN}$ and quantum 3-tensor functionals) yields a feasible Lovász $\vartheta$ solution $\implies \Phi(G_{27}) \ge 9 > 7$.
2. **Wall 2 — Modularity / Linear-Rank ($\ge R_{\mathrm{submod}}$, $\ge H_f^{\mathbb{F}}$):** Ranks in any modular lattice — fields, twisted group algebras (`Lemma T`), rank-metric perturbations (`Lemma R`), $\mathrm{II}_1$ factors (`Thm D2-3(4)`), and ultraproduct $L^2$-approximate fits ($H_\approx(G) \ge R_{\mathrm{submod}}(G)$, matching $H_f^{\mathbb{C}}$ on $C_5, C_7, \overline{C_7}$) — force $\Phi(C_5) \ge 2.5 > \sqrt{5}$.
3. **Wall 3 — Classical / Maximality ($\le \bar\chi_f$, entropic):** Classical Körner/Rényi graph entropies equal $\bar\chi_f$ on vertex-transitive graphs $\implies \Phi(C_5) \ge 2.5$ and $\Phi(G_{27}) \ge 9$.
4. **Wall 4 — Hybridization / Indefinite Signature:** Mixing families violates $\alpha$ (`21 < 27` on $\mathrm{Schl\ddot{a}fli}\boxtimes G_{27}$), `min`/`max` blends fail $\sqcup$-additivity or fail the gauntlet, and $(p,q)$ Krein signatures collapse to rank ($7^k$) or invalid $\sigma = 5^k < 6^k$.

### Single Sharpest Surviving Open Crack (`conjecture` / open separation test)
- **Opus Theorem A Finite-Product Crack:**
  $$\text{Decide whether } \sup_{k, l \ge 1} \frac{\alpha(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes l})}{5^k \cdot 7^l} \le 1 \quad \Big(\text{equivalently } \sup_{k \ge 1} \Theta(C_5^{\boxtimes k} \boxtimes G_{27}) 5^{-k/2} \le 7\Big).$$
  - **What a counterexample changes:** A single explicit independent set with $\alpha(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes l}) > 5^k \cdot 7^l$ **unconditionally refutes** the existence of *any* spectral point $\Phi \in \Delta(\mathcal{G})$ satisfying $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$, closing this entire 4th-family corridor.
  - **First non-trivial finite test instance:** $C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}$ ($5^1 \cdot 7^2 = \mathbf{245}$ cap vs floor $\ge 5 \cdot 36 = \mathbf{180}$, $H_f = \mathbf{306.25}$, $\vartheta = \mathbf{405}$).
- **Constructive Lead (`conjecture`, unproven compatibility):** Non-quantum spectral points in $\Delta(\mathcal{T}_4)\setminus Q$ (4-tensor reductions such as `CR_{0,2}`) or characteristic-$\ne 2$ affine pole-excluding polynomials; monotonicity along the graph $\to$ tensor co-homomorphism embedding remains unproved.

---

## 6. Track B Cross-Pollination Check (Cube-Face Packing & Conservation Law vs. $\Delta(\mathcal{G})$)

Testing whether Track B's two actual-set laws (`Cube-Face Adjacent-Slice Packing` $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7$ and `Exact C_7 Spectral-vs-Corner Conservation Law` $\vartheta_7 \eta + \sum_{r\ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.09783468$) can encode a valid Strassen point $\Phi \in \Delta(\mathcal{G})$ clearing the A3 gauntlet (`refuted` as a direct 2-point / single-letter $\Phi \in \Delta(\mathcal{G})$):

1. **2-Point Bypass (`proved (written proof)` + `numerical`):** Track B's own 2-point mixture $(1-t)g^* + t\delta_0$ at $t=0.17$ satisfies **both** Cube-Face Packing ($\mathbb{E}_{\mu_S}[n_0/n] = 0.83533251 \le 6/7 = 0.85714286$) and the $\eta$-marginal of the Conservation Law ($\mathbb{E}_{\nu_{u_1}}[n_0/n] = (1-t)\cdot 1 + t\cdot \frac{1+2u_1}{7} = 1 - t(1 - 1/\vartheta_7)$, giving $\eta = t(1 - 1/\vartheta_7) = 0.11875918$ and $\vartheta_7 \eta = t(\vartheta_7 - 1) = 0.39400343 \ge 0.09783468$) while retaining exponential growth rate $\vartheta_7 = 3.31766721$. Thus adding those 2-point marginals to Lovász's SDP cannot separate $\Phi(C_7) < \vartheta(C_7)$.
2. **$n=1$ Submultiplicativity Obstruction (`computer-assisted (exact arithmetic)`):** At $n=1$ on $C_7$, $\mathbb{E}_{\mu_S}[n_0/1] = 2|I_1|/7 \le 6/7$ reduces identically to $|I_1| \le 3 = \alpha(C_7)$, which breaks $\boxtimes$-submultiplicativity on $C_7^{\boxtimes 2}$ ($\alpha(C_7^2) = 10 > 3^2$). Relaxing $v_a + v_{a+1} \le 1$ fractionally returns Wall 3 ($\bar\chi_f(C_7)=3.5$, $\bar\chi_f(C_5)=2.5 > \sqrt{5}$).
3. **Why Track B's Binary Subcube Packing Does Not Certify $G_{27} \le 7$ (`computer-assisted (exact arithmetic)`):** On $C_7$, $N[u]$ is covered by $\bar\chi(N[u])=2$ cliques (`N(0)` has size $2$), enabling binary subcubes $Q(w) \subseteq \{-1/2, +1/2\}^{n-1}$ and $C_5$'s Conservation constant vanishes identically (`C5_conservation_rhs_zero = 0.0`). On $G_{27} = \mathrm{SRG}(27,10,1,5)$, `N(0)` has size $10$ forming a matching $5 K_2$ (`bar_chi(N(0)) = 5`), so Cube-Face packing imposes no $G_{27} \le 7$ bound against Wall 1 ($\vartheta(G_{27}) = 9$).
4. **Structural Bridge (`conjecture`):** The $r \ge 2$ corner-clustering term $\sum_{r\ge 2}((2u_1)^r-2u_1)\bar{q}(r)$ genuinely lives in $\ge 3$-body / higher-order tensor correlations invisible to 2-point $\vartheta$, aligning conceptually with Track A's finding that any 4th point in $\Delta(\mathcal{G})$ must arise from non-quantum higher-order tensors ($\Delta(\mathcal{T}_4)\setminus Q$).

---

## 7. Verification Artifacts
- Verification script: `research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/checks/check_trackA_spectrum.py` (passed with `python3 -B -W error`, single-threaded CPU, `status: PASS`).
- Machine-readable results: `research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/data/trackA_spectrum.json`.
- Executive summary: `research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/runs/trackA_summary.md`.
