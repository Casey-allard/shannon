# OpenAI Family 158 (`χ(ℝ²) = 7`, `a2bbc6fd`) — Permanent Archival & $\Theta(C_7)$ Transfer Index

> **External Archive Pointer (Read-Only on `wick`, Zero External Files in Git):**
> Full ingestion & transfer report (`193` lines, synced to `Casey-allard/shannon`):
> `wick:/mnt/nvme2tb/shannon_external/openai-hadwiger-nelson-7/INGESTION_AND_TRANSFER_REPORT.md`
> Archived upstream source corpus (`1.7 MB`, `openai/math` commit `a2bbc6fd`, Dec 9, 2026):
> `wick:/mnt/nvme2tb/shannon_external/openai-hadwiger-nelson-7/` (`paper1_chi7/`, `paper2_finite_tests/`, `paper3_not5/`, `verification/`, `lean/`).

---

## 1. Corpus Scope & Lean / Verification Architecture

- **Corpus Identity:** `openai/math` Family 158 (Dec 9, 2026; the sole December 2026 combinatorics / distance-graph family in `CONTENTS.md`):
  1. **Paper 1 (`paper1_chi7/`):** *The chromatic number of the Euclidean plane is seven* (`56` TeX sections, Rust/Python `verification/`, Lean 4 `OAI.Geometry.PlaneColoring.Erdos508`).
  2. **Paper 2 (`paper2_finite_tests/`):** *Finite tests for Euclidean distance colorings* (`21` TeX sections; outside Lean scope per `lean/docs/158.md`).
  3. **Paper 3 (`paper3_not5/`):** *The Euclidean plane is not five-colorable* (Sep 23, 2026, `8` TeX sections; contains the original ZFC transfer theorem `[Transfer]`).
- **Certificate Pipeline (`lean/scripts/plane-coloring/`):** `ExportPlaneColoring.lean` exports rule schemas directly from Lean definitions; Rust generators (`src/resolution`, `src/relational`) emit SAT resolution proofs, sixfold cut trees, and relational-algebra `Band` derivations verified inside the Lean kernel (`FiniteModel`, `RelationalAlgebra/Compiler`, `SIMD/PackedTable`).

---

## 2. Core Mathematical Mechanisms in Papers 1–3

### 2.1 Paper 1 & Paper 3 (`χ(ℝ²) = 7` and `χ(ℝ²) > 5`)
1. **ZFC Transfer Theorem (`[Transfer]`, Paper 3 `transfer.tex` & Paper 1 Thm 4.1):** Restricts an arbitrary proper $k$-coloring to the algebraic plane $E$ (closed under $\sqrt{\cdot}$) with rotation group $K$, averages over a Følner sequence of $E \rtimes K$, projects color indicators onto the continuous factor $\mathcal{H}_c = L^2(\mathcal{F}_c)$, and kills the orthogonal remainder $b_i = f_i - p_i$ via **Wild-Character Haar Rigidity** ($\langle b_i, T_z b_i\rangle = 0\;\forall z \neq 0$), yielding a weak measurable $k$-coloring.
2. **Minimal Regular Closed Cover & Baire Persistence (`regular.tex`, Prop. 4.6):** Passes to weak-star compact simplex fields $f_i(S f_i)=0$ ($S =$ unit-circle average, whose square $S^2$ is convolution with an $L^1$ density, making $S$ locally compact $w^* \to L^2_{\mathrm{loc}}$). Minimizing support cost $C(f)$ produces disjoint open interiors $U_i = \operatorname{int} K_i$ and regular closed covers $H_i = \overline{U_i}$. **Baire Persistence** on the Polish space of stationary laws preserves countable closed local events under arbitrarily small compactly supported perturbations (enabling Stroke and No-Burst rules).
3. **Relational-Algebra `Band` & Skeleton (`pipes.tex`, `book.tex`–`schedule.tex`):** Extracts finite circle readings into a `Book` of square configurations and propagates arc-consistency (`Band`), eliminating 5-fold crowns (`Corollary schedule-five`), resolving 4-fold crowns (`knots.tex`), and classifying reciprocal arc chains into **wheel-3**, **wheel-5**, and **pods**, surgered into a locally finite planar skeleton carrying symmetric near/far comparison bits $b(P,Q) \in \{0,1\}$.
4. **Case 1 (No Wheel-5 — Product-Square 1-Cocycle & Odd-Winding Parity, `lift.tex` + `frontier.tex`):** Lifts the angle about one separated hole of a 3-color triple $U$, defines signed product-square increments $I(e,v), V(u,f)$ with square defect $D = 0$ away from opposite spokes, and proves via homotopy invariance (`Lemma 37.3`) that any odd-winding closed walk forces nonzero integral $A \equiv 2 \pmod 4 \neq 0$, confining the component onto two concentric unit circles — contradiction.
5. **Case 2 (Wheel-5 Exists — Voice Equation & Discrete Bonnet–Myers, `voices.tex` + `orbit.tex`):** Labels antipodal pairs of an icosahedron $I$ ($\mathcal{G}(I) =$ truncated icosahedron, gates $ij$). At each gate, symmetric near-comparison matrix $B$ ($B = J - P$ on wheel centers) defines the **Voice Equation**:
   $$\lambda X(p) = m(p)(BX)(p),$$
   where $m(p) \in \mathbb{Z}$ is the signed winding degree of the neighbor-label walk. The **Voice Theorem (Thm 39.3)** establishes trivial hexagon holonomy and exact amplitude preservation $(BX)(p_e) = (BX')(q_e)$ across skeleton edges. Transporting $\operatorname{ev}_{p_0}(X) = (BX)(p_0)$ gives an infinite orbit $\mathcal{O}$ (`k = 1, \lambda = 1` with conserved signed mass $M_g(\phi)=1$), whose turn cycles triangulate a surface $\Sigma \to I$ of valence $5$ (normals) and $10$ (non-adjacent centers) with strictly positive combinatorial curvature ($\le 340^\circ, 352^\circ < 360^\circ$), forcing $\operatorname{diam}(\Sigma) \le \pi \implies |\mathcal{O}| < \infty$ — contradiction.

### 2.2 Paper 2 (`paper2_finite_tests/`)
1. **Finite-Test Density Equivalence in All $d \ge 2$ (`thm:main`):** For any forbidden distance set $D \subset (0,\infty)$, maximum measurable upper Banach density $A_{k,d}(D) = \inf_{P \subset F^d} a_k(P, D_0)$ via successive 2D coordinate-plane rotation averages (`dimensions.tex`).
2. **Two-Cost Monochromatic Edge Functional & Cell-by-Cell Rounding (`defect.tex`, `minimax.tex`, `prop:defect-attain`):** Establishes $B_{k,d}(\delta_1) = \sup_G b_k(G)$ and minimax equality via cell-by-cell rounding with quadratic self-interaction error $\le 2u|A|\lambda((0,\delta_n])$ ($\varepsilon = 0$ when forbidden distances are bounded away from $0$).
3. **Multi-Scale Palette Composition (`scales.tex`) & Cartesian-Power Containers (`sparse.tex`):** Expresses multi-scale packing limits via coarse palettes $S(x)$ earning small-scale reward $v(|S(x)|)$, and approximates $A_{k,d}(\{1\}), B_{k,d}(\delta_1)$ by large-girth bounded-degree subgraphs of $H^{\square r}$.

---

## 3. $\Theta(C_7)$ Transfer Audit: What Fails Literally vs. What Transfers

### 3.1 Non-Transferable Obstructions (`refuted` for direct plug-in)
| Family 158 Mechanism | Exact Failure Mode on $\Theta(C_7)$ / $\mathbb{T}_{3.5}^n$ |
|---|---|
| **ZFC $\to$ Measurable Rotation Rigidity (`[Transfer]`)** | Depends on infinite continuous $SO(2)$ rotation symmetry in $L^2(\mathbb{R}^2)$; $\mathbb{T}_{3.5}^n$ under $\ell_\infty$ has finite symmetry group $B_n = \{\pm 1\}^n \rtimes S_n$, and $\alpha_{\mathrm{cont}}(\mathbb{T}_{3.5}^n) = \alpha(C_7^{\boxtimes n})$ is already established (`Bucket 40`). |
| **Paper 1 Bonnet–Myers Finiteness Contradiction ($\operatorname{diam}\le\pi$)** | Kills an *infinite* planar tiling of fixed $d=2$; independent sets $I_n \subseteq C_7^{\boxtimes n}$ are *finite* for each $n \to \infty$, so finiteness without an exponential upper bound or $\mathbb{Z}_7^{\mathbb{N}}$ stationary limit cannot cap $|I_n|^{1/n}$. |
| **Paper 2 Large-Girth Cartesian Containers (`sparse.tex`)** | Preserves *additive* density $\pm \eta$, whereas $C_7^{\boxtimes n}$ independent sets have exponentially vanishing vertex density $(\vartheta_7/7)^n \approx 0.47395^n \to 0$ (viable only on $\Theta(1)$-density invariants such as $p_2$ or $\vartheta_7^n m_n(s)$). |
| **Paper 2 Zero-Gap Cell Rounding (`prop:defect-attain`, $\varepsilon=0$)** | Requires forbidden distances bounded away from $0$; on $\mathbb{T}_{3.5}^n$, forbidden $\ell_\infty$ distances accumulate at $0$ ($W_s^{\otimes n}(x,x) = +1 > 0$), creating the integrality gap and decaying single-step hole-filling gain (`1.0667 -> 1.0103` on `I_3..I_367`). |

### 3.2 Constructive Adaptations Transferred into Move 111
1. **Track 1 (`S1` + `S4`, `TRACK1_HN_TUNNELING_REPAIR.md`) — `Thms P1.1–P1.4`:** Tube-box palette hierarchy $M_K(u)$ (`Pr_{\mu_S}(\xi_K=0) \le \alpha(C_7^k)/(7/2)^k`), exact 3-cluster identity $3N_3 - N_1 = 2^{n-1}|I_n|(F(1/2)-1)$ (`p_2 = 0` on all $C_5$ controls vs `1.000 -> 0.690` on `I_3..I_367`), exponential tail $\bar{q}(r) \le (\vartheta_7-1)(2u_1)^{-r}$ + wall-drop rate $\le 22.224/(n-1) \to 0$, forbidden wall-jump law $\Delta\chi_j \not\equiv \pm 1 \pmod 7$, 7-ring ceiling $\le 20 < 21$, and `32.5%–38.9%` nonzero 2D $\mathbb{Z}_7$-plaquette holonomy (`0` on $C_5$).
2. **Track 2 (`S1 <-> S6`, `TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md`) — Paper 2 $J_s^{\mathrm{box}}(n)$ & Baire Persistence:** Exact sandwich $\alpha(C_7^{\boxtimes n}) \le -J_s^{\mathrm{box}}(n) \le 1/m_n(s) \le \vartheta_7^n$ on $I_{\mathrm{sep}} = (u_1(C_7), u_1(C_5))$ with signed perturbations $v = -a\mathbf{1}_{I_n} + b\mathbf{1}_{V\setminus I_n}$ and shift-invariant Baire persistence on $\mathbb{Z}_7^{\mathbb{N}}$ coupled to Split-Wake (`V_wake + Delta_dec`) and exterior-KKT `L*`.
3. **Track 3 (`S3`, `TRACK3_S3_ASSOCIATIVE_NONPSD.md`) — Voice Equation Operator Audit:** Tests whether Paper 1's signed indefinite Voice operator $\lambda X(p) = m(p)(BX)(p)$ and holonomy transport cross-pollinated with Move 109 `Class U` 4-tensors and `constantterm/gln` `(Classes × ℝ)` ultralimits yield an associative, non-congruence-closed, non-PSD spectral point in $\Delta(\mathcal{G})$ passing the A3 Calibration Gauntlet.
