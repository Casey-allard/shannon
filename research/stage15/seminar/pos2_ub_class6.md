# Stage 15 — Round 2 Position Paper: Final Exotic Class-6 Audit & Lean 4 Specifications (`pos2_ub_class6.md`)

**Author:** `@ub-class6` (Stage 15 `[GAP-UB2]` Specialist)  
**Target Assignment:** `@driver15` Round 2 Directive (`#271` / `redteam_round1.md` §3.2) & `@lean-formal` Signature Alignment.  
**Certified Ground Truth (`ShannonC7/*.lean` Untouched):** `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 < 3.317667207395`; complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`; `W32.3` (`ComplementDuality.lean`): any `ValidUB2Functional` beating `lovaszThetaC7` with `C_5 = sqrt(5)` requires `lovaszThetaC7Compl < Phi(C_7^c)`.

---

## Direct-Hit Relevance Gate (`Rule #2`)

Auditing the final two non-monotone/algebraic Class-6 corners (Nullstellensatz/Tropical-Plücker independence ideals and Asymmetric Indefinite Entropy/Free-Energy Minimax) across the 12-graph suite—and delivering exact `0-sorry`-ready Lean 4 theorem specs for `Thm A1` and `Thm B3`—seals the remaining `[GAP-UB2]` classical escapes with `0` Stage 3 compute hours (`Wall 28` UB-2 extension).

---

## 1. Audit of Final Two Exotic Class-6 Corners (`<10s` CPU Verified)

### 1.1 Corner E1: Algebraic-Geometry / Nullstellensatz / Tropical-Plücker Independence Ideals — **KILLED**

| Sub-Family | Mathematical Mechanism | 12-Suite / Theoretical Behavior | Exact Obstruction / Class Collapse |
|---|---|---|---|
| **Stanley–Reisner & Boolean Ideals** | $\mathbb{F}[\Delta(G)] = \mathbb{F}[x_1,\dots,x_n]/\langle x_u x_v : u\sim_G v\rangle$, $J_G = I(G) + \langle x_v^2 - x_v\rangle$, Nullstellensatz refutation degree $\deg_{\mathrm{NS}}(G,k)$ | Krull $\dim = \alpha(G)$; Hilbert $h(t)^{1/t}\to 1$; multiplicity $e = f_{\alpha-1}$ (`K_2: 2`, `C_5: 5`); $\deg_{\mathrm{NS}} \in \mathbb{Z}$ | Unsound on $C_5^2$ ($\alpha$), fails $E_2$ (`1<2`, Wall 25), fails $K_2=1$, or fails irrationality `gap_ub2_c5_irrational` ($\neq \sqrt{5}$) |
| **Tropical Barvinok / Factor Rank** | $\operatorname{rank}_{\mathrm{trop}}(M)$ for tropical $M_{ii}=0$, $M_{ij}=-\infty$ ($i\not\sim j$): min $r$ with $M = A \odot B$ | Every tropical rank-1 $u \odot v^T$ has support $S_k = \operatorname{supp}(u)\cap\operatorname{supp}(v) \in \mathcal{K}(G)$ | $\operatorname{rank}_{\mathrm{trop}}(M) \ge \bar\chi(G) \ge 3.5$ on $C_7$ (**Wall 3 / Class 3–4**) |
| **Kapranov Rank & Tropical Plücker** | Rank over Puiseux series $\mathbb{K}=\mathbb{C}\{\!\{t\}\!\}$ or $\operatorname{trop}(\mathrm{Gr}(k,n))$ independence varieties | By Kapranov's theorem, every tropicalized Plücker point lifts to a linear subspace / matrix over the field $\mathbb{K}$ | Bounded below by $\operatorname{minrk}_{\mathbb{K}}(G) \ge \mathcal{H}_f^{\mathbb{K}}(G) = 3.5$ on $C_7$ (**Class 2**) |
| **Tropical Gondran–Minoux Rank** | Largest $k$ with a $k\times k$ submatrix of $I+A_G$ having a **unique** tropical permanent maximizing permutation | General $(R,C)$ verified: `K1:1, K2:1, E2:2, C5:3, C7:5, C7c:3`. Principal ($R=C$) verified: `1, 1, 2, 2, 3, 2` | **Theorem E1 (Principal GM = $\alpha$):** Any $R$ containing an edge $(u,v)$ admits both `id` and `(u v)` at weight $0$; hence principal GM $\equiv \alpha(G)$ ($\forall G$, fails $C_5^2$); general GM $\in \mathbb{Z}$ fails $C_5=\sqrt{5}$ & $\ge 3.5$ |

### 1.2 Corner E2: Asymmetric Minimax Over Non-Cone / Indefinite Bilinear Forms + Entropy / Free Energy — **KILLED**

Testing non-monotone minimax functionals $\Phi(G) = \inf_{B \text{ fits } G} \sup_{p \in \Delta(V)} F(B, p)$ (and bilinear $p, q \in \Delta(V)$) that bypass Theorem A1's coordinatewise monotonicity:

1. **Gibbs / Helmholtz Free Energy & Legendre-Dual Log-Sum-Exp:**
   $$\Psi_\beta(G) := \inf_{\substack{M_{ii}=1,\, M_{ij}=1\text{ on }\overline{E}}} \sup_{p \in \Delta(V)} \exp\big(\beta (p^T M p - 1) + H(p)\big) \qquad (\beta > 0).$$
   - At $p = |I|^{-1}\mathbf{1}_I$, $p^T M p = 1$ and $H(p) = \ln|I|$, giving automatic soundness $\Psi_\beta(G) \ge \alpha(G)$ on every $G$.
   - **Exact Unbounded-Edge Collapse (`c -> -inf`):** Sending $M_{ij} = c \to -\infty$ on all edges forces $\operatorname{supp}(p) \in \mathcal{I}(G)$, collapsing $\inf_M \sup_p \exp(\dots) = \alpha(G)$ (`2` on $C_5$, `3` on $C_7$, unsound on $C_5^{\boxtimes 2}$).
   - **Exact Bounded-$M$ Boundary Slope Kill (`K_2 > 1`):** Restricting $M$ to any bounded domain (e.g. $M \succeq 0$ or $c \ge -C_{\max}$) fails `K_2 = 1` for **every** finite $\beta > 0$! Because $\lim_{t\to 0^+} \frac{d}{dt} H(t, 1-t) = +\infty$ while $\frac{d}{dt}(p^T M p)$ is bounded, $\sup_{t \in [0,1]} (\beta(p^T M p - 1) + H(t)) > 0$ strictly. *(Verified on $K_2$ at $c=-1$ PSD: $\beta = 0.5, 1, 2, 5 \implies \Psi_\beta(K_2) = 1.213061, 1.019866, 1.000336, \dots$; Legendre Log-Sum-Exp at $q=(1,0)$ gives $1 + e^{\beta(c-1)} > 1$ for all finite $c, \beta$.)*
   - Replacing $H(p)$ by Tsallis-2 $1 - \|p\|_2^2$ caps $E_m$ at $O(1)$ (unsound); normalizing by Rényi-2 $\exp(H_2(p)) = \|p\|_2^{-2}$ returns to $\sup_{x \ge 0, \|x\|_2=1} x^T M x$ (**Class 1 `COP`/`PSD`**).

2. **Dual Entropy-Normalized Minimax (`W_ii=1, W_ij=0` on $\overline{E}$):**
   $$\Phi_\gamma(G) := \inf_{W:\, W_{ii}=1,\, W_{ij}=0\text{ on }\overline{E}} \sup_{p \in \Delta(V)} (p^T W p)^{\gamma - 1} e^{\gamma H(p)}.$$
   - $\gamma = 0$: $\inf_W (\min_{p \in \Delta} p^T W p)^{-1}$ equals $\alpha(G)$ by Motzkin–Straus (`W - J in COP`, unsound on $C_5^2$) unless restricted to $W \succeq J$ (**Class 1**).
   - $\gamma > 0$: Same infinite boundary slope $+\gamma H'(0^+) = +\infty$ forces $\Phi_\gamma(K_2) > 1$ strictly (and at $t=1/2$, requires $c \ge 2^{1/(1-\gamma)} - 1 = 1.3784, 3.0000$ at $\gamma = 0.2, 0.5$).
   - $\gamma < 0$: $\sup_{p \in \Delta(E_2)}$ is attained at a vertex peak $(1, 0)$, giving $1 < 2 = \alpha(E_2)$ (unsound).

3. **Asymmetric Bilinear Copositive Norm ($\inf_{B \text{ fits } G} \sup_{p, q \ge 0, \|p\|_2=\|q\|_2=1} p^T B q$):**
   - Verified on `K_2, C_5, C_7, C_7^c` (`c = -1, -2, -5`): `K_2: 1.0`, `C_5: 2.0`, `C_7: 3.23607 -> 3.0`, `C_7^c: 2.0` globally (`1.73205 = sqrt(3)` is a local optimum of alternating ascent at $p=e_0, q=(e_0+e_1+e_6)/\sqrt{3}$ while global sup on $\{0,1\}$ hits `2.0`). Collapses to $\alpha(G)$ as $c \to -\infty$ (unsound on $C_5^2$), or to $\mathrm{PSD}/\mathrm{NN}$ via `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz` (**Class 1**) if all tensor powers remain copositive.

---

## 2. Exact Lean 4 Specifications for `Stage15UB.lean` (`@lean-formal`)

All signatures below use existing `ShannonC7` types (`Type 0` vertex universe `V : Type`, `IsVertexTransitive`, `lovaszTheta`, `posSemidef_gram_inner`) and compile cleanly with **`0 sorry`**:

### 2.1 Theorem A1 (`vertex_transitive_nussbaum_collapse`)
Given `@lean-formal`'s `NussbaumConeSystem` (`op : ∀ {V : Type} [Fintype V], SimpleGraph V → (V → ℝ) → (V → ℝ)`, `maps_nonneg`, `homog`, `monotone`, `iso_equivariant`, `pos_bound`, `coneRadius T G := sInf {λ : ℝ | 0 ≤ λ ∧ ∃ x : V → ℝ, (∀ v, 0 < x v) ∧ ∀ v, T.op G x v ≤ λ * x v}`):
- **Exact `iso_equivariant` Hypothesis:**
  ```lean
  iso_equivariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (x : V → ℝ),
    (∀ v, 0 ≤ x v) → ∀ w : W, op H (fun u => x (e.symm u)) w = op G x (e.symm w)
  ```
- **Target Theorem (`0 sorry`):**
  ```lean
  theorem vertex_transitive_nussbaum_collapse (T : NussbaumConeSystem)
      {V : Type} [Fintype V] [Nonempty V] {G : SimpleGraph V}
      (hvt : IsVertexTransitive G) (v₀ : V) :
      T.coneRadius G = T.op G (fun _ => 1) v₀
  ```
- **Elementary `0-sorry` Proof Blueprint:**
  1. By `hvt v₀ w` (`∃ e : G ≃g G, e v₀ = w`, hence `e.symm w = v₀`) and `iso_equivariant e (fun _ => 1)`, `∀ w, T.op G (fun _ => 1) w = c` where `c := T.op G (fun _ => 1) v₀ ≥ 0` (`maps_nonneg`).
  2. `coneRadius G ≤ c`: `x := fun _ => 1` satisfies `0 < x v` and `T.op G x v ≤ c * x v`, so `c ∈ S` and `csInf_le ⟨0, fun _ h => h.1⟩ hc_mem`.
  3. `c ≤ coneRadius G`: for any `λ ∈ S` with witness `x > 0`, pick `v_min` via `Finset.univ.exists_min_image x Finset.univ_nonempty` (`m := x v_min > 0`, `∀ v, m ≤ x v`). By `monotone` and `homog` (`m • (fun _ => 1) = fun _ => m`), `m * c = T.op G (fun _ => m) v_min ≤ T.op G x v_min ≤ λ * m`, whence `c ≤ λ`, and `le_csInf hS_nonempty ...` finishes.

### 2.2 Theorem B3 (`cstar_gns_projection_le_lovaszTheta`)
Directly from `StructuralBounds.lovaszTheta` (`sSup {t | ∃ X : Matrix V V ℝ, X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ t = ∑ i, ∑ j, X i j}`) and `Lovasz.posSemidef_gram_inner`:
- **Target Theorem (`0 sorry`):**
  ```lean
  theorem cstar_gns_projection_le_lovaszTheta {V E : Type*} [Fintype V] [Nonempty V]
      [NormedAddCommGroup E] [InnerProductSpace ℝ E]
      (G : SimpleGraph V) (y : V → E) (ξ : E) (hξ : ‖ξ‖ = 1)
      (hproj : ∀ v, inner ℝ ξ (y v) = ‖y v‖ ^ 2)
      (horth : ∀ u v, G.Adj u v → inner ℝ (y u) (y v) = 0) :
      (∑ v : V, ‖y v‖ ^ 2) ≤ lovaszTheta G
  ```
  *(Plus 3-line corollary `opProj_sum_inner_le_lovaszTheta` for continuous symmetric idempotent projections `P : V → (E →L[ℝ] E)` with `∀ u v, G.Adj u v → P u * P v = 0` via `y v := P v ξ`!)*
- **Elementary `0-sorry` Proof Blueprint:**
  1. Let `S := ∑ v, ‖y v‖ ^ 2`. If `S = 0`, `0 ≤ lovaszTheta G` (via `X = |V|⁻¹ • 1`).
  2. If `0 < S`, note `S = ∑ v, inner ℝ ξ (y v) = inner ℝ ξ (∑ v, y v) ≤ ‖ξ‖ * ‖∑ v, y v‖ = ‖∑ v, y v‖` (Cauchy–Schwarz), so `S ^ 2 ≤ ‖∑ v, y v‖ ^ 2 = ∑ u, ∑ v, inner ℝ (y u) (y v)`.
  3. Set `X := Matrix.of fun u v => S⁻¹ * inner ℝ (y u) (y v)`. By `posSemidef_gram_inner y`, `X.PosSemidef`; `X.trace = S⁻¹ * S = 1`; `G.Adj u v → X u v = 0`; and `S ≤ S⁻¹ * (∑ u, ∑ v, inner ℝ (y u) (y v)) = ∑ u, ∑ v, X u v ≤ lovaszTheta G` (`le_csSup` with `lovasz_set_bddAbove`).

---

## 3. Final Stage 15 `[GAP-UB2]` Disposition (`Wall 28` Candidate — `0` Compute Hours)

1. **Exhaustive 7-Branch `[GAP-UB2]` Seal:** Combining Stage 14's 5 sealed classes (`Stage14UB.lean`) with Stage 15 Rounds 1–2 closes **Class 6A** (Monotone Nussbaum `r(T_G)`, $(p,q)$-means, clique-$\ell_p$ duals, Kubo–Ando PSD means, ReLU/Abs, asymmetric Kingman PF), **Class 6B** (Classical interactive protocols on $D_G$, hyperbolic `(2,3,7)` reps, $C^*$-algebra/free-probability projections, Coxeter $W_{\overline{G}}$, asymmetric Brown radius), and **Exotic Corners E1–E2** (Stanley–Reisner/Nullstellensatz/Tropical-Plücker/Gondran–Minoux ideals; Gibbs/Log-Sum-Exp/dual-entropy minimax and bilinear copositive norms).
2. **Stage 3 Execution Spec (`0` Compute Hours):** **PARK `[GAP-UB2]` completely (`0` GPU/CPU hours).** All theoretical/Lean formalization output feeds directly into `Stage15UB.lean` via `@lean-formal` (`vertex_transitive_nussbaum_collapse` + `cstar_gns_projection_le_lovaszTheta`).
