# Chunk 15 — `Beta-Asym-Spectrum-New-Paradigm` Report

- **Date:** 2026-12-23
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/beta_asym_paradigm/`
- **Deliverables:**
  - `script.py` — self-contained generator & verifier (`python3 -B -W error -m py_compile` clean; `--verify-only` PASS, SHA-256 byte-identical)
  - `results.json` — strict RFC 8259 JSON (`290,860` bytes, `allow_nan=False`, SHA-256 `0b41dde572a0d62b23c558c63358062dc924a79493f2a5457b038a268ff4e309`), full IEEE-754 witness matrices & residuals
  - `REPORT.md` — this summary
- **Certified Ground-Truth Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954`
- **Overall Verdict:** **Both candidate asymptotic-spectrum paradigms cleanly closed with exact proofs, counterexamples, and dual-solver/KKT certificates; neither beats `ϑ(C_7)`.**

---

## 1. Paradigm 1 — Strassen Asymmetric 3-Mode Support Functionals `ρ_θ(T_G)` & CVZ Quantum Functional `F_θ`

### 1.1 Exact Classification & `⊗`-Functoriality of Graph 3-Tensors
For `T(G) = {(u, v, w) ∈ V^3 : r_{12}(u,v) ∧ r_{13}(u,w) ∧ r_{23}(v,w)}`, exact strong-product functoriality `T(G ⊠ H) = T(G) ⊗ T(H)` holds iff each binary relation is conjunctive under `⊠` (`Δ`, `E ∪ Δ`, or `V × V`). Because `Ē ∪ Δ` is **disjunctive** under `⊠`, mixing `Ē ∪ Δ` breaks exact functoriality (`T(G) ⊗ T(H) ⊊ T(G ⊠ H)`).

| Tensor | Definition | Exact `⊠`-functorial? | `T(K̄_m) = D_3(m)`? | Counterexample (`|T_kron|` vs `|T_AB|`, extra) |
|---|---|---|---|---|
| `T_1(G)` | `uv, uw, vw ∈ E ∪ Δ` (clique triple) | **Yes** (`exact=True`) | Yes (`m=2,3`) | None |
| `T_2(G)` | `uv, uw ∈ E ∪ Δ, vw ∈ Ē ∪ Δ` | **No** (`exact=False`) | Yes (`m=2,3`) | `C_5^2`: `625` vs `1025` (`+400`, e.g. `(0,1,9) = (0,0,1)⊗(0,1,4)`); `C_7⊠C̄_7`: `2695` vs `5243` (`+2548`, e.g. `(0,2,10) = (0,0,1)⊗(0,2,3)`) |
| `T_2b(G)` | `uv, uw ∈ Ē ∪ Δ, vw ∈ E ∪ Δ` | **No** (`exact=False`) | **No** | `K_2⊠K̄_2`: `8` vs `20` (`+12`); `C_5^2`: `625` vs `2825` (`+2200`); `C_7⊠C̄_7`: `2695` vs `20531` (`+17836`) |
| `T_3(G)` | `uv, uw ∈ E ∪ Δ, vw ∈ V × V` | **Yes** (`exact=True`) | Yes (`m=2,3`) | None |
| `T_4(G)` | `u = v, uw ∈ E ∪ Δ` | **Yes** (`exact=True`) | Yes (`m=2,3`) | None |
| `T_VC(G)` | `u, v ∈ C ∈ max_cliques(G)` | **Yes** (`max_cliques(G⊠H) = max_cliques(G)×max_cliques(H)`) | Yes (`m=2,3`) | None (mult. err `3.55e-15` on `C_5^2`, `6.39e-14` on `C_7⊠C̄_7`) |

### 1.2 Exact Collapse Theorems for `ρ_θ(T(G)) = 2^{max_{P ∈ P(T)} ∑ θ_j H_2(P_j)}`
1. **Theorem 1A (Exact `n`-collapse for `T_1, T_2, T_2b, T_3, T_4`):** For every graph `G` and every `θ ∈ Δ_2`, `ρ_θ(T(G)) = n`.
   - *Proof:* `Δ_3(G) = {(u,u,u) : u ∈ V(G)} ⊆ T(G)`, so the uniform diagonal law `P(u,u,u) = 1/n` achieves `H_2(P_1) = H_2(P_2) = H_2(P_3) = log_2 n`; conversely every marginal lives on `V(G)` of size `n`, so `H_2(P_j) ≤ log_2 n`.
   - Verified numerically across all `n ≤ 9` Gate v9 graphs at asymmetric `θ = (0.5, 0.3, 0.2)` (`|ρ_lb - n| < 1e-6`, `|ρ_ub - n| < 1e-3`).
2. **Theorem 1B (`T_VC(G)` Gate v9 sweep across 12 `θ ∈ Δ_2` points):** `T_VC(G)` is strictly `⊗`-functorial with exact endpoints `ρ_{(1,0,0)} = ρ_{(0,1,0)} = n` and `ρ_{(0,0,1)} = |max_cliques(G)|`, and KKT gap `< 1e-3` bits across all `14 × 12 = 168` Gate v9 evaluations.
   - **On `C_7`:** `n = 7` and `|max_cliques(C_7)| = 7`. The `Z_7`-invariant witness `P(u, u, {u, u+1 mod 7}) = 1/7` gives `H_2(P_1) = H_2(P_2) = H_2(P_3) = log_2 7`, proving **`ρ_θ(T_VC(C_7)) = 7` identically for all `θ ∈ Δ_2`** (likewise `5` on `C_5`, `7` on `C̄_7`, `25` on `C_5^2`, `49` on `C_7^2` and `C_7⊠C̄_7`, `9` on `H̄_1`, `13` on `C_13`).
   - Selected non-uniform graphs:

| Graph | `n` | `|maxC|` | `χ̄_f(G)` | `ρ_{(1/3,1/3,1/3)}` | `ρ_{(0.5,0.3,0.2)}` | `ρ_{(0,0,1)}` | `min_θ ρ_θ` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `K_2` | 2 | 1 | 1.00000 | — | — | 1.000000 | `1.000000` at `(0,0,1)` |
| `P_6` | 6 | 5 | 3.00000 | 5.646207 | 5.785121 | 5.000000 | `5.000000` at `(0,0,1)` |
| `C_7` | 7 | 7 | 3.50000 | 7.000000 | 7.000000 | 7.000000 | `7.000000` (all `θ`) |
| `H_8` | 8 | 9 | 3.50000 | 8.320335 | 8.190690 | 9.000000 | `8.000000` lb at `(1,0,0)` |
| `G_27` | 27 | 45 | 9.00000 | 32.012040 | 29.904291 | 45.000000 | `27.000000` at `(1,0,0)` |

   - **Why `ρ_θ` misses `χ̄_f(G)`:** `ρ_θ` maximizes marginal entropies over `supp(T)` (pushing toward `min(n, |maxC|)`), whereas `χ̄_f(G)` is a dual *covering* minimization (`∑_{C∋u} w_C ≥ 1`).

### 1.3 CVZ Quantum Functional `F_θ` on Graph 3-Tensors (Bonus Check)
1. **Lovász umbrella 3-tensor `|U_G⟩ = ∑_i |u_i⟩^{⊗3}`:** Exact `⊠`-functorial with `α(G) ≤ F_θ(|U_G⟩) ≤ d = rank(Z)`. Across all 7 tested graphs (`C_5: d=3`, `C_7: d=5`, `C̄_7: d=3`, `H_1: d=3`, `H̄_1: d=7`, `P_6: d=3`, `H_8: d=5`), Kempf–Ness `GL_d^3` semistability drives `ρ_1 = ρ_2 = ρ_3 = I_d/d`, collapsing **`F_θ(|U_G⟩) = d`** to `< 1e-6` for both `θ = (1/3,1/3,1/3)` and `θ = (0.5,0.3,0.2)` (e.g., `C_7`: `F_id = 4.17886 → F_sup = 5.000000 > ϑ(C_7) = 3.317667`).
2. **Circulant clique 3-tensor `Φ_{C_n}(a) = ∑_u e_u^{⊗3} + a ∑_{uv∈E} (e_u e_u e_v + perms)`:** DFT-diagonal scaling pushes `ρ_k → I_n/n`, collapsing **`F_θ(Φ_{C_n}(a)) = n`** across all tested `a` (max gap to `n`: `3.70e-10` on `C_5`, `8.18e-10` on `C_7`).

---

## 2. Paradigm 2 — Nov 2026 PDF Audit & Petz–/Sandwiched–Rényi Channel-Divergence Spectrum

### 2.1 Audit of `Arithmetic tensor geometry` (OpenAI, December 9, 2026)
- **Exact mechanism in PDF:** The PDF does **not** state a verbatim "flat-vs-contracting spectral-point dichotomy" theorem. Its actual separation compares:
  - the **flat baseline** `w = P(X) = ∑_j Δ(R_j) log_2 d_j` (Theorem 4.2, p. 10: normalized mean width `δ(V) = W(V) = √(2π) E max_{v∈V} G·v`; Theorem 5.8 & Corollary 5.9, p. 16: modular spectral `d`-flats exist for all `d ≥ 1` under the two-error dyadic preorder `⪯_M`), against
  - **polynomial certificates with strict gap `w - g`** (`1/poly ≤ g = o(1)`), amplified on `X^{⊗t}` against the two-error lower bound (Theorem 1.1 eq. (1.1), Lemma 16.2, Theorems 16.4 & 16.7).
- **Appendix A (Theorem A.1, p. 92 — Gaussian cut formula):** Verified numerically on the optimal `C_5^2` abelian code `{(t, 2t mod 5)}` on a unit segment (`MC = 2.324273` vs exact `log_2 5 = 2.321928`, err `2.35e-3`) and the 3-leg MDS code `{(t, 2t, 3t mod 5)}` on a unit equilateral triangle (`MC = 3.480088` vs exact `1.5 log_2 5 = 3.482892`, err `2.80e-3`). **Crucial limitation:** The `C_5^4` nonlinear keyed-flat code `{(u, 2u, v+u^2, 2v) mod 5}` is **not** an abelian subgroup (explicit witness: `(1,2,1,0) + (1,2,1,0) = (2,4,2,0) ∉ C`), so Theorem A.1 does not apply to nonlinear codes or general graph confusion tensors.
- **Appendix B (Theorem B.1, p. 97 — logistic-law scored exterior powers):** Verified numerically (`E max(0, Z_1 - z) = ln(1 + e^{-z})` for `z ∈ {-0.5, 0, 0.5, 1.0}`, max abs err `3.55e-4`, `9.72e-6` at `z=0`). Depends on Euclidean vertex placement (vanishes at `x_i = 0`, grows with `n` at unit-simplex `x_i = e_i`); does not yield a new `G ≤ H`-monotone functional beating `ϑ(C_7)`.

### 2.2 Universal Purification Lower-Bound Theorem & Pure-State Duality
**Theorem 2A (No valid `D_α` beats `ϑ(G)`):** For every graph `G`, every family of density matrices `{ρ_i}_{i ∈ V(G)}` with `tr(ρ_i ρ_j) = 0` for `ij ∈ Ē(G)`, and every density matrix `σ`:
1. `exp(max_i D_0^{Petz}(ρ_i ‖ σ)) ≥ ϑ(G)`, with equality at the pure Lovász umbrella `ρ_i = |u_i⟩⟨u_i|`, `σ = |c⟩⟨c|`.
2. `exp(max_i D̃_{1/2}(ρ_i ‖ σ)) ≥ ϑ(G)`, with equality at the pure Lovász umbrella.
3. By monotonicity in `α`, **every** Petz–Rényi divergence (`α ∈ [0, ∞]`) and **every** Sandwiched–Rényi divergence (`α ∈ [1/2, ∞]`) satisfies `inf_{ρ_i, σ} exp(max_i D_α(ρ_i ‖ σ)) ≥ ϑ(G)`.

*Proof (4 lines):* Let `P_i = supp(ρ_i)` (`P_i P_j = 0` on `Ē(G)`), let `|Φ_σ⟩ = (√σ ⊗ I)|Ω⟩` purify `σ`, and set `t_i = tr(P_i σ)`. If `min_i t_i = 0` then `D_0 = +∞`; otherwise `|ψ_i⟩ = (P_i ⊗ I)|Φ_σ⟩ / √t_i` satisfies `⟨ψ_i|ψ_j⟩ = tr(σ P_i P_j)/√(t_i t_j) = 0` on `Ē(G)` and `|⟨Φ_σ|ψ_i⟩|^2 = t_i`. Thus `{|ψ_i⟩}` is an orthonormal representation of `Ḡ` with handle `|Φ_σ⟩`, so `exp(max_i D_0^{Petz}) = max_i (1/t_i) ≥ ϑ(G)`. For `D̃_{1/2}`, Cauchy–Schwarz gives `F(ρ_i, σ)^2 = ‖√ρ_i √σ‖_1^2 ≤ ‖√ρ_i‖_2^2 ‖P_i √σ‖_2^2 = tr(P_i σ) = t_i`. □

**Theorem 2B (Exact Pure-State Duality):** For pure states `ρ_i = |u_i⟩⟨u_i|` and any `σ ≻ 0`,
$$\widetilde{D}_{\alpha_S}(|u_i⟩⟨u_i| \,\|\, \sigma) \equiv D_{2 - 1/\alpha_S}^{\mathrm{Petz}}(|u_i⟩⟨u_i| \,\|\, \sigma) \qquad \forall \alpha_S \in [1/2, \infty].$$
Verified to **`0.00e+00`** at `(α_S = 2.0, α_P = 1.5)` across all 13 graphs (and exact `D̃_{1/2} = D_0^{Petz} = log ϑ`, `D̃_∞ = D_2^{Petz}`).

**Theorem 2C (Exact Primal–Dual John-Ellipsoid Form for `D_∞` & Exact Multiplicativity):**
$$\exp\!\big(\min_\sigma \max_i D_\infty(|u_i⟩⟨u_i| \,\|\, \sigma)\big) = \min_{M \succ 0,\; u_i^\top M^{-1} u_i \le 1} \operatorname{tr}(M) = \max_{p \in \Delta_{n-1}} \Big(\operatorname{tr}\!\big((\textstyle\sum_i p_i u_i u_i^\top)^{1/2}\big)\Big)^2.$$
Both sides factor exactly under `⊗`, proving exact `⊠`-multiplicativity on product umbrellas.

### 2.3 Exact Numerical Table (`exp(min_σ max_i D_α(|u_i⟩⟨u_i| ‖ σ))`, Lovász Umbrella)
For `d ≤ 10`, `D_0` and `D_∞` are dual-solver cross-checked (`CLARABEL` + `SCS`, max diff `1.27e-6`); for `d > 10` (`K_1, C_7^2, C_7⊠C̄_7`), `D_0` uses `CLARABEL` directly on full `U` and `D_∞` uses an exact primal–dual Kronecker certificate verified directly on all `n` vertices of `U` (max duality gap `7.23e-9`). *Note:* For pure non-commuting states, `D_α^{Petz}` crosses `D_∞` at `α = 2`; column `P:∞` reports the `α = 8.0` proxy.

| Graph | `d` | `ϑ(G)` | `D_0^P = D̃_{0.5}` | `D_0.5^P` | `D̃_0.75` | `D_1` | `D̃_1.5` | `D̃_2 = D_1.5^P` | `D̃_4` | `D̃_∞ = D_2^P` | `D_∞` gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K̄_2` | 2 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | 2.00000 | `2.89e-14` |
| `K̄_3` | 3 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | `7.46e-09` |
| `P_6` | 3 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | 3.00000 | `8.53e-09` |
| `C_5` | 3 | 2.23607 | 2.23607 | 2.83458 | 2.87579 | 2.91750 | 2.93835 | 2.94528 | 2.95318 | 2.95910 | `4.49e-11` |
| **`C_7`** | **5** | **3.31767** | **3.31767** | **4.33180** | **4.45598** | **4.60728** | **4.69409** | **4.72473** | **4.76079** | **4.78857** | **`1.82e-10`** |
| `C̄_7` | 3 | 2.10992 | 2.10992 | 2.75487 | 2.81446 | 2.87605 | 2.90719 | 2.91758 | 2.92945 | 2.93834 | `1.40e-09` |
| `H_1` | 3 | 2.06418 | 2.06418 | 2.72042 | 2.78759 | 2.85769 | 2.89333 | 2.90524 | 2.91886 | 2.92908 | `1.64e-10` |
| `H̄_1` | 7 | 4.36009 | 4.36009 | 5.74626 | 5.94209 | 6.20178 | 6.36241 | 6.42123 | 6.49190 | 6.54739 | `1.19e-11` |
| `H_8` | 5 | 3.30169 | 3.30169 | 4.44167 | 4.69611 | 4.72172 | 4.74927 | 4.76324 | 4.78493 | 4.80705 | `5.52e-09` |
| `K_1` | 21 | 9.00000 | 9.00000 | 15.63226 | 16.56410 | 17.72274 | 18.40854 | 18.65523 | 18.94896 | 19.17780 | `1.11e-09` |
| `C_5^2` | 9 | 5.00000 | 5.00000 | 8.03482 | 8.27017 | 8.51179 | 8.63389 | 8.67467 | 8.72129 | 8.75625 | `6.51e-10` |
| `C_7^2` | 25 | 11.00692 | 11.00692 | 18.76448 | 19.85578 | 21.22703 | 22.03443 | 22.32303 | 22.66512 | 22.93039 | `1.74e-09` |
| `C_7⊠C̄_7` | 15 | 7.00000 | 7.00000 | 11.93353 | 12.54120 | 13.25077 | 13.64661 | 13.78477 | 13.94650 | 14.07045 | `7.23e-09` |

*(Exact multiplicativity errors: `C_5^2` — `D_0: 9.68e-14`, `D_1: 1.05e-8`, `D_∞: 3.86e-10`; `C_7^2` — `D_0: 1.46e-8`, `D_1: 1.73e-8`, `D_∞: 3.91e-14`; `C_7⊠C̄_7` — `D_0: 3.49e-9`, `D_1: 2.79e-8`, `D_∞: 1.24e-14`. Note `C_7`'s optimal `σ` is **anisotropic** across its two 2D eigenspaces, strictly improving `D_1` from `4.8574` isotropic to `4.60728`, and `D_∞` from `4.9315` isotropic to `4.78857`.)*

### 2.4 Mixed-State Zero-Error Channel Bounds & Gate 1 Refutations
- **Mixed-state `D_∞` sandwich (`tr(ρ_i ρ_j) = 0` on `Ē(G)`):** Fractional clique cover gives `ρ_i = ∑_{C∋i} w_C |e_C⟩⟨e_C| / ∑_{C∋i} w_C` and `σ = (1/χ̄_f) ∑_C w_C |e_C⟩⟨e_C|`, establishing:
  - `C_5`: `2.23607 ≤ inf exp(D_∞) ≤ min(2.95910, 2.50000) = 2.5`
  - `C_7`: `3.31767 ≤ inf exp(D_∞) ≤ min(4.78857, 3.50000) = 3.5`
  - `C̄_7`: `2.10992 ≤ inf exp(D_∞) ≤ min(2.93834, 2.33333) = 7/3`
  - `H_8`: `3.30169 ≤ inf exp(D_∞) ≤ min(4.80705, 3.50000) = 3.5`
- **Out-of-DPI-range `D̃_{0.25}` refutation:** At `α_S = 0.25 < 1/2`, Sandwiched Rényi violates DPI. On `K̄_2`, `min_σ exp(D̃_{0.25}) = 2.0`, yet on `C_7` with `σ = |c⟩⟨c|`, `exp(D̃_{0.25}) = ϑ(C_7)^{1/3} = 1.491458 < 3 = α(C_7)` (**Gate 1 violated**).
- **Non-orthogonal state refutation:** Relaxing `tr(ρ_i ρ_j) = 0` on `Ē(G)` on `K̄_2` to overlap `⟨u_0|u_1⟩ = 0.5` drops `exp(D_0)` to `4/3 = 1.333333 < 2 = α(K̄_2)` (**Gate 1 violated**).

---

## 3. Verification Status
- `python3 -B -W error -m py_compile script.py`: **PASS**
- `script.py` full run: **PASS** (`40.65 s`, exit `0`, zero warnings)
- `script.py --verify-only`: **PASS** (`results.json` SHA-256 unchanged: `0b41dde572a0d62b23c558c63358062dc924a79493f2a5457b038a268ff4e309`)
- Hygiene: only `script.py`, `results.json`, `REPORT.md` inside `chunk15/beta_asym_paradigm/`; zero `__pycache__`, zero `* 2.*`, zero compiled binaries, strict RFC 8259 JSON.
