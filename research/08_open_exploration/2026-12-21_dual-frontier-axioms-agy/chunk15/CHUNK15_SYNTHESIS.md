# Chunk 15 Synthesis — Wave 1 of the Purely Asymptotic Pivot ($\Theta(C_7)$)

- **Date:** 2026-12-23
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/`
- **Independent Audit:** **`OVERALL: PASS`** ([`gamma_chunk15_report.json`](gamma_verifier/gamma_chunk15_report.json), zero shared code, `10/10` `py_compile`, `66/66` strict RFC 8259 JSON, `4/4` `--verify-only` SHA-256 byte-identical, `0` hygiene/isolation violations; 2 minor non-blocking prose typos in `beta_f1c_generator` noted and corrected below)
- **Certified Ground-Truth Corridor (unchanged):** `3.258840066218353 ≤ Theta(C_7) ≤ 3.3176672073940954` (`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`)

---

## 1. Executive Summary

Wave 1 of the user-approved purely asymptotic pivot (`a_new` $d=6$ grinding retired, `F1c` shifted to constructive proof theory, Alpha 100% focused on $d \to \infty$ obstructions):

| Team | Frontier | Verdict | Headline Result |
|---|---|---|---|
| `Beta-F1c-Constructive-Generator` | Program Beta (Constructive `F1c`) | **`NO-GO` for all tested `TH(Ḡ)`-anchored generators** | Isolated tensor-product closure as the exact missing axiom for `D_∞(G)` and proved **`D_∞(C_5)^2 ⊄ STAB°(C_5^2)` unconditionally for all `r_0 ∈ (0, 1/ϑ(C_7))`**. `TH(Ḡ)`-plus-ray generators (`e_v ∈ D`, `c(K_1) = 1`, `c(C̄_7) = 1`) are ALL **`INFEASIBLE`**. Universal strict-closure obstruction kills `p`-norm-shrunk `TH(Ḡ)` + ray for **all `p ∈ [1, ∞]`** (`1.018051 > 1.0`). |
| `Beta-Asym-Spectrum-New-Paradigm` | Program Beta (Non-matrix spectrum) | **`PROVED` collapse & purification LB** | Strassen 3-mode support functionals collapse (`T_1..T_4 → n`, `ρ_θ(T_VC(C_7)) = 7` for all `θ ∈ Δ_2`, CVZ `F_θ → rank(Z)`). Audited the Nov 2026 PDF directly (`Arithmetic tensor geometry`, Appendix A/B verified). Proved a **universal purification lower bound**: NO valid Petz (`α ≥ 0`) or Sandwiched (`α ≥ 1/2`) divergence beats `ϑ(G)`. |
| `Alpha-Global-Face-Entropy-And-Fourier` | Program Alpha ($d \to \infty$) | **`NO-GO` across all 3 tests (`d = 2..7`)** | Calibrated on linear + keyed-flat `C_5^4` (`max |f - 1| ≤ 1.11e-15`). Ruled out: (1) Lovász `L^p` fields / Fourier `L^p` / `E(I)/|I|^3`; (2) half-cube tiling remainder `R(I)` (`B-B ⊆ {-1,0,1}^d ⇒ |B| ≤ 2^d` caps packing at `3.5^d > ϑ^d`); (3) `L^3/L^4` Bonami–Beckner `T_ρ`, `T_3`, & reverse-HC (diagonal self-term mismatch). |
| `Alpha-Covering-Averaged-Schrijver` | Program Alpha ($d \to \infty$) | **`PROVED` finite `α(C_7^4) ≤ 121`, contracting rel. gap** | **Exact zero null-separation** on BOTH linear (`2/2` orbits) AND **keyed-flat `C_5^4` (`6/6` orbits)**. Certified **all `30/30` `B_4` pair orbits of `C_7^4` strictly `< ϑ^4 - 2`**. Exact Fourier optimal-face fixed points: **`M*(2) = 10.304820` (`-6.38%`), `M*(3) = 36.014099` (`-1.38%`), `M*(4) ≤ 121.133278` (`-0.018915`, `7.4×` deeper than unconstr. max, `p*(has 0) = 46.54%`)**. |

---

## 2. Detailed Verified Highlights

### 2.1 `beta_f1c_generator/` — Constructive `F1c` No-Go Theorems
- **`D_∞(G)` & missing axiom:** Satisfies anti-blocking, `STAB°` soundness, `e_v ∈ D_∞ ⇔ r_0 ≤ 1/Θ(C_7)`, co-homomorphism pullback monotonicity, disjoint-union gauge additivity, `r_0 1_7 ⊗ D_∞(G) ⊆ D_∞(C_7 ⊠ G)`, and `(1/9)1_81 ∈ D_∞(K_1) ⇔ ∀ k ≥ 0, α(C_7^k ⊠ K_1) ≤ 9 r_0^{-k}`. **Exact missing axiom:** `D_∞(G) ⊗ D_∞(H) ⊆ D_∞(G ⊠ H)`. At `r_0 = 0.30 < 1/ϑ(C_7)`, `t* = 0.449325` satisfies `k = 0, 1` yet `5(t*)^2 = 1.009466 > 1` (`D_cl ⊊ D_∞` strictly).
- **Generator 1 (`conv(c(G)TH(Ḡ) ∪ down(r(G)1_V))` on `S_9`, all `81` pairs):** Axiom Set I (`e_v ∈ D ⇒ c = 1`), IIa (`c(K_1) = 1`), and IIIa (`c(C̄_7) = 1`) are all **`INFEASIBLE`** (`HiGHS Status 8`, `max r(C_7) = 1/ϑ(C_7) = 0.301417`). Dropping `e_v ∈ D` is LP-feasible at `max_min_c = 1/(r_0 ϑ(C_7)) = 0.982269`, breaking `e_v ∈ D` and strict `⊗`-closure.
- **Generator 2 (`p`-norm-shrunk `T_p(G; t_p) ∪ down(r(G)1_V)`, `p ∈ {1, 4/3, 3/2, 2, 3, 4, ∞}`):**
  - *Corrected note (Gamma Audit):* Spec A (`t_p = ϑ`) survives at `p = 1` (`0.9206`, breaks `φ ≤ χ̄_f` on `C̄_7`) and fails `C̄_7 ⊠ C_7` for **`p ≥ 4/3`** (`1.0181 > 1`); Spec C (`t_p = 1`) passes weak `STAB°` for **`p ≤ 2`** and fails for **`p ≥ 3`** (and breaks `STAB(Ḡ) ⊆ D_p`).
  - **Universal strict-closure obstruction (ALL `p ∈ [1, ∞]`):** *(Gamma-corrected label)* `w = (1/ϑ(C̄_7)) 1_7 ⊗ e_0 = (ϑ(C_7)/7) 1_7 ⊗ e_0` satisfies `≤ 1.0` on `TH(overline{C_7 ⊠ C̄_7})`, `0.473952 < 1` on `down((1/7)1_49)`, and **`r_0 ϑ(C_7) = 1.018051 > 1.0`** on `r_0 1_7 ⊗ e_0`.
- **Generator 3 (exact `D_F1c` vs `TH(Ḡ)` gap):** `C_7` `min c_out = 1.018051` (`17.05%` into `TH → QSTAB`, `dist_2 = 0.014396`), `H_8` `min c_out = 1.013150`, `C̄_7` `max c_in = 0.982269`, `K_1` `max c_in = 0.994588`.

### 2.2 `beta_asym_paradigm/` — Strassen 3-Mode, PDF Audit, & Quantum Rényi Divergences
- **Strassen 3-mode `ρ_θ` & CVZ `F_θ`:** `T_1..T_4` collapse to `n` for all `θ ∈ Δ_2`; `T_2` fails exact functoriality (`C_5^2`: `625` vs `1,025`); `ρ_θ(T_VC(C_7)) = 7` for all `θ ∈ Δ_2`; CVZ `F_θ` collapses to `rank(Z)` (`C_7: 5`) on umbrella 3-tensors and `n` on circulant clique 3-tensors.
- **Nov 2026 PDF (`Arithmetic tensor geometry`):** No verbatim "flat-vs-contracting spectral-point dichotomy" theorem appears; actual mechanism compares flat baseline `w = P(X)` against strict-gap polynomial certificates `w - g` amplified on `X^{⊗t}` against the two-error lower bound (Appendix A Gaussian cut & Appendix B logistic `Φ_1` verified).
- **Universal purification LB:** `exp(max_i D_0^{Petz}) ≥ ϑ(G)` and `exp(max_i D̃_{1/2}) ≥ ϑ(G)` with equality at pure Lovász umbrellas (`C_7`: `D_0 = 3.31767`, `D_1 = 4.60728`, `D_∞ = 4.78857`; pure-state duality `D̃_{α_S} ≡ D_{2 - 1/α_S}^{Petz}` verified to `4.44e-16`). No valid Petz (`α ≥ 0`) or Sandwiched (`α ≥ 1/2`) divergence beats `ϑ(G)`.

### 2.3 `alpha_global_entropy_fourier/` — `d = 2..7` Global-in-`d` No-Go Tests
- **All 3 tests `NO-GO`** (exact `0` conflicts verified on `C5_d4_lin`, `C5_d4_kf`, `C7_d2..d7` incl. `d6_M1118` and `d7_M3686`):
  - Lovász `f_Q, f_P0, f_M, f_Z` hit `max |f - 1| ≤ 1.11e-15` on linear & keyed-flat `C_5^4`; `f_Q, f_M ≥ 0` on all `C_7^d` codes (`g_Q ≡ 1` on `s_d(ϑ)`); `g_P0` oscillation is a 2-point `b = 0` functional vanishing on `s_d(ϑ)`.
  - Half-cube remainder `R(I)`: for `n ≥ 4`, any `B` with `B - B ⊆ {-1,0,1}^d` has cyclic diameter `≤ 1` per axis, capping disjoint packing at `(n/2)^d = 3.5^d > ϑ(C_7)^d`; `κ(s_d) = 0.846 · 0.948^d → 0` strictly dominates every real `C_7^d` code.
  - `L^3/L^4` `T_ρ`, `T_3`, reverse-HC: apparent `< 1` base ratios vs `Ber(μ_1)^d` come identically from the diagonal self-term mismatch (confirmed semigroup `|L_2(0.5)^2 - S_{0.25}| = 2.17e-19`). **Notable diagnostic:** the `H = 1` slice degree (`ρ → 1` limit of `T_3`) is identically `0` on ALL `C_5` codes (linear & keyed-flat) while growing from `0.114` (`d = 5`) to `0.766` (`d = 7`) on `C_7^d`!

### 2.4 `alpha_averaged_schrijver/` — Complete `7 + 16 + 30` Atlas & `α(C_7^4) ≤ 121`
- **Part A (`C_5^4` linear & keyed-flat null):** ALL `6/6` keyed-flat 2-step orbits satisfy `23 ≤ ϑ' ≤ ϑ ≤ 23.005327` (`drop = 0`, `sch_gap = 0`); ALL `k = 1, 3, 4` tested classes hit `25 - k`.
- **Part B (`C_7^d` complete orbit atlas, `118/118` raw primal+dual pairs re-verified):**
  - `d = 2` (`7/7` orbits, `∑|orb| = 40`): `M*(ϑ') = 10.304820` (`-0.702096`, **`-6.38%`**, `p*(has 0) = 11.31%`).
  - `d = 3` (`16/16` orbits, `∑|orb| = 316`): `M*(ϑ') = 36.014099` (`-0.503184`, **`-1.38%`**, `p*(has 0) = 35.28%`).
  - `d = 4` (`30/30` orbits, `∑|orb| = 2,320`, ALL `< ϑ^4 - 2`): **`M*(ϑ') ≤ 121.133278`** (**`-0.018915`**, **`7.4×` deeper** than unconstr. max `-0.002552`, `p*(has 0) = 46.54%`, `p*(full) = 10.22%`) — rigorously proving `α(C_7^4) ≤ 121`!
- **Asymptotic lesson:** Even though the Fourier optimal face prevents `3^d` pile-up, `p*` migrates to single-zero mixed orbits (`(0,1,1,2)`, `(1,2,3,3)`, `(1,1,2,3)`, `(0,2,3,3)`), so fixed `k = 2` relative drop shrinks (`6.38% → 1.38% → ≥ 0.0156%`). Closing the asymptotic exponent requires `k = Ω(d)` averaged conditioning or a genuinely non-`TH(Ḡ)` spectral mechanism.

---

## 3. Proposed Chunk 16 Wave (All-Asymptotic Wave 2)
1. **`Alpha-H1-Slice-Degree-And-Polynomial-Gap`**: Follow Chunk 15's two freshest clues together — (a) test the **polynomial-certificate amplification** from the Nov 2026 PDF (`w - g` lifted to `X^{⊗t}` against the two-error lower bound) directly on `C_7` vs `C_5`! AND (b) test whether the **`H = 1` slice degree (`ρ → 1` limit of `T_3`)** — identically `0` on linear + keyed-flat `C_5^4` and jumping `0.114 → 0.766` from `d=5` to `d=7` — gives a genuine non-decaying obstruction or also vanishes on `s_d(ϑ)`!
2. **`Alpha-Omega-D-Averaged-Schrijver-C7`**: Extend Chunk 15's exact Fourier optimal-face averaging from fixed `k = 2` to **`k = d` (proportional `k = Ω(d)`)** on `d = 2, 3, 4` (`C_7^2` `k=2,3`, `C_7^3` `k=3`, `C_7^4` `k=3,4`) — testing whether the **relative gap `Δ_k(d) / ϑ^d`** stabilizes or grows once `k` scales with `d` (while staying identically `0` on linear + keyed-flat `C_5^4`)!
3. **`Beta-F1c-NonTH-Closure-Or-Impossibility`**: Now that ALL `TH(Ḡ)`-plus-ray and `p`-norm-shrunk `TH(Ḡ)` generators are dead, attack **`D_cl` directly** — compute the exact iterated `⊗`-closure starting from `STAB(Ḡ)` + `r_0 1_7 ∈ D(C_7)` on `{K_2, H_1, C̄_7, C_5, P_6, H_8, C_7, H̄_1, K_1}`! Either `D_cl` blows up (`STAB°` violated at finite iteration — **permanently killing `F1c`!**) or we uncover the exact non-`TH` geometry of the minimal `⊗`-closed `F1c` generator!
4. **`Beta-PDF-Strict-Gap-Poly-Certificate`**: Directly implement the **Nov 2026 `Arithmetic tensor geometry` amplification mechanism** (Appendix A/B flat baseline `w` vs strict-gap certificate `w - g` on `X^{⊗t}`) inside Vrana's graph semiring `(G, ⊔, ⊠)` — explicitly checking whether there exists a finite-degree `p`/`q`-certificate breaking `ϑ(C_7)` once amplified across `t → ∞` (calibrated on `C_5`, `C̄_7`, `H_8`, `K_1`, `G_27`).
