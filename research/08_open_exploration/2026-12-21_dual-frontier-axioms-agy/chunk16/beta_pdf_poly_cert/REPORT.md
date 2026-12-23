# Chunk 16 — `Beta-PDF-Strict-Gap-Poly-Certificate` Report

- **Date:** 2026-12-23
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk16/beta_pdf_poly_cert/`
- **Deliverables:**
  - `script.py` — self-contained generator & verifier (`python3 -B -W error -m py_compile` clean; `--verify-only` PASS)
  - `results.json` — strict RFC 8259 JSON (`72,668` bytes, `allow_nan=False`, SHA-256 `f65c160fd213ba2d27884f9f6fff425fb184051d3f864da8d63cde59c270937d`), full codewords, witnesses, eigenvalues, & residuals
  - `REPORT.md` — this report
- **Certified Ground-Truth Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954`
- **Overall Verdict:** **Exact Hypothesis-Failure Proof (no strict-gap `w - g` certificate exists across tested SDP / Bose–Mesner `deg ≤ 4` / Fourier / indefinite-opnorm / Galois / Haemers-`𝔽_2` / Appendix A / Appendix B families on `C_7` or `C_7^2`).**

---

## Part A — Exact Hypotheses of `Arithmetic tensor geometry` (OpenAI, Dec 9, 2026)

Every certificate & amplification theorem in the PDF requires specific algebraic, linear, and parity-check hypotheses that were extracted verbatim from the source PDF:

| Result (PDF pages) | Exact Core Hypothesis | Conclusion / Mechanism | Failure Seam on `C_7^{⊠t}` |
|---|---|---|---|
| **Theorem 1.1 & eq. (1.1)** (pp. 2–3) | `Y = ⊗_ν D_{I_ν}(d_ν)` (product of shared indices on `S ⊂ ℝ^2`), `Y = Z + G + L`, `Z ∈ 2^{-b}ℤ`, `G ∈ 2^qℤ`, `α + β < 1` | `(1 - α - β)(P(Y) - P(Z)) ≤ (α+β) diam(S) log_2 D_Y + Δ(S) log_2 3` | No shared-index product `Y` encodes `α(C_7^t)`; `H(T_C)` depends on code `C` and placement `x`. |
| **Theorem 2.1** (p. 6) | `Y` product of shared indices with exact `I_r` flattening blocks; `Y = Z + G + E`, `‖E‖_F ≤ ε‖Y‖_F`, `G ∈ 2^qℤ` | Minor divisibility `≥ 2^{q(s-R)-bR}` vs singular value `≤ (1+ε√(r/s))^s` forces rank lower bound | `B_7 = I + A(C_7)` has `det = 3` (odd), full rank `7` over `𝔽_2` & `ℝ`; `G_27` drops via `rank_{𝔽_2}(I+G_27)=7<9`. |
| **Theorem 4.2** (p. 10) | Convex subset of `ℝ^D` embeds isometrically in a spectral space | `δ(V) = Δ(V) = W(V) = √(2π) E max_{v∈V} G·v`, `G ~ N(0, I_D)` | Evaluates diagonal `D_V(2)` on Euclidean flats, not `α(G^t)`. |
| **Theorem 5.8 & Cor. 5.9** (p. 16) | Modular preorder `⪯_M` (Def. 5.1): dyadic restrictions of `≤ 2^{εn}` copies of `Y^n` with `G_n ∈ 2^{cn}ℤ`, `|L_n| ≤ 2^{-cn}`, height `O(n)` | Existence of modular spectral `d`-flats for all `d ≥ 1` and Hilbert-space invariant modular functionals | `⪯_M` relies on additive linear maps over `ℚ` & `2^q` congruences; strong product `⊠` has disjunctive `Ē ∪ Δ`. |
| **Theorem 8.1** (pp. 27–28) | Modular `k`-flat; `Y` product of shared labels; `Y = Z + L + G` with `D ≥ 2` even, `θ = 1 - α - β > 0` | `θ(w - P_k(Z)) ≤ α K_L + β K_G + Δ(S) h(θ, α, β)` via lattice-box **abelian parity checks** `∑_{x∈P_ν} c_x ≡ 0 (mod q_ν)` | Non-subgroup ISs (`C_5^4` keyed-flat, `C_7^2` opt size 10) have no group-subtraction parity check. |
| **Def. 16.1 & Lemma 16.2** (pp. 76–78) | `X` product of shared labels (`1 ≤ Δ(S) ≤ 3`, `w = P(X)`); integer poly tensor `Φ(z)` with `P(Φ(z')) ≤ u_{ji}` for **all** complex `z'`; `X^{⊗t} = Z + G + L`, `log m ≤ tg/100 + poly`, `∑_i u_{ji} ≤ t(w - g/2)` | **Contradiction** for `t = ⌈J^B⌉`: `P(Z_0) ≤ tw - 47tg/100 + poly + O(log t)` vs `P(Z_0) ≥ tw - O(1)` | Lemma 16.2 forbids `X^{⊗t} = Z+G+L`; requires a *valid* strict-gap `Φ(z')` with `P(Φ(z')) ≤ w - g` uniformly over `ℂ`. |
| **Theorem 16.4** (pp. 79–81) | `K` with `log r, log|disc K|^{1/r} ≤ poly`; (i) all `σ(T)` have bound `w+1`; (ii) `ι(T) ≈ X`; (iii) selected arch. places of weight `ρ > 0` have `Q`-bit approx with bound `w - g`, `ρQ ≥ H/g^4` | Field trace `Tr_{K/ℚ}(ξ U)` + Minkowski covering (Lem. 16.3) yields forbidden (16.3) | On `K = ℚ(cos(π/7))`, `B_*(C_7)` violates **both** (i) (`‖σ_3(B_*)‖_op = 16.75 > w+1`) and (iii) (no conjugate `< w`). |
| **Theorem 16.7** (pp. 82–85) | Fixed prime `p`, fixed affine chart `F(a,b)=0, d(a)≠0` (monic, invertible disc); `‖T - F_v(θ_v)‖_v ≤ 2^{-Q}`; base subset of measure `≥ 1/2` with `Q J^C`-bit approx of bound `w - g` on **every sheet `b`** | Lifted scalar corrections mod `2^q` + all-sheet complex interpolation (Lem. 16.6) yield forbidden (16.3) | Optimal non-linear ISs in `C_7^t` have no algebraic polynomial chart `F_v` or additive mod-`2^q` lift. |
| **Theorem A.1** (pp. 92–96) | `C ≤ ∏_j A_j` finite **abelian subgroup** (or affine coset) | `H(T_C; x) = (√(2π)/2) E_g ∫ log_2 r_{T_C}({j : g·x_j > t}) dt` with `r_{T_C}(S) = |π_S C||π_{J\S} C|/|C|` | Broken by `C_5^4` keyed-flat, `C_5^4` asym keyed-flat, and `C_7^2` opt size 10 (see Part B1). |
| **Theorem B.1** (pp. 97–102) | Spanning columns `v_1,...,v_s ∈ K^r` placed at `x_i ∈ ℝ^d` with scores `t_i ∈ ℝ` | `F = lim M_n/n = E max_{B basis} ∑_{i∈B} (t_i + x_i · Z)`, `Pr(Z·v > u) = (1+e^u)^{-1}` | Explicitly placement-dependent; fails Gate 1 on `K̄_2, K̄_3` (`exp(F) = 1 < m`, see Part B4). |

---

## Part B1 — Appendix A (`Theorem A.1`, `Lemma A.2/A.4`, eq. `(A.7)`) Audit on Linear vs Nonlinear Codes

| Code | `|C|` | Subgroup? | Coset? | `C - C ⊆ C`? (Lem. A.2) | `(A.7)` violations | Block violations | Exact line `[0..d-1]` cut int. (bits) | Unit-simplex cut int. (bits) |
|---|---:|---|---|---|---:|---:|---:|---:|
| `C_5^2_lin` `{(t, 2t)}` | 5 | Yes | Yes | Yes | 0 | 0 | `2.321928` (`log_2 5`) | `2.321928` |
| `C_5^4_lin` `{(u, 2u, v, 2v)}` | 25 | Yes | Yes | Yes | 0 | 0 | `4.643856` (`2 log_2 5`) | `4.643294` (MC) |
| **`C_5^4_quad_keyed_flat`** `{(u, 2u, v+u^2, 2v)}` | **25** | **No** | **No** | **No** | 0 | **1** | **`6.228819` (`log_2 75`)** | **`4.929937`** (MC) |
| `C_5^4_cubic_keyed_flat` `{(u, 2u, v+u^3, 2v)}` | 25 | No | No | No | 0 | 0 | `6.965784` (`log_2 125`) | `5.063219` (MC) |
| **`C_5^4_asym_keyed_flat`** (`2v` if `u=0`, `3v` else) | **25** | **No** | **No** | **No** | **1** | **1** | **`5.643856` (`log_2 50`)** | **`4.824146`** (MC) |
| `C_7^2_subgroup_7` `{(t, 2t)}` (suboptimal) | 7 | Yes | Yes | Yes | 0 | 0 | `2.807355` (`log_2 7`) | `2.807355` |
| **`C_7^2_opt_10`** (optimal IS) | **10** | **No** | **No** | **No** | **1** | **1** | **`2.321928` (`log_2 5`)** | **`2.321928`** |

**Explicit counterexample witnesses:**
1. **`C_5^4_quad_keyed_flat` (`c5_nonlinear_keyed_flat_4d()`):**
   - Non-subgroup witness: `(1, 2, 1, 0) + (1, 2, 1, 0) = (2, 4, 2, 0) ∉ C`; shift by `a = (1, 2, 1, 0)` fails on **`20/25`** codewords (breaks Lemma A.2 shift algebra `P_a P_b = P_{a+b}`).
   - Cut `S = {0, 1} | {2, 3}`: `r = 3` (vs `1` for `C_5^4_lin`!), **non-uniform singular values `[√10, √10, √5]`** (`[3.162278, 3.162278, 2.236068]`, block multiplicities `2, 2, 1`), breaking the equal-Schmidt-coefficient / uniform-block proof of Theorem A.1 (p. 96).
   - Non-linearity strictly *inflates* the Gaussian cut integral (`log_2 75 = 6.228819` vs `log_2 25 = 4.643856` on `[0,1,2,3]`) **with zero increase in code size `|C| = 25`**.
2. **`C_5^4_asym_keyed_flat`:**
   - Valid zero-conflict size-25 optimal IS in `C_5^4`; non-subgroup witness `(0, 0, 1, 0) + (0, 0, 1, 0) = (0, 0, 2, 0) ∉ C`.
   - Cut `S = {0, 1} | {2, 3}`: **actual rank `r = 2`, Theorem A.1 formula `(A.7)` predicts `5 × 9 / 25 = 1.8000` (non-integer, error `+0.2000`)**, **`disj_or_eq = False`** (overlapping non-identical row supports!), **irrational singular values `[4.501343, 2.176675]`**.
3. **`C_7^2_opt_10` (and `C_7^3` divisibility obstruction):**
   - `|C| = 10 ∤ 49 = |ℤ_7^2|`, so **no** optimal IS in `C_7^2` can be a subgroup or affine coset (valid 1D subgroup slopes in `C_7^2` are `[2, 3, 4, 5]`, all of size `7`, giving `√7 = 2.645751 < 3 < √10`).
   - Non-subgroup witness: `(0, 2) + (0, 2) = (0, 4) ∉ C`.
   - Cut `S = {0} | {1}`: **actual rank `r = 5`, formula `(A.7)` predicts `7 × 7 / 10 = 4.9000` (error `+0.1000`)**, **row support sizes `[1, 2]` (breaks Lemma A.4 constant prefix fiber size `m_j`)**, **singular values `[2.0, √2, √2, 1.0, 1.0]`**.
   - In `C_7^3`, `α(C_7^3) = 33 < 49`, so no 2D subgroup IS exists (max subgroup IS size `7`, rate `7^{1/3} = 1.9129 < 3`).

---

## Part B2 — Explicit Search for Strict-Gap `w - g` Certificates Across All 12 Target Graphs

### 2.1 SDP / Lovász / Schrijver / Szegedy / Indefinite Spectral-Norm Bounds (`CLARABEL` + `SCS` cross-checked)
Max `CLARABEL` vs `SCS` discrepancy across all `n ≤ 9` graphs: **`1.27e-06`** (`vartheta`), **`1.26e-05`** (`min ‖M‖_op`).

| Graph | `n` | `ϑ` primal | `ϑ` dual | Duality gap | `min ‖M‖_op` (indef.) | `ϑ - min ‖M‖_op` | `ϑ'` (Schrijver) | `ϑ^+` (Szegedy) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K̄_2` | 2 | 2.00000000 | 2.00000000 | `4.72e-10` | 2.00000000 | `1.65e-09` | 2.00000000 | 2.00000000 |
| `K̄_3` | 3 | 3.00000000 | 3.00000000 | `1.26e-09` | 3.00000000 | `1.86e-09` | 3.00000000 | 3.00000000 |
| `C_5` | 5 | 2.23606798 | 2.23606798 | `4.33e-10` | 2.23606797 | `6.59e-09` | 2.23606799 | 2.23606803 |
| `C_5^2` | 25 | 5.00000000 | 5.00000000 | `1.55e-09` | 7.72542486 | **`-2.7254`** | 5.00000000 | 5.00000000 |
| **`C_7`** | **7** | **3.31766721** | **3.31766721** | **`3.54e-09`** | **3.31766721** | **`-4.80e-10`** | **3.31766721** | **3.31766731** |
| **`C_7^2`** | **49** | **11.00691572** | **11.00691571** | **`1.26e-08`** | **19.64747454** | **`-8.6406`** | **11.00691570** | **11.00691573** |
| `C̄_7` | 7 | 2.10991627 | 2.10991627 | `7.23e-10` | 2.10991626 | `2.10e-09` | 2.10991626 | 2.10991628 |
| `H_8` | 8 | 3.30169438 | 3.30169436 | `1.22e-08` | 3.30457760 | **`-0.00288`** | 3.30169435 | 3.30169435 |
| `H_1` | 9 | 2.06417779 | 2.06417778 | `6.24e-09` | 2.15697318 | **`-0.09280`** | 2.06417777 | 2.06417778 |
| `H̄_1` | 9 | 4.36008957 | 4.36008956 | `1.09e-08` | 4.36008959 | `-2.89e-08` | 4.36008958 | 4.36008958 |
| `K_1` | 81 | 9.00000028 | 9.00000024 | `3.76e-08` | 35.61510297 | **`-26.6151`** | 9.00000000 | 9.00000001 |
| `G_27` | 27 | 9.00000009 | 9.00000003 | `6.57e-08` | 8.99999997 | `5.22e-08` | 9.00000007 | 9.00000000 |

- **Bose–Mesner `deg ≤ 4` symmetric circulant family on `C_7`:** `ℝ[A(C_7)]` has dimension `4`, so every fitting symmetric circulant (`M_{ii} = 1, M_{Ē} = 1`) is `M(y) = J - y A_1`. Optimal `y* = 7/(2(1+cos(π/7))) = 1.8411663963` achieves `λ_max = ‖M(y*)‖_op = ϑ(C_7) = 3.3176672074` with **zero strict gap** (4,001-point grid min `3.318`).
- **Lasserre `θ_2` (`deg = 4` SOS):** `θ_2(C_5) = 2.0000000070 < √5 = 2.2360679775` (**violates `Θ(C_5)` soundness — Gate 1 failure**); `θ_2(C_7) = 3.0000000020 < √10 = 3.1622776602` (violates `C_7^2` multiplicativity).

### 2.2 Exhaustive Haemers `minrank_{𝔽_2}` & Confusability Mod-`p` Ranks (Two-Error Stability)
- **`C_5`:** Exhaustive check of all `2^{10} = 1,024` asymmetric `𝔽_2` fitting matrices gives **`minrank_{𝔽_2}(C_5) = 3`** (`+0.763932` above `√5`).
- **`C_7`:** Exhaustive check of all `2^{14} = 16,384` asymmetric `𝔽_2` fitting matrices gives **`minrank_{𝔽_2}(C_7) = 4`** (`+0.682333` above `ϑ(C_7)`). Witness matrix is block-diagonal `J_2 ⊕ J_2 ⊕ J_2 ⊕ [1]` (the clique cover `χ̄(C_7) = 4`).
- **Confusability matrix ranks `I + A` and `I - A`:**
  - `C_7`: `det(I+A) = 3` (odd!), `rank_ℝ = 7`, `rank_{𝔽_2} = 7`, `rank_{𝔽_3} = 6`, `rank_{𝔽_5} = 7`, `rank_{𝔽_7} = 7`. Because `det(B_7) = 3` is odd, every `B_7 + 2^q G` has `|det| ≥ 1`, so any integer `Z` with `B_7 = Z + 2^q G + L` and `‖L‖_F / ‖B_7‖_F < σ_min(B_7)/‖B_7‖_F = 0.121102` retains full rank `7` (Theorem 2.1 determinant mechanism).
  - **`G_27` positive control:** `rank_ℝ(I + G_27) = 27`, `rank_{𝔽_3} = rank_{𝔽_5} = rank_{𝔽_7} = 27`, yet **`rank_{𝔽_2}(I + G_27) = 7 < 9 = ϑ(G_27)`** (since `I + G_27 ≡ I - G_27 (mod 2)`), and `rank_ℝ(I - G_27) = rank_{𝔽_p}(I - G_27) = 7` for all `p ∈ {2, 3, 5, 7}`!

---

## Part B3 — Galois-Conjugate Audit of `Theorem 16.4` on `K = ℚ(cos(π/7))`

`K = ℚ(cos(π/7)) = ℚ(ζ_7)^+` has degree `r = 3`, discriminant `49`, minimal polynomial `x^3 - x^2 - 2x + 1` for `2 cos(π/7)`, and exact trace `∑_{j=1}^3 σ_j(ϑ(C_7)) = -7` (verified to `< 1e-10`).

| Embedding | `σ_j(ϑ(C_7))` | `B_*(C_7)` `‖·‖_op` | `‖B_*‖_F` | Passes `w+1`? | `< ϑ(C_7)`? | `M_*(C̄_7)` `‖·‖_op` | Passes `w+1`? | `< ϑ(C̄_7)`? |
|---|---:|---:|---:|---|---|---:|---|---|
| `σ_1 (m=1)` | `+3.317667` | `3.317667` | `6.701183` | Yes | No | `2.109916` | Yes | No |
| `σ_2 (m=3)` | `+1.274127` | **`5.158834`** | `9.142618` | **No** | **No** | **`5.493959`** | **No** | **No** |
| `σ_3 (m=5)` | `-11.591794` | **`16.750627`** | `31.599156` | **No** | **No** | `2.445042` | Yes | No |

Neither `B_*(C_7)` nor `M_*(C̄_7)` admits **any** Galois conjugate with operator norm below `w`, and both violate Theorem 16.4's uniform conjugate bound `w + 1` (condition (i)).

---

## Part B4 — Appendix B (`Theorem B.1`) Logistic-Law Scored Exterior Powers

- **PDF Benchmarks Verified:**
  - Rank-1 `[(0,0), (v, -z)] → ln(1+e^{-z})`: max abs error `3.95e-3` across `z ∈ {-1.0, 0.0, 0.5, 1.0}` (20,000 samples, PDF p. 101 normal scale mixture `Z = √(2 ∑ ξ_j / j^2) G`).
  - Rank-2 `[e_1, e_2, e_1, e_1+e_2]` (p. 98): `F_origin = 0.0`, `F_unit_simplex = 2.1577`.
- **Lovász Umbrella Evaluations `exp(F)` (`t_i = 0`):**
  - **`K̄_2, K̄_3` fail Gate 1:** `U_{K̄_m} = I_m` has a unique basis, so `F(I_m; x, 0) = E[∑ x_i · Z] = 0` identically (`exp(F) ≈ 1.0 < m` for all placements `x_i`).
  - **`C_5, C_7, C̄_7, H_1, H̄_1, H_8`:** At `x_i = 0`, `exp(F) = 1.0 < ϑ`; at `x_i = e_i`, `exp(F)` blows up to `16.65, 35.99, 69.01, 170.75, 64.24, 126.28` (non-monotone: `H_1` with `ϑ = 2.064` gives `170.75 > 64.24` for `H̄_1` with `ϑ = 4.360`); at `x_i = u_i`, `exp(F) = 11.71, 25.80, 31.31, 49.04, 58.10, 57.46`.

---

## Part C — Exact Diagnosis & Next-Axiom Specification

1. **Quantitative Lemma 16.2 threshold (conditional):** Using `w = log_2 ϑ(C_7) = 1.730169` bits and `log_2 α_{23}^{1/23} = 1.704359` bits (`g = 0.025810` bits), *if* a valid uniform polynomial certificate `Φ(z')` with `P(Φ(z')) ≤ w - g` and a valid `X^{⊗t} = Z + G + L` decomposition existed, Lemma 16.2 would yield a net gain of `0.47 g = 0.012131` bits/copy (crossing a 100-bit overhead at `t = 8,244`).
2. **Exact replacement required for Shannon capacity `(G, ⊔, ⊠)`:** To port OpenAI's Dec 9, 2026 amplification mechanism to arbitrary non-subgroup ISs of `C_7^{⊠t}`, a new functional must replace **all three** broken seams simultaneously:
   - **(i) Replace `Y = ⊗ D_{I_ν}(d_ν)` / abelian parity checks (Thm. 8.1 & A.1):** Replace group-difference closure `d_i = c_i - c_{i-1}` and equal-size Schmidt blocks with a **non-abelian, subset-monotone** invariant that handles arbitrary non-subgroup ISs (`C_5^4` keyed-flat, `C_7^2` opt size 10).
   - **(ii) Replace `P(Φ(z')) ≤ w - g` over `ℂ`:** Replace linear-tensor restriction monotonicity `⪯_M` (which cannot distinguish `G_27` from `ϑ = 9` in real SDP) with a **characteristic-`p` / non-PSD algebraic invariant** capable of seeing Haemers' `rank_{𝔽_2}(I + G_27) = 7 < 9` **while** preserving soundness on `C_5` (`≥ √5`) and avoiding `C_7`'s `χ̄(C_7) = 4` barrier (`minrank_{𝔽_2}(C_7) = 4`).
   - **(iii) Replace placement-dependent Appendix B (`x_i`) and Galois-unstable `B_*(C_7)`:** Enforce exact `⊠`-multiplicativity and Gate 1 (`φ(K̄_m) = m`) before attempting trace/amplification.

---

## Verification Status
- `python3 -B -W error -m py_compile script.py`: **PASS**
- `script.py` full run: **PASS** (`77.836 s`, exit `0`, zero warnings)
- `script.py --verify-only`: **PASS** (SHA-256 unchanged: `f65c160fd213ba2d27884f9f6fff425fb184051d3f864da8d63cde59c270937d`, strict RFC 8259 JSON, `max_scs_diff = 1.27e-06`, `C_7 minrank_{𝔽_2} = 4` witness verified, `G_27 rank_{𝔽_2}(I + G_27) = 7` verified)
