# p2_w13 — Non-Self-Dual Homogeneous Cone Dual Corner (Vinberg `V_5`, `V(m,r)`, `K_alpha`)

**Pod:** `pod2_vrana` | **Status:** `refuted` | **Candidate:** `false` | **Gate Passed:** `false`  
**Closest Buckets:** `24` (non-self-dual cone-Bessel & scalar 3-tensor functors), `10` (non-self-dual matrix cones), `3` (Hilbert/PSD/Lovász `vartheta`)

## Assumption Explicitly Broken
Bucket 24 tested non-self-dual **non-homogeneous** Lorentz cones `L_{3,p}` (`p != 2`) and observed that Peirce-order Bessel bounds require symmetric (self-dual + homogeneous) cones by Koecher–Vinberg. Here we drop **self-duality** (`K = K*`) while **preserving homogeneity** (transitive `Aut(K)`) using:
1. Vinberg's 5-dimensional non-self-dual homogeneous cone `V_5 = S^3_+ ∩ S^3_{P_3}` and its non-isomorphic dual `V_5* = Π_{P_3}(S^3_+)`.
2. The generalized homogeneous star-cone family `V(m, r)` and `V(m, r)*` (with `V(1, 2) = V_5`).
3. For contrast, the non-self-dual (non-homogeneous) 3D power cone `K_alpha` (`alpha ∈ {0.2, 0.3, 0.4, 0.5, 0.65, 0.8}`).

## What Is Proved (Exact Analytic Obstructions)
1. **Homogeneity & non-self-duality of `V_5`:** Using peak-last indexing `X = [[x2, 0, x4], [0, x3, x5], [x4, x5, x1]]`, the solvable group `T_5` (`L = [[b,0,0],[0,c,0],[d,e,a]]`, `a,b,c>0`) acts simply transitively on `int(V_5)` via `X ↦ L X L^T`, with dual action `Y ↦ Π_{P_3}(L^{-T} Y L^{-1})` on `V_5*`. The matrix `Y_0 = [[1,0,1],[0,1,1],[1,1,1]]` lies on `∂V_5*` (both `2×2` minors `{0,2}` and `{1,2}` have eigenvalues `{0, 2}`) while its full `3×3` eigenvalues are `{1-√2, 1, 1+√2}`, proving `V_5 ⊊ S^3_+ ⊊ V_5*`.
2. **Trace-normalized biorthogonal collapse:** For any `X ∈ V_5`, `Y ∈ V_5*` with `Tr(X) = Tr(Y) = 1` and `⟨X, Y⟩ ≥ 1 - ε`, lifting `Y = Π_{P_3}(W)` with `W ∈ S^3_+`, `Tr(W) = 1` yields `‖X - Y‖_F ≤ ‖X - W‖_F ≤ √(2ε)` for rank-1 `X` (`u u^T`). At `ε = 0`, `X = W = Y = u u^T` strictly (with `u_0 u_1 = 0`), collapsing biorthogonal `(V_5, V_5*)` handles back inside symmetric orthogonal representations (`≥ vartheta`).
3. **Strong-product non-closure of the `V_5` pattern:** `(P_3 + I) ⊠ (P_3 + I)` contains an induced `C_4` on `{(0,2), (2,0), (1,2), (2,1)}`, so the homogeneous T-algebra pattern family is not closed under Kronecker product.
4. **Exact AM-GM collapse of primal `V(1, n-1)`:** On any graph with root `0` and leaves `{1..n-1}`, `X_{l1,l2} = 0` forces `⟨J, X⟩ = 1 + 2∑_l b_l ≤ 1 + 2√(a ∑_l c_l) ≤ 2` (and `≤ vartheta(G[R]) + 1` for general `V(m, r)`), with equality `2` on `Kbar_m` (`m ≥ 2`), failing Gate 1 validity (`2 < m` for `m ≥ 3`).
5. **Unboundedness of primal `V(m, r)*`:** Whenever two leaves `l_1, l_2` form a non-edge, `X_{l1,l2}` is unconstrained in `V(m, r)*`, making `max ⟨J, X⟩ = +∞`.
6. **Conic Bessel without orthogonality = `STAB(G)^o`:** Embedding `X_v = b_v E_{22}` (peak ray) satisfies `∑_{v∈I} X_v ⪯_{V_5} I_3 ⇔ ∑_{v∈I} b_v ≤ 1` for both `V_5` and `V_5*`, giving exact `α(G)` and violating Gate 1 submultiplicativity on `C_5^2` (`5 > 4`), `C_7^2` (`10 > 9`), and `C_7 ⊠ Cbar_7` (`7 > 6`).

## What Is Numerical (`output.json`, `CLARABEL` under `-W error`)
- **Lovász baselines (`gap ≤ 7.1e-9`):** `P_6 = 3.000000`, `C_5 = 2.236068`, `C_7 = 3.317667`, `Cbar_7 = 2.109916`.
- **`V_5` geometry:** `max_group_inversion_err = 8.88e-16`, `max_pattern_leak = 0.0`, `max_adjoint_pairing_err = 2.70e-13`, `max_asymmetric_barrier_euler_err = 2.00e-14`, `min_{X∈V_5, Tr(X)=1} ⟨Y_0, X⟩ = 2.48e-9`.
- **Frobenius collapse scaling:** `max ‖X - Y‖_F = 0.004471` at `ε = 1e-5` (`√(2ε) = 0.004472`) and `0.000447` at `ε = 1e-7` (`√(2ε) = 0.000447`).
- **Unbounded biorthogonal violation on `Kbar_2` at `(I_3, I_3/3)`:** `sum_b = 1.333333 > 1`, `bessel_min_eig = -0.707107 < 0`.
- **Asymmetric Koszul–Vinberg barrier weights `(s_1, s_2, s_3)`:** diagonal `Kbar_3` yields `φ = sum(s)/min(s_i)` = `3.0` at `(1,1,1)`, `4.0` at `(2,1,1)`, `5.0` at `(3,1,1)`.
- **Star-cone relaxations:** `V(1,2)` on `Kbar_3 = 2.000000`, `V(1,3)` on `Kbar_4 = 2.000000`, `V(2,2)` on `Kbar_4 = 3.000000`. Codim-1 non-edge `V(n-2, 2)` on `C_5 = 2.000000`, `C_5^2 = 5.000000` (ratio `1.250000 > 1`). Block-Gram `Z(b, M) ∈ V(1+|R|, |L|)*` gives `2.000000` on `Kbar_3, Kbar_4, C_5, C_7, Cbar_7` for `m=1`.
- **Tensor witness:** `Y_0 ⊗ Y_0` has `λ_min = -1.0`, `Y_0 ⊗ I_3` has `λ_min = -0.414214`, while `min ⟨Y_0 ⊗ I_3, X⟩ = -3.31e-9` over `P_3×P_3`-pattern PSD matrices.
- **3D Power Cone `K_α`:** `I - P_I ∈ Pos(K_α)` fails at **every** tested `α ∈ {0.2, 0.3, 0.4, 0.5, 0.65, 0.8}` (including self-dual `α = 0.5`, where Lovász requires the quadratic map `X ↦ (I-P)X(I-P)` rather than a rank-sum projection). For exact reciprocal pairs `(t_1, t_2) = (2, 1/2)`, `t_bessel = 1.000000` at `α = 0.5` vs `1.147898` (`α = 0.2`) and `1.222617` (`α = 0.8`).

## What Was Killed & Gate Check (`gate_result.json`)
Running `checks/verify_candidate.py --manifest manifest.json --json-out gate_result.json` on the canonical `V(1, n-1)` evaluator (`evaluate.py`, runtime `2.32s`, exit code `2`, `passed: false`) returned exact `≈ 2.0` on all 9 graphs and failed:
- `gate1.validity.Kbar_3` (`2.0000000001 < 3`) and `gate1.validity.Kbar_4` (`2.0000000001 < 4`) *(note: `gate1.validity.Kbar_2` flagged `1.9999999979` strictly due to solver tolerance `2.1e-9` below `2 - 1e-12`; exact value is `2`)*
- `gate2.C5` (`1.9999999946 < √5 = 2.236068`)
- `gate3.Cbar7_above_vartheta` (`1.9999999911 < 2.109916`)
- `complement_duality.C7_Cbar7` (`3.9999999824 < 7`)

**Verdict:** Dropping self-duality while keeping homogeneity does not escape Bucket 24's Koecher–Vinberg dichotomy: any norm-balanced biorthogonal system in `(V_5, V_5*)` collapses back inside symmetric PSD representations, while unnormalized or pattern-restricted relaxations break either validity, submultiplicativity, or strong-product closure.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B \
  ../../../../checks/verify_candidate.py --manifest manifest.json --json-out gate_result.json
```
