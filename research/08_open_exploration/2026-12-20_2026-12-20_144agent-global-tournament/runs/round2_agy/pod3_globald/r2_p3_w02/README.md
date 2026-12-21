# `r2_p3_w02` — Exact `d=4` `H_0`-Reduced Schur-Weyl Block Decomposition (Part 1)

**Pod:** `pod3_globald`  
**Group:** `H_0 = D_2^4 ⋊ S_4` (hyperoctahedral group `B_4`, order `2^4 · 4! = 384`), vertex stabilizer of `0` in `Aut(C_7^{⊠4}) = D_{14}^4 ⋊ S_4`  
**Environment:** Python `3.15` (`numpy 2.5.4`, `scipy 1.18.1`), `CUDA_VISIBLE_DEVICES=""`  
**Candidate status:** Infrastructure algebra module (`is_candidate: false`, `gate_passed: false`; supports Pod 3's finite-`d=4` 3-point Terwilliger / Lasserre-2 SDP rather than proposing a closed-bucket all-`d` upper bound).

---

## 1. Exact Mathematical Decomposition (Proved)

Under `D_2 = {+1, -1}` acting by `x ↦ ±x mod 7` on `Z_7`, `W = R^{Z_7}` splits orthogonally into:
- **Even (`E`, `m_+ = 4`):** `e_0 = δ_0`, `e_1 = (δ_1+δ_6)/√2`, `e_2 = (δ_2+δ_5)/√2`, `e_3 = (δ_3+δ_4)/√2`
- **Odd (`O`, `m_- = 3`):** `o_1 = (δ_1-δ_6)/√2`, `o_2 = (δ_2-δ_5)/√2`, `o_3 = (δ_3-δ_4)/√2`

The closed neighborhood `N[0] = {0,1,6}^d` is spanned exactly by `W_N^{⊗d} = (E_N ⊕ O_N)^{⊗d}` with `E_N = span{e_0, e_1}` (`dim 2`) and `O_N = span{o_1}` (`dim 1`). By Wigner's little-group theory and Schur-Weyl duality, irreps of `H_0` in `W^{⊗d}` are bijectively indexed by bipartitions `(λ, μ)` with `|λ| = d-k`, `|μ| = k`, `ℓ(λ) ≤ 4`, `ℓ(μ) ≤ 3`, all of real orthogonal type (Frobenius-Schur indicator `+1`):
- `dim π_{λ,μ} = C(d, k) · f^λ · f^μ`
- `b_full(λ, μ) = dim S_λ(R^4) · dim S_μ(R^3)`
- `b_N0(λ, μ) = dim S_λ(R^2) · dim S_μ(R^1)`
- `b_Nbar0(λ, μ) = b_full(λ, μ) - b_N0(λ, μ)`

Young's Orthogonal Form constructs the exact real orthogonal basis `U ∈ O(7^d)` simultaneously respecting the orthogonal splitting `V = {0} ⊕ (N[0] \ {0}) ⊕ Nbar(0)`.

### Exact `d=1..4` Orbit & Dimension Summary

| `d` | `7^d` | `7^d-3^d` | Blocks | Max `b_full` | Max `b_Nbar0` | `dim End_{H_0}` (ordered orbits) | `dim Sym End_{H_0}` (sym orbits) | `S_3` distinct triples | `diag(Nbar(0))` | Terwilliger vars (`+1` for `0`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 4 | 2 | 4 | 2 | 25 | 16 | 1 | 2 | 4 |
| 2 | 49 | 40 | 5 | 12 | 10 | 325 | 181 | 35 | 7 | 43 |
| 3 | 343 | 316 | 10 | 30 | 27 | 2,925 | 1,536 | 406 | 16 | **423** |
| **4** | **2,401** | **2,320** | **19** | **60** | **58** | **20,475** | **10,491** | **3,130** | **30** | **3,161** |

- `d=3` matches the `exp129` Bucket-27 reference identically: **10 blocks, max `30×30`, 423 variables**.
- `d=4` subspace block-size summaries (all exact subsets of the single basis `U ∈ O(2401)`):
  - Full `V = Z_7^4` (`2401`): 19 blocks, max **`60×60`**, `∑ b = 507`, `∑ b² = 20,475`, `∑ b(b+1)/2 = 10,491`.
  - Non-origin `V \ {0}` (`2400`, support of `M^{(1)} = Y - M^{(0)}`): 19 blocks, max **`60×60`**, `∑ b = 506`, `∑ b(b+1)/2 = 10,456`.
  - Non-neighborhood `Nbar(0)` (`2320`): 19 blocks, max **`58×58`**, `∑ b = 485`, `∑ b² = 18,543`, `∑ b(b+1)/2 = 9,514`.
  - `Nbar(0) ∪ {0}` (`2321`): 19 blocks, max **`58×58`**, `∑ b = 486`, `∑ b(b+1)/2 = 9,545` (trivial block `((4), ())` grows `30 → 31`).
  - `N[0]` (`81`): 9 nonempty blocks, max `5×5`, `∑ b = 22`.

### Complete `d=4` 19-Block Table

| `k` | `λ` | `μ` | `dim π` | `b_full` | `b_M1` | `b_N0` | `b_Nbar0` | `b_Nbar0∪{0}` |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 0 | `(4)` | `()` | 1 | 35 | 34 | 5 | 30 | 31 |
| 0 | `(3,1)` | `()` | 3 | 45 | 45 | 3 | 42 | 42 |
| 0 | `(2,2)` | `()` | 2 | 20 | 20 | 1 | 19 | 19 |
| 0 | `(2,1,1)` | `()` | 3 | 15 | 15 | 0 | 15 | 15 |
| 0 | `(1,1,1,1)` | `()` | 1 | 1 | 1 | 0 | 1 | 1 |
| 1 | `(3)` | `(1)` | 4 | **60** | 60 | 4 | 56 | 56 |
| 1 | `(2,1)` | `(1)` | 8 | **60** | 60 | 2 | **58** | 58 |
| 1 | `(1,1,1)` | `(1)` | 4 | 12 | 12 | 0 | 12 | 12 |
| 2 | `(2)` | `(2)` | 6 | **60** | 60 | 3 | 57 | 57 |
| 2 | `(2)` | `(1,1)` | 6 | 30 | 30 | 0 | 30 | 30 |
| 2 | `(1,1)` | `(2)` | 6 | 36 | 36 | 1 | 35 | 35 |
| 2 | `(1,1)` | `(1,1)` | 6 | 18 | 18 | 0 | 18 | 18 |
| 3 | `(1)` | `(3)` | 4 | 40 | 40 | 2 | 38 | 38 |
| 3 | `(1)` | `(2,1)` | 8 | 32 | 32 | 0 | 32 | 32 |
| 3 | `(1)` | `(1,1,1)` | 4 | 4 | 4 | 0 | 4 | 4 |
| 4 | `()` | `(4)` | 1 | 15 | 15 | 1 | 14 | 14 |
| 4 | `()` | `(3,1)` | 3 | 15 | 15 | 0 | 15 | 15 |
| 4 | `()` | `(2,2)` | 2 | 6 | 6 | 0 | 6 | 6 |
| 4 | `()` | `(2,1,1)` | 3 | 3 | 3 | 0 | 3 | 3 |

*(Note: `((), (1,1,1,1))` is absent because `dim O = 3 < 4`.)*

---

## 2. Numerical Verification (`script.py` → `output.json`, threshold `< 1e-12`)

Run command:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`

All checks passed (`build_sec = 0.162s`, `total_runtime_sec = 98.987s`):

| Check | Result |
|---|---|
| Young's Orthogonal Form (`n=0..4`) | ortho/involution `1.110e-16`, braid `1.110e-16`, far-comm `0.0`, homomorphism `6.661e-16`, Schur ortho `8.882e-16` |
| `d=3` cross-check (`10` blocks, max `30`, `423` vars) | ortho `2.220e-15`, gen leak `1.227e-15`, Terwilliger leak `5.785e-15`, rel eig err `3.238e-15`, `N[0]\{0}` zero `0.0`, orbit formula err `2.082e-17` |
| `d=4` orthogonality (`U ∈ O(2401)`) | `‖U^T U - I‖_max = 4.219e-15` (`frob = 4.175e-14`), `‖U U^T - I‖_max = 9.992e-16` (`frob = 3.653e-14`) |
| `d=4` support split (`U_N` vs `U_NB`) | `U_N` leak onto `Nbar(0) = 0.0`, `U_NB` leak onto `N[0] = 0.0` |
| All 7 generators of `H_0` (`4` flips, `3` swaps) | max inter-irrep leakage `5.776e-16`, max `‖block - c·I_b‖_max = 6.217e-15` |
| Random **non-symmetric** `H_0`-equivariant matrix (exact factored 384-elem average; asymmetry `1.027`) | equivariance err `2.220e-16`, inter-irrep `2.542e-15`, inter-copy `1.359e-15`, copy discrepancy `1.510e-14` |
| Random **symmetric** `H_0`-equivariant matrix (`‖M‖_2 = 8.649`) | inter-irrep `2.807e-15`, inter-copy `1.416e-15`, copy discrepancy `1.110e-14`, block asym `9.326e-15`, abs eig err `7.461e-14`, **rel eig err `8.626e-15`** |
| Random `S_3`-reduced 3-point Terwilliger matrix (`3,161` vars, `5,205,601` nz, `‖M‖_2 = 219.727`) | equiv err `0.0`, inter-irrep `4.783e-14`, inter-copy `2.111e-14`, copy discrepancy `1.634e-13`, block asym `4.050e-13`, `N[0]\{0}` zero `0.0`, abs eig err `1.819e-12`, **rel eig err `8.278e-15`** |
| `Nbar(0)`-only Terwilliger matrix | origin zero `0.0`, `N[0]\{0}` zero `0.0`, total leak `4.783e-14`, rel eig err `7.893e-15` |
| Fast trace-free orbit projection `(rv^T rw + rw^T rv)/dim π` vs brute force | max err `1.561e-17` (trace err `5.400e-13`) |

---

## 3. Epistemic Classification

- **Proved / exact:** Dimension formulas, bipartition irrep classification, Frobenius-Schur `+1` real-orthogonal splitting, `V = {0} ⊕ (N[0]\{0}) ⊕ Nbar(0)` exact support decoupling, orbit counts (`20,475`, `10,491`, `3,130`, `30`, `3,161` at `d=4`; `423` at `d=3`), and fast rank-1 orbit-to-block formula.
- **Numerical (machine precision `< 1e-12`):** Float64 construction of `U ∈ O(2401)`, Young's Orthogonal Form checks, all-generator equivariance, random general/symmetric/Terwilliger block-diagonalization and full-spectrum equivalence, and fast orbit-formula cross-check.
- **Not claimed / killed:** Does **not** itself solve the `d=4` SDP or give an all-`d` `Θ(C_7)` bound. Fixed-level Terwilliger remains asymptotically closed at `ϑ(C_7)` (Bucket 27).
