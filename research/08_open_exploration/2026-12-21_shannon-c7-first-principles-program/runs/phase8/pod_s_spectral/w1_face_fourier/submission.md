# Phase 8 submission — `c7-s-w1`: `u1`-face entropy floor / Rényi-2 target

**Scope:** Phase 8, Pod S, task-89. Write scope only this directory.
At `u1=1/(2cos(pi/7))=0.5549581320873712`, `θ=7/(1+2u1)=3.317667207394096`,
`R_n=W_{u1}^{⊗n}−θ^{-n}J^{⊗n}`, and `P_n=ker R_n∩Δ` is the face of global
minimizers at `u1`. Goal: prove `H(p)≥(2/3)n ln7` for all `p∈P_n`, or find a
counterexample.

## 1. Fourier/kernel structure (exact)

Let `F7^n` be the alphabet. `W_{u1}=I+u1 A(C7)` is circulant with eigenvalues
`λ_k=1+2u1 cos(2πk/7)`, `k=0,...,6`. With `u1=1/(2cos(π/7))`,
`λ_{±3}=1−2u1 cos(π/7)=0`; all other `λ_k>0`, with `λ_0=1+2u1=7/θ`.
On characters `χ_ξ(x)=ω^{ξ·x}` (`ξ∈F7^n`),
`W_{u1}^{⊗n} χ_ξ = (∏_i λ_{ξ_i}) χ_ξ`. Also `J^{⊗n}=7^n|0̂><0̂|` in the
Fourier basis, so `θ^{-n}J^{⊗n}` acts only on `ξ=0` with eigenvalue
`θ^{-n}7^n=(7/θ)^n`. Therefore:
- `R_n` is diagonal in the Fourier basis; eigenvalue on `ξ=0` is
  `(7/θ)^n−θ^{-n}7^n=0`; on `ξ∈L^n\{0}` with `L={0,±1,±2}` it is
  `∏λ_{ξ_i}>0`; on `ξ` with some coordinate `±3` it is `0`.
- Hence, for probability `p` (`p̂(0)=1`),
  ```
  p∈P_n  ⇔  p̂(ξ)=0 for every ξ∈B^n\{0},  B={0,±1,±2}
         ⇔  supp(p̂) ⊂ {0} ∪ Z,  Z=F7^n\B^n.
  ```
  Dimension `|{0}∪Z| = 7^n−5^n+1` (n=1,2,3: 3,25,219).
- Equivalently `p` matches uniform `u` in all `5^n` Fourier coefficients with
  frequencies in `B^n`; in particular every coordinate marginal and every
  `k`-coordinate marginal lies in the corresponding `P_k` face.
- `p_x≤θ^{-n}` for every atom (since `W_{u1}^{⊗n}` has nonnegative entries and
  diagonal 1, so `θ^{-n}=(W^{⊗n}p)_x≥p_x`).

## 2. Proved class: uniform linear codes (Phase 7)

If `K≤F7^n` is linear with every nonzero codeword hitting `{3,4}` and `p` is
uniform on `H=K^⊥`, then `p̂=1_K` (normalized value1 on K, 0 outside), so
`p∈P_n` and `H(p)=ln|H|=(n−k)ln7`. The Alon–Füredi polynomial argument
`P(m)=∏_j((m·g_j)^2−9)` (degree `2n`, vanishes on `F7^k\{0}`, `P(0)≠0`)
gives `2n≥6k`, hence `k≤n/3` and
```
H(p) ≥ (2/3)n ln7,   equality for direct sums of K0=span(1,2,3) in F7^3.
```
At n=3, `H=K0^⊥={x0+2x1+3x2=0}` has 49 points, uniform entropy
`2ln7=3.89182029811` exactly the floor, collision `||p||_2^2=1/49=7^{-2}
=7^{-2n/3}`, and is a vertex of `P_3` (rank of the equality constraints
restricted to the 49 support columns is 49; residual `9.1e-16`). For this class
`nΔ=(n−k)ln7−nlnθ≥n[(2/3)ln7−lnθ]`, and since `I_q=E_q[a]lnu1+nlnθ≤nlnθ`
(`E_q[a]≥0`, `ln u1<0`), `R=nΔ/I_q≥0.08172655709>1/16` (Phase 7).

## 3. General `P_n`: Rényi-2 target and numerical evidence

Since `H(p)≥H_2(p)=−ln||p||_2^2`, the following suffices for the floor:
```
(Renyi-2 target)   ||p||_2^2 ≤ 7^{-2n/3}   for all p∈P_n.
```
At the n=3 hyperplane uniform point this is an equality `1/49=7^{-2}`.
Numeric LP-vertex probes (`scripts/01_face_vertices.py`,
`02_renyi2_collision.py`; entropy is concave so minima occur at vertices):

| n | probes | min H seen | floor `(2/3)n ln7` | max `||p||_2^2` seen | target `7^{-2n/3}` | min support |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 1 | all 7 vertices | 1.527637785 | 1.297273433 | 0.230851008 | 0.273275883 | 5 |
| 2 | 300 random LP vertices | 2.913449425 | 2.594546865 | 0.060827087 | 0.074679708 | 21 |
| 2 | adaptive/lead earlier | **2.846534263** | 2.594546865 | **0.063173156** | 0.074679708 | 21 |
| 3 | 60 random LP vertices | 4.478590781 | 3.891820298 | 0.013311061 | 0.020408163 | 124 |
| 3 | hyperplane uniform (exact) | **3.891820298** | 3.891820298 | **0.020408163** | 0.020408163 | 49 |

- All sampled vertices satisfy `H≥(2/3)n ln7` and `||p||_2^2≤7^{-2n/3}`;
  no counterexample found.
- The n=2 max-collision/min-entropy vertex (support21, unequal weights, e.g.
  entropy 2.846534) is **not** uniform on a subgroup/coset. Since no
  dimension-1 hitting code exists at n=2 (`n≥3k` would need n≥3), `P_2` is
  **not** the convex hull of uniform-code/subgroup distributions. Extreme
  points of `P_n` are non-uniform weighted designs (support ≤5^n at vertices).
- The n=3 hyperplane point is a local maximum of collision: maximizing
  `sum_{x∈H}q_x` over `P_3` returns the uniform-on-H vector itself
  (`max|q−p|=4.3e-16`).

## 4. Proof attempts and exact missing lemma

- Fourier–Parseval: `||p||_2^2 = 7^{-n} Σ_ξ |p̂(ξ)|^2 = 7^{-n}||p̂||_2^2`. The
  target is equivalent to `||p̂||_2^2 ≤ 7^{n/3}` for the positive-definite
  function `φ=p̂` with `φ(0)=1` supported in `{0}∪Z`.
- Support uncertainty `|supp p||supp φ|≥7^n` gives only
  `H(p)≥ln(7^n/|{0}∪Z|)=o(n)`, far too weak (`supp φ` can be almost `7^n`).
  Entropy uncertainty likewise only gives `H(p)+H(φ/||φ||_1)≥nln7` with
  `H(φ/||φ||_1)≤ln|{0}∪Z|≈nln7`, hence `o(n)`.
- Alon–Füredi applies to linear hitting-code supports / subspaces `K`, not to
  general weighted non-subgroup supports in `P_n` (n=2 vertices show these are
  genuine).
- Polynomial/level-set, compression/shifting, and PSD/Delsarte methods on
  positive-definite `φ` were not completed to a proof. `p_x≤θ^{-n}` alone only
  gives `||p||_2^2≤θ^{-n}`, weaker than `7^{-2n/3}` by `0.9067^n`.

**Exact missing lemma (open):**
```
For all n and all p∈ker R_n∩Δ:   ||p||_2^2 ≤ 7^{-2n/3}
(or directly H(p) ≥ (2/3)n ln7).
```
A proof would give on the entire `u1` face
`nΔ≥n[(2/3)ln7−lnθ]=0.0980115n` and
`R=nΔ/I_q ≥ 0.08172655709>1/16` (with `I_q≤nlnθ`). A counterexample would be a
non-uniform/low-collision face point with `H<(2/3)nln7`; none found at n≤3.
`n=2` candidate min entropy `≈2.846534`; `n=3` candidate min entropy
`=2ln7=3.891820` (hyperplane vertex). No finite-only `Theta(C7)` claim.

## 5. Files / reproduction

- `scripts/01_face_vertices.py` — builds Fourier constraints; random LP vertex
  entropy/collision stats n=1,2,3; hyperplane n=3 exact check.
- `scripts/02_renyi2_collision.py` — adaptive linear-oracle collision search
  n=2,3; hyperplane fixed point.
- `scripts/03_make_summary.py` — aggregates `outputs/summary.json`.
- `outputs/01_face_vertices.json`, `02_renyi2_collision.json`, `summary.json`.

Run from `scripts/`:
```bash
for s in 01_face_vertices.py 02_renyi2_collision.py 03_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```
No files outside scope modified; no git/installs/`__pycache__`. No
finite-only `Theta(C7)` claim.
