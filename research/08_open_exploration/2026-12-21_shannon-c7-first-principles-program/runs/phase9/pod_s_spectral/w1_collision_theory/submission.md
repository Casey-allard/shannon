# Phase 9 submission — `c7-s-w1`: Rényi-2 collision bound on `u1` face

**Scope:** Phase 9, Pod S, task-93. Write scope only this directory.
**Status:** **No proof and no certified nonlinear counterexample.** Null result plus exact reductions/obstructions; `||p||₂²≤7^{-2n/3}` (equivalently `H₂≥(2/3)n ln7`) remains open.

## 1. Target and exact setup

At `u1=1/(2cos(pi/7))`, `θ=7/(1+2u1)=3.317667207394096`,
`W_{u1}=I+u1 A(C7)`, `R_n=W_{u1}^{⊗n}−θ^{-n}J^{⊗n}`, `P_n=ker R_n∩Δ`.
`W_{u1}` has eigenvalues `λ_k=1+2u1 cos(2πk/7)`: `λ_{±3}=0`, all other `λ_k>0`, `λ_0=1+2u1=7/θ`. Hence
```
p∈P_n ⇔ p̂(ξ)=0 for all ξ∈B^n\{0}, B={0,±1,±2}
       ⇔ supp(p̂)⊂{0}∪Z, Z=F7^n\B^n, dim ker R_n=7^n−5^n+1.
```
Goal: prove `||p||₂²≤7^{-2n/3}`; since `H≥H₂=−ln||p||₂²`, this implies `H≥(2/3)n ln7`, then on the `u1` face `nΔ=H−nlnθ≥n[(2/3)ln7−lnθ]=0.0980115451n`, and with `I_q≤nlnθ`, `R=nΔ/I_q≥[(2/3)ln7−lnθ]/lnθ=0.08172655709>1/16`.

## 2. Sharp equality point (n=3 hyperplane)

`K=span(1,2,3)≤F7^3` has hit property `{3,4}` (rate 1/3, Alon–Füredi extremal); `H=K^⊥={x: x0+2x1+3x2=0}` has 49 points. `p_H=uniform_H`:
- `H(p_H)=2ln7=3.89182029831063` exactly `(2/3)·3·ln7`;
- `||p_H||₂²=1/49=7^{-2}=7^{-2·3/3}` exactly;
- Fourier zero constraints on `B^3\{0}` hold with residual `9.09e-16`;
- `p_H` is a vertex of `P_3` (rank on 49 support columns =49); and a local max of collision (linear oracle `1_H` fixed point to `4.3e-16`).

Any proof of the collision bound must be equality-sharp here. Direct sums of this block attain equality at all `n=3m`; the general nonlinear face is not covered by linear codes.

## 3. Numerical evidence (Phase 8 values; no new heavy runs)

| n | probe | min H | floor `(2/3)n ln7` | max collision | target `7^{-2n/3}` |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 1 | all 7 vertices | 1.527637785 | 1.297273433 | 0.230851008 | 0.273275883 |
| 2 | adaptive/lead/w5 | **2.846534263** | 2.594546865 | **0.063173156** | 0.074679708 |
| 2 | 300 random LP vertices | 2.913449425 | 2.594546865 | 0.060827087 | 0.074679708 |
| 3 | 60 random LP vertices | 4.478590781 | 3.891820298 | 0.013311061 | 0.020408163 |
| 3 | hyperplane uniform | **3.891820298** | 3.891820298 | **0.020408163** | 0.020408163 |

All probes satisfy both bounds; no counterexample. n=2 min-entropy vertices are non-uniform (support21, unequal weights); no dim-1 hitting code exists at n=2, so `P_2` is not the convex hull of uniform-code/subgroup distributions. Extreme points of `P_n` are weighted designs with support ≤`5^n` on which the box characters are independent. Entropy is concave, so entropy minimum over `P_n` is at a vertex; collision max is also at a vertex.

## 4. Proof attempts and obstructions (Phase 9)

1. **Fourier positivity / PSD/SOS.** `φ=p̂` is positive definite, `φ(0)=1`, `φ=0` on `B^n\{0}`, supported on `{0}∪Z`; Parseval `||p||₂²=7^{-n}||φ||₂²`; target is `||φ||₂²≤7^{n/3}`. We attempted to exploit PSD/Delsarte/Christoffel/Schur-product structure; no valid bound reaching `7^{n/3}` was found. Simple positive-definite extension does not enforce the diagonal/zero pattern tightly enough. (Linear/autocorrelation relaxations are explicitly too weak: max atom and even `r≥0, r̂≥0`, Fourier support in `{0}∪Z`, give `r_0=θ^{-n}>7^{-2n/3}`; Phase 8 w4.)
2. **Autocorrelation factorization.** Collision is `r(0)` for `r=p*p̃`, `r̂=|φ|²≥0`. The linear autocorrelation relaxation misses the target, so any proof must use the factorization `r=p*p̃` with `p≥0` (or entropy directly), not merely `r≥0`, `r̂≥0`. No SOS factorization certificate or nonlinear inequality exploiting this was obtained.
3. **Uncertainty/marginals.** `|supp p̂|≤7^n−5^n+1` is almost `7^n`, so Donoho–Stark/Meshulam support uncertainty `|supp p||supp p̂|≥7^n` gives only `o(n)`. Entropy uncertainty with normalized `|φ|²` also gives only `o(n)` because `supp φ` is huge. All subset marginals lie in `P_k`, and products of face points stay in `P_n`, but entropy is subadditive, so marginals do not yield the sum floor. `p_x≤θ^{-n}` gives `||p||²≤θ^{-n}`, weaker than target by `(θ/7^{2/3})^n≈0.9067^n`.
4. **Polynomial method.** Alon–Füredi on `P(m)=∏_j((m·g_j)^2−9)` proves `dim K≤n/3` only for linear hitting codes `K` (uniform `H=K^⊥`). n=2 non-uniform vertices show a weighted polynomial/level-set generalization is genuinely needed; none obtained.
5. **Minimum-support MILP probe (null).** HiGHS MILP `min Σz_x` s.t. `Aeq p=b`, `0≤p_x≤z_x`, `z_x∈{0,1}`:
   - n=2: time limit 60 s, status1, incumbent support 22, LP bound 10, incumbent collision `0.0603191`, H `2.91212`; note feasible support 21 is known from LP vertices, so not optimal.
   - n=3: time limit 120 s, status1, incumbent support 124, LP bound 13, incumbent collision `0.0125449`, H `4.54003`; hyperplane support 49 is feasible, so bound is very weak.
   No support lower bound or counterexample; results only in `outputs/01_reductions_and_status.json` as an honest null probe.
6. **Distinction.** Rényi-2 target is stronger than the entropy floor: a collision violation `||p||²>7^{-2n/3}` does not immediately refute `H≥(2/3)nln7`; a counterexample to entropy would need explicit `p` with `H<(2/3)nln7`. None found.

## 5. Exact missing lemma / next proof obligations

```
(Missing Lemma)  For all n and all p∈ker R_n∩Δ:  ||p||_2^2 ≤ 7^{-2n/3}.
```
Equivalently for positive-definite `φ=p̂` with `φ(0)=1`, `φ=0` on `B^n\{0}`, `supp φ⊂{0}∪Z`: `||φ||_2^2≤7^{n/3}`. A proof must be sharp at the n=3 hyperplane vertex and must use quadratic factorization/entropy beyond max-atom/autocorrelation linear relaxations. Alternatively, exhibit a certified nonlinear `p∈P_n` with `||p||²>7^{-2n/3}` (and check whether its entropy is below floor).

## 6. Files / reproduce

- `scripts/01_reductions_and_status.py` — exact constants, W spectrum, n=3 hyperplane equality check, collects Phase-8 probe values, records null MILP/obstructions.
- `outputs/01_reductions_and_status.json`.
- `README.md`, `submission.md`.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_reductions_and_status.py` (<1 s). No files outside scope modified; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
