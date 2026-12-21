# c7-a-w4 — Phase 12: Gibbs/local-potential dual for the u1 entropy floor

**Agent:** `c7-a-w4` (Pod A), task-107. **Date:** 2026-12-21 (Phase 12).
**Scope:** Gibbs variational dual with local potentials over `P_n` at `u1`,
n=3 (compare `ln49`) and n=2; plus rational-interval B&B feasibility.
**Write scope:** this directory only.
**Status: partial numerical run completed before close-out; no counterexample
and no proof of `H≥ln49`; formulas/direction established exactly.**

## 1. Definitions and dual formula

`P_n = {p∈Δ_{7^n} : \hat p(ξ)=0 for all ξ∈B^n\{0}}`, `B={0,1,2,5,6}` (the
u1 face/global-minimizer face). For a finite potential `φ:R^{7^n}→R`:
```
logZ(φ)=log Σ_x e^{φ(x)},   h_P(φ)=max_{p∈P_n} E_pφ,
U(φ)=logZ(φ) − h_P(φ).
```
Inner `h_P(φ)` is a linear program over `P_n` (343 vars n=3, 49 vars n=2;
Fourier-vanish constraints + sum=1, `p≥0`), solved by HiGHS
(`scipy.optimize.linprog`). Outer minimize `U(φ)` over local-potential
parameterizations with analytic gradient
`∂U/∂θ = F^T(q_φ − p*)`, where `q_φ=softmax(φ)` and `p*` is the LP maximizer
(envelope theorem). Implementation `scripts/gibbs_local.py`.

## 2. Logical direction (exact)

For every finite `φ` and any `p`, nonnegativity of `D(p‖q_φ)` gives
`H(p) ≤ logZ(φ) − E_pφ`. Hence for the inner maximizer `p*∈P_n`:
**`H(p*) ≤ U(φ)`**, i.e. `U(φ)` is an **upper bound on `min_{p∈P_n}H(p)`**.
- **`U(φ) < ln49` ⟹ counterexample**: `min_{P_3} H ≤ H(p*) ≤ U < ln49`.
  The LP maximizer `p*` is an explicit violating distribution (check its H).
- **`U(φ) ≥ ln49` proves nothing about `H≥ln49`** (it is consistent with the
  known upper `min H≤ln49` from the hyperplane `p_H`, and also with a lower
  minimum). It is an upper bound, not a lower bound.
- `inf_{all φ} U(φ) = min_{P_n} H`. Restricted local potentials give
  `inf_{local} U ≥ min_{P_n} H`. If `inf_{local} U > ln49`, this reveals
  **local-potential insufficiency / duality gap** (finite-order local
  potentials cannot even reach the optimum value); it does not refute
  `H≥ln49`. If `inf_{local} U = ln49`, still no proof of `H≥ln49` follows:
  the inequality direction is upper-bound only. One needs a genuine lower
  bound / vertex/B&B certificate for the floor.
- The non-invariant order-3 potential `φ_α=α·1_{x0+2x1+3x2=0}` has
  `U(φ_α)=log(294+49e^α)−α → ln49` as `α→∞`; thus local potentials of
  order3 (non-translation-invariant) can approach the floor value only in the
  limit `α→∞` (hard hyperplane constraint), not by a finite parameter value:
  `U(φ_α)>ln49` for every finite `α`. A finite-order **finite-parameter**
  local potential cannot impose the hard support constraint exactly.

## 3. Partial numerical results (captured before close-out)

`outputs/phase12_gibbs_partial.json`; outer L-BFGS-B with analytic gradient,
statistically seeded starts (θ=0 and random), inner HiGHS LP.

| n | model | params | U (upper bound on min H) | p* entropy | support |
|---|---|---:|---:|---:|---:|
| 2 | TI 1-body (`Σ g(x_i)`) | 6 | 3.05527557 | 3.055276 | 25 |
| 2 | TI 1+2-body (`+Σ h(x_i−x_j)`) | 12 | 3.05527557 | 3.055276 | 25 |
| 2 | non-TI 1-body | 12 | 3.05527557 | 3.055276 | 25 |
| 2 | non-TI 1+2-body | 60 | **3.00343816** | 3.003438 | 25 |
| 3 | TI 1-body | 6 | 4.58291335 | 4.582913 | 125 |
| 3 | TI 1+2, TI 1+2+3, non-TI, `Hindicator` | — | run stopped at close-out | — | — |

- `ln49=3.891820298`, `ln343=5.837730447`.
- n=2: best captured `U=3.00343816` (non-invariant 1+2-body); this is an upper
  bound on `min_{P_2}H`, consistent with known `P_2` candidates (e.g. `p2` has
  `H=2.8465`; `p1⊗p1` has `H=3.055276`; the latter is exactly the plateau
  reached by TI1/TI2/noninv1). No claim of new lower bound; n=2 floor
  `(2/3)·2 ln7=2.59455` untouched.
- n=3: only TI 1-body completed at close-out: `U=4.582913 > ln49`; remaining
  local orders were still running when the root closed. No counterexample
  found; no proof.
- The `Hindicator` sweep is analytic: `U(α)=log(294+49e^α)−α ↓ ln49` from
  above; at finite α every value `>ln49`.

## 4. Rational interval B&B feasibility (assessment)

`P_n` is a polytope with `7^n` variables and `1+2·((5^n−1)/2)` independent
real Fourier constraints (n=3: 343 vars, 125 equalities incl. sum; n=2: 49
vars, 25 equalities), so `dim P_3 = 218`, `dim P_2 = 24`. Minimizing entropy
(a concave function) attains its minimum at a vertex; rational interval B&B
over the full polytope would require enumerating/covering vertices in
dimension 218 (and the face is non-simplicial), so a direct B&B is not
practical for n=3. A stronger route is K1/K2 or symmetry-adapted copositive
certificates on the original 49/343 variables. This is recorded as a
feasibility obstruction, not a computed certificate.

## 5. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
- `scripts/gibbs_local.py` → `outputs/phase12_gibbs_partial.json` (partial;
  full run longer; structure/dual formula exact).
- `scripts/validate_deliverables.py`.

**Exact:** dual formula, logical-direction statements, dimension counts,
`Hindicator` limit. **Numerical:** all captured U/p* entropy values (float64).
