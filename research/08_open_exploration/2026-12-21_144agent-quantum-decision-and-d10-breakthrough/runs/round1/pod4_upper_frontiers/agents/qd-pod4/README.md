# qd-pod4 — Pod 4 lead: symmetry-reduced theta / Schrijver theta' ceilings on C7^d

## Assignment
Lead of Pod 4 (unclosed upper-bound frontiers beyond Lovasz theta), task-38, tree-a7e8c2de89848c9d.
Distinct lead seat: **symmetry-reduced Schrijver theta'(C7^⊠3) via translation averaging + synthesis**.

## Mechanism & exact reduction
For `G = C_n^{⊠d}` (vertices `Z_n^d`, strong-product adjacency: difference in `{0,±1}^d \ {0}`),
`Z_n^d` acts transitively by translation, so any feasible primal theta matrix `X` may be averaged
over translations: `X_{x,y} = f(y-x)` (circulant). Fourier diagonalisation gives
`X ⪰ 0  ⇔  f̂(χ) = Σ_δ f(δ) ω^{χ·δ} ≥ 0  ∀ χ ∈ Z_n^d`.
With `f(0)=1/n^d` (trace) and `f(δ)=0` for edge differences `δ ∈ {0,±1}^d \ {0}`, the Lovasz theta
SDP becomes an LP; Schrijver `vartheta'` adds `f(δ) ≥ 0` (entrywise-nonnegative primal `X`).
The symmetry group used is the full translation group `Z_7^3` (order 343), a subgroup of
`C7 wr S3` (order 2058) and `Aut(C7^3) = D7 wr S3` (order 16464); translation averaging is valid
because it is a subgroup of the automorphism group. (`D7 wr S3` has order `14^3·6 = 16464`; the
brief's "order 2058" is `C7 wr S3 = 7^3·6`; corrected by lead in the brief.)

LP data for d=3: 343 Fourier constraints, 158 free symmetric non-edge difference variables
(172 symmetric pairs minus 1 zero and 13 edge pairs); objective `N f̂(0)`.

## Results (captured in `lead_theta_prime_output.json`)
| graph | Lovasz theta (LP) | Schrijver theta' (LP) | exact ref |
|---|---:|---:|---:|
| C5 | 2.23606797749979 | 2.23606797749979 | √5 |
| C5^⊠2 | 5.000000000000001 | 5.0 | 5 |
| C7 | 3.3176672073940945 | 3.3176672073940945 | θ(C7) |
| C7^⊠2 | 11.006915699018121 | 11.006915699018133 | θ(C7)^2 = 11.006915699018139 |
| C7^⊠3 | 36.51728326918404 | 36.517283269184155 | θ(C7)^3 = 36.51728326918374 |

All episodes `status=0` (HiGHS Optimal); `min f̂(χ) ≥ -9.8e-16`; for nonneg runs `min f(δ) ≥ 0`.
Dual objective (plus the constant 1 from `N f(0)`) equals primal objective to `≤ 1e-13`.
`n=5,d=2` and `n=7,d=3` nonneg runs match plain theta, so the entrywise-nonnegativity constraint
is not binding at d=1,2,3 — reproducing Bucket 10 (`θ'=θ` on C7, C7^2) and extending it to d=3.

## Verdict
**KILLED (no submultiplicative gap at level 1):** `theta'(C7^⊠3) = theta(C7)^3 = 36.51728326918...`
(difference ~3e-13, within LP tolerance). Schrijver theta' does **not** dip below `theta(C7)^3`
at d=3; d=1,2,3 all equal `theta(C7)^d`. Bucket 10/exp99 already recorded `theta'=theta` on
C7,C7^2; this extends the equality numerically to d=3 under the translation-reduced LP.
Finite-d ceilings below `theta(C7)^3` only appear for genuinely higher-order Lasserre/Terwilliger
levels (Bucket 27: 3-point `theta_3(C7^3)=35.127881`); those are workers w11-w15's scope.

## Honest limitations
- This is a finite-d (d=3) numerical LP result, exact-theory limited by LP tolerance `~1e-13`;
  the d=1,2,3 values equal the exact algebraic `theta(C7)^d` to `3e-13`. No asymptotic claim.
- `theta'` at level 1 is a closed-family object (Bucket 10/16); probing it at d=3 is a finite-d
  ceiling diagnostic, not a new asymptotic mechanism. No sub-theta bound claimed.
- exp168-173 are absent from this checkout (prior ledger stops at exp133); recorded honestly.

## Files
- `lead_theta_prime_fast.py`, `lead_theta_prime_output.json` — d≤3 theta/theta' LP run.
- `lead_theta_prime_d4.py`, `lead_theta_prime_d4.log` — d=4 attempt (2401 vertices, dense 2401×1160 LP); did NOT complete within the session (HiGHS dense LP slow), killed cleanly; no d=4 claim.
- `submission.json` — machine-readable summary.
