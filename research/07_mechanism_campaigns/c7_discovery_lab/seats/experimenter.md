# EXPERIMENTER — Sprint 4 (NT-1 first pass)

**Seat:** experimenter · 2026-12-17 · wick CPU · anchor dd2e436.  
**Choice:** (a) NT-1, n=2 M=11 Hasse-norm local–global relaxation (field-number-theory). FI-3 not run.  
**Verdict (partial):** the Galois-covariant Hasse-norm **linear** relaxation is feasible at M=11, but no Hasse-admissible point was produced; the local norm test is not validated end-to-end.

## What was run [Numerical]
1. Rebuilt the n=2 Delsarte LP (49 a_d variables; symmetric 25-var version). HiGHS optimum **11.00691569901816 = θ²**.
2. **The claimed 28-dimensional optimal face is not reproduced.** 60 random-objective optimal LP points have affine rank **8** (tol 1e-6); the symmetric LP face has rank 8; the 40 zero Fourier rows (real and imaginary parts) have rank 40, giving 48−40 = **8**. (Earlier 28 figure not reproducible from these data.)
3. **Galois-covariant HN relaxation.** Parametrise the 8 projective classes by α_i∈K (24 real coefficients; α_{kξ}=σ_k(α_ξ)); a_d is linear in these. At M=11 the equality system has rank 5 and HiGHS finds a feasible point. 100 random-objective optima span affine rank 18 (nominal 24−5=19; some inequality always active, unresolved).
4. Restricting to Galois-invariant (rational) α_i is **infeasible** at M=11 ⇒ any HN point must use non-rational K-values.
5. Hasse criterion: α∈K× is N_{L/K}-norm iff totally positive and all Hilbert symbols trivial, L=K(√−7). For p≠7, parity v_P(α) even is required only when ord₇(p) is even (p mod 7 ∈ {3,5,6}); ord₇(p) odd means L/K splits (trivial condition). At the unique P|7 use (α,−7)_7=1. Derived 7-adic data: q=2−t uniformizer, v_P(7)=3, −7/q³≡6 mod 7, and (q,−7)=1 because q=N(1−ζ).
6. **Recorded error:** an initial parity checker omitted the split-prime filter and rejected 199/200 planted norms a²+7b². The corrected rule was not revalidated (job timed out); therefore no admissibility claim is made.
7. 200 rationalised HiGHS vertices of the Galois LP gave no admissible point; most were boundary points with near-zero embeddings (inconclusive).

## Exact missing step
Validate the corrected local test on planted norms z\bar z at all places, then apply it to **rational interior points** of the 19-dimensional Galois LP polytope (exact rational LP; current samples are boundary). A hit at M=11 kills NT-1; a proof of emptiness would give D_HN(7,2)≤10.

## Controls and cross-pollination
n=2 Delsarte LP = θ². C5: every code profile is a norm and α(C5²)=5=θ², so a Hasse cut cannot over-kill C5 (proof-level, not numerically run). Read: field-number-theory (NT-1), field-information (FI-3/FI-4), field-probability, cartographer, field-algebraic-geometry, field-analysis, field-combinatorics, field-topology, fresh-eyes-a/b. Adversarial: NT-1's face-dimension premise did not reproduce. Fusion: NT-1 is a thin arithmetic filter on the same Delsarte face; FI-4 is a real entropy inequality — complementary, both untested jointly.

**Files:** `checks/nt1_hasse_test.py`, `checks/nt1_hasse_result.json` (exploration: `checks/_nt1_*.py`).