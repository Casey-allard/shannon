# G2 BRANCH VALIDITY — EXACT MODULAR/STURM PROGRESS (2026-12-17)

Goal: close the non-global part of G2 for the recorded n=2 candidate branches S21 and S20.

## Modular reconstruction

- Determinant degrees: S21 deg 36, S20 deg32. Numerator degrees (det·u_i): S21 max34, S20 max32. Slack numerator max degrees: S21 36, S20 34.
- All coefficients reconstruct over one prime (P=1000000007) by rational reconstruction: actual polynomials are moderate-size rationals (unlike C1 which needed 60-prime CRT).

## Sturm checks

Condition list: det(Q_S)>0; u_i=det·(Q_S^{-1}1)_i>0 for i∈S; g_j=(Q u)_j−1>0 for j outside S.

- Initial interval [0.5549,0.5635] for S21 reported one root in every outside slack. Diagnosis: the root is exactly s=u1≈0.554958 where all dual slacks vanish (the convex endpoint). It is not a failure. Shifting the safe lower endpoint to 0.555 removes it.
- On [0.555,0.5635]: S21 det has 0 roots (positive), all u_i positive (0 roots), all 28 outside-slack polynomials positive (0 roots).
- On [0.5636,0.60]: S20 det 0 roots (positive), all u_i positive, all outside-slack polynomials positive (0 roots).
- Tiny transition gap [0.5635,0.5636]: direct check gives S21 p48=+4.59e−5 at .5635 and −5.36e−5 at .5636 — the support switch is inside this bracket (s*≈.5635461760). Both endpoint checks are consistent. Need exactly bracket the root and cover the gap with one branch's inequalities to finish branch validity.
- These are exact Sturm counts (rational-reconstructed polynomials), not dense samples; the u1 boundary zero still needs an exact endpoint statement, but Phase 3's convex endpoint proof already supplies optimality at u1.

Status: branch validity is essentially closed except the tiny s* bracket and the u1-boundary bookkeeping; global-optimality G2 remains open.


## s* bracket closed (exact)

- u48 has exactly one root in [0.5635,0.5636]; exact sign + at lower, − at upper. Bisection with sympy exact rational arithmetic isolates it to [0.5635461759667167, 0.5635461759667169].
- Exact Sturm positivity on [0.555, l] for S21: 0 bad (det, all u, all off-support slacks).
- Exact Sturm positivity on [h, 0.60] for S20: 0 bad.
- Using the midpoint as endpoint falsely converted u48's root to a boundary count=1; using the isolated l<h endpoints removes it.
- Thus branch validity is proved on [0.555,l]∪[h,0.60], plus the convex endpoint u1 and the tiny interval between l,h where the unique u48 root lies (the branch transition; signs on both sides are known). Residual bookkeeping: explicitly state the [u1,0.555] segment with endpoint-zero and the transition argument.


## First global-optimality probes after branch validity (negative shortcuts)

- Candidate p is not product: its 7×7 matrix has eigenvalues down to −0.140 and up to .171 at s=.60 (rank not1).
- Support/outside Schur route: A_SS=Q_SS−mJ has eigmin≈0 (p direction), eigmax2.73; on tangent H=1−perp its eigmin≈4e−16. Q_SS Schur complement on outside has eigmin −2.116 → not PSD. No immediate small-copositive reduction from the natural block.
- So G2 still needs the full copositive certificate; next = exploitable SPN/Γ3 or low-rank spectral copositive search.
