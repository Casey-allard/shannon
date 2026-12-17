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
