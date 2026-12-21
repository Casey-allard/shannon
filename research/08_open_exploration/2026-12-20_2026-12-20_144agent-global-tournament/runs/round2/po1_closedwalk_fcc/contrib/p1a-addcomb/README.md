# p1a-addcomb — Round-2 PO-1 contribution: exact tensor-closure counterexample

**Workstream:** PO-1 (`runs/round2/po1_closedwalk_fcc/`), object `P2-W04-CLOSEDWALK-FCC`.
**Agent:** p1a-addcomb. **Status:** refutation (computer-assisted exact arithmetic + written proof).

## Result

The global tensor-closure requirement
`C(G) ⊗ C(H) ⊆ C(G ⊠ H)` for all finite graphs is **false**.

Take `G = H = C7` and `W = 19^3 · 51^(−2.23) = (19^300 / 51^223)^(1/100) ≈ 1.0675280867`.
Define the vector `b ∈ R^{C7}` by

- `b_i = 2W − 2` for `i ∈ {0,1,2,3,4}` (`≈ 0.13505617345`),
- `b_5 = b_6 = 5 − 4W` (`≈ 0.72988765310`).

Then:

1. **`b ∈ C(C7)`.** Let `q = b/W`. With `y = 1/W`, `q_i = 2 − 2y` (i=0..4) and
   `q_5 = q_6 = 5y − 4`. These equal `q = Σ_C α_C 1_C` over the seven edge-cliques of C7 with
   `α = s` on the six edges `(0,1),(0,6),(1,2),(2,3),(3,4),(4,5)` and `α_{56} = B`, where
   `s = 1 − 1/W ≥ 0`, `B = 6/W − 5 ≥ 0`, and `6s + B = 1`. Hence `q ∈ QSTAB(C7)^∘`, so
   `b = W q ∈ D_W QSTAB(C7)^∘`. For `STAB(C7)^∘`, the maximal independent sets
   `{0,2,4}` gives `3(2W−2) = 6W−6 ≤ 1` (as `W ≤ 7/6`), and the six sets
   `{0,2,5},{0,3,5},{1,3,5},{1,3,6},{1,4,6},{2,4,6}` give `2(2W−2)+(5−4W) = 1` exactly.
   All 29 independent sets of C7 were also checked directly. Thus `b ∈ C(C7)`.
2. **`J` is an independent 10-set in C7 ⊠ C7:**
   `J = {(0,0),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,2),(6,4)}`.
3. **The tensor `b ⊗ b` violates `STAB(C7 ⊠ C7)^∘`:** its weight on `J` is
   `5u² + 4uv + v²` with `u = 2W−2`, `v = 5−4W`, which simplifies identically to
   `4W² − 8W + 5 = 1 + 4(W−1)² > 1` since `W > 1`
   (`≈ 1.0182401699870369`).
   Hence `b ⊗ b ∈ C(C7) ⊗ C(C7)` but `b ⊗ b ∉ C(C7 ⊠ C7)`.

All inequalities are certified with exact integer arithmetic:
`19^300 > 51^223` (W>1), `19^300·5^100 < 51^223·6^100` (W<6/5), and `19^300·6^100 < 51^223·7^100`
(W<7/6). The script uses no floating-point decisions and exits 0.

The official Round-2 refutation of PO-1 by co-homomorphism monotonicity (gate v7) is separately
re-verified in `runs/round2/refutation_audit/p1a-addcomb/`. This tensor-closure counterexample is an
independent, second refutation of the same candidate.

## Files

- `verify_po1_counterexample.py` — exact verification script (stdlib only; run with
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error verify_po1_counterexample.py`).
- `output.json` — exact captured stdout (the certificate).
- `README.md`, `submission.json`.

## Notes / limitations

- No finite-gate test is used as proof; the counterexample is a single explicit graph pair and
  exact algebraic vector with exact integer checks.
- The Round-1 candidate `P2-W04-CLOSEDWALK-FCC` is refuted for this corner definition; no claim is
  made about any other corner or about Θ(C7). No new upper bound.
