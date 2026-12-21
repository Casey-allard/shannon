# r2_p4_w18 — Gate v8 CE: Exact `C_13^2` (`M=39`) & `C_15^2` (`M=52`) Witnesses

## Summary

This directory supplies standalone, exact zero-conflict independent-set witnesses for `C_13^2` (`M=39`) and `C_15^2` (`M=52`), a zero-dependency 5-way exact integer checker (`checker.py`), and verified refutations of `P2-W15-THETA-REFLECT-T097` on both `C_13` and `C_15`. This is a Gate v8 counterexample / witness artifact (`is_candidate: false`), not a `Theta(C_7)` upper-bound candidate.

## Classification

- **Proved (written proof):**
  - **Row-pair upper bound for all odd `n = 2k + 1`:** For any independent set `I` in `C_n^2` and any consecutive row pair `{i, i+1} x Z_n`, the second coordinates of `I ∩ ({i, i+1} x Z_n)` form an independent set in `C_n`, so `|I_i| + |I_{i+1}| <= alpha(C_n) = k`. Summing over `i in Z_n` yields `2|I| <= n * k`, hence `alpha(C_n^2) <= floor(n * k / 2)`:
    - `alpha(C_13^2) <= floor(13 * 6 / 2) = 39`
    - `alpha(C_15^2) <= floor(15 * 7 / 2) = 52`
  - **Exact family for `n = 4m + 1` (`m >= 1`):** `I_m = {(i, (2i + 4j) mod n) : 0 <= i < n, 0 <= j < m}` has size `m(4m+1) = n(n-1)/4` and zero conflicts:
    - Same row (`di = 0`): `dy = 4(j2 - j1)` with `1 <= |j2 - j1| <= m - 1`, so `4 <= |dy| <= n - 5`.
    - Adjacent row (`di = 1`): `dy = 2 + 4(j2 - j1)` satisfies `|dy| <= 4m - 2 = n - 3` and `dy ≡ 2 (mod 4)`, avoiding `{-1, 0, 1}`.
    - By symmetry `di = -1` also avoids `{-1, 0, 1}`.
    - Matching the row-pair upper bound establishes `alpha(C_{4m+1}^2) = m(4m+1)` for all `m >= 1`; in particular `alpha(C_13^2) = 39`.

- **Computer-assisted (exact arithmetic):**
  - [`witness_c13_sq_39.json`](witness_c13_sq_39.json): `C_13^2` (`169` vertices), `size = 39`, `sqrt(39) = 6.244997998398398`, `pair_conflicts = 0`, `min_chebyshev_lee_dist = 2`, `clique_overlaps = 0` (`156` occupied / `13` empty `2x2` cliques), `bitmask_conflicts = 0`, `uncovered_vertices = 0` (`is_maximal = true`), `row_sizes = [3]*13`, `row_pair_sums = [6]*13`, `row_pair_conflicts = 0`, `is_optimal_alpha = true`.
  - [`witness_c15_sq_52.json`](witness_c15_sq_52.json): `C_15^2` (`225` vertices), `size = 52`, `sqrt(52) = 7.211102550927978`, `pair_conflicts = 0`, `min_chebyshev_lee_dist = 2`, `clique_overlaps = 0` (`208` occupied / `17` empty `2x2` cliques), `bitmask_conflicts = 0`, `uncovered_vertices = 0` (`is_maximal = true`), `row_sizes = [4,3,4,3,4,3,4,3,4,3,3,4,3,4,3]`, `row_pair_sums = [7,7,7,7,7,7,7,7,7,6,7,7,7,7,7]`, `row_pair_conflicts = 0`, `is_optimal_alpha = true`. (Found by `scipy.optimize.milp` HiGHS Status 7 Optimal, then verified independently of the solver by 5 exact integer checks in `checker.py`.)
  - `c4m1_algebraic_family_checks` in [`output.json`](output.json): all 5 exact checks passed for `m = 1..6` (`n = 5, 9, 13, 17, 21, 25`; sizes `5, 18, 39, 68, 105, 150`).

- **Killed (refuted candidate):**
  - `P2-W15-THETA-REFLECT-T097` (`phi(G) = max(alpha(G), vartheta(G)^0.97 * vartheta(Gbar)^0.03)`):
    - **`C_13`:** `phi = 6.187187676169607 < sqrt(39) = 6.244997998398398` (violation `-0.05781032222879112`; `phi^2 = 38.28129134014507 < 39`, gap `-0.7187086598549328`).
    - **`C_15`:** `phi = 7.133546222362887 < sqrt(52) = 7.211102550927978` (violation `-0.07755632856509109`; `phi^2 = 50.88748170658782 < 52`, gap `-1.1125182934121796`).

- **Numerical:** Only the floating-point evaluation of `phi_T097(C_n)` (via `math.cos(math.pi / n)`) and the HiGHS search call (whose output is independently verified in exact integer arithmetic).

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > /dev/null
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checker.py witness_c13_sq_39.json witness_c15_sq_52.json
```

## Files

- `witness_c13_sq_39.json` — clean exact `C_13^2` (`M=39`) witness
- `witness_c15_sq_52.json` — clean exact `C_15^2` (`M=52`) witness
- `checker.py` — standalone zero-dependency 5-way exact integer verifier
- `script.py` — witness construction, family check (`m=1..6`), and `P2-W15-THETA-REFLECT-T097` refutation script
- `output.json` — captured verification output
- `submission.json` — structured Round-2 submission record
- `README.md` — this summary
