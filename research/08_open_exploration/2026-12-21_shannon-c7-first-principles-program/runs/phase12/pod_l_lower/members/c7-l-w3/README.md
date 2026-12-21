# c7-l-w3 — Phase 12: 343-vertex m=4 independent-line quotient graphs on F7^4

Worker `c7-l-w3` (Pod L, task-106), Phase 12. Target: exact/certified
independence number of the 343-vertex quotient graphs
`Q_H = C7^{⊠4}/H` for independent lines `H≤F7^4` (no nonzero multiple of a
generator in `D4={−1,0,1}^4\{0}`).

## Classification built independently

* Projective lines in `F7^4`: `(7^4−1)/6 = 400`; independent lines: **360**
  (filter all nonzero multiples avoid `D4`).
* Under the signed coordinate-permutation group `B4` (`2^4·4! = 384`):
  **8 orbits** of independent lines, reps
  `(1,1,2,3), (0,1,1,2), (0,1,1,3), (1,1,2,2), (0,1,2,3), (1,1,1,2),
  (1,1,1,3), (0,0,1,2)` with orbit sizes `96,48,48,48,32,32,32,24`.
* Quotient construction: `π(x)=(x_k−x_j v_k)_{k≠j}` for pivot `j` with
  `v_j=1`; `S_H=π(D4\{0})`; `Q_H=Cay(F7^3,S_H)`. Degrees `|S_H|`:
  `80,68,74,76,80,72,78,62` (edges `13720,11662,12691,13034,13720,12348,
  13377,10633`).
* Theta: per lead/w1/w5, the line types split **six Lovasz-theta-tight /
  five Schrijver-theta′-tight**; for Lovasz-tight types
  `theta(Q_H)=theta(C7)^4/7=17.307456172184565`. (By matching the five
  Schrijver-tight degrees 78,80,80,76,72, our indices `{0,3,4,5,6}` have
  `theta=17.307456...`; the non-tight index7 has `theta=11.006915699=theta^2`.)
* **Certified upper bound for all quotient types:** an independent set `I`
  in `Q_H` lifts to an `H`-invariant independent set `π^{-1}(I)` in `C7^4`
  of size `7|I|`; with the retained exact `alpha(C7^4)=108`,
  `7|I|≤108` gives **`alpha(Q_H)≤15`** for every type (lead/known input).

## Exact alpha results

* **Exact `alpha(Q_H)=15` for `H=<(1,1,2,3)>` (degree80):** our HiGHS
  MILP (`scripts/alpha_quotients.py`, `outputs/alpha_quotients.json`,
  `outputs/alpha_test_type0_fix0.log`) with WLOG vertex0 selected (graph is
  vertex-transitive Cayley on F7^3) returned
  **`HighsModelStatus.kOptimal`, incumbent15, dual bound15, gap0, 78.3 s**.
  This is a complete optimality certificate (not just a bound) for this type.
  (Without the fix0 symmetry row the same model timed out at120 s with
  incumbent15, dual bound18.)
* **Using other workers' verified 15-sets re-verified in our own graph
  construction (`scripts/verify_summary.py`, `outputs/phase12_summary.json`):**
  - our index5 `(1,1,1,2)` degree72: verified 15-set (w5/w4) → **exact15**;
  - our index6 `(1,1,1,3)` degree78: verified 15-set (w4) → **exact15**;
  - our index3 `(1,1,2,2)` degree76: verified 14-set, upper15 → bracket **[14,15]**;
  - our index4 `(0,1,2,3)` degree80: verified 14-set, upper15 → bracket **[14,15]**;
  - our index0 `(1,1,2,3)` degree80: our MILP exact **15** (and w5 verified15-set);
  - non-tight index7 `(0,0,1,2)` degree62: w4 MILP exact **10** (verified10-set);
  - indices1 `(0,1,1,2)` degree68 and 2 `(0,1,1,3)` degree74: non-tight, not
    primary; w4 time-limited incumbent14 (no exact claim here).
* No 22-set/theorem is claimed from Phase 12; this round is purely finite
  quotient-alpha computation.

## Files

* `scripts/alpha_quotients.py` — line reps → quotient graph builder; HiGHS
  MILP (fix vertex0 selected) for alpha; saves `outputs/alpha_quotients.json`.
  (Killed remaining sequential types at lead wrap-up after type0 kOptimal.)
* `scripts/verify_summary.py` — independent verification of w4/w5 witnesses
  in our graph coordinates; writes `outputs/phase12_summary.json`.
* `outputs/alpha_quotients.json` — MILP result/witness for exact alpha=15 of
  `(1,1,2,3)`, kOptimal gap0 time78.3s.
* `outputs/phase12_summary.json` — per-orbit degree/edges/tight/lower/upper
  and alpha status, witness verification flags.
* `outputs/greedy_lower_bounds.json` — our randomized greedy lower bounds
  (14 for most types; confirms hard instances).
* `outputs/alpha_test_type0.log`, `outputs/alpha_test_type0_fix0.log`,
  `outputs/alpha_types1to7.log` — MILP logs.
* No compiled binaries or scratch left.
