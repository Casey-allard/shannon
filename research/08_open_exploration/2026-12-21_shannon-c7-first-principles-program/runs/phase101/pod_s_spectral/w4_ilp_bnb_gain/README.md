# Phase 101 / W4 — independent P1max search and full gain-bound audit

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase101, tree-6be26c8968d658d3)
**Write scope:** `runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/` only.
Exact D/full weights; no D slicing; recurrence-only; no Θ overclaim; no prior buggy code.

## 0. Bottom line — no P1max counterexample found; exact rational proof NOT closed here

- **Correct baseline normalizations verified in our D/weight builds:**
  - n21: D=7721, span rank13, Z=`7.832192218161072`;
  - n24new: D=22755, span rank14, Z=`10.509473441956603`;
  - n30new: D=355543, span rank19, Z=`18.92239902041133`.
  No wrong Z=14M used.
- **Independent P1max search** on exact D_B; parameterized all linear
  functionals ℓ on span W* via RREF pivot coordinates Y (N×r), objective
  `P1(ℓ)=Σ_y p_y 1[(Yℓ mod7)∈{1,6}]`, full weight `p_y=u^wt/Z`; seeds all
  original coordinate functionals, multi-restart SA/random dense:
  - **n21:** best P1 **`.4968534945908337`** (coordinate seed), 1753 evals,
    margin below p* `.029194`.
  - **n24new:** best P1 **`.49845663482408287`** (found SA r0_13; exceeds
    coordinate .49685349 but still below p*), 1753 evals, margin `.027591`.
  - **n30new:** best P1 **`.5101904411334428`** (coordinate seed), 683 evals
    due cost, margin `.015857`.
  - All search bests <p*=.5260475418008436; **no P1max>p* counterexample**.
    These match Phase100 w2 searched values (n21/n24/n30) from read-only
    context, independently reproduced here.
- **Full gain/penalty bound including c=±2,±3 cosets:** n21 full scalar
  coset spectrum has R0=.9468978101681138, Rmin=.946302473908208 at ±t*
  (δ=.000595336259905821), all other nonzero cosets R≥Rhigh=1.0027838771917956
  (c=Rhigh−R0=.05588606702368182, c/δ=93.87311136; c=±2,±3 cosets lie in
  this bad set). For any distribution P_c:
  `E[R_A] ≥ R0 − δQ + cO`, Q=P_{±t*}, O=P_{bad nonzero including±2,±3}.
  Beat gamma needs `O < Bmax=.004995645777792601` and
  `Q>p*+(c/δ)O`.
- **If a functional with P1 found is used as scalar map** to ±t* line,
  gain δ*P1 gives effective rates:
  - n21: `.045076286441282` >gamma by8.28e−7;
  - n24new: `.045076240993305` >gamma by7.82e−7;
  - n30new: `.045075908347574` >gamma by4.50e−7.
  All above gamma; no rate improvement.

## 1. Rational/ILP/BnB status (honest coverage)

- **Not closed:** exact rational proof `P1max(B)≤p*` over all W* (7^13/
  7^14/7^19 functionals) not achieved; no ILP/CP-SAT (not installed); no
  complete branch-and-bound interval certificate produced for P1max.
- Our SA/hillclimb is rigorous only as a lower-bound search: it proves
  P1max≥best found (all below p*), not upper bound≤p*. A counterexample
  P1max>p* was not found. No exact rational certificate for full gain bound
  to arbitrary U beyond the Phase100 hyperplane outside-mass certificates
  (those handle rank≥2 maps via bad mass O>Bmax; rank≤1 maps inspected
  via P1 search). Phase100 w1/w4 hyperplane bounds remain valid input; we
  did not alter them.
- No explicit K/rank/hitting/D/Decimal new candidate; no map found with
  effective p>p*; no rate below gamma; no counterexample.
- Recurrence-only; finite search not global proof; no Rphi≤0; no Θ
  overclaim; no finite-only Θ(C7) claim.

## 2. Files / timings

- Wall25.3s (n21 .4s,n24 1.4s,n30 23s).
- [scripts/01_p1max_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/scripts/01_p1max_search.py>)
- [outputs/01_p1max_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/outputs/01_p1max_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths; no binary.
