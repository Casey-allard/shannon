# Phase 81 / W4 — independent deep n27 order search from D84931 baseline

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase81, tree-6be26c8968d658d3)
**Write scope:** `runs/phase81/pod_s_spectral/w4_independent_order/` only.

## 0. Bottom line

- Own exact n27 product evaluator: full D21 MITM (7721), D6 box (11),
  full D27 materialized (84931); all6!=720 coordinate orders of n6 factor
  precomputed. For independent product factors, interleaving across factors
  does not change sequential collision distributions; Rphi/R2/RJ etc are
  additive and depend only on within-factor orders. We therefore evaluated
  full27 permutations via exact projection to n21 order (fast_stats D21)
  plus precomputed n6 order, then validated baseline/best on **full D27**.
- Baseline full D27:
  **Rphi `1.2437452145074195`** (lead `1.2437452145094772`, diff
  −2.1e−12 roundoff), R2 `.7755337971431162`,
  RJ `.5620598867408`/Rfull/EC in JSON, D=**84931**.
- **Deep S27 move search** (adjacent26 swaps,100 random full permutations,
  500 SA steps with swap/insertion/reversal/block moves): **626 evaluated
  full27 permutations**, **567 distinct n21 projected orders**; **no lower
  Rphi found**; all best remained identity order, full D27 Rphi
  `1.2437452145074195`.
- n6 order exhaustive: min identity `.29684740434135826`, no n6 order gain.
- Full K27 best rank9, D84931; hitting theorem: block product of K21 hitting
  (all823,542) and K6 hitting (all48) ⇒ every nonzero F7^9 coefficient pair
  hits first21 or last6; total `7^27−1` =65,712,362,363,534,280,139,542
  nonzero coefficients all hit.
- **No Rphi≤0/counterexample; current n27 baseline `1.2437452145094772`
  holds.** No finite-only Θ(C7) claim.

## 1. Method / coverage

- Built K21 D7721 via full MITM split10+11; K6 D11 via box filter; D27 =
  D21×D6 =84931; weights product; full D27 fast_stats confirms baseline
  Rphi/R2 to ~2e−12 rounded values.
- Exact factor-order reduction verified conceptually and numerically:
  interleaving independent factors leaves each factor's conditional prefix
  distributions unchanged; all metrics additive. n6 all720 orders
  precomputed; only n21 projected order affects Rphi.
- S27 search moves:
  - all26 adjacent swaps around identity;
  -100 random permutations of27 positions (various interleavings);
  -500 SA/hillclimb steps from best (swap45%, insertion23%, reversal18%,
   block move14%; T0=.002→1e−5).
  626 tested,567 distinct n21 orders evaluated; no improvement over
  identity; best archive mostly baseline/interleaving ties.
- Final full D27 validation baseline/best:
  Rphi `1.2437452145074195`, R2 `.7755337971431162`; K27 rank9,D84931;
  hitting count theorem7^27−1.
- Wall34.4s.

## 2. Files

- [scripts/01_n27_order_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81/pod_s_spectral/w4_independent_order/scripts/01_n27_order_search.py>)
- [outputs/01_n27_order_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81/pod_s_spectral/w4_independent_order/outputs/01_n27_order_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81/pod_s_spectral/w4_independent_order/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81/pod_s_spectral/w4_independent_order/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
