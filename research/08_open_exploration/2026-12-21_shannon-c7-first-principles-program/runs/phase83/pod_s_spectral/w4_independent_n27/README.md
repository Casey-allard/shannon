# Phase 83 / W4 — full-kernel n27 random-gauge + structural mutation search

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase83, tree-6be26c8968d658d3)
**Write scope:** `runs/phase83/pod_s_spectral/w4_independent_n27/` only.

## 0. Bottom line (final run completed)

- **Full-kernel MITM split13+14 D rebuild on full9×27 K27 for every
  accepted candidate; no D-slicing; D allowed to change.**
- **Baseline validated:** D=84931, rank9, full hitting bad0 over all
  `7^9−1 = 40,354,606` nonzero tuples, Rphi `1.243745214507718`
  (lead `1.2437452145094772`, diff ~1.8e−12 evaluator rounding),
  R2 `.7755337971436109`, full stats/EC in JSON.
- **Search results — no lower Rphi / no Rphi≤0:**
  - **10 random gauge/order evaluations** (random column permutations,
    column signs ±, random row GL9 gauges): all evaluated full D/stats;
    none lower; Rphi values ranged1.55–1.88 for random orders; baseline
    identity best.
  - **37 structural mutation attempts**: single/two-entry edits, column
    replacement, row replacement/crossover, coupled multi-entry edits;
    rank9 + early vectorized hitting filter gave **18 accepted hitting
    candidates**, all evaluated with full MITM D rebuild and stats.
    Rphi of mutants ranged1.24539–1.66882; **none below baseline**.
  - **28 full-kernel D rebuilds total, wall487.8s.** Final full hitting
    checks baseline and best over all40,353,606 tuples: bad0 both.
- Best remains current identity K27; **no genuine lower Rphi, no genuine
  Rphi≤0/counterexample; current n27 baseline holds.** No finite-only Θ(C7)
  claim.

## 1. Archive / validation

- `outputs/01_n27_gauge_search.json` has final baseline/best metrics+EC,
  top15 archive full K matrices, and checkpoints.
- Candidate best identical to baseline (Rphi difference<1e−14, identity
  order, D84931,rank9,hittingbad0). Mutants all higher; best mutant
  `1.2453930699339448` (higher by~.001648).
- Full hitting check used vectorized base7 embedding of all 40,353,606
  nonzero 9-tuples in chunks; baseline/best bad0.

## 2. Files

- [scripts/01_n27_gauge_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83/pod_s_spectral/w4_independent_n27/scripts/01_n27_gauge_search.py>)
- [outputs/01_n27_gauge_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83/pod_s_spectral/w4_independent_n27/outputs/01_n27_gauge_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83/pod_s_spectral/w4_independent_n27/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83/pod_s_spectral/w4_independent_n27/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
