# Phase 47 / W4 — targeted R_phi search at n12/n15/n18 tensors and orders

**Worker:** `c7-pod-s/c7-s-w4` (task-210, tree-6be26c8968d658d3)
**Write scope:** `runs/phase47/pod_s_spectral/w4_Rphi_search/` only.

## 0. Bottom line

- **New n12 R_phi best `.5692533082091198`** (below prior n12 best
  `.5738991436263481`), via coordinate permutation
  `[0,1,8,4,5,3,6,7,2,9,10,11]` of Phase29 best-Rphi K:
  R2 `.3415892356811643`, Rphi **`.5692533082091198`**, D141, rank4,
  hitting all2400 nonzero bad0. Full K in `outputs/01_Rphi_perms.json`
  (`n12_seeds.best_Rphi_phase29.best.Kperm`), verified with Phase46
  independent dense evaluator.
- Still above n9 global Rphi `.4296827911491299`; **no drop below n9, no
  Rphi≤0, no R2/Rphi counterexample found here.** n9 permutation search
  (1500 random+2000 swaps) did not lower `.429682791149`.
- Other n12 seeds/permutations:
  - D149 witness: best Rphi `.620013995135`, R2 .203270037697;
  - D171 negative-R2 family: best Rphi `.592597002804`, R2 .169548168221;
  - tensor n6 Rphi-min²: baseline `.593694808683`, no permutation improved
    (R2 .343909579899);
  - tensor K*×Rphi-min / Rphi-min×K*: best `.609010513787`, R2 .342989842603;
  - tensor K*²: best `.624326218892`, R2 .342070105306.
  All above new n12 best `.569253` and n9 `.429683`.
- Local single-entry edits around new best: 288 tried,104 hitting rank4
  evaluated; **none improves Rphi `.569253308209`** (best equal base).
- Total ~15,504 evaluations (15,400 permutation evals +104 edits); permutation
  search25.7s, edits7.4s. No Rphi≤0; no finite-only Θ(C7) claim.

## 1. Method / search

- Build D12 (531,441) once; for fixed D, coordinate permutations simply
  permute D columns keeping weights; sequential Rphi/R2/RJ/Rfull evaluated
  from D=K⊥∩D12. Baseline Rphi/R2 validated against Phase29/44/46 known
  values.
- For each n12 seed: 500 random permutations +1200 Rphi swap-hillclimb steps
  (improving only Rphi). Seeds: Phase29 best-Rphi K (D141), D149 witness,
  D171 negative-R2, and four n6 block tensor products (D121): Rphimin²,
  K*×Rphimin, Rphimin×K*, K*².
- n9 best-Rphi K (D41):1500 random+2000 swap hillclimb for Rphi; no
  improvement below `.429682791149`.
- New n12 best Rphi single-edit neighborhood: all4×12×6=288 mutations;
  rank4+ hitting2400 filtered (104), independent dense `verify` computed
  Rphi/R2/D.

## 2. Results table

| seed/order | D | Rphi (best order) | R2 at that order | perm |
|---|---:|---:|---:|---|
| **Phase29 best-Rphi n12** | 141 | **.569253308209** | .341589235681 | [0,1,8,4,5,3,6,7,2,9,10,11] |
| D149 witness n12 | 149 | .620013995135 | .203270037697 | [0,1,4,9,7,6,2,10,5,8,3,11] |
| D171 n12 | 171 | .592597002804 | .169548168221 | [0,1,2,5,6,8,9,10,3,7,11,4] |
| tensor Rphi-min² | 121 | .593694808683 | .343909579899 | identity |
| tensor K*×Rphimin | 121 | .609010513787 | .342989842603 | [1,2,6,10,11,8,5,3,4,9,0,7] |
| tensor Rphimin×K* | 121 | .609010513787 | .342989842603 | [7,0,5,8,3,11,1,10,4,9,6,2] |
| tensor K*² | 121 | .624326218892 | .342070105306 | [1,2,7,0,8,11,4,3,10,5,9,6] |
| n9 best Rphi seed | 41 | **.429682791149** | .261451487652 | identity (no gain) |

n12 best improved from `.573899143626` to `.569253308209` (delta −.0046458),
but remains `.13957` above n9 min. Rphi order changes R2; new best Rphi has
R2 .3416 positive.

## 3. n15/n18 / obstruction

- Tensor n6Rphimin² baseline n12 `.59369481`; n15/n18 tensor baselines from
  prior synthesis (n6Rphimin⊗n9Rphimin .72653, three n6 .89054) are higher;
  no n15/n18 tensor run here since n9 floor .42968 and n12 best .56925 remain
  above. Negative-R2 n12 family has Rphi .59–.66, not low-Rphi; no Rphi≤0.
- New local best n12 `.569253` still requires ~24.5% reduction to beat n9
  `.429683`; single edits/permutations around it plateau. No counterexample
  to Rphi positivity; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_Rphi_perms.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w4_Rphi_search/scripts/01_Rphi_perms.py>)
- [outputs/01_Rphi_perms.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json>)
- [outputs/02_bestphi_edits.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w4_Rphi_search/outputs/02_bestphi_edits.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w4_Rphi_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w4_Rphi_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
