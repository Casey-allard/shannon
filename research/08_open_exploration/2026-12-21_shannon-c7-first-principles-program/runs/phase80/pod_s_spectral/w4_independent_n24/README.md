# Phase 80 / W4 — full-kernel n24 order + non-additive lower-left twist search

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase80, tree-6be26c8968d658d3)
**Write scope:** `runs/phase80/pod_s_spectral/w4_independent_n24/` only.

## 0. Bottom line

- **Full-kernel MITM split12+12 D rebuild (DL=DR=3^12=531,441) and full
  hitting check5,764,800 per candidate; no D-slicing/shortcut used.
- Current n24 K24=n21(D7721) padded3 + line row independently validated:
  **D=23163**, **rank8**, **hitting bad0/5,764,800**, Z~10.5094734419566,
  **Rphi `.1.0993884731213397`** (lead range `.1.0993884731214152–.121775`,
  w4 `.8095`; our value within ~4e−13), **R2 `.6848302182847448`**,
  RJ/Rfull/E/target/Cfull/EC in JSON.
- **No lower Rphi / no Rphi≤0 found:**
  - 54 order candidates: swap[9,11], all23 adjacent swaps, 30 random swaps;
    all full MITM evaluated — none lower; identity best.
  - 15 nonzero **non-additive lower-left twists** `K24[:7,21:]=φ` (random
    single-entry7, two-entry4, plus all-ones/diagonal-structured φ; hitting
    preserved by first21 K21 hitting +last line) — all full MITM evaluated;
    all raised Rphi (e.g. twist5 `1.323870`,twist10 `1.257442`,
    twist15 `1.560048`); none lower than additive baseline `.1.099388473`.
  -71 full-kernel evaluations total, wall47.6s; best baseline identity.
- **No counterexample/Rphi≤0; current n24 D23163 record holds under full
  order + lower-left twist search.** No finite-only Θ(C7) claim.

## 1. Coverage / limits

- Full MITM split12+12: 531,441×12 each half, F7^8 syndromes, vectorized
  match, full D23163 rebuilt per candidate; fast_stats n24; final hitting
  check all5,764,800 coefficients bad0/rank8.
- Orders: swap9↔11 candidate, all23 adjacent swaps,30 random swaps.
- Twists: lower-left φ 7×3 appended to first7 rows; row8 line unchanged;
  single7/two4/structured2; all hitting by construction; all non-additive
  cells evaluated via full MITM.
- **Not completed:** arbitrary single/two/multi-entry edits, row
  replacements, crossovers, upper-right mixing from current K24 (hitting
  check5.76M is expensive); those remain coverage gaps. Order+twist search
  found no lower. Honest partial deep search.
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## 2. Files / timings

- Wall47.6s; full K24/metrics/EC/order/twists records in JSON.
- [scripts/01_n24_full_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_s_spectral/w4_independent_n24/scripts/01_n24_full_search.py>)
- [outputs/01_n24_full_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_s_spectral/w4_independent_n24/outputs/01_n24_full_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_s_spectral/w4_independent_n24/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_s_spectral/w4_independent_n24/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
