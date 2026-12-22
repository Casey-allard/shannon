# Phase 72 / W4 — n21 D6207 / n24 D22759 factor-order and product audit

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase72, tree-6be26c8968d658d3)
**Write scope:** `runs/phase72/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- Current n21 = K18new(D2069)⊕L3 and n24 = K18new⊕K6min are **additive
  products**; for independent product factors Rphi is additive and order
  effects reduce to orders within each factor (interleaving independent
  factors permutes the same conditional C_i contributions).
- **No lower Rphi found beyond roundoff; no Rphi≤0/counterexample.**
  - **K6min order exhaustive:** all6!=720 coordinate permutations of K6min
    D11 evaluated; **best identity Rphi `.29684740434135826`**, delta0.0.
  - **n18 factor order search:** D2069 fixed; 300 random permutations+600
    swap hillclimb for Rphi; **identity remains best**
    `.8201487036600756` (baseline, delta0.0); no order gain.
  - Direct product D stats with identity orders:
    n21 D6207 Rphi **`.9726393666139126`** (lead/current baseline
    `.9726393666136804`, diff2.3e−13 numeric roundoff), R2/RJ/Rfull/E etc in
    JSON; rank7, hitting all823,542 nonzero bad0.
    n24 D22759 Rphi **`1.1169961080009392`** (baseline
    `1.1169961080013877`, diff−4.5e−13 roundoff); rank8, hitting all
    5,764,800 nonzero bad0. **No genuine new record** (roundoff only).
- **Scope limitation:** full n21/n24 MITM/SA evolution with arbitrary
  two-entry/row/crossover mutations was not completed in this phase due
  per-evaluation cost; this phase did independent factor-order/product
  validation and direct full product metrics. Current n21 `.9726393666136804`
  and n24 `1.1169961080013877` records hold; no lower/counterexample found.
  No finite-only Θ(C7) claim.

## 1. Method / results

- Built D18 via MITM split9+9 (D2069; baseline Rphi `.8201487036600756`),
  D6 via D6 box filter (D11; baseline Rphi `.29684740434135826`),
  D3 line (3); D21=D18×D3=6207; D24=D18×D6=22759.
- K6min order: evaluated all720 perms with fast_stats n6; identity best
  `.29684740434135826`.
- n18 order: 300 random permutations +600 swap steps with fast_stats n18;
  no improvement; identity best `.8201487036600756`.
- Final full K21/K24 block rows (identity factor orders) in JSON; full
  hitting/rank checks pass bad0.
- Timings: K6 order1.9s; n18 order~19s; products~0.2s; wall26.2s total.

## 2. Comparison / files

| product | D | rank | hitting bad | Rphi (this run) | current record | delta |
|---|---:|---:|---:|---:|---:|---:|
| n21=K18new⊕L3 | 6207 | 7 | 0/823542 | `.9726393666139126` | `.9726393666136804` | +2.3e−13 |
| n24=K18new⊕K6min | 22759 | 8 | 0/5764800 | `1.1169961080009392` | `1.1169961080013877` | −4.5e−13 |

Both deltas are floating roundoff; no genuine lower candidate. Current
records hold. Full K/metrics in `outputs/01_orders_products.json`.

- [scripts/01_orders_products.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase72/pod_s_spectral/w4_independent_deep/scripts/01_orders_products.py>)
- [outputs/01_orders_products.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase72/pod_s_spectral/w4_independent_deep/outputs/01_orders_products.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase72/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase72/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
