# Phase 84 / W4 — n18 partial order sweep (wrap-truncated); no lower found

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase84, tree-6be26c8968d658d3)
**Write scope:** `runs/phase84/pod_s_spectral/w4_independent_n18/` only.

## 0. Status: PARTIAL — stopped at wrap; honest failure note

- Full-kernel D18 baseline materialized via MITM9+9: D=2069, rank6,
  hitting117648 bad0, Rphi `.8201487036600299` (lead), R2
  `.5210083565049737`, RJ `.3715502260715797`,
  Rfull `−.3661345472349429`, E6.359843424194515,
  target3.7450739710074648,Cfull.03408358381113028.
- Order loop bug: `itertools.permutations(range(18))` enumerates18!≈6.4e15,
  not a finite sample; it ran until Phase84 wrap kill after **11,340 order
  evaluations** (wall417.5s), not completed. Gauge and structural mutation
  stages were never reached (0 evaluated).
- Best observed remained identity order: Rphi `.8201487036600725`
  (difference vs lead baseline −2.27e−13 = evaluator rounding; R2
  `.5210083565050341`), D2069, rank6, hittingbad0. **No genuine lower
  Rphi, no Rphi≤0; flag genuine_below_baseline=false, rounding artifact.**
- Do not cite this as exhaustive; it is an incomplete order sweep with no
  structural mutation coverage. `outputs/01_n18_gauge_order_search.json`
  records partial=true, error note, counts, thresholds.

## 1. Additive propagation thresholds (baseline n18 .8201487036600299)

Partner minima computed from current additive factors (excluding n18 when
one-factor lift; n18² separately):
- **n39 direct** n18+n21: current sum `.1.767046513828149` is already the
  n39 record `.1.767046513828174` within2.5e−14 rounding; any genuine
  lowering of n18 lowers n39 direct by same amount. Required Rphi18 below
  `.8201487036600548` for strict lead-threshold improvement.
- **n33 = n18+n15** partner `.6874849560509868`: need Rphi18 <
  `.8185011344067719` to beat new n33 `.1.5059860904577587`
  (margin `.001647569253258`).
- **n36 = n18²**: need Rphi18 < `.8171913831095661` (half of current n36
  record `.1.6343827662191321`; margin `.002957320550464`). One-n18+partner
  threshold `.794407147214495` is far.
- **n45 = n18+n27** partner `.1.243745214509477`: need Rphi18 <
  `.802541068780458` (margin `.017607634879572`).
- **n48 = n18+n30** partner `.1.3749699121019736`: need Rphi18 <
  `.8156731125756687` (margin `.004475591084361`).

No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## 2. Files

- [scripts/01_n18_gauge_order_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase84/pod_s_spectral/w4_independent_n18/scripts/01_n18_gauge_order_search.py>)
- [outputs/01_n18_gauge_order_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase84/pod_s_spectral/w4_independent_n18/outputs/01_n18_gauge_order_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase84/pod_s_spectral/w4_independent_n18/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase84/pod_s_spectral/w4_independent_n18/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
