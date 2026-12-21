# pod3-lead — Pod 3 lead synthesis (24th member)

**Agent:** `pod3-globald` (Pod 3 lead). **Tree:** `c5f2cc0dd3e255de`. **Shared task:** `task-3`.

## What this directory is

- `build_report.py` — runnable aggregator (no external dependencies beyond the
  Python standard library). It scans the official worker artifacts
  (`workers_lead/p3-w01..p3-w23`), the official candidate directories
  (`candidates_lead/`), and `canonical_stats.json`, then writes:
  - `../../POD_REPORT.json` and `../../POD_REPORT.md` (pod aggregate),
  - `output.json` (the same aggregate, exact captured stdout is stored here by
    the lead),
  - `submission.json` (lead submission in the shared schema).
- `output.json` — aggregate snapshot produced by `build_report.py`.
- `submission.json` — lead synthesis submission (`is_candidate: false`).

## What is proved vs. numerical

- **Computer-assisted / exact arithmetic:** the canonical record-code audit
  (`canonical_stats.json`, `lib/seed_io.py`) re-verifies the five stored codes:
  sizes M = 108, 367, 1109, 3670, 3686; zero adjacent pairs; Parseval identity;
  full F7 rank d/d of heavy b=1 modes; reproduction of exp111's `b=1` mass drop
  63.4% → 24.2%.
- **Numerical, finite-level only:** every Species-1 margin at d = 4,5,6,7.
  A margin is a full-`7^d`-coordinate global quantity evaluated on the staged
  record codes (minimum over codes at each d). None is an all-d certificate and
  none is a Θ(C₇) bound.
- **Kills:** margins whose values drop below the local-conditioning baseline
  `(3/7)^d` (P3-B1-SURPLUS at d=7, P3-CLIQUE-BALANCE at d=7, P3-PAIRMI-KILL at
  d=5), the exact local-decay negative control P3-LOCAL-DECAY-KILL, and the
  Bucket-22 duplicate P3-PHASE-KILL are retained with their exact witnesses.

## Reproduce

```bash
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  workers_lead/pod3-lead/build_report.py
```
