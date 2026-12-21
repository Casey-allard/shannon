# Pod 4 Extremal Witness Lab — Independent Verification & Synthesis (`p4_lead`)

See [`../POD4_SUMMARY.md`](../POD4_SUMMARY.md) for the canonical pod-level report (identical content stored in [`README.md`](README.md) inside `p4_lead/`).

## Files in `p4_lead/`
- `script.py` — standalone dual-method exact verifier (`bitmask` + chunked `numpy` Lee-distance) and catalog builder.
- `output.json` — full machine-readable verification and diagnostic audit across all 276 records (260 explicit `p4_w01..p4_w23` witnesses + 16 staged/benchmark files).
- `witness_catalog.json` — curated catalog (mirrored at `../witness_catalog.json`).
- `submission.json` — tournament submission record (`is_candidate: false`, `gate_passed: false`).
- `README.md` — full synthesis report.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_lead/script.py
```
Runtime: `73.926s` (276/276 PASS, 0 failures, 0 size mismatches).
