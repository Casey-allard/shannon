# Tournament gate and independent checks

- `verify_candidate.py` — frozen baseline Species 1/2 60-second gate.
  Version `2026-12-20-v3` requires a strict Gate-3 margin of at least `1e-9`
  and known independent-set lower bounds so a merely multiplicative formula
  below the certified Θ(C7) floor cannot pass.
  Run a candidate with
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py --manifest <manifest.json> --json-out <gate_result.json>`.
  Exit 0 means the declared values passed the formal gate; it is not a proof.
- `test_verify_candidate.py` — ten synthetic pass/fail tests for the gate,
  including rounding-equality and below-Θ(C7)-floor false-positive regressions.
- `exclusion_buckets.json` — machine-readable names for Buckets 1–28; the
  master obstruction map remains authoritative.

Pod 6 owns independent adversarial verifiers under `runs/round1/pod6_redteam/`.
Those scripts must not import candidate evaluators. Any additional claim verifier
uses exact arithmetic or two solvers and records residuals.
