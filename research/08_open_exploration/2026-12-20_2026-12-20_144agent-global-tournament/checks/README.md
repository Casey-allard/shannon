# Tournament gate and independent checks

- `verify_candidate.py` — frozen baseline Species 1/2 60-second gate.
  Version `2026-12-20-v7` requires relative Gate-3 margins of at least `1e-9`,
  co-homomorphism monotonicity (`Cbar7 <= C5 <= C7`, `P3/C4 <= Kbar2`,
  `P6 <= Kbar3`, `P6 <= C7`), and known independent-set
  lower bounds on the minimal poset (P3, C4, P6, C9, Pet, C5, C7, Cbar7) and
  the products C5^2, C7^2, C7⊠Cbar7. Species-1 margins must beat exact
  rational `(3/7)^d` with relative headroom.
  Run a candidate with
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py --manifest <manifest.json> --json-out <gate_result.json>`.
  Exit 0 means the declared values passed the formal gate; it is not a proof.
- `test_verify_candidate.py` — seventeen synthetic pass/fail tests for the gate,
  including rounding-equality and below-known-lower-bound false-positive regressions.
- `exclusion_buckets.json` — machine-readable names for Buckets 1–28; the
  master obstruction map remains authoritative.

Pod 6 owns independent adversarial verifiers under `runs/round1/pod6_redteam/`.
Those scripts must not import candidate evaluators. Any additional claim verifier
uses exact arithmetic or two solvers and records residuals.
