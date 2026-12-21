# Lead `lq-pod1` — Round 2 R2-1 d6 push (task-29)

Round-2 pod: `pod1_d6_push`; tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod1,lq-reallocate`; shared task `task-29`.
Roster: same 24 official agents as Round 1 (lead + 23 workers) reactivated via `send_message`; no new workers spawned.
Starting artifact: `../../START_d6_M1120.json` (d=6 M=1120, SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, copied from Round-1 `lq-p1-w09`).

## Lead artifacts

- `verify_exact.py` — independent three-method exact verifier for discrete `Z7^d`
  witnesses (big-int bitmask, numpy cyclic-coordinate neighbor enumeration,
  pure-Python pairwise Chebyshev for d<=6). Same code as Round 1.
- `lead_start_verify.json` — START witness passes: d=6, M=1120, 0 conflicts by
  all three methods, `beats_certified_baseline=false`, `M^(1/6)=3.222574778605177`.
- `lead_lns_d6.py`, `lead_lns_d6_seed{1,2}_{log,final,checkpoint}.json`,
  `lead_r2_summary.json/.txt` — lead's ruin-and-recreate LNS seeded at M=1120
  (2 seeds x 1500 s; 6,273 + 6,067 = 12,340 iterations; best M=1120; `improved=0`).
- `lead_exchange_d6_fast.py`, `lead_exchange_d6_fast_output.{json,txt}` — exact
  local exchange scan of M=1120:
  - unoccupied forbidden-count `f` min=1 (seed maximal), max=19; histogram
    `f=1: 238, 2: 1513, 3: 4625, 4: 10158, 5: 15156, 6: 19122`.
  - candidates with f<=4: 16,534; blocker sets: 234 singletons, 1,364 pairs,
    4,176 triples, 9,442 quadruples.
  - exhaustive release-1: **0** 1-for-2 improvements (234 single-blocker groups).
  - release-2: 28,581 candidate release pairs, 27,743 passed prefilter, exact
    MIS on every pool: **0** 2-for-3 improvements.
- `lead_verify_report.json` — final lead scan of all Round-2 `witness_*.json`.
- `shared_verifier_report.json`, `shared_verifier_output.txt` — final shared
  Pod-6 verifier (`checks/verify_lower_and_quantum.py`) run over canonical
  Round-2 witnesses.
- `inventory.py`, `generate_round2_report.py`, `blockers_by_agent.json`.

## Outcome at finalization

Pod 1 produced **no verified d6 witness larger than M=1120** in Round 2 and no
d5 witness M>=368. Best verified the ending witness remains the Round-1
d6 M=1120 (`START_d6_M1120.json`, sha `ed86c4fe...`), below the d6
certified-baseline threshold M>=1198. d5 best remains M=367 (threshold 368).
The certified lower bound `3.2588407547461085` is unchanged by Pod 1.

All negative search results are finite-neighborhood / run-specific and are not
claims of global optimality or infeasibility. See `../../POD_REPORT.json/.md`
and each worker's Round-2 README/submission for per-seat evidence and limits.
