# lq-p3-w15 — Round-2 diversified constructive / iterated greedy d=6 support

- Campaign tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`; pod `pod3_d6_support`.
- Agent `lq-p3-w15` (reactivated Round-1 worker; no new subagents).
- Write scope: only `runs/round2/pod3_d6_support/agents/lq-p3-w15/`.
- Pinned interpreter for all runs: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- Input: exact Round-1 intermediate record `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json` (d=6, M=1120, file sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).

## Result in one line

**Best M = 1120 (no improvement found).** Certified-baseline threshold is M >= 1198; M=1120 remains an intermediate integer record only, root ≈ 3.222 < 3.2588407547461085. No witness > 1120 was produced, so no new WITNESS_FORMAT JSON or shared-verifier run on a new record exists to report.

## What was implemented

`d6_lib.py` — exact-integer `Z_7^6` primitives: base-7 vertex indices, closed box `N[x]` of size `3^6=729`, count array, greedy refill, exact two-method verification helpers (`verify_box_method`: occupancy array with `N[x] cap S == {x}`; `verify_direct_method`: pure-Python pairwise cyclic `L_inf` check). A 343 MB int32 box-index table `/tmp/d6_box_table_v1.npy` was built as a speed cache only; every index is exact integer arithmetic, and the scripts fall back to on-the-fly exact box computation if the cache is absent.

`d6_lns.py` — iterated large-neighbourhood / perturbation plateau search from M=1120:
- move types: `ball(v)` (remove codewords blocking a sampled low-coverage vertex v), `rand(k)` (remove k random codewords, k in [2,60]), `local(v,k)` (ball plus extra random removals), `twin` (two low-coverage balls);
- greedy random-order refill of free vertices (`cnt==0`) with 2 trials keeping the best;
- plateau moves accepted when added >= removed; any strict gain is immediately exact-verified and saved as `discrete_z7` JSON;
- accepted states >=1100 are written to a JSONL pool.

`d6_pool.py` — diversified constructive pool:
- randomized greedy from empty (recorded as weak baseline);
- greedy extension of random subsets of M=1120 for subset sizes k in {940,960,980,1000,1020,1040,1060,1080,1090,1100,1105,1110,1115};
- translation/dihedral/permutation-normalized restarts: random sign flips per coordinate, random coordinate permutation, random translation, subset-greedy, then translation-normalization so the lexicographically smallest point is `0^6`; each normalized set is box-verified.
- pool JSONL records indices, M, source, overlap-relevant metadata; any >1120 result would also be saved as WITNESS_FORMAT JSON (none occurred).

`verify_base_and_pool.py` — script written to run two-method verification of the base and box-verification of every pool entry; **not executed before the final wrap-up call** (left runnable).

## Exact outputs obtained before wrap-up

### LNS / plateau tests (all from M=1120, no gain)

- `testrun3/summary_seed9.json`: seed 9, 1000 iters, `trials=2`; final M=1120, best M=1120, accepted=643 (all plateau), gains=0, elapsed 13.55 s. Pool lines `testrun3/pool_lns_seed9.jsonl` (subsampled every 25 accepted states).
- `testrun/summary_seed1.json`: seed 1, 2000 iters, `trials=2`; final/best M=1120, accepted=1326 (all plateau), gains=0, elapsed 81.61 s; 10.5 MB pool `testrun/pool_lns_seed1.jsonl`.
- `testrun2/summary_seed9.json`: seed 9, 500 iters; final/best M=1120, accepted=328 plateau, gains=0, elapsed 16.18 s.
- Total tested LNS/plateau iterations in retained runs: 3500; **0 strict gains, 0 configurations >1120**.
- Earlier exploratory 100-iteration inline prototype also had 0 gains (not retained as output).

### Diversified pool (`pool_quick/`, seed 11, quick build)

Commands: `... d6_pool.py --seed 11 --out pool_quick --n-subset 13 --n-empty 3 --n-normalized 5`.
`pool_quick/pool_summary_seed11.json` and `pool_quick/pool_seed11.jsonl`:

- randomized greedy from empty (3 trials): sizes **692, 700, 694** — far below 1100, confirming plain empty-space random greedy is weak in d=6.
- subset-greedy trials (13, one per k value): M histogram `{1103:1, 1102:1, 1111:1, 1113:1, 1115:1, 1118:1, 1120:6, 1119:1}`.
- normalized restarts (5 trials): M histogram `{1108:1, 1114:2, 1113:1, 1117:1}`.
- pool entries with M>=1100: **19** (including the base normalized copy), min 1102, max **1120**; `witnesses_gt1120: []`; elapsed 3.36 s.
- Pool is saved in `pool_seed11.jsonl` with full index lists, source labels, k values, and translation-normalized entries.

### Kill / blocker ledger

- **No >1120 found** in 3500 retained iterated LNS/plateau iterations and 31 quick pool trials.
- Plain randomized greedy from empty is killed as a direct near-record constructor (692–700 << 1100).
- Subset-greedy recovers M=1120 but did not exceed it in this quick run (6 of 13 trials reached 1120, others 1102–1119).
- Blockers: very short LNS budget (1000–2000 iters/run) due hard wrap-up; concurrent host load average ~400+ slowed each iteration (13–80 s per 500–2000 iters); no long multi-seed run or recombination pass was executed; `verify_base_and_pool.py` written but not run.
- No global optimality claim: M=1120 is only the best explicit verified input record; M>=1198 was not reached.

## Files

- `d6_lib.py`, `d6_lns.py`, `d6_pool.py`, `verify_base_and_pool.py`
- `testrun/` (`summary_seed1.json`, `pool_lns_seed1.jsonl`), `testrun.log`
- `testrun2/` (`summary_seed9.json`, `pool_lns_seed9.jsonl`), `testrun2.log`
- `testrun3/` (`summary_seed9.json`, `pool_lns_seed9.jsonl`), `testrun3.log`
- `pool_quick/` (`pool_summary_seed11.json`, `pool_seed11.jsonl`), `pool_quick.log`
- `README.md`, `submission.json`

## Exact commands

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_lns.py --seed 9 --iters 1000 --out testrun3
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_pool.py --seed 11 --out pool_quick --n-subset 13 --n-empty 3 --n-normalized 5
```
