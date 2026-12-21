# Lead (`lq-pod1`) — Pod 1 coordination and independent audit

Pod 1 = `lq-pod1` lead + 23 direct workers `lq-p1-w01..w23` = 24 agents.
Shared task: `task-22`; tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod1`.

## Files in this directory (all runnable scripts + captured outputs)

- `verify_exact.py` — lead's independent exact verifier for discrete `Z7^d`
  witnesses. Method (i): big-integer bitmask occupancy over base-7 indices,
  cyclically shifted by every nonzero offset in `{-1,0,1}^d`, overlap test.
  Method (ii): explicit coordinate vectors, all cyclic-distance<=1 neighbors
  checked against a numpy occupancy lookup. Method (iii): plain pure-Python
  pairwise cyclic-Chebyshev loop for d<=6 or M<=1000. Also validates witness
  schema, `claimed_M`, SHA-256, and the exact rational baseline comparison
  `M > (32588407547461085/10^16)^d`.
- `verify_seeds_output.txt`, `lead_verify_report.json` — exact verification of
  the five seeds and of every `witness_*.json` found under the Pod-1 agent dirs.
- `voids_d5.py`, `voids_d5_output.txt` — exact Lovasz-field
  `Phi_I = 1_I * K_1^{⊗d}` (K_1 = indicator of {-1,0,1}) statistics for seeds
  d4/d5/d6 via FFT with integer rounding.
- `d5_swap_scan.py` — exact release-1 (1-for-2) and release-2 (2-for-3)
  candidate scan on the d5 M=367 seed.
- `d5_swap3_scan.py` — exact release-3 (3-for-4) candidate scan on the d5 seed.
- `lead_lns_d5.py` — lead's d5 ruin-and-recreate LNS from the M=367 seed
  (spatial/random/fiber removals, randomized greedy reinsertion, acceptance of
  plateau/worse moves). Any discovered M>=368 witness is saved as
  `witness_d5_M*_lead_seed*_it*.json` + `.sha256` and is re-verified by
  `verify_exact.py`.
- `inventory.py`, `inventory.json` — evidence-contract inventory of all 24
  agent directories.

## Exact seed verification results

| seed | d | M | method (i) conflict | method (ii) conflict | pass | sha256 |
|---|---:|---:|---|---|---|---|
| d4_M108.txt | 4 | 108 | False | False | True | fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20 |
| d5_M367.txt | 5 | 367 | False | False | True | d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0 |
| d6_M1118.txt | 6 | 1118 | False | False | True | 44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a |
| d7_M3686.txt | 7 | 3686 | False | False (None for method iii) | True | a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a |
| d8_M12143.txt | 8 | 12143 | False | False (None for method iii) | True | 79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59 |

## Lovasz-field void observations (exact integer Phi_I)

`Phi_I(x) = sum_{p in I} 1[x-p in {-1,0,1}^d]` is integer-valued. Thus the
"deep void" condition `Phi_I(x) < 0.7` is exactly `Phi_I(x) = 0`.

| seed | min Phi | max Phi | mean Phi | Var Phi | # Phi=0 | # Phi<0.7 |
|---|---:|---:|---:|---:|---:|---:|
| d4 M=108 | 1 | 9 | 3.643482 | 1.563857 | 0 | 0 |
| d5 M=367 | 1 | 10 | 5.306182 | 2.628214 | 0 | 0 |
| d6 M=1118 | 1 | 18 | 6.927573 | 5.656587 | 0 | 0 |

The three examined seeds are saturated with respect to single-point insertion
(no point of `Z7^d` has `Phi_I=0`): the minimum is 1 everywhere. Direct
insertion into a void cannot improve these seeds; any improvement requires
relocation/exchange moves.

## d5 M=367 exact local-optimality scan

- 1-for-2 improvements: 0 (over all 367 single-point releases).
- 2-for-3 improvements: 0 (227 blocker-pairs with >=3 candidate points).
- 3-for-4 improvements: 0 (531,273 release triples enumerated; 30 triples with
  >=4 candidate points; each admits no compatible 4-set).
- Candidate counts by blocker multiplicity: 7 points with 1 blocker, 231 with
  2 blockers, 1504 with 3 blockers; no unoccupied point has 0 blockers.

These are exact finite statements about the d5 M=367 seed only; they do not
exclude larger-neighborhood improvements (LNS/SA/MILP in progress by workers).

## Provenance note

The campaign prompt cites `exp143`–`exp144` for Lovasz-field variance
minimization; worker `lq-p1-w23` audits whether those experiment files exist
in this checkout. Lead's `find`/heading scan found no `*exp143*`/`*exp144*`
files at top level of `research/`; the observable is defined and reconstructed
from its definition in `voids_d5.py`. Final provenance audit (w23): exp143 and
exp144 do NOT exist in this checkout (prior exp ledger/index stops at exp133;
only the prompt's own citation at COMMON_BRIEF.md:103 mentions them). Prior
Lovasz-field/Stage-26 material exists read-only and is not copied.

## Recovery finalization (after harness restart)

- `lead_lns_d5_summary.json/.txt`: three lead LNS checkpoints (seeds 1,2,3) at
  72,500 / 73,200 / 73,800 iterations (219,500 total, accepted 60,100 / 61,023 /
  61,377) all ended at best M=367, `improved=0`; no witness >367 from the lead.
- All 23 direct workers were re-engaged via `send_message` from their durable
  files (no new workers spawned; roster stays 24). `lq-p1-w06`'s final
  README/submission metadata was assembled by the lead from that worker's
  on-disk outputs and `CORRECTION_NOTE.md` after it stalled; its results are its
  own. w06's earlier `r=1 M=1119` line was a false positive from an index bug
  and is explicitly retracted — it is NOT a record.
- Lead `verify_exact.py` final scan: all five seeds and all remaining Pod-1
  `witness_*.json` files pass (0 conflicts, format valid, claimed_M matches).
- Shared Pod-6 verifier final run on the four canonical Pod-1 witness files:
  `4 checked, 4 passed, 0 failed` (`shared_verifier_report.json`,
  `shared_verifier_output.txt`). Byte-identical duplicate copies created by
  w09 (`*_lq-p1-w09.json`) were removed by the lead so the shared verifier's
  `global.unique_id` check passes; every other check on those duplicates had
  passed, and the canonical files are unchanged.
- Pod-level files: `../../ROSTER.json` (headcount 24, verified),
  `../../POD_REPORT.json`, `../../POD_REPORT.md`.
- Final best verified M: d4=108 (validation seed), d5=367, d6=**1120**, d7=3686,
  d8=12143. The d6 M=1120 and M=1119 witnesses are intermediate integer records
  above seed 1118 but below the d=6 certified-baseline threshold M>=1198; no
  Pod-1 witness beats 3.2588407547461085 in d=5..8.
