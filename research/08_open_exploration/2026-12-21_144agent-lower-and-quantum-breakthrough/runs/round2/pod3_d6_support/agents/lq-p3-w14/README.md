# lq-p3-w14 — Round-2 SA/tabu search in Z_7^6 from M=1120

## Result
**Best verified independent-set size: M = 1120** (no improvement found in the bounded runs; no witness >1120 produced).
Target to beat the certified baseline is **M ≥ 1198**; M=1120 is an intermediate record only. Negative search evidence is not an optimality proof.

Base input: `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`. Local tracked copy: `best_valid_d6_M1120.json` (same sha256). Both own exact checks passed (direct cyclic L∞ pairwise, and big-integer closed-neighbourhood centre bitmask). Shared verifier `checks/verify_lower_and_quantum.py --witness best_valid_d6_M1120.json` returned `ok=true`, `passed=1`, `failed=0`, `accepted_as_certificate=1`, both methods verified (`shared_verifier_M1120.log`, `shared_verifier_M1120.json`).

## Scripts / method
- `d6_core.py`: exact incremental conflict-energy state for Z_7^6 (N=117649, closed neighbourhood size 3^6=729). `count[v]=|S ∩ N_closed[v]|`; a non-member is free iff `count[v]=0`; a member's conflict degree is `count[v]-1`; adding/removing updates only 729 counts. Also contains independent direct and bitmask exact checks. Optional `/tmp/lq_p3_w14_neigh_d6.npy` neighbour cache is built if absent (from exact base-7 arithmetic).
- `sa_tabu_d6.py`: fixed-cardinality **tabu search** with 1-1 swaps (remove a conflicting vertex p, add a non-member q from N[p] or low-count pool; energy = number of conflicting pairs; tabu tenure on removed/added vertices; aspiration on best energy). Also **variable-size simulated annealing** on cost `E*penalty - |S|` with moves: add free (`count==0`), remove conflicting, 1-1 swap (neighbour or low-count candidate), random add/remove. Fixed RNG seeds; every E=0 state above 1120 would be verified by both exact methods and saved as `WITNESS_FORMAT discrete_z7` JSON immediately.
- `finish_outputs.py`: verifies/records best set, collects run JSONs into `search_results.json`.

## Runs executed (bounded; machine was heavily loaded)
Commands (pinned env, from this directory):
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  sa_tabu_d6.py --mode tabu --K 1121 --seed 1 --seconds 15 --tag tabu1121 --log-every 200
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  sa_tabu_d6.py --mode sa_var --seed 0 --seconds 8 --tag savar --log-every 200
```
Also shorter earlier smoke runs: tabu K=1121 seeds 0,1 (5s each). Captured logs:
- `tabu1121_s1.log`: start size 1121, E=1; 571 iterations in 15s; best energy E=1, final E=10; best valid M=1120. (Tabu drifted to more conflicts; no independent K=1121.)
- `savar_s0.log`: start M=1120, E=0; 835 iterations in 8s; size grew to 1183 with E=63 (penalty SA explored larger conflicting sets) but no E=0 state above 1120; bestM=1120.
- `smoke.log`, `smoke_seed0_K1121.json`, `smoke_seed1_K1121.json`: early 5s tabu controls, no gain.
- `search_results.json`: structured run ledger; `finish_stdout.log`: best M=1120, direct_ok=true, bitmask_ok=true, base sha256 matches.

## Structural observations
- M=1120 is maximal: with the exact state, `min_{v∉S} count[v] = 1` and there are **zero free vertices** (`count==0` non-members = 0), so add-free moves are initially impossible and every 1-1 swap must remove a vertex first. 238 non-members have count=1 (blocked by one S point); 4 members have 2 private neighbours, but each such private pair is confusable, so the simplest 1-removal refill cannot increase size (consistent with prior small-exchange checks).
- K=1121 initial state (S plus one count-1 vertex) has a single conflicting pair E=1. A one-swap resolution existed for none of the sampled count-1 blockers (no count-1 neighbour candidate), so the search needs multi-step plateau/uphill moves.
- System load average was >400 during the runs (23 concurrent workers on 8 cores), limiting each bounded run to hundreds of iterations; these are smoke-scale bounded negative runs, not exhaustive.

## Files and verification
- `README.md`, `submission.json`
- `d6_core.py`, `sa_tabu_d6.py`, `finish_outputs.py`
- `search_results.json`, `best_valid_d6_M1120.json` (sha256 `ed86c4fe...`), `shared_verifier_M1120.log`, `shared_verifier_M1120.json`
- run outputs/logs: `tabu1121_seed1_K1121.json`, `tabu1121_s1.log`, `savar_seed0_Kvar.json`, `savar_s0.log`, `smoke.log`, `smoke_seed0_K1121.json`, `smoke_seed1_K1121.json`, `finish_stdout.log`

## Limitations
No independent set >1120 was found. No claim is made that M=1121 is impossible; fixed-K tabu did not reach E=0 in 571 iterations and variable-size SA ended at a high-energy larger state under the short budget. Any future successful run would automatically save a `discrete_z7` witness and should be re-checked with the shared verifier.
