# Checks and receipts

| file | content |
| :--- | :--- |
| `star_results.json` | exact C4–C7 minimax calibrations; star lower bounds and C++ state counts |
| `star64_root.cpp` | top-fixed-root max-center C7² star recursion (value 6, 509,374,589 states) |
| `star64_policy.cpp`, `star64_first.cpp`, `star64_random.cpp` | C7² policy variants (maxdegree 4, first-alive 5, random sampler) |
| `star64.cpp` | general ≤64-vertex max-center star recursion |
| `star_multi.cpp` | multiword bitset solver for C5³/C7³; C5³ timed out at 1800 s |
| `c23_baseline_replay_out.json` | fresh upstream Cycle-23 baseline replay: root/M, sidePairs 258,639,591 |
| `c24a_export_state.py` | exports current C23 packet to C++ engine state |
| `c24a_dinic_bridge.py` | path-redirected Dinic donor pass copy; one win shared9→H9 |
| `c24a_summary.json` | old/new exact roots, M, side-pair counts, hashes |
| `bridge_out/joint_physical_c24a_dinic.json` | **final verified d=700 candidate** (566 factors, 47,049 pts) |
| `bridge_out/lr1p4_final_summary.json` | final bridge summary and upstream replay stdout |
| `c24a_final_replay_out.json` | parsed fresh upstream replay output for final candidate |
| `c24a_replay_out.json` | fresh upstream replay output for the pre-Dinic engine candidate |
| `c24a_turbo.log`, `c24a_dinic_run2.log` | engine and Dinic run logs |
| `verify_campaign.py` | standalone receipt/root-bracket/hash verifier |

`python3 -B -W error verify_campaign.py` prints `ALL PASS`.
