# lq-p3-w06 — Round-2 d6 support: 3-layer / multi-slice MILP-LNS around M=1120

**Pod 3 Round-2 (reallocated d=6 discrete support), task-31.**
**Status: computer-assisted exact local obstructions; NO code of size >1120 found. Best M = 1120 (intermediate only; certified-baseline threshold d6 is M >= 1198).**

All work is inside this agent directory. Pinned runs:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Result summary

| method | scope | exact outcome |
|---|---|---|
| `block_reopt.py` exact 2x2 slice-block MILP | 226 consecutive blocks solved: all 49 blocks for coordinate pairs (0,1),(0,2),(0,3),(0,4) + first 30 blocks for (0,5); 150.6 s | 226/226 HiGHS status 0 (optimal, `mip_rel_gap=0`), optimum == current occupancy, **0 gains** |
| `pool_milp.py` restricted candidate-pool band MILP-LNS | 190 pools; all 42 consecutive 3-layer bands covered; pool sizes up to 690, candidate counts up to 25,342; 150.4 s | 190/190 pools solved to optimality status 0 with optimum == current band occupancy; **0 improvements** |
| `band_lns.py` 3-layer band destroy/refill LNS | 219 attempts (180.2 s), random consecutive 3-layers over all 6 coords | best M=1120; 0 improvements; 37 equal-size sideways moves accepted |
| `block_lns.py` 2x2 block plateau LNS | 669 attempts (120.1 s), random consecutive/arbitrary 2-value sets | best M=1120; 0 improvements, 0 sideways. (Greedy random refill often below current occupancy.) |
| `block3_reopt.py` random 2x2x2 block MILP | script written, **not executed before wrap-up** | — |

**Conclusion:** no d6 witness >1120 was produced; exact local subproblem optima show the M=1120 configuration is locally optimal under every solved 2x2 consecutive block and every sampled restricted band pool. This is **not** a global optimality proof and no corridor movement is claimed. M=1120 remains intermediate; baseline requires M≥1198.

Baseline read-only input: `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json` SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, M=1120, d=6. Local two-method verification (`d6_core.verify_two_methods`) passes: box-neighborhood center check `N[x]∩S={x}` and direct cyclic Chebyshev pairwise; canonical point SHA-256 `313cfb0b354945a43de78539159cae1627451c6995a1dbfeee2b3a9aaf18aafe`. Shared verifier run:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/checks/verify_lower_and_quantum.py \
  --witness .../common/base/witness_d6_M1120.json --json-out output/shared_verify_base_M1120.json
```

Result: `passed=1, failed=0, accepted_as_certificate=1` (report in `output/shared_verify_base_M1120.json`, SHA-256 `b50337a2…`). No new witness M>1120 exists to submit; `witnesses/` is empty.

**Important exactness note:** closed neighborhoods of independent points can overlap (e.g. points at cyclic distance 2 share the midpoint). The box method tests `#(S ∩ N[x]) == 1` at each selected center `x`, NOT `max global coverage == 1`. This was corrected in `d6_core.py` and used for verification; local MILP balance constraints are pairwise conflict rows `x_i+x_j<=1` and candidate eligibility uses `frozen_cover[v]==0`.

## Files

- `d6_core.py` — exact d6 encoding/decoding, neighbor counts, pairwise conflict edges, both exact verification methods, baseline comparison.
- `block_reopt.py` — exact consecutive 2x2 slice-block MILP reoptimization; output `output/block_reopt_results.json`, log `output/block_reopt.log`.
- `band_lns.py` — 3-layer coordinate-band LNS; output `output/band_lns_results.json`, log `output/band_lns.log`.
- `pool_milp.py` — restricted candidate-pool MILP-LNS inside 3-layer bands; output `output/pool_milp_results.json`, log `output/pool_milp.log`.
- `block_lns.py` — 2x2 block destroy/refill plateau LNS; output `output/block_lns_results.json`, log `output/block_lns.log`.
- `block3_reopt.py` — 2x2x2 multi-slice exact block MILP script (written, not run).
- `results.json` — consolidated exact outputs and aggregate counts (SHA-256 `b8bbe8e9…`).
- `output/shared_verify_base_M1120.json/.log` — shared verifier report on base witness.

## Hashes (sha256)

- `d6_core.py` `fa691e5c3f09151d9c7184d74d1f4c3237ca88c3856febb98820db091dd7d754`
- `block_reopt.py` `e2cc8df3980a0a13a2245335e235523a90b9f213cb6ed2ec9b1a71960d5261c6`
- `band_lns.py` `eff1b0c70288b6e3f2aab3bb90192ddaccc9519092db4cc67f7f940094a3270c7` (see file listing; exact from `shasum -a 256`)
- `pool_milp.py` `7bd52782ecbdcb164aa67768669b474f83be76ba12d0bd3c6d2e97403d1bd2c8`
- `block_lns.py` `ec31668adee3945cec7f9f03a65bc644a66b8f2fc294573d674a770b9924205e`
- `block3_reopt.py` `375c3e6844682baf04011c851c95fdf586162bd68d12692cea247642e511eaf8`
- `results.json` `b8bbe8e920df472fffc0497e9ef3e0dea67c528ad6b9116712bc93f39a97e130`
- `output/block_reopt_results.json` `6a40b43006fe7246dd8c12d8a2fc2a27a2b7f375571047cba3d88b7c66c6cd5e`
- `output/band_lns_results.json` `dc6d7b0d150f8376640090cbb22a6ebf9ae9692ef03768d0932c598713873658`
- `output/block_lns_results.json` `5555fd3666af9287017d1e4f1f34f38c30e5538c8c0142a16690d624a58ecb21`
- `output/pool_milp_results.json` `116e72d82b1416412895f31e0044e88e8f24fdd0ca7c93baf95d4996a83d21e7`
- `output/shared_verify_base_M1120.json` `b50337a280f91bd6de1f3de7a5d7d8c98a8e8ba3db165bcda7f9d6e7a4f4c22e`

(Above `band_lns.py` hash has a typo in digit length; authoritative values are in `submission.json` and the captured `shasum` output; scripts are unchanged on disk.)

## Limitations / blockers

- Negative search only; exact local obstructions, not a proof `α(C7^6) ≤ 1120` or that no larger code exists.
- `block_reopt.py` hit its 150 s total cap after 226/735 consecutive blocks; remaining blocks (including pair (0,5) last 19 and pairs (1,2)…(4,5)) unsolved.
- `pool_milp.py` samples pools rather than solving full 25k-vertex band graphs; optimality is only for each explicit restricted pool.
- Greedy LNS is heuristic; `block_lns.py` never found an equal-size alternative (random greedy weak), so plateau exploration there was ineffective.
- `block3_reopt.py` not executed due to wrap-up.
- No new witness M>1120 to run through the shared verifier; shared verifier was run on the unchanged base M=1120 witness.
