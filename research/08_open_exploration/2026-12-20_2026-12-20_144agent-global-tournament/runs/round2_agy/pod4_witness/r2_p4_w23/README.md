# r2_p4_w23 — Audit & Persistence of `p4_w09` `d=7 M=3,674` Witness

## Verdict
**REPRODUCED, VERIFIED, AND PERSISTED** (`computer-assisted (exact arithmetic)`).

`p4_w09`'s previously unpersisted `d=7 M=3,674` claim is **genuine, reproducible, maximal, and zero-conflict**. Its exact coordinates, base-7 vertex IDs, and previously unnamed `d=5` BFS source state (`st70`) are now persisted inside this directory.

## Exact Reproduction & Provenance
- **Source staged input (read-only):** `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt` (`M=3670`, SHA-256 `205476ce9aa28ec57c817c341e90015fd62c1760786dccc429df4b86d723c5c2`).
- **`W5_3670` 1-swap BFS component:** `78` states (`all_k`: `{3: 28, 4: 26, 5: 14, 6: 4, 7: 4, 8: 2}`; `bipartite_k`: `{3: 28, 4: 26, 5: 6}`).
- **Previously unnamed source state `st70`:** BFS index `7` (`st70_k5_w5_3670_bfs.txt`, `M=367`, `d=5`, pure-Python `0` conflicts, SHA-256 `ceca10e6087209607e252fd3ce23c176d1e83387a9e07c577c93f7e85449327a`).
- **Selected coloring & twist:** `cmask = 0` (`forb_size = 668`), exact match to `p4_w09`'s `twist_g`:
  - `perm = [0, 1, 3, 2, 4]`, `signs = [-1, 1, 1, 1, 1]`, `shift = [5, 6, 4, 5, 6]`.
- **Non-FFT exact overlap verification:** `|N_{W_B}(P1)| = 19`, `|N_{W_B}(P2)| = 12`, `d = |N1 ∩ N2| = 3` (matches FFT `min_d = 3`, max rounding error `1.599e-14`).
- **Block sizes & size identity:** `A_core=362`, `B_core=348`, `f_set=16`, `P_70=P1_70=P2_70=5`; `8*(367-5) + 2*(367-3) + 10*5 = 3674 = 3670 + 2*(5-3)`.
- **All 4 bipartite colorings of `st70`:** `cmask ∈ {0,1,2,3}` (`forb_size ∈ {668, 674, 673, 675}`) all hit `min_d = 3` (`M = 3,674`, `ties_at_min_d = 2` each) with the same `twist_g`.

## Triple Independent Verification (Reloaded From Disk)
File: `witness_p4_w09_d7_3674.txt` (SHA-256 `67f56340d3d10d31e4d661778495bf0426988a62c14e79e777931235de3cc2e0`)

| Method | Result |
|---|---|
| A. Pure-Python tuple-hash shifts (`1093` positive shifts) | `M=3674`, `d=7`, `unique=3674`, `coord_range_ok=true`, `conflicts=0` (`3.004s`) |
| B. NumPy occupancy shifts + maximality scan | `M=3674`, `conflicts=0`, `covered=823543/823543`, `uncovered=0`, `is_maximal=true` (`0.232s`) |
| C. Direct pairwise `L_∞` torus distance (no shift table) | `pairs_checked=6,747,301`, `min_pairwise_linf=2`, `conflicts=0` (`0.186s`) |

## Structural & Precision Notes
- **Rate:** `3674^(1/7) = 3.230766664626673` (`+4` over `M=3670`, `-12` below staged `M=3686`; `0.086900542767423` below `ϑ(C_7)`).
- **Exact nuance on "non-function-graph":** `x_6` is **not** a function of `(x_0, x_1, x_2, x_3)` (`685/686` distinct `(x_0..x_3)` tuples are multi-valued, unlike `M=3670` which is pure single-valued), and `x_6` is not a function of the other 6 coords. However, **`x_4` remains a pure function of the other 6 coordinates** (`x4_of_others: true`), because `perm[4] = 4` preserved `W5_3670`'s functional axis.
- **Comparison to staged records:** overlap `56` with `d=7 M=3670`, overlap `92` with `d=7 M=3686`; distinct sorted 1D-slice histogram multiset (`min_slice=372`, `max_slice=731`, `max/min=1.965054`).
- **`(x_5, x_6)` fiber profile:** `21` occupied fibers (`{5: 9, 16: 2, 348: 2, 362: 7, 367: 1}`).
- **Raw un-canonicalized Fourier invariants** (not rotated into the canonical `b=1` frame): `max|xhat|/M = 0.7001419685`, `b=1` non-DC share `0.000995445`, `b=1..3` share `0.0246587504`, `heavy_b1_count_ge_0p5 = 0`.

## Classification (Proved / Exact / Numerical / Killed)
- **Proved:** none.
- **Computer-assisted (exact arithmetic):** reproduction of `p4_w09` `st70` lift, non-FFT overlap `d=3`, triple-verified `0`-conflict maximal `d=7 M=3,674` witness (`witness_p4_w09_d7_3674.txt`, `witness_p4_w09_d7_3674_ids.txt`, `st70_k5_w5_3670_bfs.txt`), structural/slice checks.
- **Numerical:** float64 `fftn/ifftn` scan over `D_14^5 ⋊ S_5` (max round error `1.599e-14`) and raw DFT spectrum summary.
- **Killed:** none (the audit falsified the "unpersisted/unverifiable" concern by reproducing and persisting the witness; the witness itself is strictly below the `d=7 M=3,686` record and is not an upper-bound candidate).

## Files
- `script.py` — self-contained reproduction, triple verification, invariant analysis, and persistence script.
- `output.json` — machine-readable audit report and SHA-256 receipts.
- `witness_p4_w09_d7_3674.txt` — canonical sorted coordinates (`3674` lines, `{0..6}^7`, SHA-256 `67f56340d3d10d31e4d661778495bf0426988a62c14e79e777931235de3cc2e0`).
- `witness_p4_w09_d7_3674_ids.txt` — canonical sorted base-7 integer IDs (`3674` lines, SHA-256 `126419361e35540aaefff3f20b5a5dfb19e6fff3ce518640928119c2df866f93`).
- `st70_k5_w5_3670_bfs.txt` — exact `d=5 M=367` BFS state #7 source (`367` lines, SHA-256 `ceca10e6087209607e252fd3ce23c176d1e83387a9e07c577c93f7e85449327a`).
- `submission.json` — tournament submission record (`is_candidate: false`, `gate_passed: false`).
- `README.md` — this summary.

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
