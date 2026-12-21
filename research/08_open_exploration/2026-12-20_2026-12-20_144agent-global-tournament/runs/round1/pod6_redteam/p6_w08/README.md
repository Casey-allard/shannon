# `p6_w08` — Independent Zero-Shared-Code Verifier for Staged `C_7^{\boxtimes d}` Records

## Scope
Standalone, zero-shared-code verification (`verify_records.py`, no repository imports) of the five staged read-only record witnesses:

| Label | File | `d` | `M` | Pairs Checked (Method A) | Conflicts (A) | Cube Cells (Method B) | Collisions (B) | Holes (`7^d - 2^d M`) | `M^(1/d)` | `floor(vartheta^d)` | Last Coord Function |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `d4_M108` | `stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` | 4 | 108 | 5,778 | 0 | 1,728 | 0 | 673 | 3.2237097955 | 121 | `True` |
| `d5_M367` | `stage22/cycle1/witness_W55555_M367v.json` | 5 | 367 | 67,161 | 0 | 11,744 | 0 | 5,063 | 3.2578659668 | 401 | `False` |
| `d6_M1109` | `stage22/cycle1/witness_wa_d6_func_1109.txt` | 6 | 1109 | 614,386 | 0 | 70,976 | 0 | 46,673 | 3.2172780133 | 1333 | `True` |
| `d7_M3670` | `stage22/cycle2/witness_wa_c2_d7_func_from3670.txt` | 7 | 3670 | 6,732,615 | 0 | 469,760 | 0 | 353,783 | 3.2302639389 | 4424 | `True` |
| `d7_M3686` | `stage22/cycle2/witness_wa_c2_d7_from3686.txt` | 7 | 3686 | 6,791,455 | 0 | 471,808 | 0 | 351,735 | 3.2322720321 | 4424 | `False` |

All five witnesses have SHA-256 digests, full separating-coordinate histograms, axis-wise function-graph flags, and 1D slice counts recorded in `output.json`.

- **SHA-256 digests:**
  - `d4_M108`: `491d27b89b605990c79b976639635610cb1b3baf5a3a6a240287f90bde8f9ef7` (1,576 bytes)
  - `d5_M367`: `ce245a1ebca732d213d3a4e6e83549392f12b323d9accc975667f83eb2374351` (6,284 bytes)
  - `d6_M1109`: `19d5e13f704893c0341d347aa5eceecf4cfe21ae8a252ea96d6789b4e69c3bb1` (13,308 bytes)
  - `d7_M3670`: `205476ce9aa28ec57c817c341e90015fd62c1760786dccc429df4b86d723c5c2` (51,380 bytes)
  - `d7_M3686`: `0ddd040020823bfed668df65e06ad252b8c26483b5daf7f0426f37476ce0ad0d` (51,604 bytes)

## Verification Methods
1. **Strict Parsing & Structural Checks:** Rejects booleans, floats, malformed tokens, wrong counts, wrong dimensions, coordinates outside `0..6`, and duplicates. Cross-checks JSON metadata (`d`, `size`, `pure_function_graph`).
2. **Method A (`exhaustive_pairwise_numpy_int8`):** Checks all `C(M, 2)` unordered pairs (14,211,395 total across all 5 files) using exact signed `int8` cyclic distances mod 7.
3. **Method B (`disjoint_2d_cube_packing_pure_python`):** Pure-Python `bytearray(7**d)` packing of `u + {0,1}^d (mod 7)` (1,026,016 total unique cells). Uses the exact equivalence `{u_k, u_k+1} ∩ {v_k, v_k+1} ≠ ∅ ⇔ d_7(u_k, v_k) ≤ 1`.
4. **Method C (`exhaustive_pairwise_pure_python`):** Independent pure-Python pairwise check on `d=4` and `d=5`, asserting identical histograms, `min_sep`, `min_cyclic_linf`, and `min_cyclic_l1` as Method A.
5. **Adversarial Self-Tests:** 11/11 passed (valid tiny set, wrap-around diagonal conflict `{(0,0),(6,1)}`, duplicate, range `7` and `-1`, wrong count, wrong dimension, JSON `bool`/`float` rejection, malformed TXT token, and conflict injection into a copy of `d4_M108`).

## Status Honesty
- **Computer-assisted (exact arithmetic):** Exact finite verification of count, dimension, alphabet `0..6`, uniqueness, zero-conflict independence in `C_7^{\boxtimes d}`, `2^d`-cube hole counts, and pure-function-graph flags for all five staged witnesses.
- **Only numerical / floating-point:** `M^(1/d)`, `theta_c7_reference = 3.317667207394096` (float64 from `7*cos(pi/7)/(1+cos(pi/7))`), `coverage_fraction`, and `ratio_to_theta_pow_d`. (All integer floors `[121, 401, 1333, 4424]` are well-separated from integers.)
- **Not proved / not claimed:** No asymptotic upper or lower bound claim on `Theta(C_7)`, and this is not a tournament candidate (`is_candidate: false`). Note per `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E3 that `d=6 M=1109` is the staged `stage22/cycle1` witness verified here, while a larger `d=6 M=1118` record is reported elsewhere.
- **Killed:** Nothing killed; all five staged witnesses pass exact verification with 0 conflicts and 0 cube collisions.

## Closed-Bucket Check
Closest buckets: **19** (`2^d`-Cube Hole-Counting / Parity Defect) and **18** (`Multi-Mode Bohr-Set Dichotomy`). This verifier does not claim any upper bound or asymptotic theorem; it only uses disjoint `u + {0,1}^d` packing as an exact finite independence bijection for Method B verification of the five finite lower-bound witnesses.

## Re-run Command
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w08/verify_records.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w08/output.json
```
