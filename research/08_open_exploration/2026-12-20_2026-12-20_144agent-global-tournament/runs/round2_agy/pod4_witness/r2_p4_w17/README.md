# r2_p4_w17 — Exact `C_9^2` (M=18) & `C_11^2` (M=27) Witnesses

## Summary

Constructed and independently double-verified exact, inclusion-maximal, zero-conflict independent sets in the strong products `C_9^{boxtimes 2}` and `C_11^{boxtimes 2}` achieving the exact independence numbers:

| Graph | Vertices | Exact `|I|` | Exact `alpha` | `sqrt(|I|)` | Density | Disjoint 2×2 holes (`n^2 - 4M`) | `vartheta(C_n)^2` | 2×2-clique LP | Translation stabilizer |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_9^2` | 81 | **18** | **18** | `4.242640687119285` | `2/9` | `9` | `19.010381158130` | `20.25` | `9` (`<(1,4)>`) |
| `C_11^2` | 121 | **27** | **27** | `5.196152422706632` | `27/121` | `13` | `29.012259059469` | `30.25` | `1` (trivial) |

Both witness sets meet and certify the assignment benchmarks (`alpha(C_9^2) >= 18`, `alpha(C_11^2) >= 27`).

## Claim Separation

- **proved (written proof):** For every odd integer `n = 2k + 1 >= 3`, `alpha(C_n^{boxtimes 2}) <= floor(n*k / 2)`.
  - *Proof:* Let `I` be an independent set in `C_n^{boxtimes 2}`. For each `r in Z_n`, let `S_r = ({r, r+1} mod n) x Z_n`. Any two distinct vertices `(x_1, y_1), (x_2, y_2) in I cap S_r` have cyclic distance `d_n(x_1, x_2) <= 1`, so independence forces `d_n(y_1, y_2) >= 2`. Hence the second-coordinate projection maps `I cap S_r` injectively onto an independent set of `C_n`, giving `|I cap S_r| <= alpha(C_n) = k`. Summing over `r in Z_n` counts every vertex of `I` twice, so `2|I| <= n*k` and therefore `|I| <= floor(n*k / 2)`.
  - Specializing gives `alpha(C_9^2) <= 18` (`n=9, k=4`) and `alpha(C_11^2) <= 27` (`n=11, k=5`).
- **computer-assisted (exact arithmetic):**
  - `witness_C9_sq_M18.json`: 18 distinct vertices in `Z_9^2`, matching the exact 2-coset cyclic set `{(x, (4x + 2j) mod 9) : x in Z_9, j in {0, 1}}`.
  - `witness_C11_sq_M27.json`: 27 distinct vertices in `Z_11^2`, with `row_counts = [2, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3]` and `col_counts = [3, 2, 3, 2, 2, 3, 2, 3, 2, 3, 2]`.
  - Independent pure-stdlib integer checker `verify_exact.py` (zero floats, zero shared code with `script.py`) passes all 4 conflict checks (`method1_all_pairs_conflicts = 0`, `method2_bad_2x2_cliques = 0`, `method3_bitmask_conflicts = 0`, `method4_forbidden_diff_conflicts = 0`), inclusion-maximality (`0` addable vertices), disjoint 2×2 block packing (`0` overlap cells, hole counts `9` and `13`), and all row/column strip projections.
- **numerical:** `scipy.optimize.milp` (HiGHS) independently converged at the root node (`mip_node_count = 1`, `mip_gap = 0.0`) with `obj = dual = 18` (`C_9^2`) and `obj = dual = 27` (`C_11^2`).
- **killed (`P2-W15-*` audit):**
  - **Killed by `alpha(C_9^2) = 18` (`sqrt(18) = 4.242640687119285`):** 4 of 5 `P2-W15-*` candidates (including 2 of the 3 Round-1 Gate-v6-passing ones):
    - `P2-W15-CHIBARF-RATIO-T016`: `phi(C_9) = 4.027612819175876` (`-0.215028`)
    - `P2-W15-CHIF-CHIBARF-GEO-T025`: `phi(C_9) = 4.000000000000000` (`-0.242641`)
    - `P2-W15-THETA-RATIO-T004`: `phi(C_9) = 4.240862702542604` (`-0.001778`)
    - `P2-W15-THETA-REFLECT-T090`: `phi(C_9) = 4.045950645851145` (`-0.196690`)
  - **Not killed by `C_9^2 = 18` or `C_11^2 = 27`:** `P2-W15-THETA-REFLECT-T097` yields `phi(C_9) = 4.263369391 > sqrt(18)` (`+0.020729`) and formula `phi(C_11) = 5.231847874 > sqrt(27)` (`+0.035695`). Per `SYNC_01_AGY.md`, `T097` is killed separately by `alpha(C_13^2) >= 39` (`phi(C_13) = 6.187187676 < sqrt(39) = 6.244998`, `-0.057810`).

## Files

- `script.py` — Constructs witnesses via HiGHS MILP, runs `verify_exact.py`, compares `P2-W15-*` formulas against `alpha(C_9^2)`/`alpha(C_11^2)` and Round-1 `output.json` records, writes witness JSONs and `output.json`.
- `verify_exact.py` — Standalone pure-stdlib exact integer checker (4 independent conflict methods + maximality + strip projections + `C_9^2` closed-form identity).
- `witness_C9_sq_M18.json` — Exact `C_9^2` witness (`M=18`).
- `witness_C11_sq_M27.json` — Exact `C_11^2` witness (`M=27`).
- `output.json` — Complete verification and `P2-W15-*` audit output.
- `submission.json` — Submission metadata matching `templates/SUBMISSION_TEMPLATE.json`.

## Re-run

```sh
DIR=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w17
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/verify_exact.py" "$DIR/witness_C9_sq_M18.json" "$DIR/witness_C11_sq_M27.json"
```
