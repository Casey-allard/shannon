# lq-p2-w15 — Round 2: slice-based / meet-in-the-middle search for d5 M>=368

**Pod:** pod2_d5_push · **Agent:** lq-p2-w15 · **Tree:** tree-cf3b9aaf4be9b9c1 · **Shared task:** task-30

## Result (hard stop)

**No discrete `Z7^5` independent set of size `M>=368` was found.** Best verified remains the seed `M=367` (threshold 368, exact gap 1; `check_bound(367,5).beats_certified_baseline = false`). The exact structural findings below show why the seed is hard to improve by local slice moves.

- Seed slices along the last coordinate: sizes `[52, 52, 55, 52, 49, 54, 53]` (sum 367). All 7 slices are independent in `C7^4`; all 7 adjacent cyclic pairs are cross-compatible (0 conflicts).
- **Exact single-slice local optimality:** with both neighbouring slices fixed, the allowed vertex sets in `C7^4` have sizes `[107, 118, 121, 165, 142, 131, 113]`; exact HiGHS MILP maximum independent set sizes are exactly the seed slice sizes `[52, 52, 55, 52, 49, 54, 53]` (all 7 statuses optimal, gains all 0; 0.004–0.21 s each).
- **Exact two-slice local optimality:** for each of the 7 cyclic adjacent windows, exact MILP reoptimization over both slices (allowed by the two external neighbours) returned total equal to the seed pair total, gains all 0. Totals: start 0: 104→104; 1: 107→107; 2: 107→107; 3: 101→101; 4: 103→103; 5: 107→107; 6: 105→105 with an alternative plateau optimum `[53,52] → [52,53]`. All 7 solved to proven optimality (1.3–13.8 s each).
- **Alternative maximum slices:** with the seed neighbours fixed, no-good-cut enumeration found only `[2,1,1,2,18,5,1]` maximum slices (including the seed slice) per position: 30 total, 23 alternatives beyond the seed. Positions 1, 2 and 6 have a unique maximum slice under those neighbours.
- **Three-slice probe (incomplete, not an optimality proof):** the full 3-slice MILP has 3,087–3,128 variables and ~158k–163k constraints (unconstrained middle slice); at 90 s per window HiGHS hit the time limit with weak incumbents (total 69 and 74 vs seed triple total 159) and gaps ~3.0–3.3. No conclusion is drawn from it.
- Control witness `outputs/witness_d5_M367_control.json` (`sha256` `428dcefeadbc0b1f1fd5b181ba8bb635dc78465e38e725cc21a4c005f98902cc`) passes both `tools/pod2_exact.py` and `checks/verify_lower_and_quantum.py --witness`; it is the M=367 baseline, not a record.

## Method

1. `scripts/analyze_seed.py` — parse seed `seeds/d5_M367.txt`, split into 7 slices by last coordinate, verify internal/adjacent exact zero-conflict, compute per-slice allowed regions.
2. `scripts/slice_mis.py` — exact HiGHS MILP (SciPy `scipy.optimize.milp`) maximum independent set in each slice's allowed region given fixed neighbours; coordinate ascent loop (no improving move).
3. `scripts/slab_reopt.py` — exact MILP for cyclic adjacent windows of length `L` (default 2): allowed vertices per window position against external neighbour slices; constraints = within-slice `C7^4` confusability edges + adjacent cross-confusability edges; objective maximize total slice size. Runs all 7 windows and repeats while improvement exists.
4. `scripts/enum_slices.py` — enumerate all/limited alternative maximum independent sets in each allowed region with no-good cuts.
5. Exact verification of any candidate uses `tools/pod2_exact.py` (`verify_discrete`, kdtree+pair) and campaign-root `checks/verify_lower_and_quantum.py --witness`.

## Commands (environment lock)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd runs/round2/pod2_d5_push/agents/lq-p2-w15
$PY -B -W error scripts/analyze_seed.py
$PY -B -W error scripts/slice_mis.py
$PY -B -W error scripts/slab_reopt.py --window 2 --time 60 --max-iters 20
$PY -B -W error scripts/enum_slices.py --max-solutions 40 --per-solve-time 2.0 --out logs/alt_slices.json
$PY -B -W error ../../tools/pod2_exact.py outputs/witness_d5_M367_control.json
$PY -B -W error ../../../../../checks/verify_lower_and_quantum.py --witness outputs/witness_d5_M367_control.json
```

## Captured outputs on disk

- `outputs/round2_summary.json` — machine-readable summary of all exact results above.
- `outputs/witness_d5_M367_control.json` — control witness (M=367, not a record), sha256 `428dcefeadbc0b1f1fd5b181ba8bb635dc78465e38e725cc21a4c005f98902cc`.
- `outputs/verify_control_pod2exact.json`, `outputs/verify_control_campaign.json` — both pass.
- `outputs/slab_final_M367.json` — final slice configuration after exact 2-window search (still M=367).
- `logs/seed_structure.json`, `logs/slice_mis_results.json`, `logs/slab_window2_history.json`, `logs/alt_slices.json`, `logs/slab_w2_run2.log`, `logs/enum_slices.log` — captured solver outputs.

## Status

`computer-assisted (exact arithmetic)` for the exact local-optimality/enumeration results; **no new M>=368 record, no corridor movement**. Blockers: exact 1- and 2-slice local optimality of the seed, very few alternative maximum slices under fixed neighbours (unique at positions 1,2,6), and the 3-slice full MILP is too large for the bounded time window.
