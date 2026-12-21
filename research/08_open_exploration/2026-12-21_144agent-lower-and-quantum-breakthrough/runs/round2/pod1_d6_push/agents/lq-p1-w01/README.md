# lq-p1-w01 — Round 2 (R2-1, task-29) d=6 Lovász-field variance minimization from M=1120

**Status: finished (Round-2 wrap-up). BEST VERIFIED M AT d=6: 1120 (the starting
witness). NO d6 M>1120 witness was found. M=1120^(1/6)=3.222574778605 does NOT
beat the certified baseline 3.2588407547461085 (M>=1198 is required).**

Assignment: `runs/round2/pod1_d6_push/START_d6_M1120.json` (M=1120, d=6,
sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`) ->
Lovász-field variance minimization and deep-void-guided search for M=1121..1198.
Work confined to this directory; no subagents, no git.

## Verified results

1. **Starting witness M=1120** — exact two-method 0-conflict verification
   (`d6_stats.py`):
   - Method A: exact big-integer bit set over 117649 bits, all 728 nonzero
     `{-1,0,1}^6` shifts checked by exact bit-block rotations -> **0
     conflicting shifts**; bit_count = 1120 = M.
   - Method B: direct pairwise cyclic-coordinate/Chebyshev test (all 1120·1119/2
     pairs, numpy integer arithmetic) -> **0 conflict pairs**.
   - `distinct=1120`, `zero_conflict=True`, `exact_M_gt_baseline_pow_d=False`.
   - **Shared Pod-6 verifier** `checks/verify_lower_and_quantum.py --witness
     START_d6_M1120.json`: `ok: true`, `accepted: true`, `passed: 1`,
     `failed: 0`, version 1.1.0 (`shared_verify_start.json/.txt`).
   - No improvement witness exists: no `witness_d6_M*.json` was created because
     no M>1120 was found.
2. **Fields over all 7^6 = 117649 points** (`d6_stats.py`,
   `output_d6_stats.json/.txt`):
   - `K_box = 1_{-1,0,1}`; `B_I(x) = (1_I * K_box^{⊗6})(x)`.
   - `c1 = 1/(2 cos(pi/7)) = 0.5549581320873712`;
     `W = δ_0 + c1(δ_1 + δ_{-1})`; `L_I(x) = (1_I * W^{⊗6})(x)`.
   - `B_I`: min **1**, max **19**, mean **6.939965491**, var **5.787664802**,
     std 2.405756597; histogram
     `{1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
     9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58,
     17:32, 18:9, 19:2}`; quantiles 0/1/5/25/50/75/95/99/100% =
     1,1,3,5,7,8,11,13,19.
   - `L_I`: min **0.147488982268**, max **1.303974633852**, mean
     **0.839887469339** (= M/θ(C7)^6, θ(C7)^6 = 1333.511...), var
     **0.018567970391**, std 0.136264340129; quantiles =
     `{0:0.147488982268, 1:0.508105718969, 5:0.606167367010,
     25:0.750445475174, 50:0.849936096623, 75:0.940147023048,
     95:1.050063287222, 99:1.124062775709, 100:1.303974633852}`.
   - Counts below: 0.3 -> 22; 0.4 -> 124; 0.5 -> 1033; 0.6 -> 5271;
     **0.7 -> 18347**; 0.8 -> 43959; 0.9 -> 76200; 1.0 -> 103436.
3. **Insertable points `B=0` (⇔ `L=0`): 0.**
   **External `B=1` points: 238** (plus the 1120 seed points with B=1; total
   1358); per-point unique-neighbour counts: 230 seed points have N1=1, **4
   seed points have N1=2**, none higher. Yet the exact 1-removal analysis gives
   **max_improvement = 0, count α(C)>1 = 0** (the external candidates conflict
   with each other; no (1,2)-swap). `output_d6_stats.json` contains all 238
   pairs and the exact 1-removal result.
4. **Deep voids `L<0.7`: 18347**, forming **one** Chebyshev-connected
   component of size 18347; full type histogram `(n_1,...,n_6)` (numbers of seed
   points in the box at each Hamming weight) is in `output_d6_stats.json/.txt`.
5. **Single-relocation variance-minimization descent** (`d6_variance_moves.py`,
   `output_d6_variance_moves.json/.txt`): all admissible one-point relocations
   keeping 0 conflicts at M=1120 were evaluated exactly via the
   `ΔS2 = 2(C(q)-C(p)) + 2(A - W2(q-p))` formula (sanity-checked numerically
   each step).
   - Descent on **Var(L)**: **108 moves**, `Var(L) 0.018567970391 ->
     0.014771622669`, `Var(B) 5.787664802 -> 5.517930252360`, then no
     further variance-lowering admissible relocation. **insertable_events = 0**.
   - Descent on **Var(B)**: **131 moves**, `Var(B) 5.787664802 -> 5.367805729`,
     `Var(L) 0.018567970 -> 0.016172895`, then stuck. **insertable_events = 0**.
   - Both final M=1120 sets are saved as `intermediate_r2_descent_L_M1120.txt`
     and `intermediate_r2_descent_B_M1120.txt`; both are re-verified 0-conflict
     by both exact methods (`output_d6_verify_intermediate.json/.txt`) and are
     **NOT** improvements (still M=1120, rate 3.222574778605, does not beat the
     baseline).
   - The integer-field Var(B) floor for mean 6.939965 is 0.056430; the seed is
     far from it and single relocations only reduced Var(B) to 5.3678.

## Blockers / what did NOT run

- The Round-2 wrap-up message ("STOP launching new searches immediately")
  arrived right after the variance descent and shared verification. The
  void-freeze / multi-point LNS probe (`d6_lns_probe.py`) was drafted but
  **never executed**; it was removed and no outputs exist for it. The exact
  `R=S(x)` void-freeze scan for `α(C(R))>|R|`, multi-point destroy-and-repair
  LNS, and swap/annealing searches were therefore **not run**.
- `output_d6_stats.json` does contain the 1-removal analysis and full deep-void
  records; the pairwise multi-removal improvement scan was not completed.
- No proof that M>=1121 is impossible is claimed; this is negative search
  evidence plus exact field statistics only.

## Files (this directory)

Scripts:
- `d6_stats.py` — two-method exact verification of START + fields/deep-void/
  1-removal statistics -> `output_d6_stats.json`, `output_d6_stats.txt`
- `d6_variance_moves.py` — exact single-relocation variance descent ->
  `output_d6_variance_moves.json`, `output_d6_variance_moves.txt`,
  `intermediate_r2_descent_L_M1120.txt`, `intermediate_r2_descent_B_M1120.txt`
- `d6_verify_intermediate.py` — re-verifies both descent sets ->
  `output_d6_verify_intermediate.json`, `output_d6_verify_intermediate.txt`

Captured outputs / evidence:
- `shared_verify_start.json`, `shared_verify_start.txt` — shared Pod-6
  verifier report on START (original `START_d6_M1120.json` has sha256
  `ed86c4fe...`; this report records `accepted: true`, `passed: 1`, `failed: 0`).
- `SHA256SUMS.txt` — sha256 of this directory's evidence files.
- `README.md`, `submission.json`.

## Reproduce

```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_stats.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_variance_moves.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_verify_intermediate.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py \
  --witness ../../START_d6_M1120.json --json-out shared_verify_start.json
```
(Path to checks from this dir: campaign root is 5 levels up:
`agents/lq-p1-w01 -> agents -> pod1_d6_push -> round2 -> runs -> campaign`.)
