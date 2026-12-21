# lq-p1-w11 — Round-2 d=6 M=1120 structural / Lovász-field analysis and variance descent

Task R2-1 (`task-29`, tree `tree-cf3b9aaf4be9b9c1`), Pod `pod1_d6_push`,
agent `lq-p1-w11`. Write scope: only this directory.

## Bottom line

- **Best verified M for d=6: 1120** — the read-only START witness
  `runs/round2/pod1_d6_push/START_d6_M1120.json`, file SHA-256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`.
- **No M > 1120 was found.** No new witness was constructed; therefore no
  `witness_d6_M*.json` / `.sha256` was saved for an improvement. M=1198
  (threshold to beat certified baseline `3.2588407547461085`) was not reached.
- Completed: exact two-method verification of START, exact weighted Lovász
  field / occupancy / tight-point / void statistics, exact one-point
  relocation gains, exhaustive 1-for-2 exchange scan, and iterative
  best-variance-gain relocation descent (108 moves) with final checkpoint.
- Deep-void-targeted LNS was **not executed**: the Round-2 wrap-up stop
  instruction arrived after the descent checkpoint; `lns_ops6.py` contains
  prepared helpers only. This is the main blocker/remaining work.

## Pinned invocation

All Python runs used:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>` from this
directory (with `TMPDIR` inside this directory); no packages installed, no git,
no `__pycache__`/`.pyc`/compiled files left.

## Exact verification of the M=1120 START witness

From `analyze_seed6.py` / `output.json`, and independently from shared Pod-6
`checks/verify_lower_and_quantum.py` (`shared_verifier_output.json`,
`shared_verifier_stdout.txt`, exit code 0, `ok: true`, `accepted: true`):

- `verify_direct` (pairwise cyclic-coordinate/Chebyshev test): `conflicts = 0`,
  `M = 1120`.
- `verify_bitmask` (Python big-integer bitset over `7^6=117649` cells; for
  every `x in I`, `popcount(B & boxmask(x)) == 1`):
  `points_failing_box_uniqueness = 0`.
- Occupation check: `m(x)=1` for every `x in I` (min=max=1);
  `max|Phi_I(x)-1| = 0.0`; `C_0=1, C_{d>0}=0` on all `I`.
- `sum_x m(x) = 1120 * 3^6 = 816,480` exactly.

## Lovász field and occupancy statistics (d=6, M=1120)

Definitions: `K_1(0)=1`, `K_1(±1)=c1=1/(2cos(pi/7))=0.55495813208737121`,
`K_1(other)=0`; `Phi_I = 1_I * K_1^{⊗6}` (weighted Lovász field).
`C_d(x)` = number of `I` points at cyclic Hamming weight `d` in the
`{-1,0,1}^6` box around `x`; `m(x)=Σ C_d(x)` is the unweighted integer box
occupancy (`uint16`). Reconstructed by direct shifted-copy counting over all
`3^6=729` offsets. `theta_7^6 = 1333.511977362`.

- `mean(Phi) = 0.839887469339260` (theory `M/theta_7^6 = 0.839887469339261`).
- `Var(Phi) = 0.018567970390755`, `std = 0.136264340128864`,
  `Σ Phi^2 = 85175.397317`.
- `min(Phi) = 0.147488982268`, `max(Phi) = 1.30397463385`.
- Quantiles: q0=`0.147488982`, q0.001=`0.394468586`, q0.01=`0.508105719`,
  q0.05=`0.606167367`, q0.1=`0.657659628`, q0.25=`0.750445475`,
  q0.5=`0.849936097`, q0.75=`0.940147023`, q0.9=`1.00899667`,
  q0.95=`1.05006329`, q0.99=`1.12406278`, q0.999=`1.20797791`,
  q1=`1.30397463`.
- `Phi < th`: 0.2→5, 0.3→22, 0.4→124, 0.5→1033, 0.6→5271, **0.7→18347**
  (15.594693% of grid), 0.8→43959, 0.9→76200, 1.0→103436, 1.2→117500.
- `Phi == 0`: **0**; `m == 0` insertable cells: **0** (START is maximal for
  single-point insertion); `min_{x∉I} m(x) = 1`.
- Occupancy: mean `6.939965491`, max `19`; histogram in `output.json`.
- Deep-void (`Phi<0.7`, 18347 cells) occupancy histogram:
  `m=1:238, 2:465, 3:1081, 4:2471, 5:3664, 6:3884, 7:3214, 8:2064,
  9:912, 10:281, 11:62, 12:10, 13:1`.
- Deepest cell: `x=[6,5,2,5,4,5]`, `Phi=0.147488982`, `m=2`,
  shell counts `C_4=1,C_5=1`; next deepest `0.189701548` (several `m=2`,
  `C_4=2`), etc.; top-40 in `output.json`.
- **Tight points:** defined as `a in I` with `S_a'` empty, i.e. no non-`I`
  cell `x in box(a)` with `m(x)=1` (no one-point relocation target):
  **886 / 1120 tight**, 234 non-tight. Non-`I` cells with `m=1`: 238;
  group-size histogram `|S_a'|`: size0→886, size1→230, size2→4.
- Translation stabilizer size: **1** (trivial).

## Exact one-point relocation gains and 1-for-2 exchange scan

From `explore_moves6.py` / `moves_output.json`:

- 238 non-`I` cells with `m=1` (unique covering point), hence 238 exact
  one-point relocation candidates `a→x`.
- **131 have negative variance delta** `ΔΣPhi² = 2[G(x)-G(a)] + 2[W(0)-W(x-a)]`,
  with `G=K*Phi=W*1_I`, `W=K*K`, `W(0)=17.80651347057927` (value `W0` in
  `moves_output.json`).
  - Best: `a=[0,0,1,2,6,4] → x=[6,0,1,2,6,4]`, `ΔΣPhi² = -13.590577569`,
    `ΔVar = -1.15518003291e-4`.
  - Worst (positive): `+11.966398064`.
  - Formula checked against full field recomputation on best and worst:
    exact agreement (`-13.590577569` and `+11.966398064`), relocated sets
    verify by both exact methods.
- **Exhaustive 1-for-2 exchange scan: 0 independent pairs** over all groups
  `S_a'` (the 4 size-2 groups all conflict; any pair containing `a` also
  conflicts since `S_a'⊂box(a)`). Thus no one-point removal can add two
  points and reach M=1121.

## Iterative best-variance-gain relocation descent

From `variance_descent6.py` / `variance_descent_output.json`:

- Ran steepest-descent one-point relocations maintaining `m`, `Phi`, `G`
  incrementally; at every step checked for newly insertable cells (`m=0`)
  and 1-for-2 exchanges.
- **108 relocation moves accepted**, each strictly reducing `ΣPhi²`:
  - `M` stayed **1120** throughout; no `m=0` cell ever appeared; no exchange
    pair appeared.
  - `F = ΣPhi²`: `85175.397317 → 84728.760804095`.
  - `Var(Phi)`: `0.018567970391 → 0.014771622669`.
  - Incremental final `F` matched full resync recompute to `-1.455e-11`.
  - Final state verified 0-conflict by both exact methods (`variance_descent_output.json`);
    saved as non-record checkpoint `descent_points_M1120.json`.
- No witness with `M>1120` was produced, so no new record is claimed.

## Remaining work / blockers

- **Deep-void-targeted LNS was not run** (wrap-up stop arrived immediately
  after descent). `lns_ops6.py` provides `freed_cells`, `conflict_adj`,
  `greedy_mis`, `exact_indep_at_least`, `evaluate_removal`,
  `apply_removal_add` for the next window: choose deep void `x`, remove its
  covering set `R=N_I(x)`, solve MIS on freed cells `A(R)`, accept if
  `alpha(A(R)) > |R|`, then return to variance descent.
- Other untried routes: multi-restart randomized relocation/swap descent;
  larger-neighborhood removals (cover set + nearby points); lateral
  (equal-size) LNS moves; d5 route is assigned to other agents.

## Files / hashes

| file | role |
|---|---|
| `common6.py` | d=6 reconstruction, kernels, two independent exact verifiers, witness writer |
| `state6.py` | incremental mutable state (`m`, `Phi`, `G`) with atomic add/remove/relocate |
| `ops6.py` | exact relocation/exchange scan, greedy insertion, verified witness save |
| `lns_ops6.py` | prepared deep-void LNS helpers (not executed in this window) |
| `analyze_seed6.py` | START verification + field/void/tight-point statistics |
| `output.json`, `output.txt` | captured analysis outputs |
| `seed_fields.npz` | saved `C`, `m`, `Phi` arrays |
| `explore_moves6.py`, `moves_output.json` | exact one-point gains + 1-for-2 scan |
| `variance_descent6.py`, `variance_descent_output.json` | 108-step variance descent capture |
| `descent_points_M1120.json` | non-record final descent checkpoint (M=1120, verified) |
| `shared_verifier_output.json`, `shared_verifier_stdout.txt`, `shared_verifier_stderr.txt` | Pod-6 shared verifier receipt on START (exit 0, ok true) |
| `README.md`, `submission.json` | report and submission |

Key SHA-256 (captured at finalization):

- START witness: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
- `output.json`: `e648c30030381c055e6337c326e37a9f72c8c44d7427632f1b807a8679807be1`
- `output.txt`: `57493a1bd58ac79f1b004b81ca5bcd2f25c9a32facadd5e68c729b341ed36d5b`
- `moves_output.json`: `26b537ca87b4ed8de233043cd642454446ec27aee97d66115add4f6169f849ee`
- `variance_descent_output.json`: `f14d0155a1c508603445aad68eccaedb6fffff59c964751d84b50ebe987827a9`
- `descent_points_M1120.json`: `489c4b7514a8aecb5b904b7d347dd9d332bb732fed04ddf81a4ccb56104a1990`
- `shared_verifier_output.json`: `a8259bf4d2d004e5c6766601c5a104773b9d924ca0a12cc06ad2e00d5aba027e`
- `seed_fields.npz`: `c969366b49edfe6f8755f90c430eb51fa5420ec354253d9be247b34b07506afd`

## Falsifier

Rerun `analyze_seed6.py`, `explore_moves6.py`, `variance_descent6.py`; any
reported conflict, mismatched field/occupancy statistic, or any explicit
0-conflict `Z_7^6` point set with `M≥1121` refutes the negative-search finding.
A single explicit 0-conflict M≥1121 witness would immediately supersede this
report.

## Closed-bucket check

Constructive finite discrete lower-bound witness analysis on `Z_7^6` only; no
closed upper-bound or spectral certificate is proposed. Closest closed
upper-bound engines are Bucket 18 (Bohr/multi-mode bias) and Bucket 35
(KM/autocorrelation floors); neither is revived or dressed as a claim.
