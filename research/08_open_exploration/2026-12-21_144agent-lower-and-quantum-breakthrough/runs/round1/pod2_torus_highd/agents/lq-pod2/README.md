# Lead `lq-pod2` — integration, verifier tooling, and rounding-lemma proof

**Tree:** `tree-cf3b9aaf4be9b9c1` · **Tasks:** `lq-pod2` · **Shared task:** `task-23`

## Main result — half-grid rounding lemma

`M_torus(d) = alpha(C7^⊠d)` for every `d` (proof in pod-root `ROUNDING_LEMMA.md`;
computer checks in `rounding_lemma_check.py` and
`rounding_lemma_verification.json`). Every valid continuous-torus packing of
open unit `L∞` cubes in `(R/(7/2)Z)^d` rounds coordinatewise via
`R(2x)=floor(2x+1/2) mod 7` to a zero-conflict `Z_7^d` code of the same size;
conversely `x -> x/2` embeds any `Z_7^d` code. Consequences: the continuous
torus gives no finite-d advantage over discrete codes; exact snapping at
denominator 2 always suffices; rational-subgroup lattice packings are strictly
weaker.

## Other lead computations

- `lead_search_small.py` + `lead_small_d3_35_42.json`: exhaustive squarefree
  subgroup search d=3, M=35..42; no exact packing (best min_cyc 9-10 vs
  required 10-12).
- `lead_random_subgroup.py` + `lead_random_d5_368_380.json` (+ log): random
  prime-power/GL-conjugated subgroups R <= (Z/M)^5 of order M for M=368..380;
  best min_cyc 82-90 vs required 106-109 (no hit). Also d=3 M=36,40 negative.
- `lead_d3_torus_opt.py`: soft-cube L-BFGS max-min dispersion probes in d=3
  (M=30..35; random/extruded starts got stuck at minsep 0.83-0.875, never
  reaching the known 33 feasible code; consistent with the lemma that no
  torus packing can exceed 33).
- `lead_pattern_lp.py`: iterative separation-pattern LP construction
  (HiGHS) with exact Fraction rationalization; prototype for w13-style
  snapping.
- `sanity_torus_d5_M367.json`: mapped d5 seed, exact verified torus fixture
  (M=367, min_sep 1; non-record sanity check).
- Pod-level deliverables: `../../ROSTER.json` (headcount 24),
  `../../WITNESS_LEDGER.json`, `../../WITNESS_SHA256SUMS.txt`,
  `../../POD_REPORT.json`, `../../POD_REPORT.md`,
  `../../tools/pod2_exact.py`, `../../tools/build_reports.py`.

## Verification commands

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error rounding_lemma_check.py
$PY -B -W error ../../../tools/pod2_exact.py sanity_torus_d5_M367.json
$PY -B -W error ../../../../../../checks/verify_lower_and_quantum.py --witness sanity_torus_d5_M367.json
```
