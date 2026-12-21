# qd-pod3 — Pod 3 lead, d=10 seat 12/12 (lower-bound assault)

Tree `tree-a7e8c2de89848c9d`; task `qd-pod3`; shared task `task-37`.
Write scope: `runs/round1/pod3_lower_bound/` (own dir `agents/qd-pod3/`, roster/report at pod root).
Pinned environment: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No git, no installs, no new agents (roster 24 = lead + 23 workers `qd-p3-w01..w23`).

## Status

`completed_negative_with_retraction`. Lead seat produced **no valid witness above the two known
d10 objects**: the copied seed `M=134705` and the canonical Polak–Schrijver t=8 Gao product
`M=134753` (recovered independently by siblings w02 and w03; equal to the prior campaign's BPZ
d10 record, **not a new world record**). No baseline-beating witness was produced in Pod 3.
A provisional `M=135002` extension was **announced to workers and then retracted** after the
pinned verifier rejected it; it is quarantined in `rejected_artifacts/` (see below).

Baseline `B = 3.2588407547461085`; exact rule `M*10^(16d) > 32588407547461085^d`;
thresholds d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689
(`threshold_table.json`, d1..24; matches `TARGETS.md`).

## Exact lead-seat results

### 1. Seed d10 M=134705: whole-coset structure and maximality
`whole_coset_extension.py` → `whole_coset_summary.json` (+ `forbidden.npy`, `Fcnt.npy`),
`coset_refill.py` → `coset_refill_raw.json`, `refill_small_alpha.json`, `refill_greedy_*.json`.

View `Z7^10 = Z7^5 (first-layer coset c) x Z7^5 (second-layer y)`; seed fibre `S_c`.
Exactly computed with integer bitsets (16807 bits per coset, 263 uint64 words):

- Used first-layer cosets: **738**; fibre-size histogram `{363: 363 cosets, 4: 367, 9: 4, 358: 4}`.
- Seed sha256 reproduced: `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`.
- **Total single-point-addable points = 0** (0 of 16807 cosets have any addable second-layer
  word). The seed is maximal. (Independently confirmed by w05 and w01.)
- Per-coset `allowed(c)` after removing own fibre (`coset_refill_raw.json`): size-363 cosets
  allowed 15401–15867; size-358 cosets allowed 14566; size-9 cosets allowed 13; size-4 cosets
  allowed 4 or 8. Exact maximum independent set on the small allowed sets gives
  **alpha = old fibre size for all 371 small cosets** (`refill_small_alpha.json`:
  349 x (4→8: alpha 4), 18 x (4→4: alpha 4), 4 x (9→13: alpha 9)) → zero refill gain.
- Randomized greedy MIS on the large allowed sets (first 8 size-363 cosets, 40 passes each,
  `refill_greedy_M134705.json`): best 243–247 < 363 → no refill found (greedy plateau; not an
  upper bound). w05 independently proved all exact k=2 swaps over 151,919 blocker pairs are
  non-positive.

### 2. Canonical-PS d10 M=134753 (w02 witness): maximal, no cavity
`analyze_witness.py ../qd-p3-w02/witness_d10_M134753_canonicalPS.json M134753_PS`
→ `witness_analysis_M134753_PS.json` / `.stdout`, source sha256 `661c3bf2...`.

- Used first-layer cosets: **710**; fibre histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
- **Total single-point-addable points = 0** (corrected run after the mask fix below).
  So M=134753 is also maximal. Independently reproduced by w02 (`s02_fibers.py`: 0 addable over
  all 16807 layers) and w03 (corrected `cavity_check.py`: total addable 0).
- Per-coset allowed sizes after removing own fibre (size-335/327 etc.):
  `8→16`, `19→28`, `26→43`, `341→11619`, `348→12531`, `359→14123..14981`, `367→16807`
  (these use the correct 1-D masks; they are descriptive only — no refill witness was found).

### 3. RETRACTED provisional M=135002 (negative evidence; do NOT count as a witness)
`rejected_artifacts/README_RETRACTION.md`, `rejected_artifacts/witness_d10_M135002_cavity_ext_REJECTED.json`,
`rejected_artifacts/verify_d10_M135002.json`.

- A provisional witness adding 249 points in first-layer coset 262 ("6550-point cavity") was built
  by `extend_134753.py` and announced; **the pinned verifier v1.1.0 rejected it** with both
  independent methods finding conflict pair `[44744, 134938]`.
- Root cause: `forbidden[W-1] &= mask_last` applied to the 2-D array `forbidden` shape
  (16807, 263) indexes **row 262** (a coset), not the last bit-word column. Correct mask:
  `forbidden[:, W-1] &= mask_last`. With the fix coset 262's forbidden row is all 16807 bits and
  addable = 0.
- w03 had the same bug in its independent `cavity_check.py` (also reported 6550 at coset 262);
  it was alerted, fixed the code, recomputed 0 addable, and quarantined its invalid
  `M=135002`/`M=135036` witnesses under `agents/qd-p3-w03/INVALID_bug_mask_cavity/` (pinned
  rejection pair `[46948, 134756]`).
- `analyze_witness.py` was patched to the correct mask; its final `witness_analysis_M134753_PS.json`
  and stdout reflect the corrected 0-addable result.
- **No valid witness above M=134753 exists in Pod 3.**

### 4. Supporting exact checks
- Exact threshold table `threshold_table.json` (d=1..24) from integer arithmetic.
- Delsarte LP ceiling for d5: `theta(C7)^5 = 401.9426585...` → `alpha(C7^5) <= 401` (w04; cross-checked by w08).
- Max d10 Gao binary profile: `a=s=367` ⇒ `M = 367^2 + t1*t2`; t<=20 gives at most 134? (367^2+400=135089 < 135093); w08/w02 exact ceilings.
- w09 verified a d10 `M=134714` (+9 over seed) from an alternate t=5 d5 gadget; below 134753.
- w15 materialized d11 `M=411232` (heterogeneous Gao d5×d6; pure best 411040); below threshold 440246.
- w21 materialized d12 product `M=1352762` (367×3686); below threshold 1434689.
- Exact small-d: M(1)=3, M(2)=10 (HiGHS exact), M(3)=33, M(4)=108, M(5)=367, M(6)=1120, M(7)=3686, M(8)=12143, M(9)=39636 (w16/w22/w23).
- w12/w13 structural correction: at-most-one in every closed neighborhood `v+{-1,0,1}^d` is **not**
  independence (`N[v]` is not a clique); the exact local clique constraints are at-most-one in
  every `2^d` box `{b,b+1}^d` (both workers used exact pairwise conflict checks in their final sets).

## Aggregation / pod deliverables
`aggregate_pod.py` scans all 24 member dirs and writes
`../../ROSTER.json`, `../../POD_REPORT.json`, `../../POD_REPORT.md`
(roster headcount 24; per-member submission/README counts; all discrete_z7 witnesses catalogued
with exact `beats_baseline` integer flags; best-by-dimension table; retraction record).

## Commands (from this directory)
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error whole_coset_extension.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error coset_refill.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_witness.py ../qd-p3-w02/witness_d10_M134753_canonicalPS.json M134753_PS
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_greedy.py <seed> M134705 8 40
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error aggregate_pod.py
```
(Pinned verifier on any new candidate must be run from campaign root:
`checks/verify_lower_and_quantum.py --witness <path> --json-out <report>`.)

## Files
- `whole_coset_extension.py`, `whole_coset_summary.json`, `whole_coset_stdout.txt`, `forbidden.npy`, `Fcnt.npy`
- `coset_refill.py`, `coset_refill_raw.json`, `refill_small_alpha.json`, `coset_refill_stdout.txt`
- `refill_greedy.py`, `refill_greedy_M134705.json`, `refill_greedy_M134705_pilot.stdout`
- `analyze_witness.py`, `witness_analysis_M134753_PS.json`, `witness_analysis_M134753_PS.stdout`
- `threshold_table.json`, `aggregate_pod.py`
- `rejected_artifacts/` (retracted M=135002 witness + pinned rejection report + `extend_134753.py` + README_RETRACTION.md)
- pod-root `../../ROSTER.json`, `../../POD_REPORT.md`, `../../POD_REPORT.json`
