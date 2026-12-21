# Pod 3 Round-2 protocol — reallocated d=6 discrete support

Campaign: `2026-12-21_144agent-lower-and-quantum-breakthrough`; tree
`tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`.
Read `SYNC_01.md` orders R2-1/R2-4.

**Objective.** Starting from the verified Round-1 intermediate record
`common/base/witness_d6_M1120.json` (d=6, M=1120, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`), push the
d=6 `Z_7^6` zero-conflict code size above 1120. Certified-baseline threshold is
**M >= 1198** (`1198^(1/6)=3.2589382857... > 3.2588407547461085`); any verified
M > 1120 is a new intermediate integer record and must be reported as such.
M=1119 witness is also in `common/base/`.

**Write scope.** Only under
`runs/round2/pod3_d6_support/agents/<your-agent-name>/` (lead writes
`ROUND2_PROTOCOL.md`, `ROSTER.json`, `ROUND2_REPORT.md/json`, `common/`).
Never modify Round-1 dirs, Pod1 dirs, seeds, protected paths, old tournament.
You may READ Pod1 Round-1/Round-2 artifacts and other pod3 files read-only now
that the hard sync has happened. No new workers; the same 23 agents are
reactivated. No git. No package installs/OR-Tools/GPU.

**Environment.** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`;
temp under `/tmp`; no `__pycache__`/`.pyc`/binaries. `Z_7^6` has 117,649 vertices;
conflict graph degree `3^6-1=728` (highly regular). Independence = no other
codeword in the closed `3^6` neighborhood, equivalently pairwise cyclic
`L∞ >= 2` in some coordinate. Beware closed neighborhoods overlap; verify with
(a) center bitset/box method (`N[x]∩S={x}`) and (b) direct cyclic pairwise.

**Required per worker.** `README.md`, `submission.json` (template fields, pod
`pod3_d6_support`, status, exact best M, scripts, outputs, witness paths/hashes,
kill/blocker ledger), runnable deterministic scripts, exact outputs. Any
witness M>1120 must be WITNESS_FORMAT `discrete_z7` JSON with explicit integer
coordinates, two exact verifications, sha256; also run the shared verifier
`checks/verify_lower_and_quantum.py --witness PATH` and capture its report if
feasible. Report honestly: no global optimality claims; exact bounds only for
explicitly solved subproblems.

**Round-1 lessons / tools.** Pod1 w09 README: LNS from M=1118 found M=1119/1120;
single 2D-slice and 5D-layer releases around 1118 were exactly optimal; small
exchanges ≤3 blockers no gain; band MILPs partially solved. Pod3 Round-1 tools
available read-only: `runs/round1/pod3_blowup/agents/lq-p3-w19/` (exact
exchange/fiber/tabu), `w20` (MILP/MIS bitset/LNS), `w21` (HiGHS slab/LNS),
`w18/scripts` (compact generators/verifier), `w22/pod3_verify.py` (exact
verifier), `w01/exact_baseline.py`. Pod1 Round-1 has `lns.py`, `ball_exact.py`,
`band_milp.py`, `layer_release_milp.py`, `single_slice_release.py` in
`runs/round1/pod1_lower_records/agents/lq-p1-w09/`.
