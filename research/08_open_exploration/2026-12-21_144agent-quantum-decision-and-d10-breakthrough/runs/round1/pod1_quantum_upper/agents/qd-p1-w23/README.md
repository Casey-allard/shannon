# qd-p1-w23 — Independent Gap-track auditor and evidence ledger

**Pod 1 (quantum upper) · Gap Lemma sub-track · tree `tree-a7e8c2de89848c9d` · shared task `task-35`**
**Write scope:** only `runs/round1/pod1_quantum_upper/agents/qd-p1-w23/`.

## Status

- **Identity re-derivation: PROVED / machine-checked (24/24 checks).**
  `S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`; `D = sum_a S_a = sum_Q d(Q) = 49 - 4m ≡ 1 (mod 4)`;
  `S_a ≥ 1` for all `a` ⇒ `D ≥ 7` ⇒ `D ≥ 9` ⇒ `m ≤ 10`. At `m=11`, `D=5` and the average
  `Tr V_{P_a} = 2m/7 = 22/7 > 3`, so some strip violates `Tr V_{P_a} ≤ 3`.
- **General Gap strip inequality `Tr V_{P_a} ≤ 3` / `S_a ≥ 1`: OPEN.** No proof and no
  counterexample from w18–w22; `alpha*(C7⊠²) ∈ {10,11}` unchanged; **no `alpha* ≤ 10` claim**.
- **New refutations verified:** the prior R2-B sufficient subspace lemma
  `sum_i dim V_i ≤ 3d` is **REFUTED for d ≥ 4** by w19's d=4, 7-message, 14-line configuration
  with `sum_i dim V_i = 13 > 12` (max forbidden inner product 1.05e-15; re-verified by w23).
  The operator bound `sum_b P_b ≤ 3I` is **REFUTED** by w20's exact rational d=7 witness
  (Rayleigh `22/7 > 3`) and w22's d=3 `theta(C7)` witness. w22 also refutes
  `sum X ≤ 3H` and `sum Q_i^b ≤ 3I`.
- **New proved results:** projection rank bound `sum_b rank P_b ≤ 3d` for **all d ≥ 1**
  (w20 self-contained inertia proof, w18 literature proof); w18 Lemma A range reduction and
  Lemma B (SDL = direct-sum problem, `7d/2` bound); w22 range-projection trace reduction,
  C7-covariant symmetrization, and sharpness `T = 3 Tr H` for every d; orthogonal-decomposition
  and commuting/diagonal subcases.
- **Overclaims:** none material. Minor wording/status issues (stale "SDL/SD open" statements
  in w18/w20/w22; w21 README says tangent max ≤1.4e-8 while its own d=4 entry is 1.364e-7;
  w21 projected-search T=3.0195 points are infeasible with orthogonality penalty 0.41–6.13,
  NOT counterexamples; w20 tensor-inertia factor d wording; w19 witness is numerical to 1e-15,
  not an exact rational certificate — all disclosed in the report).
- **Hygiene / forbidden paths:** no `__pycache__`, `.pyc`, ELF/Mach-O binaries in any gap dir;
  all five workers have README/submission/scripts/outputs at final scan;
  protected paths mtime-scan shows no gap-track writes (details and the external concurrent
  activity in the read-only 2026-12-20 tournament are recorded in `outputs/gap_audit.json`).
  No git commands were run; all worker artifacts were read-only to this auditor.

## Deliverables

| file | content |
|---|---|
| `GAP_AUDIT_REPORT.md` | full audit report: identities, per-worker lemma ledger, overclaim/hygiene, limitations |
| `outputs/gap_audit.json` | machine-readable audit ledger |
| `scripts/verify_gap_identities.py` → `outputs/gap_identity_checks.json` | from-scratch exact re-derivation (24/24 checks): clique/incidence enumeration, exact Fraction identities, explicit protocols, strip-local d=3 attainment |
| `scripts/check_worker_claims.py` → `outputs/worker_claim_checks.json` | independent re-checks: w19 counterexample, w20 rational witness/rank arithmetic, w22 obstructions/sharpness/symmetrization, w21/w18 numerical statuses (6/6 section groups pass) |
| `scripts/audit_gap_track.py` → `outputs/gap_track_inventory.json` | hashes/mtimes/deliverable/hygiene inventory + protected-path mtime scan |
| `scripts/build_gap_audit.py` | assembles `outputs/gap_audit.json` + `GAP_AUDIT_REPORT.md` |
| `outputs/*.log` | captured console outputs |
| `submission.json` | machine-readable seat submission |

## Per-worker honest status (one line each)

| agent | status |
|---|---|
| `qd-p1-w18` | **partial / proved reductions**: identities, SL, Lemma A, Lemma B (`7d/2`), commuting & projection/decomposition subcases, all-d rank bound via literature; general strip OPEN; numerical search negative & interrupted (d=3,m=4). Its "SDL open" is superseded by w19. |
| `qd-p1-w19` | **verified numerical counterexample**: d=4 sum-13 configuration refutes SDL/R2-B for d≥4; `f(d) ≥ 3d+1`; `f(d) ≤ 7d`; exact max open; exact rational lift not obtained (disclosed). |
| `qd-p1-w20` | **proved + refuted**: rank bound all d≥1 via inertia PROVED; `sum P_b ≤ 3I` REFUTED by exact rational d=7 witness; uniform-H projection subfamily result proved; general multi-message/non-uniform open (SDL "open" superseded by w19). |
| `qd-p1-w21` | **numerical negative / exact T=3**: no feasible T>3 for general PSD strip-local effects d=4..8; tangent SDP numerical zeros (≤1.36e-7, relaxation only); equality projection points d=4..8 numerical; exact rational T=3 classical point; no proof/counterexample. |
| `qd-p1-w22` | **partial / proved reductions + obstructions**: aggregation, range-projection bound, C7-covariant normal form, sharpness all d; refutes `sum X≤3H`, `sum Q≤3I`, and RP sharpness for general H; tiny numerical probe inconclusive; general strip OPEN; "SD open" superseded by w19. |

## Reproduce (pinned environment)

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w23
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/verify_gap_identities.py   # 24/24 pass, exit 0
$PY -B -W error scripts/check_worker_claims.py     # 6/6 pass, exit 0
$PY -B -W error scripts/audit_gap_track.py         # snapshot, exit 0
$PY -B -W error scripts/build_gap_audit.py         # regenerates gap_audit.json + report
```

## Honest limitations

- Worker artifacts read read-only; their optimizers were not re-run (light audit); independent
  re-checks are in `scripts/check_worker_claims.py`.
- w19's counterexample and w21's equality points are floating point (no exact lift performed by w23).
- w18's literature citations were not re-downloaded; the projection rank result is independently
  proved by w20's inertia argument, which w23 checked exactly.
- Protected-path check is mtime-based only (no git); external concurrent modifications of the
  read-only 2026-12-20 tournament directory were observed and are not attributable to this pod.
