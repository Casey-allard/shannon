# Pod 2 — High-d quotient discrete codes and continuous-torus packings (Round 1)

**Campaign:** 2026-12-21 lower-bound / quantum breakthrough
**Tree:** `tree-cf3b9aaf4be9b9c1` · **Tasks:** `lq-pod2` · **Shared task:** `task-23`
**Scope:** `runs/round1/pod2_torus_highd/` only. No protected paths, no git operations.

## Mission

Push the constructive lower bound `Theta(C7) >= 3.2588407547461085` upward with
exact witnesses in one of two forms:

1. **Discrete** `Z_7^d` zero-conflict independent sets (subgroup quotients
   `Z_7^d/H`, `|H|=7^k`, for `d=9..14`, plus feasibility/rate limits `d=15,16`).
   A witness of `M` points certifies `Theta(C7) >= M^(1/d)`.
2. **Continuous torus** packings of `M` open unit L_inf cubes in
   `(R/(7/2)Z)^d` for `d=5..14`, coordinates given as exact rational strings.
   `M` points at cyclic L_inf distance `>= 1` certify `Theta(C7) >= M^(1/d)`.

Certified-baseline thresholds (TARGETS.md): d5 368, d6 1198, d7 3904,
d8 12721, d9 41455, d10 135093, d11 440246, d12 1434689, d13 4675422,
d14 15236456, d15 49653182, d16 161811813.

## Headcount and layout

**24 official agents = 1 lead (`lq-pod2`) + 23 direct workers (`lq-p2-w01`..`w23`)**
(see `ROSTER.json`). Each member owns `agents/<agent-name>/` with:

- `submission.json` (campaign template fields: agent, pod, claim, status,
  scripts, outputs, files, falsifier, closed_bucket_check),
- `README.md` with method, runnable commands and captured outputs,
- runnable scripts and captured outputs/JSON,
- exact witness JSON(s) where constructed (WITNESS_FORMAT.md).

Lead-owned pod-level artifacts:

| file | contents |
|---|---|
| `ROSTER.json` | exact headcount 24, assignments, write scopes |
| `POD_REPORT.json` / `POD_REPORT.md` | per-member ledger, best exact verified packings, candidate status, blockers |
| `WITNESS_LEDGER.json` | every discovered witness file: kind, d, M, SHA-256, exact verification result |
| `WITNESS_SHA256SUMS.txt` | SHA-256 of every witness / certificate JSON in the pod |
| `tools/pod2_exact.py` | exact `Fraction` torus verifier, exact `Z_7^d` zero-conflict verifier (periodic KD-tree + direct pair + bitset dilation), exact rational `check_bound` |
| `tools/build_reports.py` | regenerates the ledgers and report from member dirs |
| `shared_verifier_logs/` | captured output of Pod 6's `checks/verify_lower_and_quantum.py` on pod candidates |

## Assignment map

- **Continuous torus, lattice/subgroup packings** — `w01` d5, `w02` d6, `w03` d7,
  `w04` d8, `w05` d3+d4 blocks and product lifts, `w06` d11..14 lifts.
- **Structured/Bragg lattice families** — `w07` circulant/reverse-circulant/Toeplitz
  d5..7, `w08` 2-point/k-point periodic bases d5..8.
- **Non-lattice soft-cube relaxation + exact snapping** — `w09` d5, `w10` d6,
  `w11` d7, `w12` d8; `w13` exact rational snapping / LP / MILP projection toolkit.
- **Explicit constructions & composition** — `w14` algebraic/combinatorial
  constructions d3..6, `w15` product/tensor lift engine d9..14.
- **Discrete subgroup quotients `Z_7^d/H`** — `w16` d9, `w17` d10, `w18` d11,
  `w19` d12, `w20` d13, `w21` d14, `w22` d15..16 feasibility, `w23` quotient
  theory, structured subspace families and compressed coset certificates.

## Exact verification

All Python uses the pinned interpreter and no CUDA:

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# per-witness exact check (Fraction torus or Z_7^d zero-conflict + exact bound)
$PY -B -W error tools/pod2_exact.py agents/<agent>/<witness>.json

# Pod 6 shared verifier (campaign root)
$PY -B -W error ../../../checks/verify_lower_and_quantum.py --witness <witness.json>

# rebuild pod ledgers/reports
$PY -B -W error tools/build_reports.py
```

A numerical relaxation margin is never a record. Only exact `Fraction`
coordinates with every pairwise cyclic L_inf `>= 1`, or integer `Z_7^d`
coordinates with zero conflicting pairs, are counted as verified.

## Honest status summary

See `POD_REPORT.md` for the current member ledger and any certified records.
Round-1 structural findings from this pod (details in member dirs):

- Exhaustive d=3 HNF lattice enumeration (`w05`, cross-checked by `w01`/`w14`)
  finds **no rational-subgroup/lattice torus packing with M >= 32** in d=3; the
  maximum lattice packing is M=31, while the mapped discrete `Z_7^3` code
  attains 33. Rational-subgroup lattice packings are sharply weaker than
  arbitrary torus packings. d=2 lattice max is M=10.
- Continuous-torus slice bound: `M_torus(d) <= floor(3.5 * M_torus(d-1))`,
  giving `M_torus(1)=3`, `M_torus(2)<=10`, `M_torus(3)<=35`, `M_torus(4)<=122`,
  `M_torus(5)<=427`, `M_torus(6)<=1494`, `M_torus(7)<=5229`, `M_torus(8)<=18301`.
- Subgroup-quotient discrete codes require `H ∩ {-1,0,1}^d = {0}` (full 3^d
  cube, not the weight-1 Lee ball) and an independent set in the quotient
  Cayley graph with forbidden set `pi({-1,0,1}^d)`. Random-H first-moment
  analysis and membership/degree statistics for d=9..16 are in `w16..w23`.
- Exact rational torus witnesses found in this pod are listed in
  `WITNESS_LEDGER.json`; numerical-only relaxation results are reported
  honestly as such in member dirs.
