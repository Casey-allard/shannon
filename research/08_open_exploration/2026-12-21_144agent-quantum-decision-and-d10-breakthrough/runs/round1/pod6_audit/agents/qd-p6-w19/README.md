# qd-p6-w19 — rational Farkas/PSD certificate design + toy prototype

See [NOTE.md](NOTE.md) for the full technical design note.

## Quick start

```bash
cd runs/round1/pod6_audit/agents/qd-p6-w19
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# 33 exact deterministic self-tests (pure fractions.Fraction; no solver needed)
$PY -B -W error rational_farkas_proto.py --selftest

# CLARABEL toy solves -> rationalization -> exact verification + artifacts
$PY -B -W error rational_farkas_proto.py --demo --outdir captured

# Re-verify any self-contained certificate JSON
$PY -B -W error rational_farkas_proto.py --verify captured/toy_full_certificate.json
```

## What is here

- `rational_farkas_proto.py` — exact rational LDL^T PSD test / factor
  certificate, general multi-block Farkas and dual-bound certificate checker,
  rationalization helpers, symmetry-reduced toy with exact reconstruction,
  interval-arithmetic alternative, CLARABEL toy driver, self-tests, demo,
  certificate verifier CLI.
- `NOTE.md` — rigorous design note: math/sign conventions, pipeline from
  float dual to exact rational certificate, exact PSD certification,
  symmetry reduction and reconstruction/hashes, interval alternative,
  pitfalls, and proposed manifest schema.
- `captured/` — captured stdout, summary JSON, exact certificate JSONs,
  verifier outputs and tampered-certificate rejection evidence.
- `submission.json` — evidence contract with hashes and honest status.

## Honest status

This is a **design note + validated toy prototype**, not an NPA degree-4
m=11 certificate and not a new bound on `alpha*(C7⊠2)` or `Theta(C7)`.
No files outside this worker directory were modified. No `checks/` edits,
no git, no installs, no compiled binaries or `__pycache__`.
