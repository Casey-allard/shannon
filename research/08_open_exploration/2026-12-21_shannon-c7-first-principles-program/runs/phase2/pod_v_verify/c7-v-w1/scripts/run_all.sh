#!/usr/bin/env bash
# Reproduce every phase-2 artifact in this directory with the pinned interpreter.
# Usage: bash scripts/run_all.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-/opt/homebrew/opt/python@3.15/bin/python3}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
cd "$ROOT"
mkdir -p outputs
"$PY" -B -W error scripts/build_certificates.py > outputs/build_certificates.txt
"$PY" -B -W error scripts/selftest.py --json-out outputs/selftest.json > outputs/selftest.txt
"$PY" -B -W error scripts/selftest_phase1.py --json-out outputs/selftest_phase1_baseline.json > outputs/selftest_phase1_baseline.txt
"$PY" -B -W error scripts/selftest_phase2.py --json-out outputs/selftest_phase2.json > outputs/selftest_phase2.txt
"$PY" -B -W error scripts/audit_phase2_claims.py > outputs/phase2_claim_audit.txt
"$PY" -B -W error scripts/audit_krawczyk40_exact.py > outputs/krawczyk40_exact_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase2: OK (build -> selftests -> phase2 audits -> hashes)"
