#!/usr/bin/env bash
# Reproduce every phase-4 artifact in this directory with the pinned interpreter.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-/opt/homebrew/opt/python@3.15/bin/python3}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
cd "$ROOT"
mkdir -p outputs
"$PY" -B -W error scripts/build_certificates.py > outputs/build_certificates.txt
"$PY" -B -W error scripts/selftest.py --json-out outputs/selftest.json > outputs/selftest.txt
"$PY" -B -W error scripts/selftest_phase4.py --json-out outputs/selftest_phase4.json > outputs/selftest_phase4.txt
"$PY" -B -W error scripts/audit_phase4_claims.py > outputs/phase4_claim_audit.txt
"$PY" -B -W error scripts/audit_krawczyk64_exact.py > outputs/krawczyk64_exact_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase4: OK (build -> selftests -> phase4 audits -> hashes)"
