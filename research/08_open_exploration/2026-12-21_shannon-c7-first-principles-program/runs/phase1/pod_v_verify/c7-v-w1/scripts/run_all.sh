#!/usr/bin/env bash
# Reproduce every phase-1 artifact in this directory with the pinned interpreter.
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
"$PY" -B -W error scripts/selftest_phase1.py --json-out outputs/selftest_phase1.json > outputs/selftest_phase1.txt
"$PY" -B -W error scripts/reproduce_phase0_critical.py > outputs/reproduce_phase0_critical.json
"$PY" -B -W error scripts/audit_phase1_claims.py --json-out outputs/phase1_claim_audit.json > outputs/phase1_claim_audit.txt
"$PY" -B -W error scripts/audit_pod_t_certificates.py > outputs/pod_t_certificate_audit.txt
"$PY" -B -W error scripts/audit_phase1_more.py > outputs/phase1_additional_audits.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase1: OK (build -> selftests -> phase0 repro -> phase1 audits -> hashes)"
