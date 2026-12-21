#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-/opt/homebrew/opt/python@3.15/bin/python3}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
cd "$ROOT"
mkdir -p outputs
"$PY" -B -W error scripts/build_certificates.py > outputs/build_certificates.txt
"$PY" -B -W error scripts/selftest.py --json-out outputs/selftest.json > outputs/selftest.txt
"$PY" -B -W error scripts/selftest_phase13.py --json-out outputs/selftest_phase13.json > outputs/selftest_phase13.txt
"$PY" -B -W error scripts/audit_phase13_claims.py > outputs/phase13_claim_audit.txt
"$PY" -B -W error scripts/audit_m4_phase13.py > outputs/m4_phase13_audit.txt
"$PY" -B -W error scripts/audit_m5_phase13.py > outputs/m5_phase13_audit.txt
"$PY" -B -W error scripts/audit_m4_alpha_phase13.py > outputs/m4_alpha_phase13_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_conditional.py > outputs/weak_trmi_conditional_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_linear_K.py > outputs/weak_trmi_linear_K_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase13: OK"
