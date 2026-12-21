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
"$PY" -B -W error scripts/selftest_phase14.py --json-out outputs/selftest_phase14.json > outputs/selftest_phase14.txt
"$PY" -B -W error scripts/audit_phase14_claims.py > outputs/phase14_claim_audit.txt
"$PY" -B -W error scripts/audit_row_entropy_phase14.py > outputs/row_entropy_phase14_audit.txt
"$PY" -B -W error scripts/audit_qh2_codes_phase14.py > outputs/qh2_codes_phase14_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_conditional.py > outputs/weak_trmi_conditional_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_linear_K.py > outputs/weak_trmi_linear_K_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase14: OK"
