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
"$PY" -B -W error scripts/selftest_phase11.py --json-out outputs/selftest_phase11.json > outputs/selftest_phase11.txt
"$PY" -B -W error scripts/audit_phase11_claims.py > outputs/phase11_claim_audit.txt
"$PY" -B -W error scripts/audit_ce_phase11.py > outputs/ce_phase11_audit.txt
"$PY" -B -W error scripts/audit_n2_phase11.py > outputs/n2_phase11_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_conditional.py > outputs/weak_trmi_conditional_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_linear_K.py > outputs/weak_trmi_linear_K_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase11: OK"
