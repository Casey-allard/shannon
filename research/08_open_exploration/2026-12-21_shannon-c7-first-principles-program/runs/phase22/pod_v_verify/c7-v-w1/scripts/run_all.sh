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
"$PY" -B -W error scripts/selftest_phase22.py --json-out outputs/selftest_phase22.json > outputs/selftest_phase22.txt
"$PY" -B -W error scripts/audit_phase22_claims.py > outputs/phase22_claim_audit.txt
"$PY" -B -W error scripts/audit_rj_q_phase22.py > outputs/rj_q_phase22_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_conditional.py > outputs/weak_trmi_conditional_audit.txt
"$PY" -B -W error scripts/audit_weak_trmi_linear_K.py > outputs/weak_trmi_linear_K_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase22: OK"
