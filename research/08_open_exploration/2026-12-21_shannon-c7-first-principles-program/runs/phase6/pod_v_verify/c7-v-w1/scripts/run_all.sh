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
"$PY" -B -W error scripts/selftest_phase6.py --json-out outputs/selftest_phase6.json > outputs/selftest_phase6.txt
"$PY" -B -W error scripts/audit_phase6_claims.py > outputs/phase6_claim_audit.txt
"$PY" -B -W error scripts/audit_krawczyk40_phase6.py > outputs/krawczyk40_phase6_exact_audit.txt
"$PY" -B -W error scripts/audit_rho2_certificates.py > outputs/rho2_certificate_audit.txt
"$PY" -B -W error scripts/audit_boundary_trmi_counterexample.py > outputs/boundary_trmi_counterexample_audit.txt
"$PY" -B -W error scripts/hash_manifest.py > outputs/hash_manifest_stdout.txt
"$PY" -B -W error scripts/check_hashes.py > outputs/check_hashes.txt
echo "run_all phase6: OK"
