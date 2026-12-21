#!/usr/bin/env bash
# Regenerate the deterministic evidence files under this agent directory.
set -u
cd "$(dirname "$0")"
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
mkdir -p evidence

"$PY" -B -W error lean_axiom_audit.py probe-lean --json \
  > evidence/probe_lean.json

# Expected exit 1: the fixture set deliberately contains adverse files.
"$PY" -B -W error lean_axiom_audit.py scan fixtures/*.lean --json \
  > evidence/static_scan.json
echo "scan rc=$? (expected 1: adverse fixtures present)"

"$PY" -B -W error lean_axiom_audit.py capture \
  --spec evidence/passing_spec.json \
  --out evidence/passing_manifest.json --quiet \
  > evidence/passing_capture.txt 2>&1
echo "passing capture rc=$? (expected 0)"
cat evidence/passing_capture.txt

# Expected exit 1: every adverse fixture must be rejected.
"$PY" -B -W error lean_axiom_audit.py capture \
  --spec evidence/adverse_spec.json \
  --out evidence/adverse_manifest.json --quiet \
  > evidence/adverse_capture.txt 2>&1
echo "adverse capture rc=$? (expected 1)"
cat evidence/adverse_capture.txt

# Expected exit 1: synthetic log with an out-of-allow-list axiom token.
"$PY" -B -W error lean_axiom_audit.py parse fixtures/bad_axiom_token.log \
  --declaration uses_good --declaration uses_bad --json \
  > evidence/parse_bad_axiom_token.json \
  2> evidence/parse_bad_axiom_token.stderr
echo "bad-token parse rc=$? (expected 1)"

"$PY" -B -W error lean_axiom_audit.py check-manifest \
  evidence/passing_manifest.json --base . --recapture --json \
  > evidence/passing_manifest_check.json
echo "passing check-manifest rc=$? (expected 0)"
"$PY" -B -W error lean_axiom_audit.py check-manifest \
  evidence/passing_manifest.json --base . --recapture \
  > evidence/passing_manifest_check.txt
echo "passing check-manifest(text) rc=$? (expected 0)"
cat evidence/passing_manifest_check.txt
