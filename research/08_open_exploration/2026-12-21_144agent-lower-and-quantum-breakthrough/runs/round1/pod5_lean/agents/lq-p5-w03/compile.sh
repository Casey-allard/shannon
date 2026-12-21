#!/bin/sh
# Rebuild the standalone Lean file and capture exact logs.
set -u
cd "$(dirname "$0")"
/opt/homebrew/bin/lean lq-p5-w03.lean > compile.log 2>&1
code=$?
grep -E "depends on axioms|does not depend on any axioms|^'" compile.log > axioms.log || true
exit "$code"
