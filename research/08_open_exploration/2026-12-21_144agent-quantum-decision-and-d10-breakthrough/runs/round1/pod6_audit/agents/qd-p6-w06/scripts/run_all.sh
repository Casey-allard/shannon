#!/bin/sh
# Deterministic entry point for the qd-p6-w06 lean_module adversarial suite.
set -eu
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$HERE/build_fixtures_and_run.py" "$@"
