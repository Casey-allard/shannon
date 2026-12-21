#!/usr/bin/env python3
"""Thin test wrapper: exact deterministic self-tests (no solver required).

Run directly:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      test_rational_farkas_proto.py

The pytest-style functions are also importable if pytest is available.
"""
import sys

import rational_farkas_proto as rf


def test_exact_selftest():
    res = rf.run_selftest()
    failed = [r["name"] for r in res["results"] if not r["ok"]]
    assert res["all_ok"], "failed exact self-tests: %s" % failed
    assert len(res["results"]) == 33


if __name__ == "__main__":
    res = rf.run_selftest()
    sys.exit(0 if res["all_ok"] else 1)
