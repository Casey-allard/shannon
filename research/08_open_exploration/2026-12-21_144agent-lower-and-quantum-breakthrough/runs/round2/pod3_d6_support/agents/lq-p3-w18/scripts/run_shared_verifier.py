#!/usr/bin/env python3
"""run_shared_verifier.py -- batch wrapper around the campaign shared verifier.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/run_shared_verifier.py WITNESS [WITNESS ...] [--json-out PATH]

Runs `checks/verify_lower_and_quantum.py --witness PATH --json-out TEMP` once
per witness (separate subprocess, so two files sharing a witness_id in
different directories cannot poison each other's global-uniqueness check),
merges the per-witness reports into one JSON object and exits 0 iff every
witness was accepted.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import d6gw  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="run campaign shared verifier per witness")
    ap.add_argument("witness", nargs="+")
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args(argv)
    results = []
    all_ok = True
    for w in args.witness:
        sv = d6gw.run_shared_verifier_one(Path(w))
        results.append(sv)
        ok = bool(sv.get("accepted"))
        all_ok = all_ok and ok
        print(json.dumps({
            "path": sv["path"], "ran": sv["ran"], "exit_code": sv["exit_code"],
            "ok": sv["ok"], "accepted": sv["accepted"], "status": sv["status"],
            "error": sv.get("error"),
        }, separators=(",", ":")))
    combined = {
        "tool": "checks/verify_lower_and_quantum.py",
        "mode": "per-witness subprocess",
        "verifier": str(d6gw.VERIFIER),
        "checked": len(results),
        "accepted": sum(1 for r in results if r.get("accepted")),
        "rejected": sum(1 for r in results if not r.get("accepted")),
        "all_accepted": all_ok,
        "results": results,
    }
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(combined, indent=1, sort_keys=True) + "\n", encoding="ascii")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
