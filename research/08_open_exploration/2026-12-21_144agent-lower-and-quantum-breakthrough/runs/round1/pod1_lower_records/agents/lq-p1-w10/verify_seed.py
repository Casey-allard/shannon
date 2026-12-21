"""Exact two-method verification of the provided d=6 M=1118 seed + SHA-256.

Read-only on seeds/. Writes verify_seed_output.json next to this script.
Invocation:
  TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_seed.py
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from witness_lib import load_points, verify_both

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d6_M1118.txt"
D = 6


def main() -> None:
    raw = SEED.read_bytes()
    pts = load_points(SEED, D)
    ver = verify_both(pts, D)
    out = {
        "seed": str(SEED),
        "d": D,
        "M": len(pts),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "zero_conflict_two_methods": ver,
        "claim_note": "This is the provided read-only seed, not a new record. Exact verification only.",
    }
    (HERE / "verify_seed_output.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "zero_conflict_two_methods"}, indent=1))
    print("method_a ok:", ver["method_a"]["ok"], "method_b ok:", ver["method_b"]["ok"])
    print("method_b pairs_checked:", ver["method_b"]["pairs_checked"],
          "conflicting_pairs:", ver["method_b"]["conflicting_pairs"])
    assert ver["ok"], "seed failed verification"


if __name__ == "__main__":
    main()
