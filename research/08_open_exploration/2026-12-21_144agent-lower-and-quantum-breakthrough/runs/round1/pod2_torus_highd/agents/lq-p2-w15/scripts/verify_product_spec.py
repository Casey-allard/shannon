#!/usr/bin/env python3
"""Verify an exact product generator spec WITHOUT materializing the product.

A spec lists base factor witnesses (verified WITNESS_FORMAT JSONs or seed .txt
integer coordinate files) with their d, M and sha256.  This script:
  1. loads every factor and checks its sha256 against the spec;
  2. verifies every factor exactly with tools/pod2_exact.py primitives;
  3. checks the product generator invariants (product kind, d_total, M_total)
     and the exact product separation/distinctness argument;
  4. reports the exact bound comparison check_bound(M_total, d_total).

The only claim is the exact algebraic product theorem applied to verified
factors; no O(M^2) enumeration of the product is needed.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import product_core as pc


def resolve_path(p: str) -> Path:
    path = Path(p)
    if not path.is_absolute():
        path = pc.CAMPAIGN_DIR / path
    return path


def load_factor(fac):
    path = resolve_path(fac["path"])
    kind = fac.get("kind") or "json"
    actual_sha = pc.sha256_file(path)
    sha_ok = (fac.get("sha256") in (None, actual_sha))
    if path.suffix == ".json" and kind != "discrete_z7_txt":
        obj = pc.parse_witness(path)
        obj["_sha256"] = actual_sha
        obj["_path"] = str(path)
        # allow spec to override witness_id for stable provenance
        if fac.get("witness_id"):
            obj["witness_id"] = fac["witness_id"]
    else:
        # plain integer coordinate seed file
        d = int(fac["d"])
        pts = [tuple(int(x) for x in row) for row in pc.pe.load_points_txt(str(path), d)]
        obj = {"witness_id": fac.get("witness_id", path.stem), "kind": "discrete_z7",
               "d": d, "claimed_M": len(pts), "points": pts, "_points": pts,
               "_sha256": actual_sha, "_path": str(path)}
    return obj, {"path": str(path), "actual_sha256": actual_sha,
                 "sha256_matches_spec": bool(sha_ok),
                 "declared_d": fac.get("d"), "actual_d": obj["d"],
                 "declared_M": fac.get("M"), "actual_M": len(obj["_points"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("--cert-out", default=None)
    args = ap.parse_args()
    spec = json.loads(Path(args.spec).read_text())
    factors = []
    checks = []
    for fac in spec["factors"]:
        obj, chk = load_factor(fac)
        factors.append(obj)
        checks.append(chk)
    cert = pc.verify_implicit_product(
        factors, expected_d=spec.get("d"), expected_M=spec.get("M"),
        product_kind=spec.get("kind"), check_factors=True)
    cert["spec"] = args.spec
    cert["spec_sha256"] = pc.sha256_file(args.spec)
    cert["factor_file_checks"] = checks
    all_sha = all(c["sha256_matches_spec"] and c["declared_d"] == c["actual_d"]
                  and c["declared_M"] == c["actual_M"] for c in checks)
    cert["factor_file_checks_ok"] = bool(all_sha)
    cert["ok"] = bool(cert["ok"] and all_sha)
    if not all_sha:
        cert.setdefault("reasons", []).append("factor file metadata mismatch")
    if args.cert_out:
        Path(args.cert_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.cert_out).write_text(json.dumps(cert, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cert, indent=1, sort_keys=True))
    sys.exit(0 if cert["ok"] else 1)


if __name__ == "__main__":
    main()
