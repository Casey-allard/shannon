#!/usr/bin/env python3
"""Exact algebraic verifier + deterministic expander for compact product specs.

A spec has kind "continuous_torus_product" and lists factors that are exact
discrete Z_7^d seed independent sets embedded coordinatewise via x -> x/2 into
(R/(7/2)Z)^d.  This script:

  1. checks each factor's SHA-256, dimension, cardinality, and zero-conflict
     (exact integer methods from tools/pod2_exact.py: kdtree + bitset, plus
     direct pair test for n <= 6000);
  2. checks the exact product identity d = sum d_j, M = prod M_j;
  3. checks the exact rational bound M > baseline^d (expected False here);
  4. optionally (-write-json PATH) deterministically expands the product into a
     WITNESS_FORMAT continuous_torus JSON for external verifiers, capped at
     --max-M (default 200000) to avoid accidental huge files.

All verdict arithmetic is integer / Fraction only. No floats decide anything.
"""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w06_core as core  # noqa: E402


def load_factor_points(spec, factor, campaign_root):
    """Load a factor's integer seed coordinates, checking sha256."""
    src = factor["source_file"]
    path = Path(src)
    if not path.is_absolute():
        path = Path(campaign_root) / src
    sha = core.sha256_file(path)
    if factor.get("sha256") and sha != factor["sha256"]:
        raise ValueError(f"sha256 mismatch for {src}: {sha} != {factor['sha256']}")
    pts = core.pe.load_points_txt(path, d=int(factor["dim"]))
    if len(pts) != int(factor["M"]):
        raise ValueError(f"factor {src}: M {len(pts)} != declared {factor['M']}")
    return path, sha, pts


def verify_spec(spec_path, campaign_root):
    with open(spec_path) as f:
        spec = json.load(f)
    res = {
        "spec_path": str(spec_path),
        "spec_sha256": core.sha256_file(spec_path),
        "witness_id": spec.get("witness_id"),
        "kind": spec.get("kind"),
        "d_declared": spec.get("d"),
        "M_declared": spec.get("claimed_M"),
        "factors": [],
        "ok": False,
        "reasons": [],
    }
    if spec.get("kind") != "continuous_torus_product":
        res["reasons"].append(f"unexpected kind {spec.get('kind')!r}")
    d_total = 0
    M_total = 1
    points_lists = []
    for i, factor in enumerate(spec["factors"]):
        path, sha, pts = load_factor_points(spec, factor, campaign_root)
        dim = int(factor["dim"])
        methods = ["kdtree"]
        if len(pts) <= 6000:
            methods.append("pair")
        if dim <= 8:
            methods.append("bitset")
        v = core.pe.verify_discrete(pts, dim, methods=tuple(methods))
        frec = {
            "index": i,
            "source_file": factor["source_file"],
            "sha256": sha,
            "sha256_prefix_expected": factor.get("sha256_prefix_expected"),
            "sha256_prefix_ok": sha.startswith(factor.get("sha256_prefix_expected", "")),
            "dim": dim,
            "M": len(pts),
            "verification_methods": methods,
            "verification": v,
        }
        res["factors"].append(frec)
        if not v.get("ok"):
            res["reasons"].append(f"factor {i} failed exact zero-conflict verification")
        d_total += dim
        M_total *= len(pts)
        points_lists.append(pts)
    res["d_total"] = d_total
    res["M_total"] = M_total
    if d_total != int(spec.get("d", -1)):
        res["reasons"].append(f"d mismatch: sum factors {d_total} != declared {spec.get('d')}")
    if M_total != int(spec.get("claimed_M", -1)):
        res["reasons"].append(f"M mismatch: product {M_total} != declared {spec.get('claimed_M')}")
    if any(not f["verification"].get("ok") for f in res["factors"]):
        pass
    res["exact_bound"] = core.exact_bound_block(M_total, d_total)
    res["separation_argument"] = (
        "Each factor is an exact zero-conflict subset of Z_7^{d_j}: for distinct "
        "factor points some coordinate (a,b) has cyc_7(a,b)>=2. Under x->x/2 the "
        "torus cyclic distance is cyc_{7/2}(a/2,b/2)=cyc_7(a,b)/2>=1. Two distinct "
        "cartesian product tuples differ in at least one factor; its witnessing "
        "coordinate survives concatenation, so the product is a continuous-torus "
        "packing with cyclic L_inf>=1 and M=prod M_j points in dimension sum d_j.")
    res["ok"] = len(res["reasons"]) == 0
    res["_points_lists"] = points_lists
    return res, spec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("specs", nargs="+")
    ap.add_argument("--campaign-root", default=str(core.CAMPAIGN_DIR))
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--write-json", default=None,
                    help="expand the FIRST spec to an explicit continuous_torus witness")
    ap.add_argument("--max-M", type=int, default=200_000)
    ap.add_argument("--print-first", type=int, default=0)
    args = ap.parse_args()

    reports = []
    ok_all = True
    for i, sp in enumerate(args.specs):
        rep, spec = verify_spec(sp, args.campaign_root)
        ok_all = ok_all and rep["ok"]
        out = {k: v for k, v in rep.items() if not k.startswith("_")}
        reports.append(out)
        print(f"{out['witness_id']}: ok={out['ok']} d={out['d_total']} "
              f"M={out['M_total']} factors={[f['dim'] for f in out['factors']]} "
              f"beats_baseline={out['exact_bound']['beats_certified_baseline']} "
              f"root={out['exact_bound']['root_float']:.9f}")
        if args.print_first and i == 0:
            pts = core.expand_product_points(
                [[tuple(Fraction(p) for p in row) for row in pts]
                 for pts in rep["_points_lists"]], limit=10 ** 9)
            for row in pts[:args.print_first]:
                print(" ".join(row))
        if args.write_json and i == 0:
            M = rep["M_total"]
            if M > args.max_M:
                print(f"error: product M={M} exceeds --max-M={args.max_M}", file=sys.stderr)
                return 2
            # expand the stored factor integer lists directly (x -> x/2)
            # using core.expand_product_points on integer tuples interprets ints as x/2
            pts_tokens = core.expand_product_points(
                [pts for pts in rep["_points_lists"]], limit=args.max_M)
            w = {
                "witness_id": spec["witness_id"],
                "kind": "continuous_torus",
                "d": rep["d_total"],
                "claimed_M": M,
                "points": pts_tokens,
                "source": {
                    "pod": "pod2_torus_highd",
                    "agent": "lq-p2-w06",
                    "method": "deterministic Cartesian expansion of compact product spec",
                    "spec_sha256": core.sha256_file(sp),
                    "factors": spec["factors"],
                },
                "notes": ("Expanded from compact product spec by verify_product_spec.py. "
                          "Factor zero-conflict + product separation theorem certify the packing."),
            }
            outpath = Path(args.write_json)
            outpath.parent.mkdir(parents=True, exist_ok=True)
            with open(outpath, "w") as f:
                json.dump(w, f, separators=(",", ":"))
                f.write("\n")
            print(f"wrote explicit witness {outpath} M={M} sha256={core.sha256_file(outpath)}")
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump({"specs": reports, "ok": ok_all}, f, indent=1, sort_keys=True)
            f.write("\n")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
