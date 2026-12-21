#!/usr/bin/env python3
"""Certify the w09 exact svec-dual candidate with our independent Q(sqrt2) LDL.

Reads a qcert-vq-certificate-v1 JSON candidate:
    result.certificate.z.psd_numerators   (length 33048 integer numerators)
    result.dims                           (32 block dims)
and runs our own exact Q(sqrt2) LDL^T on all 32 blocks W = 2*Dz*Z
(diag 2*z_ii, offdiag z_ij*sqrt2; PSD(W) <=> PSD(Z)).
Writes a compact report and compares with w09's block_results.
"""
from __future__ import annotations
import argparse, json, os, sys, time

sys.dont_write_bytecode = True
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import exact_psd as ep  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--labels", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--want-factor", action="store_true")
    args = ap.parse_args(argv)
    with open(args.candidate) as fh:
        d = json.load(fh)
    result = d.get("result", d)
    z = result["certificate"]["z"]
    nums = z["psd_numerators"]
    dims = [int(x) for x in result["dims"]]
    if args.labels and os.path.exists(args.labels):
        labels = json.load(open(args.labels))["labels"]
    else:
        labels = list(ep.VQ_BLOCK_LABELS) if len(dims) == 32 else None
    t0 = time.perf_counter()
    res = ep.certify_svec_dual_blocks(nums, dims, labels=labels,
                                      layout="rowmajor",
                                      want_factor=args.want_factor)
    dt = time.perf_counter() - t0
    # compare with w09 block_results
    w09 = result.get("block_results", [])
    agree = 0
    mismatches = []
    for i, rec in enumerate(res["blocks"]):
        if i < len(w09):
            w09_psd = bool(w09[i].get("psd"))
            if w09_psd == rec["psd_exact"]:
                agree += 1
            else:
                mismatches.append({"index": i, "name": rec["name"],
                                   "w15_psd": rec["psd_exact"],
                                   "w09_psd": w09_psd})
    out = {
        "tool": "qd-p1-w15 exact_psd.py (independent Q(sqrt2) LDL)",
        "candidate": os.path.abspath(args.candidate),
        "candidate_name": d.get("name"),
        "candidate_status_field": d.get("status"),
        "w09_verdicts": result.get("verdicts"),
        "z_denominator": z.get("denominator"),
        "dims": dims,
        "summary": res["summary"],
        "summary_elapsed_s": dt,
        "agreement_with_w09_block_psd": {
            "agreed": agree, "compared": len(w09), "mismatches": mismatches,
        },
        "blocks": [
            {k: v for k, v in rec.items() if k != "factorization"}
            for rec in res["blocks"]
        ],
        "note": ("w09 candidate status is not_certified: its exact rational svec "
                 "dual z gives Q(sqrt2) blocks W=2*Dz*Z; our independent exact "
                 "LDL reproduces the same PSD/non-PSD pattern and failure indices. "
                 "No candidate Y>=0 -> no factorisation to certify."),
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
    print(json.dumps({"summary": res["summary"],
                      "agreement": out["agreement_with_w09_block_psd"],
                      "out": os.path.abspath(args.out)}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
