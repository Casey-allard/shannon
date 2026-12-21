#!/usr/bin/env python3
"""wrap_psd_block.py (qd-p4-w19) -- certify, through
checks/verify_rational_farkas.py, that an arbitrary single rational symmetric
matrix M is PSD.

Construction: system with one PSD block X (size n), one equation <I_n, X> =
tr(M), no free variables.  The feasibility_primal certificate X = M is
accepted iff M is symmetric rational and exactly PSD.  The system itself is a
format wrapper, not an SDP model of C7; this is a way to hand a rational PSD
block (e.g. a dual/asymmetric Gram block from the V_Q model) to the Pod-5 /
Pod-6 exact verifier and obtain an exact accepted manifest.

Input matrix JSON: dense list-of-lists of ints/rational strings, or
{"sparse": [[i,j,rat], ...]} with 0<=i<=j<n.
"""
from __future__ import annotations
import argparse, json, os, sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_rational_manifest import (  # noqa: E402
    InputError, parse_rational, rat_str, loads_strict, system_hashes,
    build_manifest, write_manifest_files, run_verifier, identity_map,
)


def parse_sym_matrix(value, where="matrix"):
    """Return (n, entries_upper) where entries_upper is {(i,j): Fraction}."""
    if isinstance(value, dict) and "sparse" in value:
        entries = value["sparse"]
        if not isinstance(entries, list):
            raise InputError(f"{where}.sparse: list required")
        n = 0
        parsed = {}
        for t, ent in enumerate(entries):
            if not isinstance(ent, list) or len(ent) != 3:
                raise InputError(f"{where}.sparse[{t}]: expected [i,j,rat]")
            i, j = ent[0], ent[1]
            if type(i) is not int or type(j) is not int or i < 0 or j < 0 or i > j:
                raise InputError(f"{where}.sparse[{t}]: need ints 0<=i<=j")
            if (i, j) in parsed:
                raise InputError(f"{where}.sparse: duplicate ({i},{j})")
            f = parse_rational(ent[2], f"{where}.sparse[{t}][2]")
            parsed[(i, j)] = f
            n = max(n, j + 1)
        # determine n also from entries; sparse format here has no explicit size -> require n via max index+1
        if n == 0:
            raise InputError(f"{where}: empty sparse matrix has no size; use dense or add entries")
        return n, parsed
    if not isinstance(value, list) or len(value) == 0:
        raise InputError(f"{where}: non-empty square matrix required")
    n = len(value)
    parsed = {}
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != n:
            raise InputError(f"{where}: row {i} must have length {n}")
        for j, x in enumerate(row):
            f = parse_rational(x, f"{where}[{i}][{j}]")
            if i <= j and f != 0:
                parsed[(i, j)] = f
    # symmetry check directly from dense value
    for i in range(n):
        for j in range(i + 1, n):
            if parse_rational(value[i][j], f"{where}[{i}][{j}]") != parse_rational(value[j][i], f"{where}[{j}][{i}]"):
                raise InputError(f"{where}: matrix not symmetric at ({i},{j})")
    return n, parsed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--name", default="PSD_BLOCK")
    ap.add_argument("--claim-id", default=None)
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--require-accepted", action="store_true")
    ap.add_argument("--verifier", default=str(HERE.parents[4] / "checks" / "verify_rational_farkas.py"))
    args = ap.parse_args(argv)

    raw = Path(args.matrix).read_bytes()
    obj = loads_strict(raw)
    if isinstance(obj, dict) and "matrix" in obj and "sparse" not in obj:
        obj = obj["matrix"]
    n, entries = parse_sym_matrix(obj, "matrix")
    trace = sum((entries.get((i, i), Fraction(0)) for i in range(n)), Fraction(0))
    outdir = Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    name = args.name
    # encode certificate matrix in the same form as the input object (keeps sparse compact)
    cert_mat = obj
    system = {
        "psd_blocks": [{
            "name": name, "size": n,
            "constraint_coeffs": [{"sparse": [[i, i, "1"] for i in range(n)]}],
        }],
        "rhs": [rat_str(trace)],
        "free_variables": [],
    }
    # minimal reconstruction (identity map on L=1) is required by the verifier even in primal mode
    manifest, _, _ = build_manifest(
        system, "primal", args.claim_id or f"psd-block-wrapper-{name}",
        claim_type="feasibility_certificate", blocks={name: cert_mat}, free_values=[],
        target={"note": "single rational symmetric PSD block wrapper; not a C7 model claim"},
        source={"builder": "wrap_psd_block.py", "agent": "qd-p4-w19"},
    )
    mp = outdir / f"{name}_psd_manifest.json"
    write_manifest_files(manifest, system, mp, reference_system=False, compact=True)
    # save system separately for reuse
    (outdir / f"{name}_system.json").write_text(json.dumps(system, sort_keys=True, separators=(",", ":")) + "\n")
    report = {"ok": True, "manifest": str(mp), "n": n, "trace": rat_str(trace),
              "system_hashes": system_hashes(system), "manifest_sha256": __import__("hashlib").sha256(mp.read_bytes()).hexdigest()}
    rc = 0
    if args.verify:
        vrc, vrep, verr = run_verifier(mp, Path(args.verifier), outdir / f"{name}_verify.json")
        results = vrep.get("results") or []
        report["verifier_ok"] = bool(vrep.get("ok"))
        report["accepted"] = bool(results and results[0].get("accepted"))
        report["failed_checks"] = (results[0].get("failed_checks") if results else None)
        if args.require_accepted and not report["accepted"]:
            rc = 3
    print(json.dumps(report, indent=1, sort_keys=True))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
