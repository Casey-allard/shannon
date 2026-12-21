#!/usr/bin/env python3
"""CLI for compact generators and product witnesses (Round-2 reusable).

All commands are deterministic and use only exact integer arithmetic; the
pinned interpreter/environment is the campaign rule:

  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/cli.py <command> ...

Commands
--------
  make-generator --id ID --out GEN.json --factor W1 [--factor W2 ...]
      Build a canonical compact_generator JSON from explicit discrete_z7
      factor witnesses (any order; order is part of the canonical format).
  seed-to-witness --seed seeds/dX_MY.txt --out FACTOR.json --id ID
      Convert a whitespace coordinate seed file into a discrete_z7 witness.
  info GEN.json
      Print canonical metadata, factors, baseline comparison, hash status.
  verify GEN.json [--full-stream | --sampled-stream] [--sample-count N] [--json-out PATH]
      Verify a compact generator (exact block lemma + factor certificates +
      stream/sample checks).  Exit code 0 iff ok.
  verify-witness WITNESS.json [--sample-count N] [--json-out PATH]
      Verify an explicit materialized discrete_z7 witness (exact Method A
      bitsets full over all points; direct cyclic full for M <= 12500 else
      deterministic sampled rows).  Exit code 0 iff ok.
  materialize GEN.json OUT.json --witness-id ID [--max-points N]
      Materialize a compact generator to WITNESS_FORMAT JSON.  Refuses
      M > max-points (default policy cap 200000) unless --max-points is raised
      explicitly; never pretends a compact generator is materialized.
  point GEN.json INDEX
      Print P(INDEX) as JSON list (direct mixed-radix decode).
  slice GEN.json START COUNT
      Stream COUNT points starting at START as JSONL.
  hash GEN.json [--full]
      Compute the canonical stream SHA-256 by streaming all points (--full),
      or print declared/sample hash metadata without the full scan.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import genlib as G  # noqa: E402


def _load_gen_with_factors(gen_path: str):
    gp = Path(gen_path).resolve()
    gen = G.load_json_file(gp)
    dims, sizes, factor_points = [], [], []
    for rec in gen.get("factors", []):
        pts, lrep = G.load_factor_points(rec, gp)
        dims.append(lrep["d"])
        sizes.append(lrep["M"])
        factor_points.append(pts)
    return gp, gen, dims, sizes, factor_points


def cmd_make_generator(args) -> int:
    out = Path(args.out).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    gen = G.make_generator_object(
        [Path(p) for p in args.factor],
        out_dir=out.parent,
        generator_id=args.id,
        notes=args.notes or "Round-2 compact generator built by lq-p3-w18 cli.py",
    )
    info = G.write_generator(gen, out)
    print(json.dumps({
        "generator_id": args.id,
        "path": str(out),
        "bytes": info["bytes"],
        "sha256": info["sha256"],
        "d": gen["d"],
        "M": gen["claimed_M"],
        "factor_witness_ids": [r["witness_id"] for r in gen["factors"]],
        "canonical_stream_sha256": gen["canonical_serialization"]["sha256"],
        "canonical_stream_sha256_status": gen["canonical_serialization"]["sha256_status"],
        "sample_digest_sha256": gen["canonical_serialization"]["sample_digest_sha256"],
        "beats_certified_baseline": gen["baseline"]["beats_certified_baseline"],
    }, separators=(",", ":")))
    return 0


def cmd_seed_to_witness(args) -> int:
    pts = G.load_seed_points(args.seed)
    d = len(pts[0])
    obj = {
        "witness_id": args.id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": {
            "pod": G.POD,
            "agent": G.AGENT,
            "method": f"converted unchanged from seed coordinate file {args.seed}",
        },
        "notes": f"seed sha256={G.sha256_file(args.seed)}",
    }
    raw = G.canonical_json_bytes(obj)
    out = Path(args.out).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(raw)
    print(json.dumps({
        "witness_id": args.id, "path": str(out), "bytes": len(raw),
        "sha256": G.sha256_bytes(raw), "d": d, "M": len(pts),
        "canonical_points_sha256": G.sha256_bytes(G.encode_points_raw(pts, d)),
    }, separators=(",", ":")))
    return 0


def cmd_info(args) -> int:
    gp, gen, dims, sizes, _ = _load_gen_with_factors(args.generator)
    out = {
        "path": str(gp),
        "file_sha256": G.sha256_file(gp),
        "generator_id": gen.get("generator_id"),
        "kind": gen.get("kind"),
        "schema_version": gen.get("schema_version"),
        "d": gen.get("d"),
        "claimed_M": gen.get("claimed_M"),
        "factor_dims": gen.get("factor_dims"),
        "factor_sizes": gen.get("factor_sizes"),
        "factors": [
            {"index": r.get("index"), "witness_id": r.get("witness_id"), "d": r.get("d"),
             "M": r.get("M"), "sha256": r.get("sha256"), "path": r.get("path")}
            for r in gen.get("factors", [])
        ],
        "computed_d": sum(dims),
        "computed_M": int(eval("*".join(str(s) for s in sizes))) if sizes else 1,
        "expansion": gen.get("expansion"),
        "coordinate_block_layout": gen.get("coordinate_block_layout"),
        "canonical_serialization": gen.get("canonical_serialization"),
        "factor_level_commitment_sha256": gen.get("factor_level_commitment_sha256"),
        "coordinate_range": gen.get("coordinate_range"),
        "baseline": G.baseline_exact_info(gen.get("claimed_M"), gen.get("d")),
        "materialization_policy": {
            "max_points": G.MATERIALIZATION_MAX_POINTS,
            "allowed": G.materialization_allowed(gen.get("claimed_M", 0)),
        },
    }
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0


def cmd_verify(args) -> int:
    full = None
    if args.full_stream:
        full = True
    elif args.sampled_stream:
        full = False
    rep = G.verify_generator(args.generator, full_stream=full, sample_count=args.sample_count)
    summary = {
        "path": rep["path"],
        "generator_id": rep.get("generator_id"),
        "ok": rep["ok"],
        "d": rep.get("d"),
        "claimed_M": rep.get("claimed_M"),
        "block_lemma_exact": rep.get("block_lemma", {}).get("ok"),
        "factor_certificates": [
            {"witness_id": f.get("witness_id"), "d": f.get("d"), "M": f.get("M"),
             "independent_exact": f.get("independent_exact")}
            for f in rep.get("factors", [])
        ],
        "serialization": rep.get("serialization"),
        "baseline": rep.get("baseline"),
        "failed_checks": [c for c in rep.get("checks", []) if not c["ok"]],
        "elapsed_s": rep.get("elapsed_s"),
    }
    print(json.dumps(summary, indent=1, sort_keys=True))
    if args.json_out:
        Path(args.json_out).write_bytes(G.canonical_json_bytes(rep))
    return 0 if rep["ok"] else 1


def cmd_verify_witness(args) -> int:
    rep = G.verify_materialized_witness(args.witness, sample_count=args.sample_count)
    print(json.dumps(rep, indent=1, sort_keys=True))
    if args.json_out:
        Path(args.json_out).write_bytes(G.canonical_json_bytes(rep))
    return 0 if rep["ok"] else 1


def cmd_materialize(args) -> int:
    cap = args.max_points
    if cap is None:
        cap = G.MATERIALIZATION_MAX_POINTS
    try:
        info = G.write_materialized_witness(
            args.generator, args.out, witness_id=args.witness_id, max_points=cap
        )
    except G.GenError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}))
        return 2
    print(json.dumps({"ok": True, **info}, separators=(",", ":")))
    return 0


def cmd_point(args) -> int:
    gp, gen, dims, sizes, factor_points = _load_gen_with_factors(args.generator)
    pt = G.point_at_index_from_factors(dims, factor_points, args.index)
    print(json.dumps(list(pt), separators=(",", ":")))
    return 0


def cmd_slice(args) -> int:
    gp, gen, dims, sizes, factor_points = _load_gen_with_factors(args.generator)
    M = gen["claimed_M"]
    for k, pt in enumerate(
        G.iter_generator_from_factors(dims, factor_points, args.start, args.start + args.count), start=args.start
    ):
        print(json.dumps({"index": k, "point": list(pt)}, separators=(",", ":")))
    return 0


def cmd_hash(args) -> int:
    gp, gen, dims, sizes, factor_points = _load_gen_with_factors(args.generator)
    M = gen["claimed_M"]
    d = gen["d"]
    if not args.full:
        out = {
            "path": str(gp),
            "d": d,
            "M": M,
            "declared_stream_sha256": gen.get("canonical_serialization", {}).get("sha256"),
            "declared_status": gen.get("canonical_serialization", {}).get("sha256_status"),
            "sample_digest_sha256": gen.get("canonical_serialization", {}).get("sample_digest_sha256"),
            "note": "pass --full to stream all M points and recompute the canonical stream SHA-256",
        }
        print(json.dumps(out, indent=1, sort_keys=True))
        return 0
    import hashlib
    h = hashlib.sha256()
    n = 0
    for pt in G.iter_generator_from_factors(dims, factor_points, 0, M):
        h.update(G.encode_point(pt, d))
        n += 1
    print(json.dumps({
        "path": str(gp), "d": d, "M": M, "streamed_points": n,
        "stream_bytes": n * d, "sha256": h.hexdigest(),
        "matches_declared": gen.get("canonical_serialization", {}).get("sha256") == h.hexdigest(),
    }, separators=(",", ":")))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="lq-p3-w18 compact generator CLI")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("make-generator")
    s.add_argument("--id", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--factor", action="append", required=True)
    s.add_argument("--notes", default="")
    s.set_defaults(func=cmd_make_generator)

    s = sub.add_parser("seed-to-witness")
    s.add_argument("--seed", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--id", required=True)
    s.set_defaults(func=cmd_seed_to_witness)

    s = sub.add_parser("info")
    s.add_argument("generator")
    s.set_defaults(func=cmd_info)

    s = sub.add_parser("verify")
    s.add_argument("generator")
    s.add_argument("--full-stream", action="store_true")
    s.add_argument("--sampled-stream", action="store_true")
    s.add_argument("--sample-count", type=int, default=G.DEFAULT_SAMPLE_COUNT)
    s.add_argument("--json-out", default=None)
    s.set_defaults(func=cmd_verify)

    s = sub.add_parser("verify-witness")
    s.add_argument("witness")
    s.add_argument("--sample-count", type=int, default=G.DEFAULT_SAMPLE_COUNT)
    s.add_argument("--json-out", default=None)
    s.set_defaults(func=cmd_verify_witness)

    s = sub.add_parser("materialize")
    s.add_argument("generator")
    s.add_argument("out")
    s.add_argument("--witness-id", required=True)
    s.add_argument("--max-points", type=int, default=None)
    s.set_defaults(func=cmd_materialize)

    s = sub.add_parser("point")
    s.add_argument("generator")
    s.add_argument("index", type=int)
    s.set_defaults(func=cmd_point)

    s = sub.add_parser("slice")
    s.add_argument("generator")
    s.add_argument("start", type=int)
    s.add_argument("count", type=int)
    s.set_defaults(func=cmd_slice)

    s = sub.add_parser("hash")
    s.add_argument("generator")
    s.add_argument("--full", action="store_true")
    s.set_defaults(func=cmd_hash)

    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
