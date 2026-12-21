#!/usr/bin/env python3
"""Standalone exact zero-conflict verifier for independent sets in C7^{boxtimes d}.

Arithmetic is exact integer arithmetic only.  Pair-conflict test is reduced to
bit masks: for each coordinate j and value a, B[j][a] is the bit mask of vertices
whose j-th coordinate equals a.  For a vertex u, the vertices that are equal or
adjacent to u in every coordinate are exactly

    AND_j ( B[j][u_j-1] | B[j][u_j] | B[j][u_j+1] )

so u is isolated in the conflict graph iff that mask contains only u itself.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path


def parse_file(path: Path, d: int):
    verts = []
    bad = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != d:
            bad.append({"line": lineno, "reason": "wrong_arity", "raw": raw[:120]})
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            bad.append({"line": lineno, "reason": "non_integer", "raw": raw[:120]})
            continue
        verts.append((lineno, v))
    return verts, bad


def verify(path: Path, d: int) -> dict:
    raw_verts, bad = parse_file(path, d)
    N = 7 ** d
    out_of_range = [{"line": ln, "v": list(v)} for ln, v in raw_verts
                    if any(x < 0 or x >= 7 for x in v)]
    good = [(ln, v) for ln, v in raw_verts if all(0 <= x < 7 for x in v)]
    seen = {}
    duplicates = []
    uniq = []
    for ln, v in good:
        if v in seen:
            duplicates.append({"line": ln, "first_line": seen[v], "v": list(v)})
        else:
            seen[v] = ln
            uniq.append(v)
    M = len(uniq)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    conflicts = []
    total_conf_pair = 0
    for i, u in enumerate(uniq):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        total_conf_pair += c
        if c and len(conflicts) < 20:
            j = (mask & -mask).bit_length() - 1
            conflicts.append({"u": list(u), "v": list(uniq[j]),
                              "diff_mod7": [(uniq[j][k] - u[k]) % 7 for k in range(d)],
                              "degree_in_conflict_graph": c})
    total_conf_pair //= 2
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    ok = (not bad and not out_of_range and not duplicates and total_conf_pair == 0
          and M > 0 and all(len(set(v)) >= 0 for v in uniq))
    return {
        "file": str(path), "sha256": sha, "d": d, "space_size": N,
        "parsed_lines": len(raw_verts), "unique_vertices": M,
        "duplicates_count": len(duplicates), "duplicates_first": duplicates[:10],
        "wrong_arity_or_parse": bad[:10], "out_of_range_count": len(out_of_range),
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs": total_conf_pair,
        "conflicts_first": conflicts,
        "rate_per_coordinate": (M ** (1.0 / d)) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(ok),
    }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--file", required=True)
    ap.add_argument("--json-out")
    args = ap.parse_args(argv)
    res = verify(Path(args.file), args.d)
    text = json.dumps(res, indent=2, sort_keys=True)
    if args.json_out:
        Path(args.json_out).write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if res["pass_zero_conflicts_unique_in_range"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
