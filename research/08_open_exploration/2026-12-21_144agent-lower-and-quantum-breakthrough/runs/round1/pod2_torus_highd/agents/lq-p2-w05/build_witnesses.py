#!/usr/bin/env python3
"""Build exact rational torus witnesses (WITNESS_FORMAT.md) from HNF lattice blocks.

All point coordinates are exact `fractions.Fraction` values converted to
reduced "p/q" (or integer) strings in [0, 7/2).  No floating point is used.

Lattice block format (matching the assignment's integer-exact formulation):
  B is an integer d x d matrix with |det B| = M; C = adj(B);
  R = { C z mod M : z in Z^d } is a subgroup of (Z/MZ)^d of order M;
  centers are x = (7/(2M)) * r for r in R.
Packing condition: for every nonzero r in R,
  max_i min(r_i, M-r_i) * 7 >= 2*M.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
TOOLS = HERE.parents[1] / "tools"
sys.path.insert(0, str(TOOLS))
import pod2_exact  # noqa: E402

POD = "pod2_torus_highd"
AGENT = "lq-p2-w05"


def det_int(mat):
    n = len(mat)
    if n == 0:
        return 1
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    total = 0
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in mat[1:]]
        total += ((-1) ** j) * mat[0][j] * det_int(minor)
    return total


def cofactor(mat, i, j):
    n = len(mat)
    minor = [[mat[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
    return ((-1) ** (i + j)) * det_int(minor)


def adjugate(mat):
    n = len(mat)
    return [[cofactor(mat, j, i) for j in range(n)] for i in range(n)]


def subgroup_from_columns(cols, M, d):
    S = {tuple([0] * d)}
    for col in cols:
        col = tuple(x % M for x in col)
        g = M
        for x in col:
            g = math.gcd(g, x)
        order = M // g
        if order == 1:
            continue
        new = set()
        for v in S:
            cur = v
            for _ in range(order):
                new.add(cur)
                cur = tuple((cur[k] + col[k]) % M for k in range(d))
        S = new
    return S


def frac_str(x: Fraction) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def block_from_matrix(name, B, method, source_method):
    d = len(B)
    M = abs(det_int(B))
    assert det_int(B) == M, (name, det_int(B), M)
    C = adjugate(B)
    # exact check B*C = M*I (or with sign handled: det positive for our blocks)
    for i in range(d):
        for j in range(d):
            val = sum(B[i][k] * C[k][j] for k in range(d))
            assert val == (det_int(B) if i == j else 0), (name, i, j, val)
    cols = [[C[i][j] for i in range(d)] for j in range(d)]
    R = subgroup_from_columns(cols, M, d)
    assert len(R) == M, (name, len(R), M)
    worst = M
    for r in R:
        if not any(r):
            continue
        mx = max(min(x, M - x) for x in r)
        worst = min(worst, mx)
    assert 7 * worst >= 2 * M, (name, worst, M)
    pts = []
    for r in sorted(R):
        pts.append(tuple(Fraction(7 * x, 2 * M) for x in r))
    assert len(set(pts)) == M
    return {
        "name": name,
        "d": d,
        "M": M,
        "B": B,
        "C": C,
        "R": R,
        "worst_minmax": worst,
        "min_twoM_worst": 2 * worst,  # comparison quantity: 7*worst >= 2*M
        "points": pts,
        "method": method,
        "source_method": source_method,
    }


def write_witness(path, witness_id, d, points, method, notes):
    obj = {
        "witness_id": witness_id,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points),
        "points": [[frac_str(x) for x in pt] for pt in points],
        "source": {"pod": POD, "agent": AGENT, "method": method},
        "notes": notes,
    }
    path.write_text(json.dumps(obj, separators=(",", ":"), sort_keys=False))
    return witness_id


def direct_product(blocks):
    """Cartesian product of block point lists; concatenated coordinates."""
    lists = [b["points"] for b in blocks]
    out = []
    for combo in itertools.product(*lists):
        out.append(tuple(x for pt in combo for x in pt))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(HERE / "witnesses"))
    ap.add_argument("--include-d9", action="store_true",
                    help="also materialize the d=9 M=33075 product witness (~few MB)")
    ap.add_argument("--include-d12", action="store_true",
                    help="also materialize the d=12 M=1157625 product witness (very large; slow to verify)")
    args = ap.parse_args()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    # Verified exact lattice blocks.  d=1: 3 points on circle; d=2: max 10;
    # d=3: exhaustive max 31; d=4: exhaustive max 105.
    B1 = [[3]]
    B2 = [[1, 3], [0, 10]]
    B3 = [[1, 0, 3], [0, 1, 9], [0, 0, 31]]
    B4 = [[1, 0, 0, 3], [0, 1, 0, 10], [0, 0, 1, 30], [0, 0, 0, 105]]
    blocks = {
        "d1": block_from_matrix(
            "d1_M3", B1,
            "exact continuous-torus lattice block from HNF B=[[3]] (d=1 max M=3)",
            "HNF lattice block, exact integer adjugate"),
        "d2": block_from_matrix(
            "d2_M10", B2,
            "exact continuous-torus lattice block from HNF B=[[1,3],[0,10]] (d=2 exhaustive max M=10)",
            "HNF lattice block, exact integer adjugate"),
        "d3": block_from_matrix(
            "d3_M31", B3,
            "exact continuous-torus lattice block from HNF B=[[1,0,3],[0,1,9],[0,0,31]]; exhaustive d=3 HNF max M=31",
            "HNF lattice block, exact integer adjugate"),
        "d4": block_from_matrix(
            "d4_M105", B4,
            "exact continuous-torus lattice block from HNF B=[[1,0,0,3],[0,1,0,10],[0,0,1,30],[0,0,0,105]]; exhaustive d=4 HNF max M=105",
            "HNF lattice block, exact integer adjugate"),
    }

    records = []

    def emit(tag, witness_id, d, points, method, notes, points_info=None):
        path = outdir / f"{tag}.json"
        write_witness(path, witness_id, d, points, method, notes)
        rec = {
            "tag": tag,
            "witness_id": witness_id,
            "path": str(path.relative_to(CAMPAIGN)),
            "d": d,
            "claimed_M": len(points),
            "method": method,
            "notes": notes,
            "sha256": pod2_exact.sha256_file(path),
            "bytes": path.stat().st_size,
            "bound": pod2_exact.check_bound(len(points), d),
        }
        records.append(rec)
        print(f"wrote {path.name}: d={d} M={len(points)} bytes={rec['bytes']} sha256={rec['sha256'][:16]}")

    # Original lattice block witnesses.
    for key, tag, wid in [
        ("d1", "block_d1_M3", "pod2-w05-d1-M3-lattice-v1"),
        ("d2", "block_d2_M10", "pod2-w05-d2-M10-lattice-v1"),
        ("d3", "block_d3_M31", "pod2-w05-d3-M31-lattice-v1"),
        ("d4", "block_d4_M105", "pod2-w05-d4-M105-lattice-v1"),
    ]:
        b = blocks[key]
        emit(tag, wid, b["d"], b["points"], b["method"],
             f"HNF B={b['B']}; C=adj(B)={b['C']}; worst_r=max_i min(r_i,M-r_i)={b['worst_minmax']} "
             f"(packing iff 7*worst_r >= 2M); exact rational coordinates 7*r/(2M).")

    # Direct products (independent Cartesian sums).
    product_specs = [
        ("d5_M315", "pod2-w05-d5-M315-product-v1", ["d4", "d1"],
         "Direct product d4(M=105) x d1(M=3)"),
        ("d5_M310", "pod2-w05-d5-M310-product-v1", ["d3", "d2"],
         "Direct product d3(M=31) x d2(M=10)"),
        ("d6_M1050", "pod2-w05-d6-M1050-product-v1", ["d4", "d2"],
         "Direct product d4(M=105) x d2(M=10)"),
        ("d6_M961", "pod2-w05-d6-M961-product-v1", ["d3", "d3"],
         "Direct product d3(M=31) x d3(M=31)"),
        ("d7_M3255", "pod2-w05-d7-M3255-product-v1", ["d4", "d3"],
         "Direct product d4(M=105) x d3(M=31)"),
        ("d8_M11025", "pod2-w05-d8-M11025-product-v1", ["d4", "d4"],
         "Direct product d4(M=105) x d4(M=105)"),
    ]
    large_specs = [
        ("d9_M33075", "pod2-w05-d9-M33075-product-v1", ["d4", "d4", "d1"],
         "Direct product d4(M=105) x d4(M=105) x d1(M=3)", "--include-d9"),
        ("d12_M1157625", "pod2-w05-d12-M1157625-product-v1", ["d4", "d4", "d4"],
         "Direct product d4(M=105) x d4(M=105) x d4(M=105)", "--include-d12"),
    ]
    if not args.include_d9:
        large_specs = [s for s in large_specs if s[4] != "--include-d9"]
    if not args.include_d12:
        large_specs = [s for s in large_specs if s[4] != "--include-d12"]

    for tag, wid, keys, desc in product_specs + [(s[0], s[1], s[2], s[3]) for s in large_specs]:
        bs = [blocks[k] for k in keys]
        d = sum(b["d"] for b in bs)
        M = 1
        for b in bs:
            M *= b["M"]
        pts = direct_product(bs)
        assert len(pts) == M and len(set(pts)) == M
        emit(tag, wid, d, pts,
             "exact direct product (Cartesian sum) of verified rational torus blocks; "
             + desc,
             f"factors: {desc}; exact rational point coordinates; "
             "cyclic L_inf distance >= 1 in every block implies >= 1 in the sum.")

    summary = {
        "agent": AGENT,
        "pod": POD,
        "blocks": {
            k: {"d": b["d"], "M": b["M"], "B": b["B"], "C": b["C"],
                "worst_minmax": b["worst_minmax"],
                "packing_inequality_7worst_ge_2M": 7 * b["worst_minmax"] >= 2 * b["M"]}
            for k, b in blocks.items()
        },
        "witnesses": records,
    }
    (HERE / "witness_manifest.json").write_text(json.dumps(summary, indent=1))
    print("wrote witness_manifest.json", len(records), "witnesses")


if __name__ == "__main__":
    main()
