#!/usr/bin/env python3
"""Pod 4 lead: consolidated standalone exact verification of staged high-d witness records.

Recomputes, from explicit coordinates only:
  * exact zero-conflict / uniqueness / range / arity checks for every staged witness;
  * reproducibility of the materialized d=8 M=12143 lift from read-only repository sources;
  * sha256 hashes and rates M^(1/d).
Exact integer arithmetic throughout (bitmasks).  Bytecode-free, CPU-only.
"""
from __future__ import annotations
import hashlib, json, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD = HERE.parent
DATA = POD / "data"
ROOT = POD.parents[5]  # .../shannon
assert (ROOT / "ShannonC7").is_dir(), ROOT

RECORDS = [
    ("d4_seed_108", 4, "seed_d4_108.txt"),
    ("d5_seed_367", 5, "seed_d5_367.txt"),
    ("d6_seed_1109", 6, "seed_d6_1109.txt"),
    ("d6_stage25_1118", 6, "d6_stage25_1118.txt"),
    ("d6_stage25_1118_cycle2", 6, "d6_stage25_1118_cycle2.txt"),
    ("d7_seed_3686", 7, "seed_d7_3686.txt"),
    ("d7_witstrike_3670", 7, "d7_WIT_STRIKE3_3670_coords.txt"),
    ("d8_stage21_12143", 8, "d8_stage21_12143.txt"),
    ("d8_venn_12119", 8, "d8_venn_12119.txt"),
    ("d8_witstrike_12111", 8, "d8_WIT_STRIKE3_12111_coords.txt"),
    ("d8_quotient_10633", 8, "d8_quotient_10633.txt"),
    ("d8_chiral_10290", 8, "d8_chiral_10290.txt"),
    ("d8_top5404_9996", 8, "d8_top5404_9996.txt"),
    ("d8_func_9009", 8, "d8_func_9009.txt"),
    ("d8_func_probe_8060", 8, "d8_func_probe_8060.txt"),
]


def parse_coords(path: Path, d: int):
    verts, bad = [], 0
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != d:
            bad += 1
            continue
        v = tuple(int(x) for x in parts)
        verts.append(v)
    return verts, bad


def verify_file(path: Path, d: int) -> dict:
    verts, bad = parse_coords(path, d)
    oor = sum(1 for v in verts if any(x < 0 or x >= 7 for x in v))
    good = [v for v in verts if all(0 <= x < 7 for x in v)]
    uniq = list(dict.fromkeys(good))
    dup = len(good) - len(uniq)
    M = len(uniq)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    conf = 0
    first = None
    for i, u in enumerate(uniq):
        m = full
        for j in range(d):
            x = u[j]
            m &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        m &= ~(1 << i)
        c = m.bit_count()
        conf += c
        if c and first is None:
            k = (m & -m).bit_length() - 1
            first = [list(u), list(uniq[k])]
    conf //= 2
    return {
        "file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "d": d, "parsed": len(verts), "bad_arity": bad, "out_of_range": oor,
        "unique": M, "duplicates": dup, "conflicting_pairs": conf,
        "first_conflict": first, "pairs_checked": M * (M - 1) // 2,
        "rate": round(M ** (1.0 / d), 12), "pass": bool(M > 0 and bad == 0 and oor == 0 and dup == 0 and conf == 0),
    }


def parse_trie7_lean(path: Path, name: str):
    txt = path.read_text(encoding="utf-8")
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Trie7\s+5\s*:=\s*", txt)
    if not m:
        raise ValueError(name)
    toks = re.findall(r"\.n|\.l|\.e|\(|\)", txt[m.end():])
    idx = 0

    def node(depth):
        nonlocal idx
        t = toks[idx]
        if t == "(":
            idx += 1
            r = node(depth)
            assert toks[idx] == ")"
            idx += 1
            return r
        if t == ".e":
            idx += 1
            return []
        if t == ".l":
            idx += 1
            return [()]
        if t == ".n":
            idx += 1
            out = []
            for dd in range(7):
                for tail in node(depth - 1):
                    out.append((dd,) + tail)
            return out
        raise ValueError(t)

    return node(5)


def reproduce_12143() -> dict:
    lean = ROOT / "ShannonC7" / "TandonDataLower.lean"
    cat = ROOT / "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
    tb = sorted(parse_trie7_lean(lean, "tB5"))
    tp = sorted(parse_trie7_lean(lean, "tPH5"))
    tv = sorted(parse_trie7_lean(lean, "tXV5"))
    tx = sorted(parse_trie7_lean(lean, "tX05"))
    th = sorted(parse_trie7_lean(lean, "tXH5"))
    tpv = sorted(parse_trie7_lean(lean, "tPV5"))
    fib = {0: tb, 1: tp, 2: sorted(set(tv) | set(tx)), 3: th, 4: tpv}
    catj = json.loads(cat.read_text(encoding="utf-8"))
    lifted = []
    for h, u in catj["vertices"]:
        for v in fib[(2 * int(h)) % 5]:
            lifted.append(tuple(int(x) for x in u) + tuple(v))
    text = "\n".join(" ".join(map(str, v)) for v in lifted) + "\n"
    staged = (DATA / "d8_stage21_12143.txt").read_text(encoding="utf-8")
    staged_body = "\n".join(l for l in staged.splitlines() if not l.startswith("#")).strip()
    return {
        "base_fiber_counts": [len(fib[h]) for h in range(5)],
        "catalyst_vertices": len(catj["vertices"]),
        "h_counts_reported": catj.get("h_counts"),
        "lifted": len(lifted),
        "unique": len(set(lifted)),
        "sha256_regenerated_body": hashlib.sha256((text).encode()).hexdigest(),
        "match_staged_body": staged_body == text.strip(),
        "reported_lift_formula": catj.get("baseR5_lift_formula"),
    }


def main():
    rows = []
    for name, d, fn in RECORDS:
        r = verify_file(DATA / fn, d)
        r["name"] = name
        rows.append(r)
    out = {
        "agent": "pod4-witness (Pod 4 lead)",
        "records": rows,
        "all_staged_pass": all(r["pass"] for r in rows),
        "reproduce_12143": reproduce_12143(),
        "notes": "Exact integer bitmask verifier: for each vertex u, AND_j (B[j][u_j-1]|B[j][u_j]|B[j][u_j+1]) minus self must be empty. No floats in independence checks.",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
