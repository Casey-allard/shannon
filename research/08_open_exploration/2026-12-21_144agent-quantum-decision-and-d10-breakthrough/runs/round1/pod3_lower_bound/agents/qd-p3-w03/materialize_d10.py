#!/usr/bin/env python3
"""Materialise the maximum-weight length-2 outer code over the public BPZ/baseR5
seven-symbol d=5 alphabet and verify it by the exact block lemma.

Outer code (q=7 non-binary, length 2) found by exact MILP maximum-weight clique
in bpz_alphabet.py:
    C = {(B,B),(N,H),(A,V),(D,H),(H,N),(H,A),(V,D)}
Weight  sum |F_u||F_v| = 134753.
Inner alphabet: the seven independent sets F_B..F_V of Z7^5 (sizes
B=359,N=322,A=19,D=26,O=8,H=8,V=8), read-only source base_gadget.json of prior
worker lq-p3-w08 (decoded public repository baseR5_data.json).

W = union over (u,v) in C of F_u x F_v  subset Z7^10 (first factor, second factor).

Exact independence: every F_u independent; for every two distinct codewords one
coordinate has cross-independent symbols (checked by z7lib exact grids).
Also writes a standalone witness JSON (discrete_z7, d=10) in this directory.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_d10.py
"""
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import z7lib as Z

HERE = Path(__file__).resolve().parent
BLOOM = HERE.parents[5] / "2026-12-21_144agent-lower-and-quantum-breakthrough"
W08 = BLOOM / "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w08"
BASE = W08 / "base_gadget.json"

BLOCKS = [("B", "B"), ("N", "H"), ("A", "V"), ("D", "H"),
          ("H", "N"), ("H", "A"), ("V", "D")]


def main():
    t0 = time.time()
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    labels = ["B", "N", "A", "D", "O", "H", "V"]
    sizes = {k: len(fam[k]) for k in labels}
    grids = {k: Z.as_grid(fam[k]) for k in labels}
    dil = {k: Z.dilate(grids[k]) for k in labels}
    indep = {k: Z.independent(fam[k]) for k in labels}
    assert all(indep.values()), indep
    assert sizes == {"B": 359, "N": 322, "A": 19, "D": 26, "O": 8, "H": 8, "V": 8}, sizes

    def compat(a, b):
        return a != b and bool(not np.any(dil[a] & grids[b]))

    comp = {(a, b): compat(a, b) for a in labels for b in labels}

    # exact block-lemma checks
    factor_ok = {}
    for name, u, v in [(f"{u}x{v}", u, v) for u, v in BLOCKS]:
        assert indep[u] and indep[v]
        factor_ok[name] = True
    pair_checks = []
    for i in range(len(BLOCKS)):
        for j in range(i + 1, len(BLOCKS)):
            u, v = BLOCKS[i]
            u2, v2 = BLOCKS[j]
            ok1 = comp[(u, u2)]
            ok2 = comp[(v, v2)]
            assert ok1 or ok2, (BLOCKS[i], BLOCKS[j])
            pair_checks.append({"block1": list(BLOCKS[i]), "block2": list(BLOCKS[j]),
                                "separated_first": bool(ok1),
                                "separated_second": bool(ok2)})
    # weights and size
    weights = [sizes[u] * sizes[v] for u, v in BLOCKS]
    M = sum(weights)
    assert M == 134753, M

    # materialise points (10-tuples)
    pts = []
    block_sizes = {}
    for u, v in BLOCKS:
        s = 0
        for a in fam[u]:
            for b in fam[v]:
                pts.append(a + b)
                s += 1
        block_sizes[f"{u}x{v}"] = s
    print("materialised", len(pts), "points in", round(time.time() - t0, 2), "s")
    assert len(pts) == M
    pset = set(pts)
    assert len(pset) == M, (len(pset), M)
    # every coordinate in 0..6
    assert min(min(p) for p in pts) >= 0 and max(max(p) for p in pts) <= 6

    # (optional lightweight) direct spot-check of pairwise independence on a
    # deterministic sample using independent cyclic distance comparisons.
    def conf10(p, q):
        return all(min((p[i] - q[i]) % 7, (q[i] - p[i]) % 7) <= 1 for i in range(10))

    rng = np.random.default_rng(20261221)
    sample_pairs = 4000
    viol = 0
    for _ in range(sample_pairs):
        i, j = rng.integers(0, M, size=2)
        if i != j and conf10(pts[int(i)], pts[int(j)]):
            viol += 1
    assert viol == 0, viol
    print("random direct cyclic spot checks:", sample_pairs, "violations", viol)

    pts_sorted = sorted(pts)
    witness_id = "qd-p3-w03-discrete-d10-M134753-v1"
    wit = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": M,
        "points": [list(p) for p in pts_sorted],
        "representation": "materialized_outer_code_blocks",
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w03",
            "method": ("q=7 length-2 non-binary outer code over the public BPZ/baseR5 "
                       "seven-family d=5 alphabet; blocks BxB,NxH,AxV,DxH,HxN,HxA,VxD; "
                       "exact MILP max-weight-clique optimum 134753 (recovery of prior BPZ q2 d10)"),
        },
        "notes": ("Non-binary (q=7) length-2 outer code over the public BPZ/baseR5 "
                  "seven-family d=5 alphabet; recovers prior BPZ q2 d10 size 134753, "
                  "not a new record and still below the certified baseline threshold 135093. "
                  "blocks " + json.dumps([list(b) for b in BLOCKS])),
    }
    wpath = HERE / f"{witness_id}.json"
    # compact deterministic JSON (sorted points)
    ws = json.dumps(wit, separators=(",", ":"))
    wpath.write_text(ws + "\n")
    sha = hashlib.sha256((ws + "\n").encode()).hexdigest()

    # 10-d exact independence via the independent verifier is run separately;
    # here also do a second own exact check on the block structure already done.

    out = {
        "witness_id": witness_id,
        "witness_file": wpath.name,
        "witness_sha256": sha,
        "d": 10,
        "M": M,
        "blocks": [{"first": u, "second": v, "first_size": sizes[u],
                    "second_size": sizes[v], "weight": sizes[u] * sizes[v],
                    "materialized": block_sizes[f"{u}x{v}"]} for (u, v) in BLOCKS],
        "weights": weights,
        "sum_weights": M,
        "alphabet_sizes": sizes,
        "alphabet_independent": indep,
        "compatible_pairs": [[a, b] for a in labels for b in labels if comp[(a, b)]],
        "block_pair_checks": pair_checks,
        "n_block_pairs": len(pair_checks),
        "random_direct_cyclic_spot_checks": {"pairs": sample_pairs, "violations": viol},
        "baseline": {
            "B": "3.2588407547461085",
            "threshold_d10": 135093,
            "beats_baseline": False,
            "shortfall_to_threshold": 135093 - M,
            "M_minus_prior_seed_134705": M - 134705,
            "root_float": float(M) ** 0.1,
            "note": "M=134753 recovers prior BPZ d10 (w08) and is < 134705+388; not a new record.",
        },
        "provenance": {
            "source_families": str(BASE),
            "source_file_sha256": hashlib.sha256(BASE.read_bytes()).hexdigest(),
            "inner_alphabet": "seven independent sets F_B..F_V of Z7^5 from public baseR5_data.json (decoded by prior lq-p3-w08)",
            "outer_code_optimizer": "bpz_alphabet.py exact MILP max-weight clique (status 0 Optimal) = 134753",
        },
        "limitations": [
            "Exact ceiling 134753 holds only for length-2 outer codes over this fixed 7-family alphabet (49 ordered symbol pairs); it is NOT a global bound for Z7^10.",
            "No witness >134753 was found; no baseline beat; M=134753 is a recovery of prior BPZ d10 q2.",
        ],
    }
    (HERE / "materialize_d10.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", wpath.name, "sha256", sha)
    print("M =", M, "blocks", BLOCKS, "weights", weights)
    print("beats_baseline False; shortfall to 135093:", 135093 - M)


if __name__ == "__main__":
    main()
