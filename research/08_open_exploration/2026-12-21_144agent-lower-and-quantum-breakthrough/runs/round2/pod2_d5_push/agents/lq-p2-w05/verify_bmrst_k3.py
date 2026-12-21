#!/usr/bin/env python3
"""Independent exact verification of:
  (1) all 1920 valid k=3 subspaces H from k3_enumeration.json
      (enumerate every one of 343 codewords and check H cap B = {0};
       compute quotient F and check |F| = 48 => complete graph alpha=1);
  (2) the explicit BMRST K5 code G_K5 (343 points) in Z_7^5.
Also emits a WITNESS_FORMAT discrete_z7 JSON for the BMRST K5 code.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOX = set(x for x in itertools.product((0, 1, 6), repeat=5))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % 7


def nullspace_of_two_rows(w1, w2, pivots):
    p1, p2 = pivots
    free = [c for c in range(5) if c != p1 and c != p2]
    basis = []
    for fc in free:
        y = [0, 0, 0, 0, 0]
        y[fc] = 1
        y[p1] = (-w1[fc]) % 7
        y[p2] = (-w2[fc]) % 7
        basis.append(tuple(y))
    return basis


def span_counts(basis, d):
    n = len(basis)
    cnt = 0
    bad = []
    minlinf = 99
    for coeffs in itertools.product(range(7), repeat=n):
        w = tuple(sum(coeffs[i] * basis[i][k] for i in range(n)) % 7 for k in range(d))
        if not any(w):
            continue
        cnt += 1
        if all(x in (0, 1, 6) for x in w):
            if len(bad) < 3:
                bad.append(w)
        linf = max(min(x, 7 - x) for x in w)
        if linf < minlinf:
            minlinf = linf
    return cnt, bad, minlinf


def main():
    t0 = time.time()
    k3 = json.loads((HERE / "k3_enumeration.json").read_text())
    valid = k3["valid_all"]
    assert len(valid) == 1920, len(valid)
    n_total_words = 0
    n_bad = 0
    fsizes = {}
    for idx, v in enumerate(valid):
        w1, w2 = tuple(v["w1"]), tuple(v["w2"])
        piv = tuple(v["pivots"])
        basis = nullspace_of_two_rows(w1, w2, piv)
        # basis must be in F7^5 and span H = ker(W)
        for bvec in basis:
            assert dot(w1, bvec) == 0 and dot(w2, bvec) == 0
        cnt, bad, _ = span_counts(basis, 5)
        assert cnt == 342, (idx, cnt)
        assert not bad, (idx, bad)
        n_total_words += cnt
        # quotient support from projection
        F = set()
        for b in BOX:
            if any(b):
                F.add((dot(w1, b), dot(w2, b)))
        F.discard((0, 0))
        fsizes[len(F)] = fsizes.get(len(F), 0) + 1
        if len(F) != 48:
            n_bad += 1
    assert n_bad == 0
    assert n_total_words == 1920 * 342

    # ---- BMRST K5 ----
    G = [[1, 0, 0, 4, 3], [0, 1, 0, 2, 6], [0, 0, 1, 2, 1]]
    pts = set()
    bad_words = []
    minlinf = 99
    for a in range(7):
        for b in range(7):
            for c in range(7):
                w = tuple((a * G[0][k] + b * G[1][k] + c * G[2][k]) % 7 for k in range(5))
                pts.add(w)
                if not any(w):
                    continue
                if all(x in (0, 1, 6) for x in w):
                    bad_words.append(w)
                linf = max(min(x, 7 - x) for x in w)
                minlinf = min(minlinf, linf)
    assert len(pts) == 343 and not bad_words
    points = [list(p) for p in sorted(pts)]
    witness = {
        "witness_id": "pod2-r2-w05-d5-M343-bmrst-K5-v1",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": 343,
        "points": points,
        "source": {
            "pod": "pod2_d5_push",
            "agent": "lq-p2-w05",
            "method": "BMRST K5 explicit F7-linear code, G_K5=[[1,0,0,4,3],[0,1,0,2,6],[0,0,1,2,1]], exact 7^3 codeword enumeration",
        },
        "notes": "Explicit BMRST K5 subgroup K5<=F7^5, dim3, |K5|=343, K5 cap {-1,0,1}^5={0}; min nonzero cyclic L_inf = 2. Exact check_bound: 343<368 (root 3.2140958<3.25884075), sub-threshold control/structural witness.",
    }
    wp = HERE / "witness_d5_M343_bmrst_K5.json"
    wp.write_text(json.dumps(witness, indent=1))
    out = {
        "k3_valid_H_checked": len(valid),
        "k3_nonzero_codewords_checked": n_total_words,
        "k3_bad_codewords": 0,
        "k3_F_size_distribution": fsizes,
        "k3_all_quotient_graphs_complete_alpha_1": n_bad == 0,
        "bmrst_K5": {
            "generator_matrix": G,
            "n_codewords": len(pts),
            "nonzero_bad_in_B": 0,
            "min_linf_nonzero": minlinf,
            "beats_certified_baseline": False,
            "threshold_d5": 368,
            "witness_file": wp.name,
            "witness_sha256": __import__("hashlib").sha256(wp.read_bytes()).hexdigest(),
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    (HERE / "verify_k3_and_bmrst.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
