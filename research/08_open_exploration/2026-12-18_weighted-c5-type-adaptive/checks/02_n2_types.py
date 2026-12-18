#!/usr/bin/env python3
"""W-01 / 02: the n=2 type-refined fractional-Haemers table for C5.

For every 2-type P (15 counts) build the type class T_P^2, its induced graph
C5^{boxtimes 2}[T_P^2], and record

    N    = |T_P^2|,
    alpha = alpha(T_P^2)  (exhaustive, exact),
    H_f   = H_f^F(T_P^2)  = alpha  (squeeze: alpha <= H_f <= H^F <= alpha;
                              H^F <= alpha via the explicit fitting matrices
                              listed in the README),
    lambda(P) = Marton's value (0 for a clique support; log 2 for a
                              nonadjacent-pair support where C(P)=lambda(P)=log 2),
    b_2(P)    = (1/2) log H_f(P),
    gap       = lambda(P) - b_2(P),
    L1 to p*.

Run: python3 -B 02_n2_types.py   (stdlib only)
Output: results/02_n2_types.json
"""
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

PSTAR_RECORD = [0.7009033385133604, 0.013183724032965688,
                0.010227557944627553, 0.008450370846843754,
                0.26723500866220257]
CYCLIC_DIST = [[min((a - b) % 5, (b - a) % 5) for b in range(5)] for a in range(5)]


def cyc(a, b):
    return CYCLIC_DIST[a][b]


def words_of_type(counts):
    letters = []
    for i, c in enumerate(counts):
        letters += [i] * c
    return sorted(set(itertools.permutations(letters)))


def graph_of_words(words):
    N = len(words)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if all(cyc(words[i][t], words[j][t]) <= 1 for t in range(len(words[i]))):
                adj[i][j] = adj[j][i] = True
    return adj


def alpha_exact(adj):
    N = len(adj)
    nb = [0] * N
    for i in range(N):
        for j in range(N):
            if adj[i][j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v), size)
        rec(cand & ~(1 << v) & ~nb[v], size + 1)

    rec((1 << N) - 1, 0)
    return best


def main():
    types = [tuple(c) for c in itertools.product(range(3), repeat=5) if sum(c) == 2]
    assert len(types) == 15
    rows = []
    for counts in types:
        words = words_of_type(counts)
        adj = graph_of_words(words)
        N = len(words)
        a = alpha_exact(adj)
        support = [i for i, c in enumerate(counts) if c > 0]
        # clique test on the support (C5 has no triangles; support has size <=2)
        support_clique = all(cyc(support[i], support[j]) <= 1
                             for i in range(len(support)) for j in range(i + 1, len(support)))
        support_indep = all(cyc(support[i], support[j]) > 1
                            for i in range(len(support)) for j in range(i + 1, len(support)))
        if support_clique:
            lam = 0.0
            lam_exact = "0"
            cap_note = "clique support, C=0"
        elif support_indep and len(support) == 2:
            lam = math.log(2.0)
            lam_exact = "log 2"
            cap_note = "nonedge-pair support, C=H(P)=log 2=lambda"
        else:
            raise RuntimeError(("unexpected n=2 support", counts, support))
        Hf = float(a)  # squeeze in the README
        b2 = 0.5 * math.log(Hf)
        l1 = sum(abs(counts[i] / 2.0 - PSTAR_RECORD[i]) for i in range(5))
        rows.append({
            "counts": list(counts),
            "N": N,
            "alpha": a,
            "H_f": Hf,
            "lambda": lam,
            "lambda_exact": lam_exact,
            "b2": b2,
            "gap_lambda_minus_b2": lam - b2,
            "L1_to_pstar": l1,
            "support_clique": support_clique,
            "support_independent_pair": bool(support_indep and len(support) == 2),
            "capacity_note": cap_note,
        })

    rows.sort(key=lambda r: (r["lambda"], r["L1_to_pstar"]))
    nearest = min(rows, key=lambda r: r["L1_to_pstar"])
    out = {
        "n": 2,
        "num_types": len(rows),
        "pstar_record": PSTAR_RECORD,
        "nearest_type": nearest["counts"],
        "nearest_L1": nearest["L1_to_pstar"],
        "nearest_lambda": nearest["lambda"],
        "nearest_H_f": nearest["H_f"],
        "nearest_b2": nearest["b2"],
        "n2_equality_count": sum(1 for r in rows if abs(r["gap_lambda_minus_b2"]) < 1e-13),
        "n2_strict_deficit_count": sum(1 for r in rows if r["gap_lambda_minus_b2"] > 1e-13),
        "rows": rows,
    }
    with open(OUT / "02_n2_types.json", "w") as f:
        json.dump(out, f, indent=1)
    for r in rows:
        print(r["counts"], "N", r["N"], "alpha", r["alpha"],
              "lambda %.6f" % r["lambda"], "b2 %.6f" % r["b2"],
              "gap %.6f" % r["gap_lambda_minus_b2"], "L1 %.4f" % r["L1_to_pstar"])
    print("nearest", nearest["counts"], "L1", nearest["L1_to_pstar"])
    print("wrote", OUT / "02_n2_types.json")


if __name__ == "__main__":
    main()
