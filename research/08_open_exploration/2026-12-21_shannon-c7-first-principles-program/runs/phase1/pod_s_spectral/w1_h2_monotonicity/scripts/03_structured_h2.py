"""03_structured_h2.py -- H2 tests on structured graphs (up to 10 vertices for
pair enumeration; extended named table up to 15 vertices), plus checks of
induced-subgraph / surjective-homomorphism monotonicity.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import os
import time

import numpy as np

import rho2lib as r

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
TOL = 1e-4


def alpha_bruteforce(A):
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        if mask.bit_count() <= best:
            continue
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best


def mycielski(A):
    n = A.shape[0]
    N = 2 * n + 1
    B = np.zeros((N, N), dtype=int)
    B[:n, :n] = A
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                B[i, n + j] = B[n + j, i] = 1
    for j in range(n):
        B[n + j, 2 * n] = B[2 * n, n + j] = 1
    return B


def paley(p):
    squares = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in squares:
                A[i, j] = A[j, i] = 1
    return A


def main():
    base = {
        "C5": r.cycle(5), "C5bar": r.complement(r.cycle(5)),
        "C7": r.cycle(7), "C7bar": r.complement(r.cycle(7)),
        "C8": r.cycle(8), "C9": r.cycle(9), "C10": r.cycle(10),
        "P6": r.path(6), "P7": r.path(7), "P8": r.path(8),
        "Petersen": r.kneser(5, 2),
    }
    extended = {
        "Grotzsch_MycielskiC5": mycielski(r.cycle(5)),
        "Paley13": paley(13),
        "C9bar": r.complement(r.cycle(9)),
        "C10bar": r.complement(r.cycle(10)),
        "C11bar": r.complement(r.cycle(11)),
        "KG62": r.kneser(6, 2),
    }
    out = {"definition": "rho_2: basis independent subsets |S|<=2, M>=0, mu_empty=1",
           "rho2": {}, "H2_pairs_up_to_10": {}, "surjective_hom_pairs": {},
           "extended_rho2": {}}
    # base table
    for name, A in base.items():
        st, val, det = r.rho2(A, return_details=True)
        a = alpha_bruteforce(A)
        out["rho2"][name] = {
            "n": int(A.shape[0]), "edges": int(A.sum() // 2), "alpha": a,
            "rho2": val, "status": st, "rho2_minus_alpha": None if val is None else val - a,
            "solvers": {"CLARABEL": {"status": st, "value": val}},
        }
        print(f"{name:10s} n={A.shape[0]:2d} alpha={a} rho2={val}", flush=True)

    # H2 over all ordered pairs of base graphs
    names = list(base.keys())
    tested = 0
    violations = []
    pairs = []
    for i, gi in enumerate(names):
        for j, gh in enumerate(names):
            if i == j:
                continue
            # cohom order: G <=_c H iff hom(Gbar -> Hbar)
            if r.hom_exists(r.complement(base[gi]), r.complement(base[gh])):
                tested += 1
                rg = out["rho2"][gi]["rho2"]
                rh = out["rho2"][gh]["rho2"]
                margin = None if (rg is None or rh is None) else rh - rg
                pairs.append({"G": gi, "H": gh, "rhoG": rg, "rhoH": rh, "margin": margin})
                if margin is not None and margin < -TOL:
                    violations.append({"G": gi, "H": gh, "rhoG": rg, "rhoH": rh,
                                       "margin": margin, "adjG": base[gi].tolist(), "adjH": base[gh].tolist()})
    out["H2_pairs_up_to_10"] = {
        "n_graphs": len(names), "pairs_tested": tested,
        "violations": violations, "holds": len(violations) == 0,
        "comparable_pairs": pairs,
        "min_margin": min((p["margin"] for p in pairs if p["margin"] is not None), default=None),
    }
    print("H2 structured pairs tested:", tested, "violations:", len(violations))

    # surjective graph homomorphisms G -> H: alpha monotone decreasing => expect rho2(G)>=rho2(H)
    surj_tested = 0
    surj_violations = []
    surj_pairs = []
    for gi in names:
        for gh in names:
            if gi == gh:
                continue
            phi = r.hom_map(base[gi], base[gh])
            if phi is None:
                continue
            if len(set(phi)) == base[gh].shape[0]:  # surjective
                surj_tested += 1
                rg = out["rho2"][gi]["rho2"]
                rh = out["rho2"][gh]["rho2"]
                margin = rg - rh
                surj_pairs.append({"G": gi, "H": gh, "phi": phi, "rhoG": rg, "rhoH": rh, "margin": margin})
                if margin is not None and margin < -TOL:
                    surj_violations.append({"G": gi, "H": gh, "phi": phi, "rhoG": rg, "rhoH": rh})
    out["surjective_hom_pairs"] = {
        "pairs_tested": surj_tested, "violations": surj_violations,
        "holds": len(surj_violations) == 0, "pairs": surj_pairs,
    }
    print("surjective hom pairs tested:", surj_tested, "violations:", len(surj_violations))

    # extended named table (rho2 only; alpha via brute force if n<=15)
    for name, A in extended.items():
        t = time.time()
        st, val, det = r.rho2(A, return_details=True)
        a = alpha_bruteforce(A)
        out["extended_rho2"][name] = {
            "n": int(A.shape[0]), "edges": int(A.sum() // 2), "alpha": a,
            "rho2": val, "status": st, "rho2_minus_alpha": None if val is None else val - a,
            "elapsed_s": round(time.time() - t, 2),
        }
        print(f"{name:22s} n={A.shape[0]:2d} alpha={a} rho2={val} ({time.time()-t:.1f}s)", flush=True)

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "03_structured_h2.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "03_structured_h2.json"))


if __name__ == "__main__":
    main()
