#!/usr/bin/env python3
"""Phase 5 / w4: search pairs G,H for large alpha(G boxtimes H)/(rho2_upper(G) rho2_upper(H))."""
from __future__ import annotations
import itertools, json, pathlib, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "03_pair_search.json"
PREV = ROOT / "outputs" / "02_candidate_alpha_squares.json"


def complement(A):
    n = A.shape[0]
    return (np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A).astype(int)


def strong(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
            - np.eye(nA * nB, dtype=int)).astype(int)


def cycle(n):
    A = np.zeros((n, n), dtype=int); idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1; A[idx, (idx - 1) % n] = 1
    return A


def petersen():
    V = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(V); A = np.zeros((n, n), dtype=int)
    for a in range(n):
        for b in range(a + 1, n):
            if len(set(V[a]) & set(V[b])) == 0: A[a, b] = A[b, a] = 1
    return A


def mycielski(A):
    n = A.shape[0]; m = 2 * n + 1; B = np.zeros((m, m), dtype=int)
    B[:n, :n] = A; B[n:2 * n, :n] = A; B[:n, n:2 * n] = A
    B[2 * n, n:2 * n] = 1; B[n:2 * n, 2 * n] = 1
    return B


def rook3():
    V = [(i, j) for i in range(3) for j in range(3)]
    A = np.zeros((9, 9), dtype=int)
    for a in range(9):
        for b in range(a + 1, 9):
            if V[a][0] == V[b][0] or V[a][1] == V[b][1]: A[a, b] = A[b, a] = 1
    return A


def alpha_milp(A, time_limit=25.0):
    n = A.shape[0]
    rows = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(rows), n), dtype=float)
    for r, (i, j) in enumerate(rows):
        M[r, i] = 1.0; M[r, j] = 1.0
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(rows))),
               options={"mip_rel_gap": 0.0, "time_limit": time_limit})
    if res.status == 0 and res.x is not None:
        x = res.x; vals = [i for i in range(n) if x[i] > 0.5]
        ok = all(A[i, j] == 0 for i in vals for j in vals if i != j)
        return {"status": int(res.status), "value": int(round(-res.fun)), "seconds": time.time() - t0,
                "witness_independent": bool(ok)}
    return {"status": int(res.status), "value": None, "seconds": time.time() - t0, "message": str(res.message)}


def main():
    with open(PREV) as f:
        prev = json.load(f)
    graphs = {}
    graphs["C5"] = cycle(5)
    graphs["C7"] = cycle(7)
    graphs["C7bar"] = complement(cycle(7))
    graphs["C9"] = cycle(9)
    graphs["Petersen"] = petersen()
    G = mycielski(cycle(5))
    graphs["Groetzsch"] = G
    graphs["Groetzsch_complement"] = complement(G)
    graphs["Paley9_rook3"] = rook3()
    graphs["C11"] = cycle(11)

    rho_ub = {}
    label = {}
    for name, A in graphs.items():
        rec = prev["graphs"].get(name)
        if name == "C5":
            rho_ub[name], label[name] = 2.0, "exact_rational"
        elif name == "C7":
            rho_ub[name], label[name] = 3.0, "exact_rational"
        elif rec and rec["alpha_G"]["value"] is not None and abs(rec["theta_G"]["value"] - rec["alpha_G"]["value"]) < 1e-5:
            rho_ub[name], label[name] = float(rec["alpha_G"]["value"]), "theta=alpha"
        elif rec and rec["theta_G"]["value"] is not None:
            rho_ub[name], label[name] = float(rec["theta_G"]["value"]), "theta_upper_only"
        else:
            rho_ub[name], label[name] = None, "missing"

    names = list(graphs)
    out = {"pairs": {}, "notes": "MILP exact alpha(G boxtimes H) with time limit 25s; rho2 upper labels from script 02."}
    for ia in range(len(names)):
        for ib in range(ia, len(names)):
            a, b = names[ia], names[ib]
            A, B = graphs[a], graphs[b]
            if A.shape[0] * B.shape[0] > 121:
                continue
            print("pair", a, b, A.shape[0] * B.shape[0], flush=True)
            P = strong(A, B)
            res = alpha_milp(P, time_limit=25.0)
            ra, rb = rho_ub[a], rho_ub[b]
            rat = None
            if res["value"] is not None and ra and rb:
                rat = res["value"] / (ra * rb)
            key = f"{a} x {b}"
            out["pairs"][key] = {"nG": int(A.shape[0]), "nH": int(B.shape[0]),
                                 "n_product": int(P.shape[0]), "alpha_product": res,
                                 "rho_upper_G": ra, "rho_upper_H": rb,
                                 "rho_label_G": label[a], "rho_label_H": label[b],
                                 "ratio_lower": rat}
            print(key, "alpha", res["value"], "ratio", rat, flush=True)
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
