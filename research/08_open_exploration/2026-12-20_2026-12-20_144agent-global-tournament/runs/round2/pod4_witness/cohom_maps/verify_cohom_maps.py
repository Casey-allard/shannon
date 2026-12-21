#!/usr/bin/env python3
"""Independent exact verification of the four Vrana P4 co-homomorphism witness maps
for the P2-W04-CLOSEDWALK-FCC refutation (lead Round-2 reassignment).

Convention (Round-1 pod2 / Vrana order): G <= H iff there is a graph homomorphism
Gbar -> Hbar.  A map f: V(G) -> V(H) is such a homomorphism iff for every edge
{u,v} of Gbar the image pair {f(u), f(v)} is an edge of Hbar (in particular
f(u) != f(v) on every Gbar-edge; non-edges of Gbar impose no constraint).

All graph checks are exact discrete combinatorics on explicit edge sets.
We also recompute the P2-W04 corner values phi(G) from their definition with
float LP (numerical cross-check only) to confirm the four strict monotonicity
violations.
"""
from __future__ import annotations
import itertools, json
import numpy as np
from scipy.optimize import linprog


def path(n):
    return {frozenset((i, i + 1)) for i in range(n - 1)}


def cycle(n):
    return {frozenset((i, (i + 1) % n)) for i in range(n)}


def edgeless(n):
    return set()


def complement_edges(n, E):
    E = {frozenset(e) for e in E}
    return {frozenset((i, j)) for i, j in itertools.combinations(range(n), 2)
            if frozenset((i, j)) not in E}


def check_hom(nG, EG, nH, EH, f, label):
    """Check f is a homomorphism Gbar -> Hbar; return exact edge-by-edge record."""
    Gbar = complement_edges(nG, EG)
    Hbar = complement_edges(nH, EH)
    ok_map = (len(f) == nG and all(isinstance(x, int) and 0 <= x < nH for x in f))
    bad = []
    checked = []
    for e in sorted(Gbar, key=lambda s: tuple(sorted(s))):
        u, v = sorted(e)
        fu, fv = f[u], f[v]
        is_edge = (fu != fv) and (frozenset((fu, fv)) in Hbar)
        checked.append({"u": u, "v": v, "f(u)": fu, "f(v)": fv, "image_edge_in_Hbar": bool(is_edge)})
        if not is_edge:
            bad.append({"u": u, "v": v, "f(u)": fu, "f(v)": fv})
    return {
        "relation": label, "Gbar_edges": len(Gbar), "Hbar_edges": len(Hbar),
        "map_f": list(f), "map_range_ok": bool(ok_map),
        "all_Gbar_edges_map_to_Hbar_edges": bool(ok_map and not bad),
        "edges_checked": len(Gbar), "bad_images": bad,
        "edge_by_edge": checked,
    }


# ---------- numerical cross-check of P2-W04 corner values (float LP) ----------
def maximal_cliques(n, E):
    E = {frozenset(e) for e in E}
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if i != j and frozenset((i, j)) in E:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]


def closed_walk_weights(n, E, exp=2.23):
    A = np.zeros((n, n), dtype=np.int64)
    for e in E:
        u, v = tuple(e)
        A[u, v] = A[v, u] = 1
    N = A + np.eye(n, dtype=np.int64)
    c4 = np.diag(np.linalg.matrix_power(N, 4)).astype(np.int64)
    c5 = np.diag(np.linalg.matrix_power(N, 5)).astype(np.int64)
    w = (c4.astype(float) ** 3) * (c5.astype(float) ** (-exp))
    return w, c4, c5


def p2w04_phi(n, E):
    """Corner value phi(G)=1/max min_v w_v q_v as in Round-1 P2-W04 evaluator LP."""
    E = {frozenset(e) for e in E}
    w, c4, c5 = closed_walk_weights(n, E)
    cliques = maximal_cliques(n, E)
    mis = maximal_cliques(n, complement_edges(n, E))
    m = len(cliques)
    Nvar = m + n + 1
    c = np.zeros(Nvar)
    c[-1] = -1.0  # maximize t = c[-1] variable
    A_ub, b_ub = [], []
    row = np.zeros(Nvar); row[:m] = 1.0
    A_ub.append(row); b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar); row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row); b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar); row[m + v] = -float(w[v]); row[-1] = 1.0
        A_ub.append(row); b_ub.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = float(w[v])
        A_ub.append(row); b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    t = float(res.x[-1])
    return {"phi": 1.0 / t, "radius_t": t, "w": w.tolist(), "c4": c4.tolist(),
            "c5": c5.tolist(), "maximal_cliques": [list(x) for x in cliques],
            "maximal_independent_sets": [list(x) for x in mis]}


def main():
    graphs = {
        "P3": (3, path(3)), "C4": (4, cycle(4)), "P6": (6, path(6)),
        "C7": (7, cycle(7)), "Kbar_2": (2, edgeless(2)), "Kbar_3": (3, edgeless(3)),
    }
    specs = [
        ("P3 <= Kbar_2", "P3", "Kbar_2", [0, 0, 1]),
        ("C4 <= Kbar_2", "C4", "Kbar_2", [0, 0, 1, 1]),
        ("P6 <= Kbar_3", "P6", "Kbar_3", [0, 0, 2, 2, 1, 1]),
        ("P6 <= C7", "P6", "C7", [0, 0, 4, 4, 2, 2]),
    ]
    hom = []
    for label, g, h, f in specs:
        nG, EG = graphs[g]; nH, EH = graphs[h]
        rec = check_hom(nG, EG, nH, EH, f, label)
        rec["G"] = g; rec["H"] = h
        hom.append(rec)
        print(f"[MAP] {label}: map={f} edges_checked={rec['edges_checked']} pass={rec['all_Gbar_edges_map_to_Hbar_edges']}")

    vals = {name: p2w04_phi(n, E) for name, (n, E) in graphs.items()}
    phi = {k: v["phi"] for k, v in vals.items()}
    violations = [
        {"relation": "P3 <= Kbar_2", "required": "phi(P3) <= phi(Kbar_2)=2", "phi_G": phi["P3"], "phi_H": phi["Kbar_2"], "excess": phi["P3"] - phi["Kbar_2"]},
        {"relation": "C4 <= Kbar_2", "required": "phi(C4) <= phi(Kbar_2)=2", "phi_G": phi["C4"], "phi_H": phi["Kbar_2"], "excess": phi["C4"] - phi["Kbar_2"]},
        {"relation": "P6 <= Kbar_3", "required": "phi(P6) <= phi(Kbar_3)=3", "phi_G": phi["P6"], "phi_H": phi["Kbar_3"], "excess": phi["P6"] - phi["Kbar_3"]},
        {"relation": "P6 <= C7", "required": "phi(P6) <= phi(C7)", "phi_G": phi["P6"], "phi_H": phi["C7"], "excess": phi["P6"] - phi["C7"]},
    ]
    for v in violations:
        print(f"[PHI] {v['relation']}: phi(G)={v['phi_G']:.12f} phi(H)={v['phi_H']:.12f} excess={v['excess']:+.12f} violated={v['excess'] > 0}")
    out = {
        "agent": "pod4-witness",
        "purpose": "independent exact verification of the four Vrana P4 co-homomorphism witness maps for the P2-W04-CLOSEDWALK-FCC refutation",
        "order_convention": "G <= H iff exists graph homomorphism Gbar -> Hbar; map f: V(G)->V(H) must send every Gbar edge to an Hbar edge",
        "graphs": {k: {"n": n, "edges": [list(e) for e in sorted(E, key=lambda s: tuple(sorted(s)))]} for k, (n, E) in graphs.items()},
        "homomorphism_checks": hom,
        "all_four_maps_valid": all(r["all_Gbar_edges_map_to_Hbar_edges"] for r in hom),
        "p2w04_phi_recomputed_float": vals,
        "p2w04_phi_values": phi,
        "monotonicity_violations": violations,
        "all_four_violations_confirmed": all(v["excess"] > 0 for v in violations),
        "exactness_note": "Map verification is exact discrete combinatorics. phi values use float weights w_v=c4^3*c5^(-2.23) and HiGHS LP; they are a numerical cross-check of the published strict margins, not needed for the exact map verification."
    }
    print(json.dumps({"all_four_maps_valid": out["all_four_maps_valid"],
                      "all_four_violations_confirmed": out["all_four_violations_confirmed"],
                      "phi": phi}, indent=2))
    with open("output.json", "w") as fh:
        json.dump(out, fh, indent=2)
    return 0 if out["all_four_maps_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
