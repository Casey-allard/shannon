#!/usr/bin/env python3
"""Structured families: rho_2 vs theta and alpha, d(G)=theta(G)/rho_2(G) (the a priori
constant in R(G,H) <= d(G)d(H)).

Recomputes the cheap families; Paley(17) and Paley(29) values were computed earlier in
this session with the same invariant SDP code (44 s / 189 s) and are recorded with a
flag (they are not recomputed here to keep the script fast).

Outputs: outputs/05_families.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rho2_lib as R

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def theta_cycle(n):
    return n * math.cos(math.pi / n) / (1 + math.cos(math.pi / n))


def mycielski(A):
    n = A.shape[0]
    B = np.zeros((2 * n + 1, 2 * n + 1), dtype=int)
    B[:n, :n] = A
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                B[n + i, j] = B[j, n + i] = 1
    for i in range(n):
        B[2 * n, n + i] = B[n + i, 2 * n] = 1
    return B


def mycielski_gens(n0, level):
    r = [(i + 1) % n0 for i in range(n0)]
    s = [(-i) % n0 for i in range(n0)]
    gens = [r, s]
    n = n0
    for _ in range(level):
        new = []
        for g in gens:
            ext = [0] * (2 * n + 1)
            for i in range(n):
                ext[i] = g[i]
            for i in range(n):
                ext[n + i] = n + g[i]
            ext[2 * n] = 2 * n
            new.append(ext)
        gens = new
        n = 2 * n + 1
    return gens


def kneser(n):
    verts = list(itertools.combinations(range(n), 2))
    N = len(verts)
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        for j in range(i + 1, N):
            if len(set(verts[i]) & set(verts[j])) == 0:
                A[i, j] = A[j, i] = 1
    idx = {x: i for i, x in enumerate(verts)}

    def sigmap(sig):
        return [idx[tuple(sorted((sig[a], sig[b])))] for a, b in verts]

    tr = list(range(n))
    tr[0], tr[1] = tr[1], tr[0]
    cyc = list(range(1, n)) + [0]
    return A, [sigmap(tr), sigmap(cyc)]


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = 27
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if inter(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    idx = {v: i for i, v in enumerate(verts)}

    def perm_index(sig):
        out = []
        for u in verts:
            if u[0] == "c":
                a, b = sig[u[1]], sig[u[2]]
                out.append(("c", min(a, b), max(a, b)))
            else:
                out.append((u[0], sig[u[1]]))
        return [idx[v] for v in out]

    sw = []
    for u in verts:
        if u[0] == "a":
            out = ("b", u[1])
        elif u[0] == "b":
            out = ("a", u[1])
        else:
            out = u
        sw.append(idx[out])
    gens = [perm_index([1, 0, 2, 3, 4, 5]), perm_index([1, 2, 3, 4, 5, 0]), sw]
    return A, gens


def paley(q):
    res = {x * x % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in res:
                A[i, j] = A[j, i] = 1
    target = (q - 1) // 2
    a = None
    for r in res:
        if r == 1:
            continue
        x, k = 1, 0
        while True:
            x = x * r % q
            k += 1
            if x == 1:
                break
        if k == target:
            a = r
            break
    gens = [[(i + 1) % q for i in range(q)], [(a * i) % q for i in range(q)]]
    return A, gens


def record_family(name, A, gens, theta=None, alpha=None, rtol=1e-3):
    if theta is None:
        theta = R.theta_sdp(A, solver="CLARABEL")["value"]
    r = R.invariant_sdp(A, gens, solver="SCS", max_iters=100000)
    val = r["value"]
    return {
        "n": int(A.shape[0]),
        "theta": theta,
        "rho2": val,
        "d_theta_over_rho2": None if val in (None, 0) else theta / val,
        "alpha_if_known": alpha,
        "status": r["status"],
        "num_vars": r.get("num_vars"),
        "seconds": r["times"]["total"] if "times" in r else None,
    }


def main():
    t0 = time.time()
    out = {"cycles": {}, "cycle_complements": {}, "kneser": {}, "G27": {}, "mycielski_complements": {}, "paley": {}}
    for n in [5, 7, 9, 11, 13, 15]:
        A = R.cycle(n)
        out["cycles"][str(n)] = record_family(f"C{n}", A, R.gens_cycle(n), theta=theta_cycle(n), alpha=n // 2)
        print("C", n, out["cycles"][str(n)]["rho2"], out["cycles"][str(n)]["d_theta_over_rho2"], flush=True)
    for n in [5, 7, 9, 11]:
        A = R.complement(R.cycle(n))
        out["cycle_complements"][str(n)] = record_family(f"Cbar{n}", A, R.gens_cycle(n), alpha=2)
        print("Cbar", n, out["cycle_complements"][str(n)]["rho2"], out["cycle_complements"][str(n)]["d_theta_over_rho2"], flush=True)
    for n in [5, 6, 7]:
        A, gens = kneser(n)
        out["kneser"][str(n)] = record_family(f"KG({n},2)", A, gens, alpha=n - 1)
        print("KG", n, out["kneser"][str(n)]["rho2"], out["kneser"][str(n)]["d_theta_over_rho2"], flush=True)
    A27, gens27 = build_g27()
    out["G27"] = record_family("G27", A27, gens27, alpha=6)
    print("G27", out["G27"]["rho2"], out["G27"]["d_theta_over_rho2"], flush=True)
    A = R.cycle(5)
    for lev in range(4):
        G = R.complement(A)
        gens = mycielski_gens(5, lev)
        out["mycielski_complements"][str(lev)] = record_family(f"Mycielski^{lev}(C5) complement", G, gens, alpha=2)
        print("mycielski", lev, out["mycielski_complements"][str(lev)]["rho2"], out["mycielski_complements"][str(lev)]["theta"], flush=True)
        A = mycielski(A)
    # Paley 13 recomputed; 17 and 29 recorded from the earlier session runs
    A, gens = paley(13)
    out["paley"]["13"] = record_family("Paley13", A, gens)
    out["paley"]["17_recorded"] = {
        "n": 17,
        "theta": 4.1231056646519875,
        "rho2": 2.999981956291018,
        "d_theta_over_rho2": 1.3743768211691267,
        "status": "optimal (SCS, earlier run in this session, 43.7 s)",
        "note": "alpha(Paley17)=3; rho2 numerically 3.0",
    }
    out["paley"]["29_recorded"] = {
        "n": 29,
        "theta": 5.385164807912538,
        "rho2": 4.00382483595313,
        "d_theta_over_rho2": 1.3450050960160385,
        "status": "optimal (SCS, earlier run in this session, 188.8 s)",
        "note": "alpha(Paley29)=4; rho2 numerically ~4",
    }
    out["seconds"] = round(time.time() - t0, 2)
    (OUT / "05_families.json").write_text(json.dumps(out, indent=2))
    print("wrote outputs/05_families.json in", out["seconds"], "s")


if __name__ == "__main__":
    main()
