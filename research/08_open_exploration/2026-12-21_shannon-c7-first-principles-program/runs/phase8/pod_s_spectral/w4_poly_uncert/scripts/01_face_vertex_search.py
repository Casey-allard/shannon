#!/usr/bin/env python3
r"""Phase 8 / w4: face-polytope vertex/entropy/collision search at u1.

P_n = {p>=0,sum p=1, hat p(xi)=0 for xi in B^n\{0}}, B={0,+-1,+-2}.
Extreme points have support <=5^n; entropy minimum of concave H is at a vertex.
Samples LP vertices and runs concave Frank-Wolfe minimization.
"""
from __future__ import annotations
import itertools, json, math, pathlib, time
import numpy as np
from scipy.optimize import linprog

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_face_vertex_search.json"
P = 7
B = [0, 1, 2, 5, 6]


def build(n):
    X = list(itertools.product(range(P), repeat=n))
    Xi = list(itertools.product(B, repeat=n))
    A = []; b = []
    for xi in Xi:
        dots = np.array([sum(xi[i] * x[i] for i in range(n)) % P for x in X])
        ang = 2 * math.pi * dots / P
        A.append(np.cos(ang)); b.append(1.0 if all(t == 0 for t in xi) else 0.0)
        A.append(np.sin(ang)); b.append(0.0)
    return X, np.array(A), np.array(b)


def ent(p):
    nz = p[p > 1e-14]
    return float(-np.sum(nz * np.log(nz)))


def main():
    out = {"target_per_n": (2 / 3) * math.log(7)}
    for n, ntrials in ((2, 60), (3, 40)):
        t0 = time.time()
        X, A, b = build(n); N = len(X)
        rng = np.random.default_rng(20261221 + n)
        rows = []
        for t in range(ntrials):
            c = rng.standard_normal(N)
            res = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
            if res.status != 0:
                continue
            p = np.maximum(res.x, 0); p /= p.sum()
            if np.max(np.abs(A @ p - b)) > 1e-6:
                continue
            rows.append({"H": ent(p), "collision": float(p @ p),
                         "support": int((p > 1e-9).sum())})
        # concave entropy minimization from starts (includes p_H for n=3 and uniform)
        starts = [np.ones(N) / N]
        if n == 3:
            idxH = [i for i, x in enumerate(X) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
            pH = np.zeros(N); pH[idxH] = 1 / 49; starts.append(pH)
        for _ in range(2):
            c = rng.standard_normal(N)
            r = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
            if r.status == 0:
                q = np.maximum(r.x, 0); q /= q.sum(); starts.append(q)
        fw_best = None; fw_rows = []
        for p in starts:
            p = p.copy()
            for it in range(15):
                H = ent(p); coll = float(p @ p)
                if fw_best is None or H < fw_best["H"]:
                    fw_best = {"H": H, "collision": coll, "support": int((p > 1e-9).sum())}
                g = 1 + np.log(np.maximum(p, 1e-300))
                r = linprog(g, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
                if r.status != 0:
                    break
                q = np.maximum(r.x, 0); q /= q.sum()
                if ent(q) >= H - 1e-9:
                    break
                p = q
            fw_rows.append({"final_H": ent(p), "final_collision": float(p @ p)})
        out[f"n{n}"] = {
            "N": N, "trials": len(rows),
            "min_H": min(r["H"] for r in rows),
            "max_collision": max(r["collision"] for r in rows),
            "min_support": min(r["support"] for r in rows),
            "max_support": max(r["support"] for r in rows),
            "target_H": (2 / 3) * n * math.log(7),
            "target_collision": 7 ** (-2 * n / 3),
            "FrankWolfe": {"best": fw_best, "rows": fw_rows},
            "wall_seconds": time.time() - t0,
        }
        print("n", n, out[f"n{n}"]["min_H"], out[f"n{n}"]["max_collision"], flush=True)
    out["known_exact"] = {
        "n1_p1_H": 1.5276377847952858, "n1_p1_collision": 0.23085100810568696,
        "n2_p2_H": 2.8465342631413355, "n2_p2_collision": 0.0631731563098496,
        "n3_pH_H": math.log(49), "n3_pH_collision": 1 / 49,
        "n3_target_H": 2 * math.log(7), "n3_target_collision": 7 ** -2,
        "equality": "n3 p_H attains H=H2=(2/3)*3*log7 exactly",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in out if k.startswith("n") or k == "known_exact"}, indent=2)[:2000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
