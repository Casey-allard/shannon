#!/usr/bin/env python3
"""Verify Phase-1 systematic-form witnesses and summarise residuals."""
import json, os, sys, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from systematic_search import all_box_vectors, bad_mask, P

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")


def load_last_json(path):
    with open(path) as fh:
        lines = [l for l in fh if l.strip().startswith("{")]
    return json.loads(lines[-1])


def verify_B(B, L, m):
    """Return number of nonzero u in B_L with uB in B_m (should be 0)."""
    B = np.array(B, dtype=np.int32)
    U = all_box_vectors(L)
    V = (U.astype(np.int32) @ B) % P
    return int(bad_mask(V).sum())


def main():
    summary = {"witnesses": {}, "residuals": {}}
    cases = [("sys_m4_L6_n10.json", 4, 6, 10),
             ("sys_m5_L7_n12.json", 5, 7, 12),
             ("sys_m5_L8_n13_seed1.json", 5, 8, 13)]
    for fn, m, L, n in cases:
        path = os.path.join(OUT, fn)
        if not os.path.exists(path):
            continue
        d = load_last_json(path)
        B = d["B"]
        r = verify_B(B, L, m)
        summary["witnesses"].setdefault(f"m{m}_L{L}_n{n}", {})
        summary["witnesses"][f"m{m}_L{L}_n{n}"] = {
            "m": m, "L": L, "n": n, "verify_bad_u_count": r,
            "B": B,
        }
        if r == 0:
            # construct the generator matrix G = [I_L | B] (L x n)
            G = np.zeros((L, n), dtype=np.int32)
            for i in range(L):
                G[i, i] = 1
                G[i, L:] = B[i]
            summary["witnesses"][f"m{m}_L{L}_n{n}"]["G"] = G.tolist()
            summary["witnesses"][f"m{m}_L{L}_n{n}"]["size"] = P ** L
    # best n=13 residual (genuine R=8 state)
    p = os.path.join(OUT, "sys_m5_L8_n13_pen2_seed12.txt")
    if os.path.exists(p):
        d = load_last_json(p)
        B = np.array(d["B"], dtype=np.int32)
        U = all_box_vectors(8)
        V = (U @ B) % P
        mask = bad_mask(V)
        bad = U[mask]
        summary["residuals"]["m5_L8_n13_best"] = {
            "verify_bad_u_count": int(mask.sum()),
            "bad_u": bad.tolist(), "B": B.tolist(),
        }
        with open(os.path.join(OUT, "best_m5_L8_R8.json"), "w") as fh:
            json.dump(summary["residuals"]["m5_L8_n13_best"], fh, indent=1)
    # m=7 residual summaries
    for s in (1, 2):
        p = os.path.join(OUT, f"sys_m7_L11_n18_seed{s}.txt")
        if os.path.exists(p):
            d = load_last_json(p)
            summary["residuals"][f"m7_L11_n18_seed{s}"] = {
                "verify_bad_u_count": d.get("verify_R"),
                "best_R": d.get("best_R"), "iters": d.get("iters")}
    # exhaustive radius-2 (coset) check for m=2,L=3
    D3 = np.array(list(itertools.product(range(-2, 3), repeat=3)), dtype=np.int32)
    nz = D3[~np.all(D3 == 0, axis=1)]
    found = None
    for vals in itertools.product(range(7), repeat=6):
        B = np.array(vals, dtype=np.int32).reshape(3, 2)
        V = (nz @ B) % 7
        Vc = np.where(V > 3, V - 7, V)
        if not np.all((Vc >= -2) & (Vc <= 2), axis=1).any():
            found = B.tolist()
            break
    summary["coset_radius2_m2_L3"] = {
        "universe": len(nz), "all_3x2_matrices_checked": 7 ** 6,
        "exists_B_mapping_D3_minus0_outside_D2": found is not None,
        "found": found,
    }
    # affine line check in F_7^2 / F_7^3 for D_n = {-2..2}^n
    line_results = {}
    for n in (2, 3):
        seen = set()
        avoiding = []
        for a in itertools.product(range(7), repeat=n):
            if all(x == 0 for x in a):
                continue
            k = next(i for i, x in enumerate(a) if x != 0)
            inv = pow(a[k], -1, 7)
            v = tuple((x * inv) % 7 for x in a)
            if v in seen:
                continue
            seen.add(v)
            if all(any((t * x) % 7 not in {0, 1, 2, 5, 6} for x in v)
                   for t in range(1, 7)):
                avoiding.append(v)
        line_results[str(n)] = {"num_lines": len(seen),
                                "avoiding_D_lines": avoiding}
    summary["affine_lines"] = line_results

    with open(os.path.join(OUT, "phase1_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print("witnesses:")
    for k, v in summary["witnesses"].items():
        print(k, "bad_u", v["verify_bad_u_count"], "size", v.get("size"))
    print("residuals:", {k: v.get("verify_bad_u_count") for k, v in summary["residuals"].items()})
    print("radius2 coset m2 L3:", summary["coset_radius2_m2_L3"]["exists_B_mapping_D3_minus0_outside_D2"])
    print("affine lines avoiding D:", {k: (v["num_lines"], len(v["avoiding_D_lines"]))
                                        for k, v in summary["affine_lines"].items()})


if __name__ == "__main__":
    main()
