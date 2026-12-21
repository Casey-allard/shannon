"""Enumerate exact 1-point relocation candidates and 1-for-2 exchange
candidates (remove one a in I, add two cells that become insertable) for the
d=7 M=3686 seed.  Captures exact counts and variance deltas."""
import json
import math
import os
import time

import numpy as np

import common

BASE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(BASE, "../../../../../seeds/d7_M3686.txt"))


def w_kernel_1d():
    """1-D values of W=K*K indexed by cyclic distance 0,1,2."""
    c = common.C1
    return np.array([1.0 + 2.0 * c * c, 2.0 * c, c * c], dtype=np.float64)


def W_tensor(vals):
    # product over coordinates of w[|v_i|] for v in {-2..2}^7
    import itertools
    out = []
    for v in itertools.product((-2, -1, 0, 1, 2), repeat=7):
        w = 1.0
        for t in v:
            w *= vals[abs(t)]
        out.append(w)
    return out


def main():
    t0 = time.perf_counter()
    pts = common.read_seed(SEED)
    M = len(pts)
    p7 = common.pow7()
    C, m, phi = common.reconstruct(pts)
    fl = common.flat_encode(pts)
    occ = np.zeros(common.NGRID, dtype=bool)
    occ[fl] = True
    theta = 7.0 / (1.0 + 2.0 * common.C1)
    print(f"M={M} theta7={theta:.15f} theta7^7={theta**7:.6f} threshold3904^{{1/7}}={3904**(1/7):.12f}")
    print(f"seed rate 3686^(1/7)={3686**(1/7):.12f}")
    print(f"Phi var seed={float(phi.var()):.12f} sum_sq={float(np.sum(phi.astype(np.float64)**2)):.6f}")

    # --- cells with m==1 that are not in I ---
    m1 = np.flatnonzero((m == 1) & (~occ))
    print("non-I cells with m==1:", len(m1))
    m1pts = common.decode_flat(m1)

    # identify the unique covering point a for each such cell
    # For each candidate cell x, the unique point is x - v with v in {-1,0,1}^7;
    # search via membership.
    offs_all = np.concatenate(common.OFFS, axis=0)  # (2187,7) arbitrary order
    # map cell -> point index in pts
    groups = {i: [] for i in range(M)}
    point_flat_to_idx = {int(f): i for i, f in enumerate(fl)}
    for t, xf in enumerate(m1.tolist()):
        x = m1pts[t]
        cand = ((x[None, :] - offs_all) % 7)
        cf = (cand * p7[None, :]).sum(axis=1)
        hits = [point_flat_to_idx[int(f)] for f in cf if int(f) in point_flat_to_idx]
        assert len(hits) == 1, (t, xf, len(hits))
        groups[hits[0]].append(int(xf))
    group_sizes = np.array([len(v) for v in groups.values()])
    print("groups S_a' sizes: total", len(m1), "nonzero a", int(np.sum(group_sizes > 0)),
          "max", int(group_sizes.max()))
    hist = np.bincount(group_sizes)
    print("group size hist:", {i: int(c) for i, c in enumerate(hist) if c})

    # --- check 1-for-2 independent pairs within each S_a' ---
    def conflict(x, y):
        diff = np.abs(x - y)
        cd = np.minimum(diff, 7 - diff)
        return bool(np.all(cd <= 1))

    exch = []
    for ai, cells in groups.items():
        if len(cells) < 2:
            continue
        dec = common.decode_flat(np.array(cells))
        L = len(cells)
        for i in range(L):
            for j in range(i + 1, L):
                if not conflict(dec[i], dec[j]):
                    exch.append({"a_flat": int(fl[ai]), "a_idx": int(ai),
                                 "x": dec[i].tolist(), "y": dec[j].tolist(),
                                 "xflat": int(cells[i]), "yflat": int(cells[j])})
    print("1-for-2 independent exchange pairs found:", len(exch))
    if exch:
        print("first 5:", exch[:5])

    # --- exact 1-point relocation variance deltas ---
    # G = W * 1_I = K * Phi, evaluated with 5^7 tensor weights
    vals = w_kernel_1d()
    offs5 = np.array(np.meshgrid(*[np.arange(-2, 3)] * 7, indexing="ij")).reshape(7, -1).T
    # weights
    wts = np.ones(len(offs5), dtype=np.float64)
    for j in range(7):
        wts *= vals[np.abs(offs5[:, j])]
    # For each unique a involved, compute G(a); for each candidate x compute G(x)
    # G = W * 1_I = K * Phi; query with the 3^7 kernel K applied to Phi.
    offsK = np.concatenate(common.OFFS, axis=0)
    wK = np.concatenate([np.full(len(common.OFFS[w]), common.C1 ** w)
                         for w in range(8)])

    def G_query(y):
        idx = (((y[None, :] + offsK) % 7) * p7[None, :]).sum(axis=1)
        return float(np.dot(wK, phi[idx]))
    # compute G(a) and G(x) only for relevant a and x
    rel = []
    # map cell -> covering ai
    cell_to_ai = {}
    for ai, cells in groups.items():
        for cf in cells:
            cell_to_ai[cf] = ai
    Ga = {}
    for ai in set(cell_to_ai.values()):
        Ga[ai] = G_query(pts[ai])
    # decode x from flat index
    W0 = float(np.prod([vals[0]] * 7))  # K*K at 0 = (1+2c1^2)^7
    F0 = float(np.sum(phi.astype(np.float64) ** 2))
    for cf in m1.tolist():
        ai = cell_to_ai[cf]
        x = common.decode_flat(np.array([cf]))[0]
        a = pts[ai]
        Gx = G_query(x)
        # W(x-a) = product over coords of w1d[cyclic distance]
        diff = (x - a) % 7
        cd = np.minimum(diff, 7 - diff).astype(int)  # entries 0 or 1 here (x in box(a))
        Wxa = float(np.prod(vals[cd]))
        dF = 2.0 * (Gx - Ga[ai]) + 2.0 * (W0 - Wxa)
        rel.append({"a_idx": int(ai), "a": a.tolist(), "x": x.tolist(), "xflat": int(cf),
                    "Gx": Gx, "Ga": Ga[ai], "W0": W0, "Wxa": Wxa, "delta_sum_sq": float(dF),
                    "delta_var": float(dF / common.NGRID)})
    rel.sort(key=lambda r: r["delta_sum_sq"])
    print(f"relocation candidates: {len(rel)}; best 10 delta_sum_sq:")
    for r in rel[:10]:
        print("  ", r["a"], "->", r["x"], "dF=", r["delta_sum_sq"], "dVar=", r["delta_var"])
    nneg = sum(1 for r in rel if r["delta_sum_sq"] < -1e-9)
    print("negative-variance relocation candidates:", nneg)
    worst = rel[-1] if rel else None
    if worst:
        print("worst relocation dF:", worst["delta_sum_sq"])

    # verify delta formula on best candidate by direct recompute of full Phi
    if rel:
        r = rel[0]
        newpts = pts.copy()
        # replace a_idx point
        newpts[r["a_idx"]] = np.array(r["x"], dtype=np.int64)
        # recompute Phi via reconstruct for check
        C2, m2, phi2 = common.reconstruct(newpts)
        F2 = float(np.sum(phi2.astype(np.float64) ** 2))
        print("direct recompute F2-F0:", F2 - F0, "formula dF:", r["delta_sum_sq"],
              "var_new:", float(phi2.var()))
        # exact conflict check of relocated set
        vd = common.verify_direct(newpts)
        print("relocated set direct verify:", vd)

    out = {
        "M": M, "theta7": theta, "theta7_pow7": theta ** 7,
        "rate": 3686 ** (1 / 7), "phi_var_seed": float(phi.var()),
        "phi_sum_sq_seed": F0,
        "nonI_m1_count": int(len(m1)),
        "groups_nonzero": int(np.sum(group_sizes > 0)),
        "groups_hist": {str(i): int(c) for i, c in enumerate(hist) if c},
        "exchange_pairs_count": len(exch), "exchange_pairs_first5": exch[:5],
        "relocation_candidates_count": len(rel),
        "relocation_negative_count": int(nneg),
        "relocation_best20": rel[:20],
        "relocation_worst": worst,
        "seconds": time.perf_counter() - t0,
    }
    with open(os.path.join(BASE, "moves_output.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print(f"seconds={time.perf_counter()-t0:.2f}")


if __name__ == "__main__":
    main()
