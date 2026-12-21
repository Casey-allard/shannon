"""Search operations: exact one-point relocation scan, exchange scan,
greedy insertion of newly insertable cells, and witness persistence."""
import hashlib
import json
import os

import numpy as np

import common6
from state6 import ALL_OFFS, P7, N


def scan_relocations(state):
    """Return dict with candidate cells x (non-I, m(x)=1), unique owner a,
    groups and exact variance deltas dSumSq."""
    m = state.m
    occ = state.occ
    M = state.M
    m1 = np.flatnonzero((m == 1) & (~occ))
    L = len(m1)
    c = common6.C1
    w1d = np.array([1.0 + 2.0 * c * c, 2.0 * c, c * c], dtype=np.float64)
    W0 = float(w1d[0] ** 6)
    if L == 0:
        return {"L": 0, "m1": m1, "x": np.zeros((0, 6), dtype=np.int64),
                "owner": np.zeros(0, dtype=np.int64), "delta": np.zeros(0),
                "groups": {}, "Gx": np.zeros(0), "Ga": np.zeros(0),
                "Wxa": np.zeros(0), "W0": W0}
    xpts = common6.decode_flat(m1)
    cand = ((xpts[:, None, :] - ALL_OFFS[None, :, :]) % 7)
    cf = (cand * P7[None, None, :]).sum(axis=2)
    hits = state.flat_to_idx[cf]
    cnt = (hits >= 0).sum(axis=1)
    assert bool(np.all(cnt == 1)), f"bad owner counts: {cnt[cnt != 1][:10]}"
    owners = hits.max(axis=1).astype(np.int64)
    ca = state.pts[owners]
    Gx = state.G[m1]
    af = common6.flat_encode(ca)
    Ga = state.G[af]
    diff = (xpts - ca) % 7
    cd = np.minimum(diff, 7 - diff).astype(int)
    Wxa = np.ones(L, dtype=np.float64)
    for j in range(6):
        Wxa *= w1d[cd[:, j]]
    delta = 2.0 * (Gx - Ga) + 2.0 * (W0 - Wxa)
    groups = {}
    for i in range(L):
        groups.setdefault(int(owners[i]), []).append(int(m1[i]))
    return {"L": L, "m1": m1, "x": xpts, "owner": owners, "delta": delta,
            "groups": groups, "Gx": Gx, "Ga": Ga, "Wxa": Wxa, "W0": W0}


def find_exchanges(groups, state):
    """Check all pairs in every S_a' for non-conflicting pairs."""
    exch = []
    for a, cells in groups.items():
        if len(cells) < 2:
            continue
        dec = common6.decode_flat(np.array(cells))
        for i in range(len(cells)):
            for j in range(i + 1, len(cells)):
                diff = np.abs(dec[i] - dec[j])
                cd = np.minimum(diff, 7 - diff)
                if not bool(np.all(cd <= 1)):
                    exch.append({"a_idx": int(a), "a": state.pts[a].tolist(),
                                 "x": dec[i].tolist(), "y": dec[j].tolist(),
                                 "xflat": int(cells[i]), "yflat": int(cells[j])})
    return exch


def add_insertables(state, max_add=10000):
    """Greedily add all currently insertable cells (m==0)."""
    added = []
    while len(added) < max_add:
        zeros = np.flatnonzero(state.m == 0)
        if len(zeros) == 0:
            break
        progressed = False
        for z in zeros.tolist():
            if state.m[z] == 0:
                p = common6.decode_flat(np.array([z]))[0]
                state.add_point(p)
                added.append(int(z))
                progressed = True
                if len(added) >= max_add:
                    break
        if not progressed:
            break
    return added


def verify_and_save(state, out_dir, tag, best_tracker=None, notes=""):
    pts = state.pts[:state.M].copy()
    vd = common6.verify_direct(pts)
    vb = common6.verify_bitmask(pts)
    if not (vd["ok"] and vb["ok"]):
        raise RuntimeError(f"witness verification failed: {vd} {vb}")
    M = len(pts)
    path = os.path.join(out_dir, f"witness_d6_M{M}.json")
    common6.write_witness(path, pts, f"lq-p1-w11-d6-M{M}-{tag}",
                          method="d6 Lovasz-field variance + deep-void LNS",
                          notes=notes or f"tag={tag}")
    with open(path, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    with open(path + ".sha256", "w", encoding="utf-8") as fh:
        fh.write(f"{sha}  witness_d6_M{M}.json\n")
    rec = {"M": M, "tag": tag, "path": path, "sha256": sha,
           "verify_direct": vd, "verify_bitmask": vb, "notes": notes}
    if best_tracker is not None:
        best_tracker.setdefault("witnesses", []).append(rec)
        if M > best_tracker.get("best_M", 0):
            best_tracker["best_M"] = M
            best_tracker["best_witness"] = rec
    print(f"SAVED VERIFIED witness: {path} M={M} sha256={sha}")
    return rec
