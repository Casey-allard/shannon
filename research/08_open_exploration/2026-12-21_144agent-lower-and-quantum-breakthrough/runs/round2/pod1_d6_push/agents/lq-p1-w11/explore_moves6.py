"""Exact one-point relocation gains and exhaustive 1-for-2 exchange scan for
d=6 M=1120 witness.  If an independent exchange pair exists, construct and
save the M=1121 witness immediately."""
import hashlib
import json
import os
import time

import numpy as np

import common6

BASE = os.path.dirname(os.path.abspath(__file__))
WIT = os.path.normpath(os.path.join(BASE, "../../START_d6_M1120.json"))


def scan_one_point(pts, C, m, phi, G, occ):
    M = len(pts)
    p7 = common6.pow7()
    fl = common6.flat_encode(pts)
    flat_to_idx = np.full(common6.NGRID, -1, dtype=np.int32)
    flat_to_idx[fl] = np.arange(M, dtype=np.int32)
    m1 = np.flatnonzero((m == 1) & (~occ))
    L = len(m1)
    groups = {}
    cand_x = []
    cand_a = []
    if L:
        xpts = common6.decode_flat(m1)  # (L,6)
        # unique covering point for each cell
        cand = ((xpts[:, None, :] - common6.ALL_OFFS[None, :, :]) % 7)  # (L,729,6)
        cf = (cand * p7[None, None, :]).sum(axis=2)  # (L,729)
        hits = flat_to_idx[cf]  # (L,729)
        for i in range(L):
            row = hits[i]
            owners = row[row >= 0]
            assert len(owners) == 1, (i, m1[i], owners)
            a = int(owners[0])
            groups.setdefault(a, []).append(int(m1[i]))
            cand_x.append(int(m1[i]))
            cand_a.append(a)
    # ---- exhaustive 1-for-2 independent pair scan ----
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
                    exch.append({"a_idx": a, "a": pts[a].tolist(),
                                 "x": dec[i].tolist(), "y": dec[j].tolist(),
                                 "xflat": int(cells[i]), "yflat": int(cells[j])})
    # ---- exact relocation deltas ----
    c = common6.C1
    w1d = np.array([1.0 + 2.0 * c * c, 2.0 * c, c * c], dtype=np.float64)
    W0 = float(w1d[0] ** 6)
    rel = []
    if L:
        cx = common6.decode_flat(np.array(cand_x))
        ca = pts[np.array(cand_a)]
        Gx = G[np.array(cand_x)]
        Ga = G[common6.flat_encode(ca)]
        diff = (cx - ca) % 7
        cd = np.minimum(diff, 7 - diff).astype(int)
        Wxa = np.ones(L, dtype=np.float64)
        for j in range(6):
            Wxa *= w1d[cd[:, j]]
        dF = 2.0 * (Gx - Ga) + 2.0 * (W0 - Wxa)
        for i in range(L):
            rel.append({"a_idx": int(cand_a[i]), "a": ca[i].tolist(),
                        "x": cx[i].tolist(), "xflat": int(cand_x[i]),
                        "Gx": float(Gx[i]), "Ga": float(Ga[i]),
                        "W0": W0, "Wxa": float(Wxa[i]),
                        "delta_sum_sq": float(dF[i]),
                        "delta_var": float(dF[i] / common6.NGRID)})
    rel.sort(key=lambda r: r["delta_sum_sq"])
    return {"m1_count": L, "groups": {str(k): v for k, v in groups.items()},
            "exch": exch, "rel": rel, "W0": W0}


def main():
    t0 = time.perf_counter()
    pts, obj = common6.read_witness(WIT)
    M = len(pts)
    C, m, phi = common6.reconstruct(pts)
    fl = common6.flat_encode(pts)
    occ = np.zeros(common6.NGRID, dtype=bool)
    occ[fl] = True
    G = common6.G_field_from_phi(phi)
    F0 = float(np.sum(phi.astype(np.float64) ** 2))
    scan = scan_one_point(pts, C, m, phi, G, occ)
    rel = scan["rel"]
    exch = scan["exch"]
    print(f"M={M} F0={F0:.6f} var={F0/common6.NGRID - (M/common6.THETA7**6)**2:.12f}")
    print("non-I m=1 cells:", scan["m1_count"], "groups:", len(scan["groups"]))
    print("1-for-2 independent exchange pairs:", len(exch))
    for e in exch[:5]:
        print("  EXCH:", e)
    print("relocation candidates:", len(rel))
    if rel:
        for r in rel[:15]:
            print(f"  {r['a']} -> {r['x']} dF={r['delta_sum_sq']:.9f} dVar={r['delta_var']:.12g}")
        print("negative relocation count:", sum(1 for r in rel if r["delta_sum_sq"] < -1e-9))
        print("worst dF:", rel[-1]["delta_sum_sq"])
        # verify formula on best and worst by direct recompute
        for tag, r in [("best", rel[0]), ("worst", rel[-1])]:
            newpts = pts.copy()
            newpts[r["a_idx"]] = np.array(r["x"], dtype=np.int64)
            C2, m2, phi2 = common6.reconstruct(newpts)
            F2 = float(np.sum(phi2.astype(np.float64) ** 2))
            vd = common6.verify_direct(newpts)
            vb = common6.verify_bitmask(newpts)
            print(f"  {tag} direct dF={F2-F0:.9f} formula dF={r['delta_sum_sq']:.9f} "
                  f"direct_ok={vd['ok']} bitmask_ok={vb['ok']}")

    with open(WIT, "rb") as fh0:
        wit_sha = hashlib.sha256(fh0.read()).hexdigest()
    out = {"M": M, "witness_file_sha256": wit_sha,
           "W0": scan["W0"], "F0": F0, "m1_count": scan["m1_count"],
           "groups": scan["groups"], "exchange_pairs_count": len(exch),
           "exchange_pairs": exch, "relocation_candidates_count": len(rel),
           "relocation_negative_count": sum(1 for r in rel if r["delta_sum_sq"] < -1e-9),
           "relocation_best50": rel[:50], "relocation_worst5": rel[-5:],
           "seconds": time.perf_counter() - t0}

    # If exchange pair exists, build M+1 witness
    if exch:
        e = exch[0]
        keep = [i for i in range(M) if i != e["a_idx"]]
        newpts = np.vstack([pts[keep], np.array(e["x"]), np.array(e["y"])])
        vd = common6.verify_direct(newpts)
        vb = common6.verify_bitmask(newpts)
        print("exchange candidate M:", len(newpts), "verify direct:", vd["ok"], "bitmask:", vb["ok"])
        if vd["ok"] and vb["ok"]:
            wpath = os.path.join(BASE, f"witness_d6_M{len(newpts)}.json")
            common6.write_witness(
                wpath, newpts, f"lq-p1-w11-d6-M{len(newpts)}-exch-v1",
                method="exhaustive 1-for-2 exchange from d6 M1120 START",
                notes=f"remove point index {e['a_idx']} {e['a']} and add {e['x']}, {e['y']}")
            with open(wpath, "rb") as fh:
                wh = hashlib.sha256(fh.read()).hexdigest()
            with open(wpath + ".sha256", "w", encoding="utf-8") as fh:
                fh.write(f"{wh}  witness_d6_M{len(newpts)}.json\n")
            print("saved", wpath, "sha256", wh)
            out["exchange_witness"] = {"path": wpath, "sha256": wh}
    with open(os.path.join(BASE, "moves_output.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print(f"seconds={time.perf_counter()-t0:.2f}")


if __name__ == "__main__":
    main()
