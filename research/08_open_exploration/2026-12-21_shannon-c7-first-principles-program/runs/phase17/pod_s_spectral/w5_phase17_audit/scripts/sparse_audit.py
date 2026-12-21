#!/usr/bin/env python3
"""w5 Phase-17 exact sparse sequential R_phi/R2 evaluator audit."""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7; U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * U1)


def entropy(d):
    d = np.asarray(d, float); nz = d[d > 1e-300]
    return float(-np.sum(nz * np.log(nz)))


def phi7(C):
    C = min(1.0, max(1.0 / 7.0, float(C)))
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m))
        if m == 1:
            continue
        for k in range(1, m):
            pp = k / m; var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            var = max(0.0, var); d = math.sqrt(var / (pp * (1.0 - pp)))
            b = 1.0 / m + (1.0 - pp) * d; a = 1.0 / m - pp * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(0.0, a); b = max(0.0, b)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def sparse_seq(support, probs, n):
    """support: list of tuples; probs array positive. Returns sequential stats."""
    probs = np.asarray(probs, float); m_sup = {x: i for i, x in enumerate(support)}
    s = len(support)
    pairs = []  # (i,j,a,w,q) nonzero q
    mval = 0.0
    for i, x in enumerate(support):
        px = probs[i]
        choices = [[(x[j] + d) % P for d in (0, 1, -1)] for j in range(n)]
        for y in itertools.product(*choices):
            j = m_sup.get(y)
            if j is None:
                continue
            a = sum(1 for t in range(n) if x[t] != y[t])
            w = U1 ** a
            q0 = px * probs[j] * w
            mval += q0
            pairs.append((i, j, a, w, q0))
    # q = q0/mval
    qpairs = [(i, j, a, q0 / mval) for (i, j, a, w, q0) in pairs]
    rows = []
    for pos in range(n):
        groups = {}
        for i, j, a, qv in qpairs:
            if qv <= 1e-300:
                continue
            y = support[j]
            key = (i, y[:pos])
            g = groups.setdefault(key, [0.0] * 7)
            g[y[pos]] += qv
        eH = ephi = eneg = eC = ediag = 0.0; Cmin = 9.0; Cmax = 0.0; diffmin = 1e9
        for (i, pref), mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = np.array(mass) / Pp
            Hq = entropy(dist); C = float(np.sum(dist * dist)); ph = phi7(C)
            eH += Pp * Hq; ephi += Pp * ph; eneg += Pp * (-math.log(C)); eC += Pp * C
            ediag += Pp * float(dist[support[i][pos]])
            Cmin = min(Cmin, C); Cmax = max(Cmax, C); diffmin = min(diffmin, Hq - ph)
        rows.append({"i": pos, "E_H": eH, "E_C": eC, "E_phi": ephi, "E_neglnC": eneg,
                     "E_diag": ediag, "C_min": Cmin, "C_max": Cmax, "min_H_minus_phi": diffmin})
    Ea = sum(a * qv for i, j, a, qv in qpairs)
    Lam = Ea / n; target = n * Lam * math.log(1 / U1)
    EH = sum(r["E_H"] for r in rows); Ephi = sum(r["E_phi"] for r in rows); Eneg = sum(r["E_neglnC"] for r in rows)
    Hp = -sum(float(p) * math.log(float(p)) for p in probs if p > 0)
    return {"n": n, "support_size": s, "pairs_q_nonzero": len(qpairs), "m": mval,
            "Lambda": Lam, "target": target, "EH": EH, "Ephi": Ephi, "EneglnC": Eneg,
            "Rphi": Ephi - target, "R2": Eneg - target, "H_minus_L": Hp - n * math.log(TH),
            "chain_residual": EH - target - (Hp - n * math.log(TH)),
            "row_min_H_minus_phi": min(r["min_H_minus_phi"] for r in rows), "rows": rows}


def dense_seq3(p):
    # dense n=3 reference (same formulas)
    W = np.array([[1.0]])
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = U1; M[i, (i - 1) % 7] = U1
    for _ in range(3):
        W = np.kron(W, M)
    p = np.asarray(p, float); m = float(p @ W @ p); Qmat = p[:, None] * p[None, :] * W / m
    rows = []
    for pos in range(3):
        pref_count = 7 ** pos; seg = 7 ** (3 - pos); fut = 7 ** (3 - pos - 1)
        eH = ephi = eneg = 0.0
        for xi in range(343):
            if p[xi] <= 1e-15:
                continue
            row = Qmat[xi]
            for pref in range(pref_count):
                sl = row[pref * seg:(pref + 1) * seg]; Pp = float(sl.sum())
                if Pp <= 1e-15:
                    continue
                mass = sl.reshape(7, fut).sum(axis=1); dist = mass / Pp
                C = float(np.sum(dist * dist)); eH += Pp * entropy(dist); ephi += Pp * phi7(C); eneg += Pp * (-math.log(C))
        rows.append((eH, ephi, eneg))
    EH = sum(r[0] for r in rows); Ephi = sum(r[1] for r in rows); Eneg = sum(r[2] for r in rows)
    a_sum = 0.0
    for xi in range(343):
        if p[xi] <= 1e-15:
            continue
        for yi in range(343):
            qv = Qmat[xi, yi]
            if qv > 1e-18 and W[xi, yi] > 0:
                xs = (xi // 49, (xi // 7) % 7, xi % 7); ys = (yi // 49, (yi // 7) % 7, yi % 7)
                a_sum += qv * sum(1 for j in range(3) if xs[j] != ys[j])
    target = 3 * (a_sum / 3) * math.log(1 / U1)
    return {"Rphi": Ephi - target, "R2": Eneg - target, "EH": EH, "target": target, "m": m}


def W_power_residual_pull(p_arr, n):
    # apply W_u1 along each axis to tensor p and compare theta^{-n}
    arr = np.asarray(p_arr, float).reshape([7] * n)
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = U1; M[i, (i - 1) % 7] = U1
    for ax in range(n):
        arr = np.moveaxis(np.tensordot(M, arr, axes=([0], [ax])), 0, ax)
    return float(np.max(np.abs(arr - TH ** (-n))))


def main():
    out = {"u1": U1, "theta": TH, "checks": {}, "discrepancies": []}
    # H3 support
    H3 = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    pH3 = np.zeros(343)
    for x in H3:
        pH3[x[0] * 49 + x[1] * 7 + x[2]] = 1 / 49
    rH3 = sparse_seq(H3, np.array([1 / 49] * 49), 3)
    out["checks"]["H_n3_sparse_vs_Phase16"] = {"Rphi": rH3["Rphi"], "R2": rH3["R2"], "EH": rH3["EH"], "target": rH3["target"], "m": rH3["m"],
                                               "expected_Rphi": 0.1524906629536506, "expected_R2": 0.08125121108865346}
    # H x H n6
    support6 = [a + b for a in H3 for b in H3]
    rHH = sparse_seq(support6, np.array([1 / 2401] * 2401), 6)
    out["checks"]["HxH_n6"] = {"support_size": len(support6), "pairs_q_nonzero": rHH["pairs_q_nonzero"],
                               "Rphi": rHH["Rphi"], "R2": rHH["R2"], "EH": rHH["EH"], "target": rHH["target"],
                               "m": rHH["m"], "expected_Rphi": 2 * 0.1524906629536506,
                               "expected_R2": 2 * 0.08125121108865346,
                               "chain_residual": rHH["chain_residual"],
                               "matches_additivity": bool(abs(rHH["Rphi"] - 2 * 0.1524906629536506) < 1e-8 and abs(rHH["R2"] - 2 * 0.08125121108865346) < 1e-8)}
    # p1^tensor6
    su = U1; den = 5 - su - su * su
    a = 1 / den; b = (1 - su) / den; c = (1 + su - su * su) / den
    p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    sup1 = [i for i in range(7) if p1[i] > 0]
    supp = list(itertools.product(sup1, repeat=6)); probs = np.array([np.prod([p1[t] for t in x]) for x in supp])
    r1 = sparse_seq(supp, probs, 6)
    p1full = np.zeros(7 ** 6)
    for x, pr in zip(supp, probs):
        idx = 0
        for d in x: idx = idx * 7 + d
        p1full[idx] = pr
    out["checks"]["p1_tensor6"] = {"support_size": len(supp), "pairs_q_nonzero": r1["pairs_q_nonzero"],
                                    "Rphi": r1["Rphi"], "R2": r1["R2"], "EH": r1["EH"], "target": r1["target"],
                                    "expected_Rphi": 6 * 0.32795693219634203, "expected_R2": 6 * 0.26396302620765677,
                                    "W6p_residual": W_power_residual_pull(p1full, 6),
                                    "matches_additivity": bool(abs(r1["Rphi"] - 6 * 0.32795693219634203) < 1e-8 and abs(r1["R2"] - 6 * 0.26396302620765677) < 1e-8)}
    # random small support n3 compare sparse vs dense
    rng = np.random.default_rng(20261224)
    tests = []
    for it in range(5):
        S = rng.choice(343, size=int(rng.integers(4, 10)), replace=False)
        sup = [(int(i // 49), int((i // 7) % 7), int(i % 7)) for i in S]
        pp = rng.random(len(S)); pp /= pp.sum()
        rs = sparse_seq(sup, pp, 3)
        pd = np.zeros(343)
        for i, v in zip(S, pp): pd[i] = v
        rd = dense_seq3(pd)
        tests.append({"it": it, "support": len(S), "Rphi_sparse": rs["Rphi"], "Rphi_dense": rd["Rphi"],
                      "R2_sparse": rs["R2"], "R2_dense": rd["R2"],
                      "max_diff": max(abs(rs["Rphi"] - rd["Rphi"]), abs(rs["R2"] - rd["R2"]))})
    out["checks"]["random_small_support_n3"] = tests
    # HxH coset mixture direction (cosets of H3 x H3 in F7^6)
    # coset label c(x)=x0+2x1+3x2 mod7; coset pair (a,b)
    def coset_indices(ca, cb):
        A = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == ca]
        B = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == cb]
        return [x + y for x in A for y in B]
    S0 = coset_indices(0, 0); S1 = coset_indices(1, 0)
    mixres = []
    for t in [0.001, 0.01, 0.1]:
        sup = S0 + S1; probs = np.array([(1 - t) / 2401] * len(S0) + [t / 2401] * len(S1))
        rr = sparse_seq(sup, probs, 6)
        mixres.append({"t": t, "support": len(sup), "pairs": rr["pairs_q_nonzero"], "Rphi": rr["Rphi"],
                       "R2": rr["R2"], "delta_Rphi": rr["Rphi"] - rHH["Rphi"], "min_p": float(probs.min())})
    out["checks"]["HxH_coset_mix_direction"] = mixres
    out["pass"] = bool(out["checks"]["HxH_n6"]["matches_additivity"] and out["checks"]["p1_tensor6"]["matches_additivity"]
                       and out["checks"]["p1_tensor6"]["W6p_residual"] < 1e-8
                       and all(t["max_diff"] < 1e-8 for t in tests))
    if not out["pass"]:
        out["discrepancies"].append("sparse evaluator consistency failed")
    out["worker_scan"] = {}
    p17 = os.path.normpath(os.path.join(HERE, "..", ".."))
    for rel in sorted(os.listdir(p17)):
        if rel == "w5_phase17_audit":
            continue
        for root, dirs, files in os.walk(os.path.join(p17, rel)):
            for f in files:
                if f.endswith(".json") and "outputs" in root:
                    out["worker_scan"][rel + "/" + f] = os.path.relpath(os.path.join(root, f), p17)
    with open(os.path.join(OUT_ROOT, "sparse_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78); print("w5 Phase-17 sparse evaluator audit")
    print("H3 sparse", rH3["Rphi"], rH3["R2"])
    print("HxH n6", {k: out["checks"]["HxH_n6"][k] for k in ("support_size", "pairs_q_nonzero", "Rphi", "R2", "matches_additivity", "chain_residual")})
    print("p1^6", {k: out["checks"]["p1_tensor6"][k] for k in ("support_size", "pairs_q_nonzero", "Rphi", "R2", "matches_additivity", "W6p_residual")})
    print("random tests", tests)
    print("coset mix", mixres)
    print("workers", out["worker_scan"])
    print("PASS" if out["pass"] else "FAIL", out["discrepancies"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
