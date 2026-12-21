#!/usr/bin/env python3
"""w5 Phase-18 independent audit of R_J and R_full at u1."""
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
    C = min(1.0, max(1.0 / 7.0, float(C))); best = float("inf")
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


def analyze_sparse(support, probs, n):
    probs = np.asarray(probs, float); sm = {x: i for i, x in enumerate(support)}
    pairs = []
    for i, x in enumerate(support):
        choices = [[(x[j] + d) % P for d in (0, 1, -1)] for j in range(n)]
        for y in itertools.product(*choices):
            j = sm.get(y)
            if j is None:
                continue
            a = sum(1 for t in range(n) if x[t] != y[t]); w = U1 ** a
            pairs.append((i, j, a, probs[i] * probs[j] * w))
    mval = sum(q for _, _, _, q in pairs)
    qpairs = [(i, j, a, q0 / mval) for i, j, a, q0 in pairs]
    rows = []
    for pos in range(n):
        groups = {}
        for i, j, a, qv in qpairs:
            if qv <= 1e-300:
                continue
            y = support[j]; key = (i, y[:pos])
            g = groups.setdefault(key, [0.0] * 7); g[y[pos]] += qv
        eH = ephi = eneg = eC = 0.0; diffmin = 1e9
        for (i, pref), mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = np.array(mass) / Pp; Hq = entropy(dist); C = float(np.sum(dist * dist)); ph = phi7(C)
            eH += Pp * Hq; ephi += Pp * ph; eneg += Pp * (-math.log(C)); eC += Pp * C
            diffmin = min(diffmin, Hq - ph)
        rows.append({"i": pos, "E_H": eH, "E_C": eC, "E_phi": ephi, "E_neglnC": eneg, "min_H_minus_phi": diffmin})
    Ea = sum(a * qv for i, j, a, qv in qpairs)
    Lam = Ea / n; target = n * Lam * math.log(1 / U1)
    EH = sum(r["E_H"] for r in rows); Ephi = sum(r["E_phi"] for r in rows); Eneg = sum(r["E_neglnC"] for r in rows)
    EJs = [-math.log(r["E_C"]) for r in rows]
    RJ = sum(EJs) - target
    # full-row collision C_x = sum_y K(x,y)^2; C_full=sum_x p_x C_x
    Cx = {}
    for i, j, a, qv in qpairs:
        Cx[i] = Cx.get(i, 0.0) + (qv / probs[i]) ** 2
    Cfull = sum(probs[i] * Cx.get(i, 0.0) for i in range(len(support)))
    Rfull = -math.log(Cfull) - target
    Hp = -sum(float(p) * math.log(float(p)) for p in probs if p > 0)
    return {"n": n, "support_size": len(support), "pairs": len(qpairs), "m": mval, "Lambda": Lam, "target": target,
            "EH": EH, "Ephi": Ephi, "EneglnC": Eneg, "EJs": EJs,
            "R_phi": Ephi - target, "R2": Eneg - target, "R_J": RJ, "R_full": Rfull,
            "C_full": Cfull, "H_minus_L": Hp - n * math.log(TH),
            "R_J_le_R2": bool(RJ <= Eneg - target + 1e-9), "R_full_le_HminusL": bool(Rfull <= Hp - n * math.log(TH) + 1e-9),
            "R_full_minus_RJ": Rfull - RJ, "row_min_H_minus_phi": min(r["min_H_minus_phi"] for r in rows)}


def W_resid(p_arr, n):
    arr = np.asarray(p_arr, float).reshape([7] * n)
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = U1; M[i, (i - 1) % 7] = U1
    for ax in range(n):
        arr = np.moveaxis(np.tensordot(M, arr, axes=([0], [ax])), 0, ax)
    return float(np.max(np.abs(arr - TH ** (-n))))


def idx_to_tuple(ix, n):
    t = []
    for _ in range(n):
        t.append(ix % 7); ix //= 7
    return tuple(t[::-1])


def dense_vec(support, probs, n):
    a = np.zeros(7 ** n)
    for x, pr in zip(support, probs):
        ix = 0
        for d in x:
            ix = ix * 7 + d
        a[ix] = pr
    return a


def main():
    out = {"u1": U1, "theta": TH, "cases": {}, "discrepancies": []}
    # H n3
    H3 = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    rH = analyze_sparse(H3, [1 / 49] * 49, 3); out["cases"]["H_n3"] = rH
    # p1
    su = U1; den = 5 - su - su * su
    a = 1 / den; b = (1 - su) / den; c = (1 + su - su * su) / den
    p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    sup1 = [(i,) for i in range(7) if p1[i] > 0]; pr1 = [p1[x[0]] for x in sup1]
    rp1 = analyze_sparse(sup1, pr1, 1); rp1["Wp_resid"] = W_resid(p1, 1); out["cases"]["p1_n1"] = rp1
    # p2
    n2p = os.path.join(CAMPAIGN, "runs", "phase0", "pod_e_entropy", "members", "c7-e-w1", "outputs", "n2_minimizers.json")
    p2 = np.array([r for r in json.load(open(n2p)) if abs(r["s"] - U1) < 1e-12][0]["p"], float); p2 /= p2.sum()
    sup2 = [idx_to_tuple(i, 2) for i in range(49) if p2[i] > 1e-12]; pr2 = [p2[i] for i in range(49) if p2[i] > 1e-12]
    rp2 = analyze_sparse(sup2, pr2, 2); rp2["Wp_resid"] = W_resid(p2, 2); out["cases"]["p2_n2"] = rp2
    # p1^3
    supp3 = list(itertools.product([x[0] for x in sup1], repeat=3)); pr3 = [np.prod([p1[t] for t in x]) for x in supp3]
    rp13 = analyze_sparse(supp3, pr3, 3); out["cases"]["p1_3_n3"] = rp13
    # p1 x p2
    supp12 = [(x, y) for x in [x[0] for x in sup1] for y in sup2]
    # support entries are tuples: flatten pairs
    supp12 = [tuple([xx] + list(y)) for xx in [x[0] for x in sup1] for y in sup2]
    pr12 = [p1[t[0]] * p2[t[1] * 7 + t[2]] for t in supp12]
    rp12 = analyze_sparse(supp12, pr12, 3); out["cases"]["p1xp2_n3"] = rp12
    # uniform n3
    unif = list(itertools.product(range(7), repeat=3)); runif = analyze_sparse(unif, [1 / 343] * 343, 3)
    out["cases"]["uniform_n3"] = runif
    # HxH n6
    HH = [a + b for a in H3 for b in H3]; rHH = analyze_sparse(HH, [1 / 2401] * 2401, 6)
    out["cases"]["HxH_n6"] = rHH
    # compare expected Phase17 values
    expected = {
        "p1_n1": (0.2049999034, 0.2049999034), "p2_n2": (0.2346965315, 0.2609146756),
        "p1_3_n3": (0.6149997102, 0.6149997102), "p1xp2_n3": (0.454943786, 0.4659145790),
        "H_n3": (0.0812512111, 0.0812512111), "uniform_n3": (None, None), "HxH_n6": (0.1625024222, None),
    }
    for nm in out["cases"]:
        r = out["cases"][nm]
        if nm in expected:
            r["expected_RJ_Rfull"] = expected[nm]
    out["pass"] = bool(abs(rH["R_J"] - 0.08125121108865) < 1e-9 and abs(rH["R_full"] - 0.08125121108865) < 1e-9
                       and abs(rHH["R_J"] - 0.1625024221773) < 1e-8 and rH["R_J_le_R2"] and rH["R_full_le_HminusL"]
                       and abs(rp1["R_J"] - 0.2049999034) < 1e-8 and abs(rp2["R_J"] - 0.2346965315) < 1e-8)
    if not out["pass"]:
        out["discrepancies"].append("R_J/R_full reproduction mismatch")
    with open(os.path.join(OUT_ROOT, "rj_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78); print("w5 Phase-18 R_J/R_full audit")
    for nm, r in out["cases"].items():
        print(nm, "Rphi %.9f R2 %.9f RJ %.9f Rfull %.9f target %.9f H-L %.9f Rfull-RJ %+.3e" % (
            r["R_phi"], r["R2"], r["R_J"], r["R_full"], r["target"], r["H_minus_L"], r["R_full_minus_RJ"]))
    print("PASS" if out["pass"] else "FAIL", out["discrepancies"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
