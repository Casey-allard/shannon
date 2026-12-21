#!/usr/bin/env python3
"""w5 Phase-16 independent audit of sequential R_phi/R2 at u1."""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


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
            p = k / m
            var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            var = max(0.0, var)
            d = math.sqrt(var / (p * (1.0 - p)))
            b = 1.0 / m + (1.0 - p) * d
            a = 1.0 / m - p * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(a, 0.0); b = max(b, 0.0)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def Wmat(n, s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = s; M[i, (i - 1) % 7] = s
    W = np.array([[1.0]])
    for _ in range(n):
        W = np.kron(W, M)
    return W


def analyze(name, p, n, s=U1, W=None):
    p = np.asarray(p, float); p = p / p.sum()
    if W is None:
        W = Wmat(n, s)
    m = float(p @ (W @ p))
    Qmat = (p[:, None] * p[None, :] * W) / m
    rows = []
    for i in range(n):
        pref_count = 7 ** i; seg_len = 7 ** (n - i); future_len = 7 ** (n - i - 1)
        eH = eC = ephi = eneg = ediag = 0.0
        Cmin = 9.0; Cmax = 0.0; diffmin = 1e9
        for xi in range(7 ** n):
            px = p[xi]
            if px <= 1e-15:
                continue
            row = Qmat[xi, :]
            xdig = []
            tmp = xi
            for _ in range(n):
                xdig.append(tmp % 7); tmp //= 7
            xdig = xdig[::-1]
            for pref in range(pref_count):
                sl = row[pref * seg_len:(pref + 1) * seg_len]
                Pp = float(np.sum(sl))
                if Pp <= 1e-15:
                    continue
                mass = sl.reshape(7, future_len).sum(axis=1)
                dist = mass / Pp
                Hq = entropy(dist); C = float(np.sum(dist * dist))
                ph = phi7(C); w = Pp
                eH += w * Hq; eC += w * C; ephi += w * ph
                eneg += w * (-math.log(C))
                ediag += w * float(dist[xdig[i]])
                Cmin = min(Cmin, C); Cmax = max(Cmax, C)
                diffmin = min(diffmin, Hq - ph)
        rows.append({"i": i, "E_H": eH, "E_C": eC, "E_phi": ephi, "E_neglnC": eneg,
                     "E_diag": ediag, "C_min": Cmin, "C_max": Cmax, "min_H_minus_phi": diffmin})
    # Lambda via adjacency count q
    states = list(itertools.product(range(7), repeat=n))
    Ea = 0.0
    for xi in range(len(states)):
        if p[xi] <= 1e-15:
            continue
        for yi in range(len(states)):
            qv = Qmat[xi, yi]
            if qv <= 1e-18 or W[xi, yi] <= 0:
                continue
            a = sum(1 for j in range(n) if states[xi][j] != states[yi][j])
            Ea += qv * a
    Lam = Ea / n
    target = n * Lam * math.log(1 / s)
    EH = sum(r["E_H"] for r in rows); Ephi = sum(r["E_phi"] for r in rows); Eneg = sum(r["E_neglnC"] for r in rows)
    Hp = entropy(p); L = n * math.log(TH) if abs(s - U1) < 1e-12 else None
    rec = {"name": name, "n": n, "s": s, "m": m, "Lambda": Lam, "target": target,
           "EH": EH, "Ephi": Ephi, "EneglnC": Eneg,
           "Rphi": Ephi - target, "R2": Eneg - target,
           "row_min_H_minus_phi": min(r["min_H_minus_phi"] for r in rows),
           "rows": rows}
    if abs(s - U1) < 1e-12:
        rec["H_minus_L"] = Hp - L
        rec["chain_residual"] = EH - target - (Hp - L)
        rec["Rphi_le_HminusL"] = bool(rec["Rphi"] <= Hp - L + 1e-9)
    return rec


def main():
    out = {"u1": U1, "theta": TH, "cases": {}, "gradients": {}, "discrepancies": []}
    # H n3
    Hpts = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    pH = np.zeros(343)
    for x in Hpts:
        pH[x[0] * 49 + x[1] * 7 + x[2]] = 1 / 49
    rH = analyze("H_n3", pH, 3)
    out["cases"]["H_n3"] = rH
    # p1,p2,uniform
    su = U1; den = 5 - su - su * su
    a = 1 / den; b = (1 - su) / den; c = (1 + su - su * su) / den
    p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    rp1 = analyze("p1_n1", p1, 1); out["cases"]["p1_n1"] = rp1
    n2p = os.path.join(CAMPAIGN, "runs", "phase0", "pod_e_entropy", "members", "c7-e-w1", "outputs", "n2_minimizers.json")
    if os.path.exists(n2p):
        n2rows = json.load(open(n2p))
        p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], float); p2 /= p2.sum()
        out["cases"]["p2_n2"] = analyze("p2_n2", p2, 2)
    out["cases"]["uniform_n3"] = analyze("uniform_n3", np.ones(343) / 343, 3)
    # HxH n6 additive from n3 rows
    out["cases"]["HxH_n6_additivity"] = {
        "Rphi": 2 * rH["Rphi"], "R2": 2 * rH["R2"], "target": 2 * rH["target"],
        "Ephi": 2 * rH["Ephi"], "EneglnC": 2 * rH["EneglnC"], "EH": 2 * rH["EH"],
        "H_minus_L": 2 * rH["H_minus_L"],
        "note": "q factorizes on product; C_i sequence and conditional entropies concatenate; R_phi and R2 additive, target additive.",
    }
    # local perturbation at H n3 along zero-mode direction d_x=cos(2pi*3*x0/7), mean zero
    d = np.zeros(343)
    for x in itertools.product(range(7), repeat=3):
        d[x[0] * 49 + x[1] * 7 + x[2]] = math.cos(2 * math.pi * 3 * x[0] / 7)
    d = d - d.mean()
    pert = []
    for eps in [1e-2, 1e-3, -1e-3, 1e-2]:
        p = pH + eps * d
        if p.min() < -1e-12:
            continue
        r = analyze(f"H_eps{eps}", p, 3)
        pert.append({"eps": eps, "Rphi": r["Rphi"], "R2": r["R2"], "delta_Rphi": r["Rphi"] - rH["Rphi"],
                     "delta_R2": r["R2"] - rH["R2"], "min_p": float(p.min())})
    out["gradients"]["H_n3_zero_mode"] = pert
    # uniform convex mix direction
    mix = []
    for t in [1e-3, 1e-2, 0.1]:
        p = (1 - t) * pH + t * (np.ones(343) / 343)
        r = analyze(f"H_mix{t}", p, 3)
        mix.append({"t": t, "Rphi": r["Rphi"], "delta_Rphi": r["Rphi"] - rH["Rphi"], "R2": r["R2"]})
    out["gradients"]["H_n3_uniform_mix"] = mix
    out["gradients"]["HxH_local_note"] = ("Product perturbation pH(eps) x pH: Rphi= Rphi(H_eps)+Rphi(H) by additivity, "
                                          "so local slope equals H n3 zero-mode direction; full n6 nullspace not exhaustively tested.")
    out["worker_scan"] = {}
    for rel in sorted(os.listdir(os.path.normpath(os.path.join(HERE, "..", "..")))):
        if rel == "w5_phase16_audit":
            continue
        for root, dirs, files in os.walk(os.path.join(os.path.normpath(os.path.join(HERE, "..", "..")), rel)):
            for f in files:
                if f.endswith(".json") and "outputs" in root:
                    out["worker_scan"][rel + "/" + f] = os.path.relpath(os.path.join(root, f), os.path.normpath(os.path.join(HERE, "..", "..")))
    out["pass"] = bool(abs(rH["Rphi"] - 0.15249066) < 1e-5 and abs(rH["R2"] - 0.08125121) < 1e-5)
    out["discrepancies"] = [] if out["pass"] else ["H n3 Rphi/R2 did not reproduce expected values"]
    if not out["pass"]:
        out["discrepancies"].append(f"got Rphi {rH['Rphi']} R2 {rH['R2']}")
    with open(os.path.join(OUT_ROOT, "rphi_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78); print("w5 Phase-16 sequential Rphi audit")
    print("H_n3: EH", rH["EH"], "target", rH["target"], "Rphi", rH["Rphi"], "R2", rH["R2"],
          "H-L", rH.get("H_minus_L"), "chainres", rH.get("chain_residual"))
    for k in ("p1_n1", "p2_n2", "uniform_n3"):
        r = out["cases"].get(k)
        if r:
            print(k, "Rphi", r["Rphi"], "R2", r["R2"], "target", r["target"])
    print("HxH add", out["cases"]["HxH_n6_additivity"])
    print("pert", out["gradients"]["H_n3_zero_mode"])
    print("mix", out["gradients"]["H_n3_uniform_mix"])
    print("workers", out["worker_scan"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
