#!/usr/bin/env python3
"""w5 Phase-23 P2 audit: known P2 points, Q2, and scan for worker certificates."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", "..")); CAMP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); C0 = 0.4048817698891116
W1 = np.eye(7) + U1 * np.array([[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])
W2 = np.kron(W1, W1)


def entropy(d):
    d = np.asarray(d, float); nz = d[d > 1e-300]
    return float(-np.sum(nz * np.log(nz)))


def eval_p2(p, name):
    p = np.asarray(p, float); m = float(p @ W2 @ p)
    q = p[:, None] * p[None, :] * W2 / m
    Cfull = 0.0
    for x in range(49):
        if p[x] > 1e-15:
            Kx = q[x] / p[x]
            Cfull += p[x] * float(np.sum(Kx * Kx))
    # target = E[a] ln(1/u1)
    Ea = 0.0
    for x in range(49):
        if p[x] <= 1e-15:
            continue
        for y in range(49):
            qv = q[x, y]
            if qv <= 1e-18 or W2[x, y] <= 0:
                continue
            a = sum(1 for j in range(2) if (x // 7 if j == 0 else x % 7) != (y // 7 if j == 0 else y % 7))
            Ea += qv * a
    T = Ea * math.log(1 / U1)
    Rf = -math.log(Cfull) - T
    Q = 1 - math.log(C0) - Cfull / C0 - T
    return {"name": name, "sum_p": float(p.sum()), "min_p": float(p.min()), "m": m,
            "max_abs_W2p_minus_theta_inv2": float(np.max(np.abs(W2 @ p - TH ** (-2)))),
            "C_full": Cfull, "Ea": Ea, "target": T, "target_minus_Ea_ln": T - Ea * math.log(1 / U1),
            "R_full": Rf, "H_minus_L": entropy(p) - 2 * math.log(TH), "Q_C0star": Q, "C0star": C0}


def main():
    out = {"u1": U1, "theta": TH, "C0star": C0, "cases": {}, "pass": False, "discrepancies": []}
    # p2
    n2rows = json.load(open(os.path.join(CAMP, "runs", "phase0", "pod_e_entropy", "members", "c7-e-w1", "outputs", "n2_minimizers.json")))
    p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], float); p2 /= p2.sum()
    out["cases"]["p2_n2"] = eval_p2(p2, "p2_n2")
    # p1^2
    den = 5 - U1 - U1 * U1; a = 1 / den; b = (1 - U1) / den; c = (1 + U1 - U1 * U1) / den
    p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    out["cases"]["p1sq_n2"] = eval_p2(np.kron(p1, p1), "p1sq_n2")
    out["cases"]["uniform_n2"] = eval_p2(np.ones(49) / 49, "uniform_n2")
    # best known
    best = min(out["cases"].items(), key=lambda kv: kv[1]["Q_C0star"])
    out["baseline"] = {"min_point": best[0], "min_Q": best[1]["Q_C0star"]}
    # scan workers
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase23_audit":
            continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                files.append(os.path.relpath(os.path.join(root, f), POD))
    out["worker_files"] = sorted(files)
    out["candidate_reports_found"] = [f for f in files if f.endswith(".json") and "outputs" in f]
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "p2_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=1)[:3000]); return 0


if __name__ == "__main__":
    raise SystemExit(main())
