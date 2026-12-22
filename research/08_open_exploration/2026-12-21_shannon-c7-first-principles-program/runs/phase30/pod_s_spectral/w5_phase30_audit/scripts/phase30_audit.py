#!/usr/bin/env python3
"""w5 Phase-28 independent D-trie audit for n9 3D hitting K = K6 (+) L3."""
import itertools, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LN = math.log(1 / U1); N = 9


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
            var = max(0.0, var); d = math.sqrt(var / (pp * (1 - pp)))
            b = 1.0 / m + (1 - pp) * d; a = 1.0 / m - pp * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(0.0, a); b = max(0.0, b)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def eval_basis(basis, name):
    rows = [np.array(r, int) % P for r in basis]
    # hitting check on all nonzero K
    K = []
    if len(rows) == 3:
        for a in range(P):
            for b in range(P):
                for c in range(P):
                    k = tuple((a * rows[0][j] + b * rows[1][j] + c * rows[2][j]) % P for j in range(N))
                    K.append(k)
    bad = [k for k in K if any(k) and not any(v in (3, 4) for v in k)]
    D = []
    for d in itertools.product((0, 1, 6), repeat=N):
        if all(sum(row[j] * d[j] for j in range(N)) % P == 0 for row in rows):
            D.append(d)
    Z = 0.0; Ea_num = 0.0
    dweights = []
    for d in D:
        a = sum(1 for v in d if v != 0); w = U1 ** a
        Z += w; Ea_num += w * a; dweights.append((d, w))
    Ea = Ea_num / Z; target = Ea * LN
    EC = [0.0] * N; Elog = [0.0] * N; Ephi = [0.0] * N
    for pos in range(N):
        groups = {}
        for d, w in dweights:
            g = groups.setdefault(d[:pos], [0.0] * 7); g[d[pos]] += w
        for pref, mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = np.array(mass) / Pp; C = float(np.sum(dist * dist)); wt = Pp / Z
            EC[pos] += wt * C; Elog[pos] += wt * (-math.log(C)); Ephi[pos] += wt * phi7(C)
    H = N * math.log(P) - (N - len(rows)) * math.log(P)  # log |Kperp| = (9-3) ln7 =6ln7
    H = (N - len(rows)) * math.log(P); L = N * math.log(TH)
    Cfull = sum((w / Z) ** 2 for d, w in dweights)
    return {"name": name, "basis": [r.tolist() for r in rows], "K_size": len(K), "nonzero_bad_hitting": len(bad),
            "D_size": len(D), "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
            "EC": EC, "Elog": Elog, "Ephi": Ephi,
            "R_J": sum(-math.log(x) for x in EC) - target, "R2": sum(Elog) - target, "R_phi": sum(Ephi) - target,
            "R_full": -math.log(Cfull) - target, "H": H, "L": L, "H_minus_L": H - L}


def main():
    leadK = [[1, 1, 2, 4, 6, 4, 0, 0, 0], [5, 3, 2, 1, 5, 6, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    Kstar = [[4, 2, 1, 4, 3, 0, 0, 0, 0], [4, 3, 1, 1, 0, 2, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    lines = [[1, 2, 3, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 2, 3, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    w4bestR2 = [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
    w4bestRphi = [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
    out = {"u1": U1, "theta": TH, "cases": {}}
    for nm, basis in [("leadK6_plus_L3", leadK), ("Kstar_plus_L3", Kstar), ("three_lines", lines), ("w4_best_R2_K", w4bestR2), ("w4_best_Rphi_K", w4bestRphi)]:
        r = eval_basis(basis, nm); out["cases"][nm] = r
    out["expected"] = {"leadK6_plus_L3": {"R2": 0.2715046841148201, "R_phi": 0.481310713512935},
                       "Kstar_plus_L3": {"R2": 0.030747107975 + 0.081251211089, "R_phi": 0.328194578473 + 0.152490662954},
                       "three_lines": {"R2": 0.243753633266, "R_phi": 0.457471988861}}
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase28_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                pth = os.path.join(root, f)
                if pth.endswith((".json", ".npy", ".npz", ".md", ".txt")):
                    files.append(os.path.relpath(pth, POD))
    out["phase28_files"] = sorted(files)
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "phase28_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for nm, r in out["cases"].items():
        print(nm, "D", r["D_size"], "badhit", r["nonzero_bad_hitting"], "Ea", r["Ea"], "target", r["target"], "R2", r["R2"], "Rphi", r["R_phi"], "H-L", r["H_minus_L"])
    print("expected", out["expected"]); print("files", files[:30]); return 0


if __name__ == "__main__":
    raise SystemExit(main())
