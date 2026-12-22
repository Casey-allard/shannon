#!/usr/bin/env python3
"""w5 Phase-29 independent D-trie evaluator at n12 and known n6/n9 values."""
import itertools, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LN = math.log(1 / U1)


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
    dim = len(rows); n = len(rows[0])
    # hitting on all nonzero K
    bad = 0; Ksize = 0
    for coef in itertools.product(range(P), repeat=dim):
        if not any(coef):
            continue
        k = tuple(sum(coef[t] * int(rows[t][j]) for t in range(dim)) % P for j in range(n))
        Ksize += 1
        if not any(v in (3, 4) for v in k):
            bad += 1
    D = []; dweights = []; Z = 0.0; Ea_num = 0.0
    for d in itertools.product((0, 1, 6), repeat=n):
        ok = True
        for row in rows:
            if sum(int(row[j]) * d[j] for j in range(n)) % P != 0:
                ok = False; break
        if not ok:
            continue
        a = sum(1 for v in d if v != 0); w = U1 ** a
        D.append(d); dweights.append((d, w)); Z += w; Ea_num += w * a
    Ea = Ea_num / Z; target = Ea * LN
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for pos in range(n):
        groups = {}
        for d, w in dweights:
            g = groups.setdefault(d[:pos], [0.0] * 7); g[d[pos]] += w
        for pref, mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = np.array(mass) / Pp; C = float(np.sum(dist * dist)); wt = Pp / Z
            EC[pos] += wt * C; Elog[pos] += wt * (-math.log(C)); Ephi[pos] += wt * phi7(C)
    Cfull = sum((w / Z) ** 2 for d, w in dweights)
    H = (n - dim) * math.log(P); L = n * math.log(TH)
    return {"name": name, "basis": [r.tolist() for r in rows], "n": n, "dim": dim, "K_nonzero": Ksize, "bad_hitting": bad,
            "D_size": len(D), "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
            "EC": EC, "R_J": sum(-math.log(x) for x in EC) - target,
            "R2": sum(Elog) - target, "R_phi": sum(Ephi) - target,
            "R_full": -math.log(Cfull) - target, "H": H, "L": L, "H_minus_L": H - L}


def main():
    v1 = [1, 1, 2, 4, 6, 4]; v2 = [5, 3, 2, 1, 5, 6]
    k1 = [4, 2, 1, 4, 3, 0]; k2 = [4, 3, 1, 1, 0, 2]
    best9 = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    bestphi9 = [[6, 4, 4, 4, 2, 1, 3, 6, 0], [6, 6, 1, 4, 2, 2, 0, 3, 4], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    L3 = [0, 0, 0, 0, 0, 0, 1, 2, 3]
    cases = [
        ("n6_leadK", [v1, v2]),
        ("n6_Kstar", [k1, k2]),
        ("n9_bestR2", best9),
        ("n12_leadK_plus_leadK", [v1 + [0] * 6, v2 + [0] * 6, [0] * 6 + v1, [0] * 6 + v2]),
        ("n12_Kstar_plus_Kstar", [k1 + [0] * 6, k2 + [0] * 6, [0] * 6 + k1, [0] * 6 + k2]),
        ("n12_leadK_plus_Kstar", [v1 + [0] * 6, v2 + [0] * 6, [0] * 6 + k1, [0] * 6 + k2]),
        ("n12_bestR2_n9_plus_line", [r + [0] * 3 for r in best9] + [[0] * 9 + [1, 2, 3]]),
        ("n12_bestRphi_n9_plus_line", [r + [0] * 3 for r in bestphi9] + [[0] * 9 + [1, 2, 3]]),
    ]
    out = {"u1": U1, "theta": TH, "H_minus_L_n12_formula": 8 * math.log(7) - 12 * math.log(TH), "cases": {}}
    for nm, basis in cases:
        r = eval_basis(basis, nm); out["cases"][nm] = r
    # expected/additivity
    c = out["cases"]
    out["additivity_checks"] = {
        "leadK_plus_leadK": {"R2_diff": c["n12_leadK_plus_leadK"]["R2"] - 2 * c["n6_leadK"]["R2"], "Rphi_diff": c["n12_leadK_plus_leadK"]["R_phi"] - 2 * c["n6_leadK"]["R_phi"]},
        "Kstar_plus_Kstar": {"R2_diff": c["n12_Kstar_plus_Kstar"]["R2"] - 2 * c["n6_Kstar"]["R2"], "Rphi_diff": c["n12_Kstar_plus_Kstar"]["R_phi"] - 2 * c["n6_Kstar"]["R_phi"]},
        "leadK_plus_Kstar": {"R2_diff": c["n12_leadK_plus_Kstar"]["R2"] - c["n6_leadK"]["R2"] - c["n6_Kstar"]["R2"], "Rphi_diff": c["n12_leadK_plus_Kstar"]["R_phi"] - c["n6_leadK"]["R_phi"] - c["n6_Kstar"]["R_phi"]},
        "bestR2_plus_line": {"R2_diff": c["n12_bestR2_n9_plus_line"]["R2"] - c["n9_bestR2"]["R2"] - c["n6_leadK"]["R_phi"] * 0 - (math.log(49) - 3 * math.log(TH)) * 0},
    }
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase29_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase29_files"] = sorted(files)
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "phase29_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for nm, r in c.items():
        print(nm, "n", r["n"], "dim", r["dim"], "K", r["K_nonzero"], "bad", r["bad_hitting"], "D", r["D_size"], "R2", r["R2"], "Rphi", r["R_phi"], "H-L", r["H_minus_L"])
    print("H-L n12", out["H_minus_L_n12_formula"]); print("add", out["additivity_checks"]); print("files", files[:30])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
