#!/usr/bin/env python3
"""w5 Phase-34 independent n18 direct-sum D-trie audit (n9bestR2 (+) itself)."""
import itertools, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LN = math.log(1 / U1)
rows9 = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]


def phi7(C):
    C = min(1.0, max(1.0 / 7.0, float(C))); best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12: best = min(best, math.log(m))
        if m == 1: continue
        for k in range(1, m):
            pp = k / m; var = C / m - 1.0 / (m * m)
            if var < -1e-14: continue
            var = max(0.0, var); d = math.sqrt(var / (pp * (1 - pp)))
            b = 1.0 / m + (1 - pp) * d; a = 1.0 / m - pp * d
            if a < -1e-12 or b < -1e-12: continue
            a = max(0.0, a); b = max(0.0, b)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0: H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def D_of_rows(rows, n):
    D = []
    for d in itertools.product((0, 1, 6), repeat=n):
        if all(sum(row[j] * d[j] for j in range(n)) % P == 0 for row in rows):
            a = sum(1 for v in d if v != 0); D.append((d, U1 ** a))
    return D


def eval_D(D, n, name):
    Z = sum(w for d, w in D); Ea_num = sum(w * sum(1 for v in d if v != 0) for d, w in D)
    Ea = Ea_num / Z; target = Ea * LN
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for pos in range(n):
        groups = {}
        for d, w in D:
            g = groups.setdefault(d[:pos], [0.0] * 7); g[d[pos]] += w
        for pref, mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300: continue
            dist = [m / Pp for m in mass]; C = sum(x * x for x in dist); wt = Pp / Z
            EC[pos] += wt * C; Elog[pos] += wt * (-math.log(C)); Ephi[pos] += wt * phi7(C)
    Cfull = sum((w / Z) ** 2 for d, w in D)
    return {"name": name, "D_size": len(D), "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
            "EC": EC, "R_J": sum(-math.log(x) for x in EC) - target,
            "R2": sum(Elog) - target, "R_phi": sum(Ephi) - target,
            "R_full": -math.log(Cfull) - target, "H_minus_L": (n - 3 if n == 9 else 12) * math.log(7) - n * math.log(TH)}


def main():
    D1 = D_of_rows(rows9, 9)
    r9 = eval_D(D1, 9, "n9bestR2")
    # direct sum D product and weights product (rows block diagonal)
    D18 = [(d1 + d2, w1 * w2) for d1, w1 in D1 for d2, w2 in D1]
    r18 = eval_D(D18, 18, "n9bestR2_plus_n9bestR2")
    out = {"u1": U1, "theta": TH, "n9": r9, "n18_direct_sum": r18,
           "expected": {"n18_R2": 2 * 0.006290758767102833, "n18_Rphi": 2 * 0.516431574789006,
                        "n18_D": 1521, "H_minus_L": 12 * math.log(7) - 18 * math.log(TH)},
           "additivity_diffs": {"R2": r18["R2"] - 2 * r9["R2"], "R_phi": r18["R_phi"] - 2 * r9["R_phi"],
                                "R_J": r18["R_J"] - 2 * r9["R_J"], "R_full": r18["R_full"] - 2 * r9["R_full"],
                                "Ea": r18["Ea"] - 2 * r9["Ea"], "target": r18["target"] - 2 * r9["target"],
                                "C_full_ratio_minus_square": r18["C_full"] - r9["C_full"] ** 2}}
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase34_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs: files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase34_files"] = sorted(files)
    with open(os.path.join(OUT_ROOT, "phase34_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("n9", {k: r9[k] for k in ("D_size", "Z", "Ea", "target", "C_full", "R_J", "R2", "R_phi", "R_full", "H_minus_L")})
    print("n18", {k: r18[k] for k in ("D_size", "Z", "Ea", "target", "C_full", "R_J", "R2", "R_phi", "R_full", "H_minus_L")})
    print("diffs", out["additivity_diffs"]); print("expected", out["expected"]); print("files", files[:30])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
