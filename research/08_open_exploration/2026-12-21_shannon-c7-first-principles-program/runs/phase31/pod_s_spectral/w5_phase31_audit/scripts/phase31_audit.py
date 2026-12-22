#!/usr/bin/env python3
"""w5 Phase-31 independent baseline C_i/Y_i moment audit."""
import itertools, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LN = math.log(1 / U1)
rows = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]


def moments(vals_probs):
    # vals_probs list (value, probability)
    m = sum(v * p for v, p in vals_probs)
    m2 = sum((v - m) ** 2 * p for v, p in vals_probs)
    m3 = sum((v - m) ** 3 * p for v, p in vals_probs)
    m4 = sum((v - m) ** 4 * p for v, p in vals_probs)
    return {"mean": m, "E2": sum(v * v * p for v, p in vals_probs), "var": m2, "kappa3_central": m3, "kappa4_central": m4,
            "excess_kurtosis": (m4 / (m2 * m2) - 3) if m2 > 0 else None}


def main():
    D = []; Z = 0.0; Ea_num = 0.0
    for d in itertools.product((0, 1, 6), repeat=9):
        if all(sum(row[j] * d[j] for j in range(9)) % 7 == 0 for row in rows):
            a = sum(1 for v in d if v != 0); w = U1 ** a; D.append((d, w)); Z += w; Ea_num += w * a
    Ea = Ea_num / Z; target = Ea * LN
    levels = []
    for i in range(9):
        groups = {}
        for d, w in D:
            g = groups.setdefault(d[:i], [0.0] * 7); g[d[i]] += w
        cp = []; yp = []
        for pref, mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = [m / Pp for m in mass]; C = sum(x * x for x in dist)
            prob = Pp / Z; cp.append((C, prob)); yp.append((-math.log(C), prob))
        mc = moments(cp); my = moments(yp)
        EC = mc["mean"]; Elog = my["mean"]
        gap = Elog + math.log(EC)
        levels.append({"i": i, "EC": EC, "Elog": Elog, "Eneg": Elog, "Jensen_gap": gap, "gap": gap,
                       "C_moments": mc, "Y_moments": my, "Cdist": [(c, p) for c, p in cp]})
    sumElog = sum(r["Elog"] for r in levels); sumlnEC = sum(-math.log(r["EC"]) for r in levels)
    gaps = sum(r["Jensen_gap"] for r in levels)
    R2 = sumElog - target; RJ = sumlnEC - target
    out = {"rows": rows, "D_size": len(D), "Z": Z, "Ea": Ea, "target": target, "levels": levels,
           "sum_Elog": sumElog, "sum_minus_lnEC": sumlnEC, "sum_gaps": gaps,
           "R2": R2, "R_J": RJ, "R2_minus_RJ": R2 - RJ,
           "H_minus_L": 9 * math.log(7) - 9 * math.log(TH)}
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase31_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs: files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase31_files"] = sorted(files)
    with open(os.path.join(OUT_ROOT, "phase31_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("D", len(D), "Ea", Ea, "target", target)
    for r in levels:
        print(r["i"], "EC", r["EC"], "Elog", r["Elog"], "gap", r["Jensen_gap"], "Cvars", r["C_moments"]["var"], r["C_moments"]["kappa3_central"], r["C_moments"]["kappa4_central"], "Yvar", r["Y_moments"]["var"], "Yk3", r["Y_moments"]["kappa3_central"], "Yk4", r["Y_moments"]["kappa4_central"])
    print("sumElog", sumElog, "sumlnEC", sumlnEC, "gaps", gaps, "R2", R2, "RJ", RJ, "R2-RJ", R2 - RJ)
    print("files", files)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
