#!/usr/bin/env python3
"""w5 Phase-32 independent baseline moments and sharp 3-moment envelope G3 on [0,ln3]."""
import json, math, os
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P31 = os.path.join(CAMPAIGN, "runs", "phase31", "pod_s_spectral", "w5_phase31_audit", "outputs", "phase31_audit.json")
L = math.log(3)


def main():
    p31 = json.load(open(P31)); out = {"L3": L, "levels": [], "source": "phase31_w5_Cdist (independently computed baseline atoms)"}
    sumG = 0.0
    for i, r in enumerate(p31["levels"]):
        atoms = [(-math.log(c), p) for c, p in r["Cdist"] if p > 0]
        mu = sum(y * p for y, p in atoms); m2 = sum(y * y * p for y, p in atoms); m3 = sum(y * y * y * p for y, p in atoms)
        var = m2 - mu * mu; k3 = m3 - 3 * mu * m2 + 2 * mu ** 3
        EC = sum(math.exp(-y) * p for y, p in atoms); g = mu + math.log(EC)
        Cmin = min(math.exp(-y) for y, p in atoms); Cmax = max(math.exp(-y) for y, p in atoms); Ymax = max(y for y, p in atoms)
        rec = {"i": i, "mu": mu, "var": var, "m2": m2, "m3": m3, "kappa3_central": k3,
               "C_support": sorted(set(math.exp(-y) for y, p in atoms)), "C_min": Cmin, "C_max": Cmax, "Y_min": min(y for y, p in atoms), "Y_max": Ymax,
               "Y_in_0_ln3": bool(min(y for y, p in atoms) >= -1e-15 and Ymax <= L + 1e-12), "EC": EC, "g_actual": g}
        if var <= 1e-24:
            rec.update({"G3": 0.0, "primal_Eexp": EC, "dual_coeffs": [0, 0, 0, 0], "dual_obj": EC, "min_slack": 0.0, "contacts": [], "note": "deterministic atom"})
        else:
            grid = np.unique(np.concatenate([np.linspace(0, L, 4001), np.array([y for y, p in atoms])]))
            f = np.exp(-grid)
            Aeq = np.vstack([np.ones_like(grid), grid, grid ** 2, grid ** 3])
            res = linprog(f, A_eq=Aeq, b_eq=[1, mu, m2, m3], bounds=(0, None), method="highs")
            if not res.success:
                rec.update({"G3": None, "error": res.message}); out["levels"].append(rec); continue
            lam = res.eqlin.marginals
            q = lam[0] + lam[1] * grid + lam[2] * grid ** 2 + lam[3] * grid ** 3
            obj = float(res.fun); G3 = mu + math.log(obj); dual_obj = float(lam @ np.array([1, mu, m2, m3]))
            slack = f - q
            rec.update({"G3": G3, "primal_Eexp": obj, "dual_coeffs": [float(x) for x in lam], "dual_obj": dual_obj,
                        "dual_obj_minus_primal": dual_obj - obj, "min_slack": float(slack.min()), "max_dual_violation": float(max(0, -slack.min())),
                        "contacts": [float(x) for x in grid[slack < 1e-7]], "G3_le_g": bool(G3 <= g + 1e-9), "g_minus_G3": g - G3})
            sumG += G3
        out["levels"].append(rec)
    RJ = p31["R_J"]; R2 = p31["R2"]
    out["sum_G3"] = sumG; out["sum_g"] = sum(r["g_actual"] for r in out["levels"])
    out["minus_RJ"] = -RJ; out["sumG3_minus_minusRJ"] = sumG - (-RJ)
    out["RJ_plus_sumG3"] = RJ + sumG; out["c_env3"] = (RJ + sumG) / 9
    out["test_sumG3_ge_minusRJ"] = bool(sumG >= -RJ)
    out["R2"] = R2; out["R_J"] = RJ
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase32_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs: files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase32_files"] = sorted(files)
    with open(os.path.join(OUT_ROOT, "phase32_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for r in out["levels"]:
        print(r["i"], "mu", r["mu"], "var", r["var"], "m2", r["m2"], "m3", r["m3"], "Cmin", r["C_min"], "Ymax", r["Y_max"], "g", r["g_actual"], "G3", r.get("G3"), "diff", r.get("g_minus_G3"), "slack", r.get("min_slack"))
    print("sumG3", sumG, "-RJ", -RJ, "RJ+sumG3", RJ + sumG, "cenv3", (RJ + sumG) / 9, "pass test", out["test_sumG3_ge_minusRJ"])
    print("files", files)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
