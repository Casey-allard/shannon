#!/usr/bin/env python3
"""w5 Phase-27 independent audit of n=6 hitting-plane crystal K."""
import itertools, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LN = math.log(1 / U1)
V1 = np.array([1, 1, 2, 4, 6, 4]); V2 = np.array([5, 3, 2, 1, 5, 6]); N = 6


def phi7(C):
    C = min(1.0, max(1.0 / 7.0, float(C))); best = float("inf")
    for mm in range(1, 8):
        if abs(C - 1.0 / mm) < 1e-12:
            best = min(best, math.log(mm))
        if mm == 1:
            continue
        for k in range(1, mm):
            pp = k / mm; var = C / mm - 1.0 / (mm * mm)
            if var < -1e-14:
                continue
            var = max(0.0, var); d = math.sqrt(var / (pp * (1 - pp)))
            b = 1.0 / mm + (1 - pp) * d; a = 1.0 / mm - pp * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(0.0, a); b = max(0.0, b)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((mm - k) * a * math.log(a))
            best = min(best, H)
    return best


def W1mat():
    M = np.eye(7)
    for i in range(7):
        M[i, (i + 1) % 7] = U1; M[i, (i - 1) % 7] = U1
    return M


def W6_apply(p_arr):
    arr = p_arr.reshape([7] * N); M = W1mat()
    for ax in range(N):
        arr = np.moveaxis(np.tensordot(M, arr, axes=([0], [ax])), 0, ax)
    return arr.ravel()


def main():
    out = {"u1": U1, "theta": TH, "V1": V1.tolist(), "V2": V2.tolist()}
    # K enumeration and checks
    K = []
    for a in range(7):
        for b in range(7):
            k = tuple((a * V1[j] + b * V2[j]) % P for j in range(N)); K.append(k)
    Kset = set(K); nonzero = [k for k in K if any(k)]
    hit = [any(v in (3, 4) for v in k) for k in nonzero]
    D6 = {tuple((x) % P for x in d) for d in itertools.product((-1, 0, 1), repeat=N)}
    D6big = {tuple((x) % P for x in d) for d in itertools.product((-2, -1, 0, 1, 2), repeat=N)}
    out["K_checks"] = {"size": len(K), "nonzero": len(nonzero), "all_hit_3_or_4": bool(all(hit)),
                       "KcapD6_size": sum(1 for k in nonzero if k in D6),
                       "KcapD6big_size": sum(1 for k in nonzero if k in D6big),
                       "basis_v1_v2_independent": bool(np.linalg.matrix_rank(np.array([V1, V2])) == 2)}
    # Kperp
    supp = []
    for x in itertools.product(range(7), repeat=N):
        if sum(V1[j] * x[j] for j in range(N)) % P == 0 and sum(V2[j] * x[j] for j in range(N)) % P == 0:
            supp.append(x)
    out["Kperp"] = {"size": len(supp), "expected": 2401}
    smap = {x: i for i, x in enumerate(supp)}
    # p array and W6p residual
    p_arr = np.zeros(7 ** N)
    for x in supp:
        ix = 0
        for d in x:
            ix = ix * 7 + d
        p_arr[ix] = 1 / len(supp)
    Wp = W6_apply(p_arr)
    out["P6"] = {"m_expected": TH ** (-N), "max_abs_W6p_minus_theta_minus6": float(np.max(np.abs(Wp - TH ** (-N)))),
                 "p_min": float(p_arr.min()), "p_sum": float(p_arr.sum()), "support": int((p_arr > 0).sum())}
    # q pairs: v_xy=p_y W_xy, rs_x=sum_y v
    mval = TH ** (-N); probs = {x: 1 / len(supp) for x in supp}
    vpairs = []; rs = [0.0] * len(supp); Ea_num = 0.0; Cfull = 0.0
    for i, x in enumerate(supp):
        choices = [[(x[j] + d) % P for d in (0, 1, -1)] for j in range(N)]
        for y in itertools.product(*choices):
            j = smap.get(y)
            if j is None:
                continue
            a = sum(1 for t in range(N) if x[t] != y[t]); v = probs[y] * (U1 ** a)
            vpairs.append((i, j, a, v)); rs[i] += v; Ea_num += probs[x] * v * a
    for i in range(len(supp)):
        Cfull += probs[supp[i]] * sum((v / rs[i]) ** 2 for ii, j, a, v in vpairs if ii == i)
    Ea = Ea_num / mval
    target = Ea * LN
    EC = [0.0] * N; Elog = [0.0] * N; Ephi = [0.0] * N
    for pos in range(N):
        groups = {}
        for i, j, a, v in vpairs:
            if v <= 1e-300:
                continue
            y = supp[j]; key = (i, y[:pos]); g = groups.setdefault(key, [0.0] * 7); g[y[pos]] += v
        for (i, pref), mass in groups.items():
            Pp = sum(mass)
            if Pp <= 1e-300:
                continue
            dist = np.array(mass) / Pp; C = float(np.sum(dist * dist))
            wt = probs[supp[i]] * (Pp / rs[i])
            EC[pos] += wt * C; Elog[pos] += wt * (-math.log(C)); Ephi[pos] += wt * phi7(C)
    H = math.log(len(supp)); L = N * math.log(TH)
    vals = {"Ea": Ea, "Lambda": Ea / N, "target": target, "C_full": Cfull,
            "EC": EC, "R_J": sum(-math.log(x) for x in EC) - target,
            "R2": sum(Elog) - target, "R_phi": sum(Ephi) - target,
            "R_full": -math.log(Cfull) - target, "H": H, "L": L, "H_minus_L": H - L,
            "Elog": Elog, "Ephi": Ephi, "pairs": len(vpairs), "rs_minmax": [min(rs), max(rs)]}
    out["values"] = vals
    out["expected"] = {"Ea": 2.012287189, "C_full": 0.3264058684, "R_full": -0.0653470008,
                       "R_J": 0.105648767, "R2": 0.190253473, "R_phi": 0.32882, "H_minus_L": 4.47989}
    # scan worker files
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase27_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                pth = os.path.join(root, f)
                if pth.endswith((".json", ".npy", ".npz", ".md", ".txt")):
                    files.append(os.path.relpath(pth, POD))
    out["phase27_files"] = sorted(files)
    out["pass"] = bool(out["K_checks"]["all_hit_3_or_4"] and out["K_checks"]["KcapD6_size"] == 0 and out["K_checks"]["KcapD6big_size"] == 0
                       and out["Kperp"]["size"] == 2401 and out["P6"]["max_abs_W6p_minus_theta_minus6"] < 1e-12
                       and abs(vals["R_full"] - (-0.0653470008)) < 1e-7 and abs(vals["R_J"] - 0.105648767) < 1e-7)
    with open(os.path.join(OUT_ROOT, "phase27_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("K checks", out["K_checks"]); print("Kperp", out["Kperp"]); print("P6", out["P6"])
    print("values", {k: vals[k] for k in ("Ea", "C_full", "target", "R_full", "R_J", "R2", "R_phi", "H_minus_L", "pairs")})
    print("workers", files[:30]); print("PASS", out["pass"]); return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
