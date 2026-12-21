#!/usr/bin/env python3
"""Independent EXACT-RATIONAL Krawczyk audit of Pod T phase4 general-map
Krawczyk64 certificate for E77_9_rank(7,7,7)_sz33.

No reliance on float interval arithmetic for the certificate:
  * T = E77_9 support from phase2 w4 escape77_milp + diagonal ones (exact ints)
  * numeric center proposal only from their find_D4_numeric(seed31)
  * rational center x0 = round(xstar, 1e6)
  * exact residual F0, exact Jacobian J at x0
  * simple rational radius r0=1e-6 and rational B = rounded float inv(Jsel)
  * exact Fraction interval enclosure J(X) over the full box
  * exact Krawczyk operator K(X)=m - B F(m)+(I-BJ(X))(X-m)
Strict inclusion K(X) inside interior(X) proves existence of a real solution
(A,B,C) of (A tensor B tensor C)T=D4 on the full 64 equations.
"""
from __future__ import annotations
import hashlib, json, sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
PHASE4 = ROOT.parents[1]
RUNS = ROOT.parents[2]
TSCRIPTS = PHASE4 / "pod_t_tensor" / "agents" / "c7-t-w3" / "scripts"
if str(TSCRIPTS) not in sys.path:
    sys.path.insert(0, str(TSCRIPTS))
F = Fraction
NAME = "E77_9_rank(7, 7, 7)_sz33"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


# ---------------- exact tensor / map functions ----------------
def mapvals(x):
    vals = [F(v) for v in x]
    A = [[vals[m * 28 + i * 7 + u] for u in range(7)] for m, i in [(0, r) for r in range(4)]]
    B = [[vals[28 + i * 7 + u] for u in range(7)] for i in range(4)]
    C = [[vals[56 + i * 7 + u] for u in range(7)] for i in range(4)]
    return [A, B, C]


def phi_exact(x, Tnz):
    maps = mapvals(x)
    out = []
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                s = F(0)
                for (u, a, b), tv in Tnz.items():
                    s += tv * maps[0][o0][u] * maps[1][o1][a] * maps[2][o2][b]
                out.append(s)
    return out


def deriv_exact_for_col(maps, Tnz, col):
    """Exact derivative vector (64) of Phi wrt variable col at point maps."""
    d = [F(0)] * 64
    if col < 56:
        m = col // 28; rem = col % 28; row, u = divmod(rem, 7)
        for o0 in range(4):
            for o1 in range(4):
                for o2 in range(4):
                    o = [o0, o1, o2]
                    if o[m] != row:
                        continue
                    idx = o0 * 16 + o1 * 4 + o2
                    s = F(0)
                    if m == 0:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a0 != u: continue
                            s += tv * maps[1][o1][a1] * maps[2][o2][a2]
                    elif m == 1:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a1 != u: continue
                            s += tv * maps[0][o0][a0] * maps[2][o2][a2]
                    else:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a2 != u: continue
                            s += tv * maps[0][o0][a0] * maps[1][o1][a1]
                    d[idx] = s
    else:
        rem = col - 56; row, u = divmod(rem, 7)
        for o0 in range(4):
            for o1 in range(4):
                for o2 in range(4):
                    if o2 != row: continue
                    idx = o0 * 16 + o1 * 4 + o2
                    s = F(0)
                    for (a0, a1, a2), tv in Tnz.items():
                        if a2 != u: continue
                        s += tv * maps[0][o0][a0] * maps[1][o1][a1]
                    d[idx] = s
    return d


def deriv_interval_for_col(mapsiv, Tnz, col):
    """Exact Fraction interval derivative vector (64) over box mapsiv."""
    import audit_krawczyk40_exact as a40  # reuse exact interval ops
    iv_mul, iv_add = a40.iv_mul, a40.iv_add
    d = [(F(0), F(0))] * 64
    if col < 56:
        m = col // 28; rem = col % 28; row, u = divmod(rem, 7)
        for o0 in range(4):
            for o1 in range(4):
                for o2 in range(4):
                    o = [o0, o1, o2]
                    if o[m] != row: continue
                    idx = o0 * 16 + o1 * 4 + o2
                    acc = (F(0), F(0))
                    if m == 0:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a0 != u: continue
                            prod = (tv, tv)
                            prod = iv_mul(prod, mapsiv[1][o1][a1]); prod = iv_mul(prod, mapsiv[2][o2][a2])
                            acc = iv_add(acc, prod)
                    elif m == 1:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a1 != u: continue
                            prod = (tv, tv)
                            prod = iv_mul(prod, mapsiv[0][o0][a0]); prod = iv_mul(prod, mapsiv[2][o2][a2])
                            acc = iv_add(acc, prod)
                    else:
                        for (a0, a1, a2), tv in Tnz.items():
                            if a2 != u: continue
                            prod = (tv, tv)
                            prod = iv_mul(prod, mapsiv[0][o0][a0]); prod = iv_mul(prod, mapsiv[1][o1][a1])
                            acc = iv_add(acc, prod)
                    d[idx] = acc
    else:
        rem = col - 56; row, u = divmod(rem, 7)
        for o0 in range(4):
            for o1 in range(4):
                for o2 in range(4):
                    if o2 != row: continue
                    idx = o0 * 16 + o1 * 4 + o2
                    acc = (F(0), F(0))
                    for (a0, a1, a2), tv in Tnz.items():
                        if a2 != u: continue
                        prod = (tv, tv)
                        prod = iv_mul(prod, mapsiv[0][o0][a0]); prod = iv_mul(prod, mapsiv[1][o1][a1])
                        acc = iv_add(acc, prod)
                    d[idx] = acc
    return d


def audit_one(name, krec, source_path=None):
    import numpy as np
    import p4_krawczyk_general as K
    import w3p4_lib as L
    import audit_krawczyk40_exact as a40
    Tnest = K.get_T_by_name(name)
    Tnz = {}
    for u in range(7):
        for a in range(7):
            for b in range(7):
                v = F(Tnest[u][a][b])
                if v != 0:
                    Tnz[(u, a, b)] = v
    if krec.get("xstar_maps_flat_float_84"):
        xs = list(krec["xstar_maps_flat_float_84"])
    else:
        Tn = np.asarray(L.T_to_numpy(Tnest))
        rn, xs = L.find_D4_numeric(Tn, restarts=8, seed=31, max_nfev=300)
        assert rn < 1e-11, rn
    D = 10 ** 6
    x0 = [F(int(round(float(v) * D)), D) for v in xs]
    rows = [(i, j, k) for i in range(4) for j in range(4) for k in range(4)]
    free = list(krec["free_vars"]); fixed = list(krec["fixed_vars"])
    assert sorted(free + fixed) == list(range(84)) and len(free) == 64
    maps0 = mapvals(x0)
    Phi0 = phi_exact(x0, Tnz)
    F0 = [Phi0[idx] - (F(1) if rows[idx][0] == rows[idx][1] == rows[idx][2] else F(0)) for idx in range(64)]
    cols = [deriv_exact_for_col(maps0, Tnz, c) for c in free]
    J = [[cols[j][idx] for j in range(64)] for idx in range(64)]
    Jnum = np.array([[float(J[i][j]) for j in range(64)] for i in range(64)])
    Bf = np.linalg.inv(Jnum)
    results = {}
    for Bden in (10 ** 8, 10 ** 10):
        B = [[F(int(round(float(Bf[i][j]) * Bden)), Bden) for j in range(64)] for i in range(64)]
        for r0 in (F(1, 10 ** 6), F(2, 10 ** 6), F(3, 10 ** 6)):
            Xiv = [None] * 84
            for k in range(84):
                if k in set(free):
                    Xiv[k] = (x0[k] - r0, x0[k] + r0)
                else:
                    Xiv[k] = (x0[k], x0[k])
            mapsiv = []
            for m in range(3):
                mapsiv.append([[Xiv[m * 28 + i * 7 + u] for u in range(7)] for i in range(4)])
            ivcols = [deriv_interval_for_col(mapsiv, Tnz, c) for c in free]
            Jiv = [[ivcols[j][idx] for j in range(64)] for idx in range(64)]
            Biv = [[(B[i][j], B[i][j]) for j in range(64)] for i in range(64)]
            F0iv = [(v, v) for v in F0]
            ziv = [a40.iv_matvec([Biv[i]], F0iv)[0] for i in range(64)]
            BJ = a40.iv_matmul(Biv, Jiv)
            Iiv = [[(F(1), F(1)) if i == j else (F(0), F(0)) for j in range(64)] for i in range(64)]
            Mmat = [[a40.iv_sub(Iiv[i][j], BJ[i][j]) for j in range(64)] for i in range(64)]
            m_ivs = [(x0[free[t]], x0[free[t]]) for t in range(64)]
            Xsel = [(x0[free[t]] - r0, x0[free[t]] + r0) for t in range(64)]
            dx = [a40.iv_sub(Xsel[t], m_ivs[t]) for t in range(64)]
            Mdx = a40.iv_matvec(Mmat, dx)
            Kx = [a40.iv_add(a40.iv_sub(m_ivs[t], ziv[t]), Mdx[t]) for t in range(64)]
            included = all(Kx[t][0] > Xsel[t][0] and Kx[t][1] < Xsel[t][1] for t in range(64))
            margins = [min(Kx[t][0] - Xsel[t][0], Xsel[t][1] - Kx[t][1]) for t in range(64)]
            key = f"Bden={Bden},r={r0}"
            results[key] = {"exact_rational_krawczyk_inclusion": bool(included),
                            "min_margin_exact_float": float(min(margins)),
                            "worst_index": int(min(range(64), key=lambda t: margins[t]))}
            print(name, key, "INCLUDED", included, "margin", float(min(margins)), flush=True)
            if included:
                out = {
                    "name": name, "source": str(source_path or jp), "source_sha256": sha(source_path or jp),
                    "center_denominator": D, "radius_exact": str(r0), "B_denominator": Bden,
                    "exact_F0_max_abs": str(max(abs(v) for v in F0)),
                    "exact_F0_max_abs_float": float(max(abs(v) for v in F0)),
                    "exact_rational_krawczyk_inclusion": True,
                    "min_margin_exact_float": float(min(margins)),
                    "min_margin_exact_str": str(min(margins)),
                    "n_equations": 64, "n_free": 64, "n_fixed": 20,
                    "certifies": "(A tensor B tensor C)T = D4 has a real solution for this sparse tensor; hence Q(T)>=4 (computer-assisted exact rational interval verification)",
                    "attempts": results,
                }
                return out
    return {"name": name, "checks_attempted": results, "exact_rational_krawczyk_inclusion": False}


def main():
    global jp
    runs = ROOT.parents[2]
    # gather Krawczyk64 records from all phase4 Pod T w3 certificate files
    cand_paths = [
        PHASE4 / "pod_t_tensor" / "agents" / "c7-t-w3" / "outputs" / "p4_krawczyk64_certificates.json",
        PHASE4 / "pod_t_tensor" / "agents" / "c7-t-w3" / "outputs" / "p4_krawczyk_general.json",
    ]
    allrec = {}; source_of = {}
    for path in cand_paths:
        if not path.is_file():
            continue
        d = load(path)
        for nm, rec in d.items():
            if not isinstance(rec, dict):
                continue
            # prefer records that have xstar persisted and PASS status
            if nm not in allrec or rec.get("xstar_maps_flat_float_84"):
                allrec[nm] = rec; source_of[nm] = path
    # phase5 Pod T w3 new certificates nested under p5_search.json["krawczyk64_new"]
    p5 = ROOT.parents[2] / "phase5" / "pod_t_tensor" / "agents" / "c7-t-w3" / "outputs" / "p5_search.json"
    if p5.is_file():
        d = load(p5)
        for nm, rec in d.get("krawczyk64_new", {}).items():
            if isinstance(rec, dict):
                allrec[nm] = rec; source_of[nm] = p5
    names = sys.argv[1:] if len(sys.argv) > 1 else sorted([nm for nm, r in allrec.items() if r.get("status") == "KRAWCZYK64_PASS_REAL_D4"])
    out = {"script": "scripts/audit_krawczyk64_exact.py", "source_files": {str(p): sha(p) for p in cand_paths if p.is_file()}, "families": {}}
    for nm in names:
        if nm not in allrec:
            out["families"][nm] = {"error": "not in current Krawczyk64 records"}; continue
        rec = allrec[nm]
        if rec.get("status") != "KRAWCZYK64_PASS_REAL_D4":
            out["families"][nm] = {"status": rec.get("status"), "skipped": True}; continue
        out["families"][nm] = audit_one(nm, rec, source_path=source_of.get(nm))
    out["status"] = "EXACT_RATIONAL_KRAWCZYK64_AUDIT_COMPLETE"
    out["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(out, indent=2, sort_keys=True) + "\n"
    (ROOT / "outputs" / "krawczyk64_exact_audit.json").write_text(blob, encoding="utf-8")
    print("WROTE", ROOT / "outputs" / "krawczyk64_exact_audit.json", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
