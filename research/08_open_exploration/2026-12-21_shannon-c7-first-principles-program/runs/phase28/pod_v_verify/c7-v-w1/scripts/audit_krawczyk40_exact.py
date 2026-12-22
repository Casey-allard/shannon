#!/usr/bin/env python3
"""Independent EXACT-RATIONAL Krawczyk check of Pod T w3 repaired 40x40 certificate.

Uses exact Fraction intervals (no float interval library dependence) for:
  * tensor T = O34_allones from phase1 w2 data (read-only snapshot path)
  * symmetric ansatz maps (M,M,C) with mode swap pair from p2_krawczyk40.json
  * all 40 distinct symmetric output equations (10 unordered mode pairs x 4)
  * 40 free variables selected by their complete-pivoting rank-40 point
  * rational center x0 = round(xstar, 1e6), exact residual F0, exact Jacobian
  * exact rational B = rounded float inverse of Jnum (any fixed B works)
  * interval K(X) = m - B F(m) + (I - B J(X))(X - m)
and checks strict inclusion K(X) subset interior(X).

The numeric least-squares solver is used ONLY to propose the center xstar; the
certificate itself is verified entirely over Q.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CAMPAIGN = ROOT.parents[3]
PHASE2 = ROOT.parents[1]
PHASE1 = CAMPAIGN / "runs" / "phase1"

F = Fraction


def closed_adj(u, v):
    return u == v or (u - v) % 7 in (1, 6)


def mask77(fam):
    S = {"357": (3, 5, 7), "367": (3, 6, 7), "567": (5, 6, 7)}[fam]
    def ok(u, a, b):
        r = 0
        if closed_adj(u, a): r |= 1
        if closed_adj(u, b): r |= 2
        if closed_adj(a, b): r |= 4
        return any((r & s) == s for s in S)
    return ok


def build_O34(fam):
    p = PHASE1 / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json"
    with open(p, encoding="utf-8") as fh:
        inv = json.load(fh)
    entries = [tuple(int(x) for x in t) for t in inv[fam]["O34"]]
    T = {(v, v, v): F(1) for v in range(7)}
    for t in entries:
        assert mask77(fam)(*t), t
        assert t not in T
        T[t] = F(1)
    return T


def unpack(x, swap):
    M = [[x[r * 7 + c] for c in range(7)] for r in range(4)]
    C = [[x[28 + r * 7 + c] for c in range(7)] for r in range(4)]
    maps = [None, None, None]
    maps[swap[0]] = M
    maps[swap[1]] = M
    rem = [k for k in range(3) if k not in swap][0]
    maps[rem] = C
    return maps


def phi_exact(x, swap, T):
    maps = unpack([F(v) for v in x], swap)
    out = {}
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                out[(o0, o1, o2)] = sum(
                    (maps[0][o0][t[0]] * maps[1][o1][t[1]] * maps[2][o2][t[2]] * tv
                     for t, tv in T.items()), F(0))
    return out


def deriv_exact(xbase, swap, T, wrt, row, u):
    """Exact derivative of Phi at xbase wrt variable (mode-group, row,u)."""
    maps = unpack([F(v) for v in xbase], swap)
    rem = [k for k in range(3) if k not in swap][0]
    out = {}
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                o = (o0, o1, o2)
                val = F(0)
                for t, tv in T.items():
                    if wrt == "M":
                        good = t[swap[0]] == u and o[swap[0]] == row
                        if not good:
                            # also could map via swap[1] but M is shared: derivative wrt M gets contributions
                            pass
                        # derivative wrt shared M[row,u] = derivative wrt A_swap0[row,u] + derivative wrt A_swap1[row,u]
                        for mode in swap:
                            if t[mode] != u or o[mode] != row:
                                continue
                            prod = F(1)
                            for m2 in range(3):
                                if m2 != mode:
                                    if m2 == 0:
                                        prod *= maps[0][o0][t[0]]
                                    elif m2 == 1:
                                        prod *= maps[1][o1][t[1]]
                                    else:
                                        prod *= maps[2][o2][t[2]]
                            val += prod * tv
                    else:
                        if t[rem] != u or o[rem] != row:
                            continue
                        prod = F(1)
                        for m2 in range(3):
                            if m2 != rem:
                                if m2 == 0:
                                    prod *= maps[0][o0][t[0]]
                                elif m2 == 1:
                                    prod *= maps[1][o1][t[1]]
                                else:
                                    prod *= maps[2][o2][t[2]]
                        val += prod * tv
                out[o] = val
    return out


# ---------- exact rational interval arithmetic ----------
def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def iv_scale(a, c):
    c = F(c)
    if c >= 0:
        return (a[0] * c, a[1] * c)
    return (a[1] * c, a[0] * c)


def iv_add_pt(a, pt):
    return (a[0] + pt, a[1] + pt)


def deriv_interval(mapsiv, T, wrt, row, u, swap):
    out = {}
    rem = [k for k in range(3) if k not in swap][0]
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                o = (o0, o1, o2)
                acc = (F(0), F(0))
                for t, tv in T.items():
                    modes = swap if wrt == "M" else (rem,)
                    for mode in modes:
                        if t[mode] != u or o[mode] != row:
                            continue
                        prod = (tv, tv)
                        for m2 in range(3):
                            if m2 != mode:
                                if m2 == 0:
                                    prod = iv_mul(prod, mapsiv[0][o0][t[0]])
                                elif m2 == 1:
                                    prod = iv_mul(prod, mapsiv[1][o1][t[1]])
                                else:
                                    prod = iv_mul(prod, mapsiv[2][o2][t[2]])
                        acc = iv_add(acc, prod)
                out[o] = acc
    return out


def iv_matvec(M, v):
    out = []
    for row in M:
        acc = (F(0), F(0))
        for a, b in zip(row, v):
            acc = iv_add(acc, iv_mul(a, b))
        out.append(acc)
    return out


def iv_matmul(A, B):
    n, k, m = len(A), len(A[0]), len(B[0])
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            acc = (F(0), F(0))
            for t in range(k):
                acc = iv_add(acc, iv_mul(A[i][t], B[t][j]))
            row.append(acc)
        out.append(row)
    return out


def main() -> int:
    scripts = PHASE2 / "pod_t_tensor" / "agents" / "c7-t-w3" / "scripts"
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    sys.dont_write_bytecode = True
    import numpy as np
    from p2_o34_probe import find_sym_numeric
    from p2_krawczyk40 import distinct_rows

    with open(PHASE2 / "pod_t_tensor" / "agents" / "c7-t-w3" / "outputs" / "p2_krawczyk40.json", encoding="utf-8") as fh:
        k40 = json.load(fh)
    out = {"script": "scripts/audit_krawczyk40_exact.py", "families": {}}
    for fam in ("357", "367"):
        rec = k40["families"][fam]
        if rec.get("status") != "KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS":
            out["families"][fam] = {"status": rec.get("status"), "checked": False}
            continue
        swap = tuple(rec["swap"])
        T = build_O34(fam)
        Tnested = [[[T.get((u, a, b), F(0)) for b in range(7)] for a in range(7)] for u in range(7)]
        # numeric center proposal only
        val, xstar = find_sym_numeric(Tnested, swap=swap, restarts=1, seed=int(rec["rank40_seed"]), max_nfev=120)
        assert val < 1e-10, val
        D = 10 ** 6
        x0 = [F(int(round(float(v) * D)), D) for v in xstar]
        rows = distinct_rows(swap)
        triples = [(r // 16, (r // 4) % 4, r % 4) for r in rows]
        free = list(rec["free_vars"])
        assert len(rows) == 40 and len(free) == 40
        # exact residual F0 on the 40 distinct rows
        Phi0 = phi_exact(x0, swap, T)
        F0 = [Phi0[o] - (F(1) if o[0] == o[1] == o[2] else F(0)) for o in triples]
        # exact Jacobian columns at x0, restricted to 40 rows
        cols = []
        for c in free:
            if c < 28:
                row, u = divmod(c, 7)
                d = deriv_exact(x0, swap, T, "M", row, u)
            else:
                row, u = divmod(c - 28, 7)
                d = deriv_exact(x0, swap, T, "C", row, u)
            cols.append([d[o] for o in triples])
        J = [[cols[j][i] for j in range(40)] for i in range(40)]
        # exact z = J^{-1} F0
        from shannon_calib.fields import solve_field_linear
        z = solve_field_linear(J, F0, zero=F(0))
        assert z is not None
        zmax = max(abs(v) for v in z)
        r0 = max(4 * zmax, F(1, 10 ** 8))
        # B: rounded float inverse of exact J (any fixed rational B is valid)
        Jnum = np.array([[float(J[i][j]) for j in range(40)] for i in range(40)])
        Bf = np.linalg.inv(Jnum)
        B = [[F(int(round(float(Bf[i][j]) * 10 ** 12)), 10 ** 12) for j in range(40)] for i in range(40)]
        # intervals: free vars [x0-r0, x0+r0], fixed exact points
        Xiv = []
        for k in range(56):
            if k in set(free):
                Xiv.append((x0[k] - r0, x0[k] + r0))
            else:
                Xiv.append((x0[k], x0[k]))
        Miv = [[Xiv[r * 7 + c] for c in range(7)] for r in range(4)]
        Civ = [[Xiv[28 + r * 7 + c] for c in range(7)] for r in range(4)]
        mapsiv = [None, None, None]
        mapsiv[swap[0]] = Miv
        mapsiv[swap[1]] = Miv
        rem = [k for k in range(3) if k not in swap][0]
        mapsiv[rem] = Civ
        # interval Jacobian J(X) over box for 40 free columns
        ivcols = []
        for c in free:
            if c < 28:
                row, u = divmod(c, 7)
                d = deriv_interval(mapsiv, T, "M", row, u, swap)
            else:
                row, u = divmod(c - 28, 7)
                d = deriv_interval(mapsiv, T, "C", row, u, swap)
            ivcols.append([d[o] for o in triples])
        Jiv = [[ivcols[j][i] for j in range(40)] for i in range(40)]
        # B as point intervals
        Biv = [[(B[i][j], B[i][j]) for j in range(40)] for i in range(40)]
        # z_iv = B * F0 (point intervals from exact F0)
        F0iv = [(v, v) for v in F0]
        ziv = [iv_matvec([Biv[i]], F0iv)[0] for i in range(40)]
        BJ = iv_matmul(Biv, Jiv)
        Iiv = [[(F(1), F(1)) if i == j else (F(0), F(0)) for j in range(40)] for i in range(40)]
        Mmat = [[iv_sub(Iiv[i][j], BJ[i][j]) for j in range(40)] for i in range(40)]
        m_ivs = [(x0[free[i]], x0[free[i]]) for i in range(40)]
        Xsel = [(x0[free[i]] - r0, x0[free[i]] + r0) for i in range(40)]
        dx = [iv_sub(Xsel[i], m_ivs[i]) for i in range(40)]
        Mdx = iv_matvec(Mmat, dx)
        Kx = [iv_add(iv_sub(m_ivs[i], ziv[i]), Mdx[i]) for i in range(40)]
        included = all(Kx[i][0] > Xsel[i][0] and Kx[i][1] < Xsel[i][1] for i in range(40))
        margins = [min(Kx[i][0] - Xsel[i][0], Xsel[i][1] - Kx[i][1]) for i in range(40)]
        out["families"][fam] = {
            "checked": True,
            "swap": list(swap),
            "n_distinct_equations": 40,
            "center_denominator": D,
            "exact_F0_max_abs": str(max(abs(v) for v in F0)),
            "zmax_exact_float": float(zmax),
            "radius_exact": str(r0),
            "B_denominator": 10 ** 12,
            "exact_rational_krawczyk_inclusion": bool(included),
            "min_margin_exact_float": float(min(margins)),
            "min_margin_exact_str": str(min(margins)),
            "all_40_distinct_eqs": True,
        }
    out["status"] = "EXACT_RATIONAL_KRAWCZYK40_AUDIT_COMPLETE"
    out["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(out, indent=2, sort_keys=True) + "\n"
    (ROOT / "outputs" / "krawczyk40_exact_audit.json").write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
