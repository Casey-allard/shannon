#!/usr/bin/env python3
"""Phase 4 w1: exact-rational Krawczyk certificate on a full 64-row square
subsystem (20 variables fixed) for O34_allones F567, starting from a general
(non-symmetric) numeric solution from search_general_o34.py.

All interval arithmetic is exact over fractions.Fraction.  If the Krawczyk
operator maps a box X strictly into its interior, interval Newton/Krawczyk
proves existence of a real root of the 64 square polynomial equations inside X;
this certifies (A x B x C)T = c D4 over R, hence Q(T)>=4 over C.

Outputs ../outputs/krawczyk_general_F567.json and .log
"""
import sys, os, json, math, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import qr

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
INV = os.path.join(ROOT, "runs", "phase1", "pod_t_tensor", "agents", "c7-t-w2", "outputs", "phase1_invariants.json")
NUM = os.path.join(HERE, "..", "outputs", "numeric_general_o34.json")
P_LIST = [1000003, 1000033]

with open(INV) as fh:
    INVJ = json.load(fh)

def build_T(fam):
    T = np.zeros((7, 7, 7))
    for v in range(7):
        T[v, v, v] = 1.0
    for (u, a, b) in INVJ[fam]["O34"]:
        T[u, a, b] = 1.0
    return T

D4np = np.zeros((4, 4, 4))
for i in range(4):
    D4np[i, i, i] = 1.0
D4flat = [1 if (i == j == k) else 0 for i in range(4) for j in range(4) for k in range(4)]

def unpack_maps_vec(x):
    return (np.asarray(x[:28], float).reshape(4, 7),
            np.asarray(x[28:56], float).reshape(4, 7),
            np.asarray(x[56:84], float).reshape(4, 7))

def phi_float(x, T):
    A, B, C = unpack_maps_vec(x)
    return np.einsum('ia,jb,kc,abc->ijk', A, B, C, T).ravel()

def jac_float(x, T):
    """64 x 84 numeric Jacobian of (A x B x C)T - D4 wrt A,B,C entries."""
    A, B, C = unpack_maps_vec(x)
    J = np.zeros((64, 84))
    # loop support triples with nonzero T
    supp = [(i, j, k, T[i, j, k]) for i in range(7) for j in range(7) for k in range(7) if T[i, j, k] != 0]
    for (a, b, c, val) in supp:
        # d/dA[i,a]: output (i,j,k) += B[j,b]C[k,c] val
        for i in range(4):
            for j in range(4):
                bj = B[j, b]
                if bj == 0: continue
                for k in range(4):
                    ck = C[k, c]
                    if ck == 0: continue
                    row = (i * 4 + j) * 4 + k
                    J[row, i * 7 + a] += val * bj * ck
                    J[row, 28 + j * 7 + b] += val * A[i, a] * ck
                    J[row, 56 + k * 7 + c] += val * A[i, a] * bj
    return J

def rank_mod_rows(rows, p):
    a = [[int(x) % p for x in r] for r in rows]
    if not a: return 0, []
    m = len(a); n = len(a[0]); r = 0; pivcols = []
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c]: piv = i; break
        if piv is None: continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c]:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(n)]
        pivcols.append(c); r += 1
        if r == m: break
    return r, pivcols

def frac_m(rows, p):
    out = []
    for r in rows:
        rr = []
        for v in r:
            v = Fraction(v)
            rr.append(int(v.numerator % p) * pow(int(v.denominator % p), p - 2, p) % p)
        out.append(rr)
    return out

def rank_exact_mod(rows):
    r1, _ = rank_mod_rows(frac_m(rows, P_LIST[0]), P_LIST[0])
    r2, _ = rank_mod_rows(frac_m(rows, P_LIST[1]), P_LIST[1])
    return r1, r2

# ---------------- exact evaluation of Phi and Jacobian over Fractions ----------------
def phi_frac(xlist, supp):
    # xlist length 84 Fractions, supp list (a,b,c,val int/Fraction)
    A = [xlist[i * 7:(i + 1) * 7] for i in range(4)]
    B = [xlist[28 + i * 7:28 + (i + 1) * 7] for i in range(4)]
    C = [xlist[56 + i * 7:56 + (i + 1) * 7] for i in range(4)]
    out = [Fraction(0)] * 64
    for (a, b, c, val) in supp:
        val = Fraction(val)
        for i in range(4):
            ai = A[i][a]
            if ai == 0: continue
            for j in range(4):
                bj = B[j][b]
                if bj == 0: continue
                for k in range(4):
                    ck = C[k][c]
                    if ck == 0: continue
                    out[(i * 4 + j) * 4 + k] += val * ai * bj * ck
    return out

def jac_frac(xlist, supp, cols):
    """Exact Fraction Jacobian columns `cols` (list of ints 0..83), returns list of rows 64 x len(cols)."""
    A = [xlist[i * 7:(i + 1) * 7] for i in range(4)]
    B = [xlist[28 + i * 7:28 + (i + 1) * 7] for i in range(4)]
    C = [xlist[56 + i * 7:56 + (i + 1) * 7] for i in range(4)]
    out = [[Fraction(0)] * len(cols) for _ in range(64)]
    for ci, col in enumerate(cols):
        if col < 28:
            i, a = divmod(col, 7)
            for (ta, b, c, val) in supp:
                if ta != a: continue
                val = Fraction(val)
                for j in range(4):
                    bj = B[j][b]
                    if bj == 0: continue
                    for k in range(4):
                        ck = C[k][c]
                        if ck == 0: continue
                        out[(i * 4 + j) * 4 + k][ci] += val * bj * ck
        elif col < 56:
            j, b = divmod(col - 28, 7)
            for (a, tb, c, val) in supp:
                if tb != b: continue
                val = Fraction(val)
                for i in range(4):
                    ai = A[i][a]
                    if ai == 0: continue
                    for k in range(4):
                        ck = C[k][c]
                        if ck == 0: continue
                        out[(i * 4 + j) * 4 + k][ci] += val * ai * ck
        else:
            k, c = divmod(col - 56, 7)
            for (a, b, tc, val) in supp:
                if tc != c: continue
                val = Fraction(val)
                for i in range(4):
                    ai = A[i][a]
                    if ai == 0: continue
                    for j in range(4):
                        bj = B[j][b]
                        if bj == 0: continue
                        out[(i * 4 + j) * 4 + k][ci] += val * ai * bj
    return out

# ---------------- exact interval arithmetic (Fractions) ----------------
def iv_add(a, b): return (a[0] + b[0], a[1] + b[1])
def iv_sub(a, b): return (a[0] - b[1], a[1] - b[0])
def iv_neg(a): return (-a[1], -a[0])
def iv_mul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(ps), max(ps))
def iv_scale(a, c): return (a[0] * c, a[1] * c) if c >= 0 else (a[1] * c, a[0] * c)
def iv_contains(outer, inner): return outer[0] <= inner[0] and inner[1] <= outer[1]
def iv_strict_inside(inner, outer): return outer[0] < inner[0] and inner[1] < outer[1]

def jac_interval(xiv, supp, cols):
    """x_lists of interval pairs length 84; returns 64 x len(cols) interval matrix."""
    out = [[(Fraction(0), Fraction(0))] * len(cols) for _ in range(64)]
    for ci, col in enumerate(cols):
        if col < 28:
            i, a = divmod(col, 7)
            for (ta, b, c, val) in supp:
                if ta != a: continue
                val = Fraction(val)
                for j in range(4):
                    bj = xiv[28 + j * 7 + b]
                    for k in range(4):
                        ck = xiv[56 + k * 7 + c]
                        prod = iv_mul(iv_mul(bj, ck), (val, val))
                        row = (i * 4 + j) * 4 + k
                        out[row][ci] = iv_add(out[row][ci], prod)
        elif col < 56:
            j, b = divmod(col - 28, 7)
            for (a, tb, c, val) in supp:
                if tb != b: continue
                val = Fraction(val)
                for i in range(4):
                    ai = xiv[i * 7 + a]
                    for k in range(4):
                        ck = xiv[56 + k * 7 + c]
                        prod = iv_mul(iv_mul(ai, ck), (val, val))
                        row = (i * 4 + j) * 4 + k
                        out[row][ci] = iv_add(out[row][ci], prod)
        else:
            k, c = divmod(col - 56, 7)
            for (a, b, tc, val) in supp:
                if tc != c: continue
                val = Fraction(val)
                for i in range(4):
                    ai = xiv[i * 7 + a]
                    for j in range(4):
                        bj = xiv[28 + j * 7 + b]
                        prod = iv_mul(iv_mul(ai, bj), (val, val))
                        row = (i * 4 + j) * 4 + k
                        out[row][ci] = iv_add(out[row][ci], prod)
    return out

def iv_matvec(M, v):
    n = len(M)
    out = []
    for i in range(n):
        acc = (Fraction(0), Fraction(0))
        for j in range(len(v)):
            if M[i][j][0] == 0 and M[i][j][1] == 0: continue
            acc = iv_add(acc, iv_mul(M[i][j], v[j]))
        out.append(acc)
    return out

def iv_matmul(M, N):
    r = len(M); m = len(N); c = len(N[0])
    out = [[(Fraction(0), Fraction(0))] * c for _ in range(r)]
    for i in range(r):
        for k in range(m):
            if M[i][k][0] == 0 and M[i][k][1] == 0: continue
            for j in range(c):
                if N[k][j][0] == 0 and N[k][j][1] == 0: continue
                out[i][j] = iv_add(out[i][j], iv_mul(M[i][k], N[k][j]))
    return out

def to_frac_list(vals, limit_den=10**6):
    return [Fraction(float(v)).limit_denominator(limit_den) for v in vals]

def main(fam="567"):
    t0 = time.time()
    with open(NUM) as fh:
        num = json.load(fh)
    rec = num[fam]
    good = [r for r in rec["runs"] if "x" in r]
    good.sort(key=lambda r: (-(r.get("jacobian_numeric_rank") or 0), r["residual"]))
    out = {"fam": fam, "num_converged": len(good), "attempts": []}
    T = build_T(fam)
    supp = [(i, j, k, int(round(T[i, j, k]))) for i in range(7) for j in range(7) for k in range(7) if T[i, j, k] != 0]
    for gi, r in enumerate(good[:4]):
        xstar = np.array(r["x"], float)
        # rational center rounded to 1e-7
        xrat = [Fraction(float(v)).limit_denominator(10**7) for v in xstar]
        xlist = [Fraction(v) for v in xrat]
        # exact Jacobian at rounded center mod primes for pivot selection
        Jex = jac_frac(xlist, supp, list(range(84)))
        # build rows as Fractions -> mod p
        rk1, pivcols = rank_mod_rows(frac_m(Jex, P_LIST[0]), P_LIST[0])
        rk2, _ = rank_mod_rows(frac_m(Jex, P_LIST[1]), P_LIST[1])
        attempt = {"index": gi, "numeric_rank": r.get("jacobian_numeric_rank"),
                   "residual": r["residual"], "exact_rank_at_rounded_center_mod_p": [rk1, rk2],
                   "num_pivot_cols": len(pivcols)}
        if min(rk1, rk2) < 64:
            attempt["status"] = "exact rank at rounded numeric center < 64; cannot select invertible 64x64 submatrix"
            out["attempts"].append(attempt); print(fam, gi, attempt["status"], rk1, rk2, flush=True); continue
        free = sorted(pivcols[:64]); fixed = [c for c in range(84) if c not in free]
        attempt["fixed_vars"] = fixed
        # solve the square system for free variables with fixed values held at rounded center
        x_fix = np.array([float(xrat[c]) for c in fixed])
        def embed(y):
            x = np.array([float(v) for v in xrat], float)
            x[free] = y
            return x
        def res64(y):
            return phi_float(embed(y), T) - D4np.ravel()
        y0_num = np.array([float(xrat[c]) for c in free])
        try:
            sol = least_squares(res64, y0_num, method="lm", max_nfev=2000, ftol=1e-15, xtol=1e-15, gtol=1e-15)
        except Exception as e:
            attempt["status"] = "least_squares failed: " + str(e); out["attempts"].append(attempt); continue
        att = float(np.linalg.norm(sol.fun)); attempt["fixed20_residual_after_refine"] = att
        if att > 1e-10:
            attempt["status"] = "residual after fixing 20 vars too large"; out["attempts"].append(attempt); print(fam,gi,"res",att,flush=True); continue
        ystar = sol.x
        ycenter = [Fraction(float(v)).limit_denominator(10**7) for v in ystar]
        # full rational center xc
        xc = list(xrat)
        for c, v in zip(free, ycenter): xc[c] = v
        G0 = [a - Fraction(b) for a, b in zip(phi_frac(xc, supp), D4flat)]
        Jsel = jac_frac(xc, supp, free)  # 64 x 64 exact Fractions
        Jsel_np = np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
        try:
            Ynp = np.linalg.inv(Jsel_np)
        except Exception as e:
            attempt["status"] = "numeric inverse failed " + str(e); out["attempts"].append(attempt); continue
        # rational preconditioner Y (limit denominator)
        Yrat = [[Fraction(float(Ynp[i][j])).limit_denominator(10**7) for j in range(64)] for i in range(64)]
        ry1, _ = rank_mod_rows(frac_m(Yrat, P_LIST[0]), P_LIST[0])
        ry2, _ = rank_mod_rows(frac_m(Yrat, P_LIST[1]), P_LIST[1])
        attempt["Y_rank_mod_p"] = [ry1, ry2]
        if min(ry1, ry2) < 64:
            # tighten rounding; float inverse should be nonsingular
            Yrat = [[Fraction(float(Ynp[i][j])).limit_denominator(10**9) for j in range(64)] for i in range(64)]
            ry1, _ = rank_mod_rows(frac_m(Yrat, P_LIST[0]), P_LIST[0]); ry2, _ = rank_mod_rows(frac_m(Yrat, P_LIST[1]), P_LIST[1])
            attempt["Y_rank_mod_p"] = [ry1, ry2]
        if min(ry1, ry2) < 64:
            attempt["status"] = "rational preconditioner Y singular mod p"; out["attempts"].append(attempt); continue
        # Krawczyk fixed point z = Y G0 (rational vector), and Y*J interval
        zvec = []
        for i in range(64):
            s = Fraction(0)
            for j in range(64):
                s += Yrat[i][j] * G0[j]
            zvec.append(s)
        Yiv = [[(Yrat[i][j], Yrat[i][j]) for j in range(64)] for i in range(64)]
        Iiv = [[(Fraction(1), Fraction(1)) if i == j else (Fraction(0), Fraction(0)) for j in range(64)] for i in range(64)]
        success = None
        for r_exp in [10, 9, 8, 7, 6, 5, 4, 3]:
            r = Fraction(1, r_exp)
            # full variable interval vector: fixed exact, free [ycenter-r, ycenter+r]
            xiv = [(v, v) for v in xc]
            for c in free:
                xiv[c] = (xc[c] - r, xc[c] + r)
            Jiv = jac_interval(xiv, supp, free)
            YJ = iv_matmul(Yiv, Jiv)
            Mmat = [[iv_sub(Iiv[i][j], YJ[i][j]) for j in range(64)] for i in range(64)]
            dx = [(-r, r) for _ in range(64)]
            Mdx = iv_matvec(Mmat, dx)
            Kiv = []
            for i in range(64):
                # K = ycenter_i - zvec_i + Mdx_i
                base = ycenter[i] - zvec[i]
                Kiv.append((base + Mdx[i][0], base + Mdx[i][1]))
            included = all(Kiv[i][0] > ycenter[i] - r and Kiv[i][1] < ycenter[i] + r for i in range(64))
            margin = min(min(Kiv[i][0] - (ycenter[i] - r), (ycenter[i] + r) - Kiv[i][1]) for i in range(64))
            attempt.setdefault("krawczyk_trials", []).append({"denominator": r_exp, "radius": float(r), "included": bool(included),
                                                               "min_margin_float": float(margin)})
            print(fam, gi, "Krawczyk r=1/10^%d" % r_exp, "included", included, "margin", float(margin), flush=True)
            if included:
                success = {"radius": str(r), "min_margin_exact": str(margin), "min_margin_float": float(margin)}
                break
        if success:
            attempt["status"] = "KRAWCZYK_PASS_FULL64_SQUARE_EXACT_RATIONAL_INTERVALS"
            attempt["krawczyk_certificate"] = success
            # save numeric center and fixed vars for audit
            attempt["ycenter_rational"] = [str(v) for v in ycenter]
            attempt["fixed_center_rational"] = {str(c): str(xc[c]) for c in fixed}
            attempt["Y_denominator_scale"] = "limit_denominator 10^7 (or 10^9 fallback)"
            out["attempts"].append(attempt)
            out["status"] = "CERTIFIED_F567_Q_GE_4_BY_KRAWCZYK_FULL64"
            break
        else:
            attempt["status"] = "Krawczyk inclusion failed for tested radii"
            out["attempts"].append(attempt)
    if "status" not in out:
        out["status"] = "NO_KRAWCZYK_CERTIFICATE"
    out["elapsed_s"] = time.time() - t0
    os.makedirs(os.path.join(HERE, "..", "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "..", "outputs", "krawczyk_general_F567.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("STATUS", out["status"], flush=True)

if __name__ == "__main__":
    fam = sys.argv[1] if len(sys.argv) > 1 else "567"
    main(fam)
