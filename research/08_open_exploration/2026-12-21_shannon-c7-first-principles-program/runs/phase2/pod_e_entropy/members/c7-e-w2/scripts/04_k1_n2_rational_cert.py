"""Rational PSD certificate for a Parrilo-K1 lower bound at n=2, s=3/5.

Solve the symmetry-reduced K1 SDP numerically, rationalize the H_0 orbit
variables with a fixed denominator, add a small rational diagonal shift so
that H_0 is positive definite (checked by exact rational LDL^T), then compute
the exact rational m_cert for which all K1 coefficient inequalities hold.
This certifies K1_opt >= m_cert rigorously (finite exact arithmetic).
"""
import json, math, sys, time, warnings
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import cvxpy as cp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from k1_lib import orbit_maps, build_k1_constraints, orbit_indicator_vectors, w_vector

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
n = 2; N = 49; s = 0.6
maps = orbit_maps(n); Kh = maps["Kh"]; orb = maps["orb_pair"]
B = orbit_indicator_vectors(n, maps)
A, b = build_k1_constraints(n, s, maps)
mvar = cp.Variable(); h = cp.Variable(Kh); x = cp.hstack([mvar, h])
H = cp.reshape(B @ h, (N, N), order="C")
pr = cp.Problem(cp.Maximize(mvar), [H >> 0, A @ x + b >= 0])
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    val = pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
hv = np.asarray(h.value, dtype=float).reshape(-1)
# exact rationalization
DEN = 10 ** 9
hr = [F(int(round(float(v) * DEN)), DEN) for v in hv]
# numeric min eigen and choose rational shift α on diagonal orbit
Hd = np.zeros((N, N))
for i in range(N):
    for j in range(N): Hd[i, j] = hv[orb[i, j]]
mineig = float(np.linalg.eigvalsh((Hd + Hd.T) / 2).min())
# add alpha to diagonal entries: orbit_diag index
diag_orbit = int(orb[0, 0])
# try small rational shifts until exact LDL^T succeeds
psd_ok = False
for try_alpha in [F(1, 10**9), F(1, 10**8), F(1, 10**7), F(1, 10**6), F(1, 10**5), F(1, 10**4), F(1, 1000)]:
    hr_try = list(hr); hr_try[diag_orbit] += try_alpha
    Hq = [[hr_try[int(orb[i, j])] for j in range(N)] for i in range(N)]
    L = [[F(0)] * N for _ in range(N)]
    pivots = []
    ok = True
    for k in range(N):
        sval = Hq[k][k] - sum(L[k][j] * L[k][j] * pivots[j] for j in range(k))
        if sval <= 0:
            ok = False; break
        pivots.append(sval); L[k][k] = F(1)
        for i in range(k + 1, N):
            valik = Hq[i][k] - sum(L[i][j] * L[k][j] * pivots[j] for j in range(k))
            L[i][k] = valik / sval
    if ok:
        hr = hr_try; alpha = try_alpha; psd_ok = True
        print("exact LDL PSD with alpha=", alpha, flush=True)
        break
    else:
        print("LDL failed with alpha=", try_alpha, flush=True)

def w_frac(d):
    """s^a if d is confusable (each coordinate in {0,1,6}), else 0, for n=2."""
    # decode state index d to coordinates
    x0 = d // 7; x1 = d % 7
    if x0 in (0, 1, 6) and x1 in (0, 1, 6):
        a = (x0 != 0) + (x1 != 0)
        return F(3, 5) ** a
    return F(0)

# compute exact m bounds from every constraint row: A[j,0]*m + A[j,1:]@h + b[j] >=0, A[j,0] negative
add = __import__("k1_lib")._ADD[n]; neg = __import__("k1_lib")._NEG[n]
bounds = []
# diag
bounds.append((F(1) - hr[diag_orbit]) / 1)
# d constraints
seen = set()
for d in range(1, N):
    ko = int(maps["d_orb"][d])
    if ko in seen: continue
    seen.add(ko)
    c = F(1) + 2 * w_frac(d)
    hterm = 2 * hr[int(orb[0, d])] + hr[int(orb[d, d])]
    bounds.append((c - hterm) / 3)
# triples
done = np.zeros(maps["Ktr"], dtype=bool)
for d1 in range(N):
    if d1 == 0: continue
    for d2 in range(N):
        if d2 == 0 or d2 == d1: continue
        ko = int(maps["trip_idx"][d1, d2])
        if ko < 0 or done[ko]: continue
        done[ko] = True
        d3 = int(add[d2, neg[d1]])
        md1, md2, md3 = int(neg[d1]), int(neg[d2]), int(neg[d3])
        c = w_frac(d1) + w_frac(d2) + w_frac(d3)
        hterm = hr[int(orb[d1, d2])] + hr[int(orb[md1, d3])] + hr[int(orb[md2, md3])]
        bounds.append((c - hterm) / 3)
m_cert = min(bounds)
cand = F(143104, 1534511)
res = {
    "n": n, "s": "3/5", "exact_PSD_LDLT": bool(psd_ok), "Kh": Kh,
    "rational_denominator": DEN, "alpha_diagonal_shift": str(alpha),
    "solver_m": float(val), "min_eig_numeric_before_shift": mineig,
    "m_K1_rational_certificate": str(m_cert),
    "m_K1_rational_certificate_float": float(m_cert),
    "candidate_m2": str(cand), "candidate_m2_float": float(cand),
    "gap_candidate_minus_cert": float(cand - m_cert),
    "relative_gap_fraction": float((cand - m_cert) / cand),
    "prior_Stage30_m_K1": 0.092765171,
    "diag_orbit": diag_orbit,
    "h_orbit_rationals": [str(v) for v in hr],
    "reconstruction": "orb = orbit_maps(2)['orb_pair'] from scripts/k1_lib.py; H0[i,j] = Fraction(h_orbit_rationals[orb[i,j]]). Exact PSD verified by rational LDL^T in this script. Constraints are rebuilt by build_k1_constraints(2, 3/5, orbit_maps(2)); m_cert is the minimum over rows of (const + H-terms)/|coef_m|.",
    "note": "Exact rational H0 (PSD verified by rational LDL^T) certifies m_K1 >= m_cert. This is a rigorous finite certificate that the K1 copositive relaxation at n=2,s=3/5 is at least m_cert; it does NOT close the gap to the candidate m2."
}
with open(OUT / "04_k1_n2_rational_cert.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps({k: res[k] for k in ["exact_PSD_LDLT", "solver_m", "m_K1_rational_certificate_float",
                                       "candidate_m2_float", "gap_candidate_minus_cert", "relative_gap_fraction"]}, indent=2))
print("wrote", OUT / "04_k1_n2_rational_cert.json")
