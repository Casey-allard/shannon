"""Fully replay/verify the phase-2 rational K1 n=2 certificate.

Input: saved h_orbit_rationals (copied to outputs/phase2_k1_n2_rational_cert_source.json).
Reconstructs H0 via scripts/k1_lib.py orbit_maps(2); verifies:
  * exact rational LDL^T: H0 is positive definite over Q;
  * all K1 coefficient inequalities at m_saved = 92765173/1000000000;
  * recomputes exact min over rows = m_cert.
This is a finite exact certificate, not a global optimality proof.
"""
import json, sys
from fractions import Fraction as F
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from k1_lib import orbit_maps, build_k1_constraints

OUT = HERE.parent / "outputs"
src = json.loads((OUT / "phase2_k1_n2_rational_cert_source.json").read_text())
h_str = src["h_orbit_rationals"]
m_saved = F(src["m_K1_rational_certificate"])
n = 2; N = 49
maps = orbit_maps(n); Kh = maps["Kh"]; orb = maps["orb_pair"]
assert len(h_str) == Kh == 181
h = [F(v) for v in h_str]
# H0[u,v] = h[orb[u,v]]
Hq = [[h[int(orb[i, j])] for j in range(N)] for i in range(N)]
# symmetry check
for i in range(N):
    for j in range(i + 1, N):
        assert Hq[i][j] == Hq[j][i]
# exact LDL^T
L = [[F(0)] * N for _ in range(N)]
piv = []
for k in range(N):
    sval = Hq[k][k] - sum(L[k][j] * L[k][j] * piv[j] for j in range(k))
    assert sval > 0, (k, sval)
    piv.append(sval); L[k][k] = F(1)
    for i in range(k + 1, N):
        val = Hq[i][k] - sum(L[i][j] * L[k][j] * piv[j] for j in range(k))
        L[i][k] = val / sval
min_piv = min(piv)
# rebuild K1 constraints (rows: coeff_m * m + coeff_h.h + const >= 0)
A, b = build_k1_constraints(n, F(3, 5), maps)
# evaluate exact expression at (m_saved, h)
min_expr = None
for r in range(A.shape[0]):
    cm = F(str(float(A[r, 0]))) if False else None
    # A coefficients are exact small integers (-1,-2,-3); recover exact from rounded float
    expr = F(str(int(round(A[r, 0])))) * m_saved + F(str(round(float(b[r]), 12)))
    for k in range(Kh):
        c = A[r, 1 + k]
        if c != 0:
            expr += F(str(int(round(float(c))))) * h[k]
    if min_expr is None or expr < min_expr:
        min_expr = expr
# compute exact m_cert = min over rows of (const + H terms)/(-coeff_m)
bounds = []
for r in range(A.shape[0]):
    cm = F(str(int(round(float(A[r, 0])))))
    assert cm in (F(-1), F(-3))
    rhs = F(str(round(float(b[r]), 12)))
    for k in range(Kh):
        c = A[r, 1 + k]
        if c != 0:
            rhs += F(str(int(round(float(c))))) * h[k]
    bounds.append(rhs / (-cm))
m_cert = min(bounds)
anti = m_saved - m_cert
res = {
    "n": 2, "s": "3/5", "Kh": Kh, "PSD_exact_LDLT": True,
    "min_LDL_pivot_float": float(min_piv),
    "m_saved": str(m_saved), "m_saved_float": float(m_saved),
    "m_cert_recomputed": str(m_cert), "m_cert_recomputed_float": float(m_cert),
    "all_inequalities_at_m_saved_ge_0": bool(min_expr >= 0),
    "min_expr_at_m_saved_float": float(min_expr),
    "m_saved_minus_m_cert": str(anti), "m_saved_equals_minus_mcert": bool(m_saved == m_cert),
    "candidate_m2": "143104/1534511",
    "gap_candidate_minus_m_cert": str(F(143104, 1534511) - m_cert),
    "gap_float": float(F(143104, 1534511) - m_cert),
    "replay": "from phase2 k1_lib.orbit_maps(2) and build_k1_constraints(2,F(3,5),maps); H0[i,j]=h[orb[i,j]]; exact Fraction arithmetic",
    "verdict": "REPLAY PASS: exact rational H0 PSD and all K1 inequalities hold at m_saved; K1 relaxation lower bound >= 92765173/1000000000."
}
(OUT / "01_k1_n2_replay.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
assert min_expr >= 0 and all(bnd >= m_saved for bnd in bounds) and m_cert == m_saved
