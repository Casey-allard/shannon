#!/usr/bin/env python3
"""Phase 2 (c7-e-w3): HGR/FKG feasibility and spectral-gap / log-Sobolev obstruction.

(1) No total order on the 7 vertices makes W_s (s>0) log-supermodular (MTP2), so the
    standard FKG/Griffiths/HGR product-lattice association machinery does not apply.
(2) The p-reversible kernel K is reducible on every computed non-crystal global
    candidate at s=3/5: eigenvalue 1 has multiplicity 2 (n=1, n=3 p*), 3 (n=2 S20),
    3 (n=3 S62), 6 (n=3 S65). Standard spectral gap = 0; within nontrivial classes
    the largest sub-unit eigenvalue is 0.9242 (n=1), 0.9886 (n=2), 0.99833 (n=3 p*),
    i.e. gaps 0.0758, 0.01144, 0.001669, shrinking with n. Any Poincare / log-Sobolev /
    SDPI bound with an n-uniform positive constant is unavailable.
(3) The spectral sufficient inequality (S8): n Delta >= (1/8) ln(1+chi2)
    (which implies TRMI(1/8) because I_q<=ln(1+chi2)) holds on the computed window
    candidates but FAILS at the exact strict-local KKT point S62 (ratio 0.124248<1/8).
Outputs outputs/02_hgr_lsi_checks.json.
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

Q = 7
S = 0.6
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def W1(s):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = s
        M[i, (i - 1) % Q] = s
    return M


def is_mtp2(W, order):
    M = W[np.ix_(order, order)]
    n = len(order)
    for i in range(n):
        for ip in range(i + 1, n):
            for j in range(n):
                for jp in range(j + 1, n):
                    if M[i, j] * M[ip, jp] < M[i, jp] * M[ip, j] - 1e-14:
                        return False
    return True


W = W1(S)
good = []
for perm in itertools.permutations(range(Q)):
    if is_mtp2(W, perm):
        good.append(list(perm))

with open(OUT / "01_spectral_probe.json") as f:
    sp = json.load(f)
recs = sp["records"]


def pick(name):
    return next(r for r in recs if r["name"] == name)


summary = {}
for nm in ["n1_s0.600", "n2_n2_s_3over5", "n3_pstar", "n3_S62_localKKT", "n3_S65_localKKT"]:
    r = pick(nm)
    summary[nm] = dict(num_eigenvalues_equal_1=r["num_eigenvalues_equal_1"],
                       lam_max_below_1=r["lam_max_below_1"],
                       spectral_gap_below1=r["spectral_gap"],
                       TRMI_ratio=r["TRMI_ratio"],
                       ratio_nDelta_over_ln1pchi2=r["ratio_nDelta_over_ln1pchi2"])

# spectral sufficient S8 test
s8 = {r["name"]: r["ratio_nDelta_over_ln1pchi2"] for r in recs if r["ratio_nDelta_over_ln1pchi2"] is not None}
s8_fail = [nm for nm, v in s8.items() if v < 0.125]
out = dict(
    mtp2=dict(s=S, num_orderings_tested=math.factorial(Q), num_mtp2_orderings=len(good),
              verdict="no total order makes W_s MTP2; standard FKG/Griffiths/HGR lattice route unavailable"),
    spectral_gap_summary=summary,
    spectral_gap_verdict=("K is reducible on all computed global candidates (eigenvalue 1 multiplicity >=2); "
                          "spectral gap=0. Within classes gaps 0.0758 (n1) -> 0.01144 (n2) -> 0.001669 (n3 p*) "
                          "shrink with n; no n-uniform Poincare/LSI/SDPI constant."),
    spectral_sufficient_S8=dict(
        statement="n Delta_n >= (1/8) ln(1+chi2) implies TRMI(1/8) since I_q <= ln(1+chi2)",
        ratios=s8,
        failing_points=s8_fail,
        verdict="S8 holds on computed window candidates (min ratio p* 0.14322 > 1/8) but FAILS at exact strict-local KKT S62 (0.124248 < 0.125), so S8 cannot be a KKT/SOSC consequence; it is strictly stronger than TRMI at S62."),
)
with open(OUT / "02_hgr_lsi_checks.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1)[:2500])
