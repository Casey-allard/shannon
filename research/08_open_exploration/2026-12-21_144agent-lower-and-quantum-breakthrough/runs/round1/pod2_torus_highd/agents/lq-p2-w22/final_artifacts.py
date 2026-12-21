#!/usr/bin/env python3
"""Build final exact certificates + tables (all exact integer/Fraction arithmetic)."""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent.parent / "tools"))
import gf7lib as g
import quotient_tools as qt
import pod2_exact as pe

P = 7
A5 = np.array([[2, 1, 2, 1, 3], [1, 1, 0, 5, 4]], dtype=np.int64) % P  # 2x5 parity check; columns = D(2) witness
assert g.mitm_zero_count(A5) == 1


def block_diag(mats, extra_zero_cols=0, extra_rows=0):
    """Block diagonal direct sum of matrices, appending zero columns."""
    rows = sum(m.shape[0] for m in mats) + extra_rows
    cols = sum(m.shape[1] for m in mats) + extra_zero_cols
    out = np.zeros((rows, cols), dtype=np.int64)
    r = 0
    c = 0
    for m in mats:
        out[r:r + m.shape[0], c:c + m.shape[1]] = m
        r += m.shape[0]
        c += m.shape[1]
    return out


out = {}

# ---- H5: d=5, k=3 -----------------------------------------------------------
A5_ = A5
H5 = g.nullspace(A5_)
assert g.rank_mod7(A5_) == 2 and H5.shape == (3, 5)
assert np.all((A5_ @ H5.T) % P == 0)
H5c, piv5 = g.canonical_basis(H5)
chk5 = g.exact_check_basis(H5c)
assert chk5["ok"]
T5 = qt.support([tuple(A5_[:, i]) for i in range(5)], 2)
assert int(T5.sum()) == 49
out["H_d5_k3"] = {
    "d": 5, "k": 3, "parity_check_A": A5_.tolist(),
    "basis_H_rref": H5c.tolist(), "pivot_cols": [int(x) for x in piv5],
    "mitm_zero_count": int(g.mitm_zero_count(A5_)),
    "exact_enumeration": chk5,
    "quotient_support_size": int(T5.sum()), "quotient_group_size": 49,
    "quotient_alpha": 1, "coset_code_M": int(P ** 3 * 1),
    "check_bound_M": pe.check_bound(P ** 3, 5),
    "note": "support = whole F7^2 => quotient graph complete => alpha=1; M=7^3=343 < d5 threshold 368.",
}

# ---- H15: d=15, k=9 = three direct-sum copies of H5 ------------------------
A15 = block_diag([A5, A5, A5])
assert A15.shape == (6, 15) and g.rank_mod7(A15) == 6
mc15 = int(g.mitm_zero_count(A15))
assert mc15 == 1
H15 = g.nullspace(A15)
assert H15.shape == (9, 15)
assert np.all((A15 @ H15.T) % P == 0)
H15c, piv15 = g.canonical_basis(H15)
T15 = qt.support([tuple(A15[:, i]) for i in range(15)], 6)
assert int(T15.sum()) == 7 ** 6
out["H_d15_k9"] = {
    "d": 15, "k": 9, "parity_check_A": A15.tolist(),
    "basis_H_rref": H15c.tolist(), "pivot_cols": [int(x) for x in piv15],
    "mitm_zero_count": mc15,
    "method": "H15 = H5 (+) H5 (+) H5 (block diagonal direct sum, 3 blocks of 5 coords)",
    "structural_proof": "any nonzero h has a nonzero block h_j in H5\\{0}; exact enumeration of H5 shows every nonzero H5 word has >=1 coordinate outside {0,1,6}; hence h is not in B.",
    "quotient_support_size": int(T15.sum()), "quotient_group_size": int(7 ** 6),
    "quotient_alpha": 1,
    "quotient_alpha_reason": "support T(A15)=F7^6 (saturated; D(6)=15-property: every valid 15-set in F7^6 is maximal) => quotient graph complete => alpha=1",
    "coset_code_M": int(P ** 9),
    "check_bound_M": pe.check_bound(P ** 9, 15),
    "rate_7_pow_k_over_d": float(P) ** (9.0 / 15.0),
    "note": "M=7^9=40,353,607 < d15 threshold 49,653,182.",
}

# ---- H16: d=16, k=9 = H5(+)H5(+)H5(+)0 ------------------------------------
A16 = block_diag([A5, A5, A5], extra_zero_cols=1, extra_rows=1)
A16[-1, -1] = 1
assert A16.shape == (7, 16) and g.rank_mod7(A16) == 7
mc16 = int(g.mitm_zero_count(A16))
assert mc16 == 1
H16 = g.nullspace(A16)
assert H16.shape == (9, 16) and np.all((A16 @ H16.T) % P == 0)
H16c, piv16 = g.canonical_basis(H16)
T16 = qt.support([tuple(A16[:, i]) for i in range(16)], 7)
assert int(T16.sum()) == 7 ** 6 * 3
M16 = 3 * P ** 9
out["H_d16_k9"] = {
    "d": 16, "k": 9, "parity_check_A": A16.tolist(),
    "basis_H_rref": H16c.tolist(), "pivot_cols": [int(x) for x in piv16],
    "mitm_zero_count": mc16,
    "method": "H16 = H5 (+) H5 (+) H5 (+) {0} (last coordinate forced 0)",
    "quotient_support_size": int(T16.sum()), "quotient_group_size": int(7 ** 7),
    "quotient_alpha": 3,
    "quotient_alpha_proof": "F=T(A16)=F7^6 x {-1,0,1}; two cosets (u,c),(u',c') conflict iff c-c' in {-1,0,1} mod 7 (projection onto last coord). Independent S must project injectively onto a subset of Z_7 with no two at cyclic distance 1 => |S|<=alpha(C7)=3; attained by c in {0,2,4} (any fixed u).",
    "coset_code_M": int(M16),
    "check_bound_M": pe.check_bound(M16, 16),
    "rate_M_pow_1_over_d": float(M16) ** (1.0 / 16.0),
    "note": "M=3*7^9=121,060,821 < d16 threshold 161,811,813; root 3.2014 < baseline 3.25884.",
}

# ---- tables ----------------------------------------------------------------
THRESH = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
          11: 440246, 12: 1434689, 13: 4675422, 14: 15236456,
          15: 49653182, 16: 161811813}
BASE = Fraction("3.2588407547461085")


def k_low_dp(maxd=16):
    # blocks (length, dimension) known to exist: (2,1) from D(1)=2; (5,3) from D(2)=5
    blocks = [(2, 1), (5, 3)]
    best = [0] * (maxd + 1)
    best[0] = 0
    for d in range(1, maxd + 1):
        b = 0
        for (dd, kk) in blocks:
            if dd <= d:
                b = max(b, best[d - dd] + kk)
        best[d] = b
    return best


tab = {}
klow = k_low_dp(16)
for d in range(1, 17):
    # first moment exact expectation for k=0..d
    E = {}
    kg = None
    for k in range(0, d + 1):
        num = (P ** k - 1) * (3 ** d - 1)
        den = (P ** d - 1)
        f = Fraction(num, den)
        E[k] = str(f)
        if f < 1:
            kg = k
    m_sub = math.ceil(d * math.log(2.0) / math.log(7.0))
    k_up_sub = d - m_sub
    k_up_poly = d - math.ceil(d / 3.0)
    k_lo = klow[d]
    exact = None
    if k_lo == k_up_sub:
        exact = k_lo
    tab[d] = {
        "k_lower_constructed": k_lo,
        "k_first_moment_guaranteed": kg,
        "k_upper_subset_sum_2^d<=7^(d-k)": k_up_sub,
        "k_upper_polynomial_2d_over_3": k_up_poly,
        "k_exact_if_pinned": exact,
        "threshold_M_to_beat_baseline": THRESH.get(d),
        "7_pow_k_lower": P ** k_lo,
        "root_of_7_pow_k_lower": round(float(P) ** (k_lo / d), 6),
        "first_moment_E_k": E,
    }
out["table_d1_16"] = tab

# exact E values d=15,16 around threshold
out["first_moment_d15_16"] = {
    d: {k: str(Fraction((P ** k - 1) * (3 ** d - 1), P ** d - 1)) for k in range(5, 11)}
    for d in (15, 16)
}
# exact baseline thresholds check
out["threshold_audit"] = {
    d: {"target_M": THRESH[d], "exact_M>baseline^d": bool(Fraction(THRESH[d]) > BASE ** d),
        "M-1>baseline^d": bool(Fraction(THRESH[d] - 1) > BASE ** d)}
    for d in range(9, 17)
}
out["hypothetical_k10_d16"] = {
    "M": P ** 10, "check_bound": pe.check_bound(P ** 10, 16),
    "note": "k(16)>=10 iff D(6)>=16; D(6)>=15 only (product D(2)^3). Unresolved; subset-sum upper allows k<=10.",
}
out["hypothetical_k8_d8"] = {
    "M": P ** 5, "check_bound": pe.check_bound(P ** 5, 8),
    "note": "k(8)=5 iff D(3)=8; D(3)>=7 only; subset-sum upper allows D(3)<=8. BFS partial (depth<=3 full, depth4 partial), no 8-set found.",
}

with open(HERE / "results_summary.json", "w") as f:
    json.dump(out, f, indent=1)

# certificate files
for name, key in [("certificate_H_d5_k3.json", "H_d5_k3"),
                  ("certificate_H_d15_k9.json", "H_d15_k9"),
                  ("certificate_H_d16_k9.json", "H_d16_k9")]:
    cert = {
        "witness_id": f"lq-p2-w22-{key}",
        "kind": "linear_subgroup_quotient_coset_code",
        "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w22",
                   "method": "exact D(2)=5 seed (exhaustive), direct-sum product, exact MITM cube enumeration"},
        "definition": "H = ker(A) over F7 (parity check A, m x d, rank m); k=d-m; H cap {-1,0,1}^d = {0} verified by mitm_zero_count(A)==1 (complete enumeration of all 3^d cube vectors via meet-in-the-middle). Coset code = preimage of a max independent set S of Cay(F7^m, T(A)\\{0}); M=7^k |S|.",
        "certificate": out[key],
        "files": ["final_artifacts.py", "gf7lib.py", "quotient_tools.py", "results_summary.json"],
    }
    p = HERE / name
    p.write_text(json.dumps(cert, indent=1))
    cert["sha256_file"] = pe.sha256_file(p)
    p.write_text(json.dumps(cert, indent=1))
out["certificate_sha256"] = {
    n: pe.sha256_file(HERE / n) for n in
    ["certificate_H_d5_k3.json", "certificate_H_d15_k9.json",
     "certificate_H_d16_k9.json", "results_summary.json"]
}
with open(HERE / "sha256_manifest.json", "w") as f:
    json.dump(out["certificate_sha256"], f, indent=1)

print(json.dumps({k: out[k] for k in ("H_d5_k3", "H_d15_k9", "H_d16_k9")}, indent=1)[:9000])
print("SHA256:", json.dumps(out["certificate_sha256"]))
print("TABLE:")
for d in range(9, 17):
    t = tab[d]
    print(d, "klow", t["k_lower_constructed"], "kguar", t["k_first_moment_guaranteed"],
          "kup_sub", t["k_upper_subset_sum_2^d<=7^(d-k)"], "exact", t["k_exact_if_pinned"],
          "7^k", t["7_pow_k_lower"], "root", t["root_of_7_pow_k_lower"], "target", t["threshold_M_to_beat_baseline"])
