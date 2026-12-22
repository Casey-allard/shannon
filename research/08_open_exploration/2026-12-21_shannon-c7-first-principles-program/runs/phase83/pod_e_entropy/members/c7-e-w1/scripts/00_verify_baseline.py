#!/usr/bin/env python3
"""00_verify_baseline.py -- exact baseline verification for Phase83 c7-e-w1 n27."""
from __future__ import annotations
import hashlib
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BRIEF_RPHI_DEC = ("1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728")
BRIEF_PINS = {"R_phi": 1.2437452145094772, "R2": 0.77553379714625456578,
              "R_J": 0.56205988674194342122, "R_full": -0.42000420806012129664,
              "E_a": 9.26564206445699152, "target": 5.456190130131173705,
              "C_full": 0.006498486846214765926, "Z": 14.10193071756907996}


def digest_rows(D):
    a = np.ascontiguousarray(D, dtype=np.int8)
    order = np.lexsort(a.T[::-1])
    s = a[order]
    return hashlib.sha256(s.tobytes()).hexdigest(), s


def main():
    t0 = time.time()
    res = {"suite": "phase83_c7-e-w1_n27_baseline", "python": sys.version,
           "numpy": np.__version__}

    # 0. brief literal shape vs right-padded baseline
    brief_rows = [r + [0, 0, 0] for r in L.K27_BASE[:7]] + L.K27_BASE[7:]
    Kpad = np.array(brief_rows, dtype=np.int64)
    res["brief_rows_raw_lengths"] = [len(r) for r in L.K27_BASE]
    res["rightpad_equals_blockdiag"] = bool(np.array_equal(Kpad, L.K27))
    assert np.array_equal(Kpad, L.K27), "K27 right-padding mismatch"

    # 1. RREF
    R, piv = L.rref_mod7(L.K27)
    assert np.array_equal(R, L.K27)
    res["rank"] = len(piv)
    res["pivots"] = list(piv)
    res["RREF_equals_input"] = True
    res["pivots_match_brief"] = list(piv) == L.BRIEF_PIVOTS
    assert list(piv) == L.BRIEF_PIVOTS

    # 2. hitting: restricted pivot check (C++ and Python numpy)
    t = time.time(); bad_cpp = F.hit_bad(R, piv); t_cpp = time.time() - t
    t = time.time(); bad_py = L.hit_bad_pivots(R, piv); t_py = time.time() - t
    res["hit_bad_cpp"] = bad_cpp
    res["hit_bad_python_pivot"] = bad_py
    res["hit_bad_seconds"] = {"cpp": round(t_cpp, 3), "python": round(t_py, 3)}
    assert bad_cpp == 0 and bad_py == 0

    # block-diagonal analytic check: each block hitting => product hitting
    bad21 = L.hit_bad_direct(L.K21) if False else None
    # full direct enumeration of each block
    def hit_direct_small(K):
        r, n = K.shape
        idx = np.arange(1, 7 ** r, dtype=np.int64)
        co = np.empty((len(idx), r), dtype=np.int16)
        t2 = idx.copy()
        for j in range(r - 1, -1, -1):
            co[:, j] = t2 % 7; t2 //= 7
        V = (co @ K.astype(np.int16)) % 7
        return int((~np.any((V == 3) | (V == 4), axis=1)).sum())
    t = time.time(); bad21 = hit_direct_small(L.K21); bad6 = hit_direct_small(L.K6)
    res["block_hitting_direct"] = {"K21_bad": bad21, "K21_total": 7 ** 7 - 1,
                                   "K6_bad": bad6, "K6_total": 7 ** 2 - 1,
                                   "seconds": round(time.time() - t, 2)}
    assert bad21 == 0 and bad6 == 0

    # full direct enumeration 7^9 - 1 = 40,353,606
    t = time.time(); bad_direct = L.hit_bad_direct(L.K27, chunk=500000); t_direct = time.time() - t
    res["hit_bad_direct_full"] = bad_direct
    res["hit_bad_direct_total"] = 7 ** 9 - 1
    res["hit_bad_direct_seconds"] = round(t_direct, 2)
    assert bad_direct == 0

    # 3. D materialization
    t = time.time(); sc = F.buildD_stats(R, want_D=True); t_cppD = time.time() - t
    D = sc["D"]; wt = sc["wt"]
    res["D_cpp"] = int(len(D))
    res["D_cpp_seconds"] = round(t_cppD, 3)
    assert len(D) == L.BRIEF_D

    t = time.time(); Dpy, wtpy = L.buildD(R); t_pyD = time.time() - t
    res["D_python_13_14"] = int(len(Dpy))
    res["D_python_seconds"] = round(t_pyD, 3)
    dg_cpp, s_cpp = digest_rows(D)
    dg_py, s_py = digest_rows(Dpy)
    res["D_digest_cpp"] = dg_cpp
    res["D_digest_python"] = dg_py
    res["D_sets_equal_cpp_python"] = bool(np.array_equal(s_cpp, s_py))
    assert np.array_equal(s_cpp, s_py)

    # independent split 14+13 (reverse partition) via python
    t = time.time(); Drev, wtrev = L.buildD_split(R, 14, 13); t_rev = time.time() - t
    dg_rev, s_rev = digest_rows(Drev)
    res["D_split_14_13"] = int(len(Drev))
    res["D_split_14_13_seconds"] = round(t_rev, 3)
    res["D_split_14_13_equal"] = bool(np.array_equal(s_rev, s_py))
    assert np.array_equal(s_rev, s_py)

    # product check D27 = D21 (7721) x D6 (11)
    D21, w21 = L.buildD(L.K21)
    # D6 direct signed envelope
    D6all = L.signed_table(6)
    syn6 = (D6all.astype(np.int64) @ L.K6.T) % 7
    D6 = D6all[np.all(syn6 == 0, axis=1)]
    w6 = np.sum(D6 != 0, axis=1).astype(np.int16)
    Dprod = np.empty((len(D21) * len(D6), 27), dtype=np.int8)
    Dprod[:, :21] = np.repeat(D21, len(D6), axis=0)
    Dprod[:, 21:] = np.tile(D6, (len(D21), 1))
    dg_prod, s_prod = digest_rows(Dprod)
    res["D21_size"] = int(len(D21))
    res["D6_size"] = int(len(D6))
    res["D_product_size"] = int(len(Dprod))
    res["D_product_equal"] = bool(np.array_equal(s_prod, s_py))
    assert np.array_equal(s_prod, s_py)
    # every row in signed kernel
    res["all_rows_in_signed_kernel"] = bool(np.all((D.astype(np.int64) @ L.K27.T) % 7 == 0))
    assert res["all_rows_in_signed_kernel"]
    res["unique_rows"] = int(len(np.unique(D, axis=0)))
    res["weight_hist"] = np.bincount(wt.astype(int)).tolist()
    res["contains_zero_row"] = bool(np.any(wt == 0))
    assert res["unique_rows"] == len(D) == 84931

    # 4. float stats
    st_py = L.stats_fast(D, wt)
    res["stats_python_float"] = {k: float(st_py[k]) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    res["stats_cpp_float"] = {k: float(sc[k]) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    res["brief_float_pins"] = BRIEF_PINS
    res["cpp_vs_brief_abs"] = {k: abs(sc[k] - v) for k, v in BRIEF_PINS.items()}

    # order eval via C++ matches buildD_stats
    p, target, Ea, Cfull = F.make_weight_args(D, wt)
    rphi_o, r2_o, rj_o = F.order_eval(D, p, np.arange(27), target)
    res["order_eval_identity"] = {"R_phi": rphi_o, "R2": r2_o, "R_J": rj_o}
    res["order_eval_matches_build"] = bool(abs(rphi_o - sc["R_phi"]) < 1e-12)

    # 5. Decimal exact (prec 170) via exact product decomposition:
    #    D27 = D21 (7721 rows, first 21 coords) x D6 (11 rows, last 6 coords)
    #    -> Rphi27 = Rphi21 + Rphi6, likewise R2, RJ, Rfull; E_a,target additive;
    #    C_full,Z multiplicative.  (Trie levels split exactly at 21.)
    t = time.time()
    dec21 = L.trie_decimal_fast(D21, w21, None, prec=170)
    dec6 = L.trie_decimal_fast(D6, w6, None, prec=170)
    t_factors = time.time() - t
    from decimal import getcontext
    _oldprec = getcontext().prec
    getcontext().prec = 190
    Rphi_dec = dec21["R_phi"] + dec6["R_phi"]
    R2_dec = dec21["R2"] + dec6["R2"]
    RJ_dec = dec21["R_J"] + dec6["R_J"]
    Rfull_dec = dec21["R_full"] + dec6["R_full"]
    Ea_dec = dec21["Ea"] + dec6["Ea"]
    target_dec = dec21["target"] + dec6["target"]
    Cfull_dec = dec21["C_full"] * dec6["C_full"]
    Z_dec = dec21["Z"] * dec6["Z"]
    getcontext().prec = _oldprec
    res["decimal_mode"] = "exact product factorization D21 x D6 (levels split at 21)"
    res["decimal_seconds"] = round(t_factors, 1)
    res["decimal_prec"] = 170
    res["R_phi_decimal"] = L.dec_to_str(Rphi_dec)
    res["R2_decimal"] = L.dec_to_str(R2_dec)
    res["R_J_decimal"] = L.dec_to_str(RJ_dec)
    res["R_full_decimal"] = L.dec_to_str(Rfull_dec)
    res["E_a_decimal"] = L.dec_to_str(Ea_dec)
    res["target_decimal"] = L.dec_to_str(target_dec)
    res["C_full_decimal"] = L.dec_to_str(Cfull_dec)
    res["Z_decimal"] = L.dec_to_str(Z_dec)
    res["decimal_R_phi21"] = L.dec_to_str(dec21["R_phi"])
    res["decimal_R_phi6"] = L.dec_to_str(dec6["R_phi"])
    res["brief_R_phi_decimal"] = BRIEF_RPHI_DEC
    res["decimal_prefix_matches_brief"] = res["R_phi_decimal"].startswith(BRIEF_RPHI_DEC)
    res["decimal_match_len"] = len(BRIEF_RPHI_DEC) if res["decimal_prefix_matches_brief"] else None
    # consistency of exact decomposition with full-D C++ float stats
    res["decimal_vs_cpp_float_abs"] = {
        "R_phi": abs(float(Rphi_dec) - sc["R_phi"]),
        "R2": abs(float(R2_dec) - sc["R2"]),
        "R_J": abs(float(RJ_dec) - sc["R_J"]),
        "R_full": abs(float(Rfull_dec) - sc["R_full"]),
        "E_a": abs(float(Ea_dec) - sc["E_a"]),
        "target": abs(float(target_dec) - sc["target"]),
        "C_full": abs(float(Cfull_dec) - sc["C_full"]),
        "Z": abs(float(Z_dec) - sc["Z"]),
    }
    res["elapsed_seconds"] = round(time.time() - t0, 1)
    L.save_json(OUT / "00_baseline_verification.json", res)
    print(json.dumps({k: v for k, v in res.items() if k in (
        "rank", "pivots", "hit_bad_cpp", "hit_bad_python_pivot", "hit_bad_direct_full",
        "D_cpp", "D_digest_cpp", "D_split_14_13_equal", "D_product_equal",
        "R_phi_decimal", "R2_decimal", "decimal_prefix_matches_brief", "decimal_match_len",
        "cpp_vs_brief_abs", "decimal_seconds", "elapsed_seconds")}, indent=1))


if __name__ == "__main__":
    main()
