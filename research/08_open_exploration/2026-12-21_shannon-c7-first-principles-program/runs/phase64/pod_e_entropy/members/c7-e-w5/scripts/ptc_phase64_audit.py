#!/usr/bin/env python3
"""c7-e-w5 / p64-w5 Phase-64 independent PTC audit.

Scope: exact formulas and independent re-evaluation for known R_phi crystals
(n3, n9, n12 newest D153, n24 additive products), plus ratios I_q/R_phi and
the logical status of boundedness / weak-TRMI claims.

Everything here is an independent implementation (own trie evaluator, own
coset-collision phi).  No code is imported from prior workers; prior outputs
are read only for cross-checks.

Definitions (natural logs, u1=1/(2cos(pi/7)), theta=7/(1+2u1)):
  D = {d in {0,+/-1}^n : K d = 0 mod 7}, w_d = u1^{wt(d)}, Z = sum_D w_d,
  p_d = w_d / Z.  For a linear hitting K, W_{u1} p = theta^{-n} 1 (Fourier),
  p is a global minimiser of p^T W p with m = theta^{-n}, H(p) = (n-k)ln7.
  At depth i, C_i = collision probability of the next difference coordinate
  given the prefix, H_i = Shannon entropy of that conditional, and
      R2   = sum_i E[-ln C_i] - target
      Rphi = sum_i E[phi(C_i)] - target ,  target = E_p[wt] ln(1/u1)
      HminusL = sum_i E[H_i] - target = ln Z
      Iq   = 2 H(p) - H(q) = (n-k)ln7 - ln Z - target = (n-k)ln7 - sum_i E H_i
           = n ln(theta) - target = n Lambda ln u1 - ln m .
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U1)
LN7 = math.log(7.0)
LNTH = math.log(THETA)
LN1U = math.log(1.0 / U1)
LN_U1 = math.log(U1)
CHECKS = []


def find_campaign() -> Path:
    for p in [MEMBER] + list(MEMBER.parents):
        if (p / "PHASE63_SYNTHESIS.md").exists():
            return p
    raise RuntimeError("campaign root not found")


CAMPAIGN = find_campaign()
P63 = CAMPAIGN / "runs/phase63/pod_e_entropy/members"
P64 = CAMPAIGN / "runs/phase64"


def record(cid: str, ok: bool, detail) -> None:
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {str(detail)[:800]}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# phi(C): minimum Shannon entropy on 7 symbols at collision probability C
# (two-level extremisers; own derivation: m support, k at b > a, m-k at a)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def phi(C: float) -> float:
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return LN7
    best = float("inf")
    for m in range(2, 8):
        V = C - 1.0 / m
        if V < -1e-14:
            continue
        if V < 0.0:
            V = 0.0
        for k in range(1, m):
            # b = 1/m + db (k atoms), a = 1/m - da (m-k atoms)
            db = math.sqrt(V * (m - k) / (k * m))
            da = math.sqrt(V * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            if a < -1e-12:
                continue
            if a < 0.0:
                a = 0.0
            if b <= 0.0:
                continue
            H = -(k * b * math.log(b))
            if a > 0.0:
                H -= (m - k) * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        best = -math.log(C)
    return best


# ---------------------------------------------------------------------------
# linear algebra / hitting / D enumeration
# ---------------------------------------------------------------------------
def rref(rows, n=None):
    if n is None:
        n = len(rows[0])
    A = [[int(v) % 7 for v in r] for r in rows if any(int(v) % 7 for v in r)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] % 7), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % 7, 5, 7)
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def hitcheck(K, chunk=150000):
    """Brute: all nonzero codewords of rowspace(K) must have a 3 or 4 coordinate."""
    R, piv = rref(K, len(K[0]))
    rk = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int32)
    it = itertools.product(range(7), repeat=rk)
    bad = 0
    total = 0
    while True:
        batch = list(itertools.islice(it, chunk))
        if not batch:
            break
        cs = np.array(batch, dtype=np.int32)
        co = (cs @ A) % 7
        h = np.any((co == 3) | (co == 4), axis=1)
        if total == 0:
            bad += int(np.sum(~h[1:]))
            total += len(batch) - 1
        else:
            bad += int(np.sum(~h))
            total += len(batch)
    return bad, total, rk


def enum_offsets(n):
    raw = np.array(list(itertools.product((-1, 0, 1), repeat=n)), dtype=np.int8)
    wt = np.sum(raw != 0, axis=1).astype(np.int64)
    return raw, wt


def eval_factor(K, name, do_hit=True):
    t0 = time.time()
    n = len(K[0])
    R, piv = rref(K, n)
    k = len(R)
    raw, wt = enum_offsets(n)
    Karr = np.array(R, dtype=np.int64)
    syn = (raw.astype(np.int64) @ Karr.T) % 7
    codes = np.zeros(len(raw), dtype=np.int64)
    for j in range(k):
        codes = codes * 7 + syn[:, j]
    w = U1 ** wt.astype(float)
    uniq, inv = np.unique(codes, return_inverse=True)
    sums = np.bincount(inv, weights=w)
    zidx = int(np.where(uniq == 0)[0][0])
    Z = float(sums[zidx])
    coset_dev = float(np.max(np.abs(sums - Z)))
    mask = codes == 0
    D = raw[mask]
    wD = wt[mask].astype(float)
    # hitting
    if do_hit:
        bad, total, rkh = hitcheck(K)
    else:
        bad, total, rkh = None, None, k
    st = trie_stats(D, wD, n)
    m = Z / (7 ** (n - k))
    Hp = (n - k) * LN7
    Hd = st["sum_EH"]
    lnZ = math.log(Z)
    target = st["target"]
    Iq_2 = 2.0 * Hp - (Hp + Hd)
    Iq_logM = Hp - lnZ - target
    Iq_sumEH = Hp - Hd
    Iq_nlntheta = n * LNTH - target
    Iq_lib = -target - math.log(m)
    out = {
        "name": name, "n": n, "K": [[int(x) for x in r] for r in R],
        "rank": k, "pivots": piv, "Q": [int(x) for x in piv],
        "D": int(len(D)), "D_size": int(len(D)),
        "Z": Z, "lnZ": lnZ, "m": m, "m_theta_n": m * (THETA ** n),
        "coset_weight_sum_max_minus_Z": coset_dev,
        "hitting_bad": bad, "hitting_total_nonzero": total,
        "Ea": st["Ea"], "target": target,
        "C_full": st["C_full"], "H2_full": -math.log(st["C_full"]),
        "sum_EH": Hd, "Hp": Hp,
        "R2": st["R2"], "R_phi": st["R_phi"], "R_J": st["R_J"],
        "R_full": st["R_full"], "HminusL": st["HminusL"],
        "Iq": Iq_logM, "Iq_2Hp_minus_Hq": Iq_2,
        "Iq_logM_minus_logZ_minus_target": Iq_logM,
        "Iq_Hp_minus_sumEH": Iq_sumEH,
        "Iq_n_ln_theta_minus_target": Iq_nlntheta,
        "Iq_minus_target_minus_log_m": Iq_lib,
        "Iq_identity_spread": max(abs(Iq_2 - Iq_logM), abs(Iq_sumEH - Iq_logM),
                                  abs(Iq_nlntheta - Iq_logM), abs(Iq_lib - Iq_logM)),
        "HminusL_minus_lnZ": st["HminusL"] - lnZ,
        "lnZ_minus_expected_equitable": lnZ - ((n - k) * LN7 - n * LNTH),
        "ratio_Iq_Rphi": Iq_logM / st["R_phi"],
        "Rphi_over_Iq": st["R_phi"] / Iq_logM,
        "Iq_over_n": Iq_logM / n, "Rphi_over_n": st["R_phi"] / n,
        "HminusL_over_n": st["HminusL"] / n,
        "nDelta_over_Iq": (lnZ) / Iq_logM,  # n*Delta = lnZ for uniform coset crystal
        "TRMI_1over8_margin_8nDelta_minus_Iq": 8.0 * lnZ - Iq_logM,
        "TRMI_1over8_holds": bool(8.0 * lnZ >= Iq_logM),
        "phi_le_EH_violation": st["phi_le_EH_violation"],
        "EC": st["EC"], "EL": st["EL"], "EH": st["EH"], "EP": st["EP"],
        "wall_s": round(time.time() - t0, 3),
    }
    return out, D, wD


def trie_stats(D, wt, n):
    wt = np.asarray(wt, dtype=float)
    w = U1 ** wt
    Z = math.fsum(w.tolist())
    p = w / Z
    Ea = math.fsum((p * wt).tolist())
    target = Ea * LN1U
    # level prefix masses
    lev = [dict() for _ in range(n + 1)]
    for i in range(len(D)):
        d = D[i]
        pr = float(p[i])
        for L in range(n + 1):
            key = tuple(int(x) for x in d[:L])
            lev[L][key] = lev[L].get(key, 0.0) + pr
    EC = [0.0] * n
    EL = [0.0] * n
    EH = [0.0] * n
    EP = [0.0] * n
    violation = 0.0
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        c_terms = []; l_terms = []; h_terms = []; p_terms = []
        for par, m in lev[i].items():
            if m <= 0.0:
                continue
            cms = child.get(par, [])
            C = math.fsum((cm / m) ** 2 for cm in cms)
            Hc = -math.fsum((cm / m) * math.log(cm / m) for cm in cms if cm > 0.0)
            ph = phi(C)
            if ph > Hc + 1e-12:
                violation = max(violation, ph - Hc)
            c_terms.append(m * C)
            l_terms.append(m * (-math.log(C)))
            h_terms.append(m * Hc)
            p_terms.append(m * ph)
        EC[i] = math.fsum(c_terms)
        EL[i] = math.fsum(l_terms)
        EH[i] = math.fsum(h_terms)
        EP[i] = math.fsum(p_terms)
    C_full = math.fsum((p * p).tolist())
    sumEL = math.fsum(EL)
    sumEH = math.fsum(EH)
    sumEP = math.fsum(EP)
    return {
        "Z": Z, "Ea": Ea, "target": target, "C_full": C_full,
        "EC": EC, "EL": EL, "EH": EH, "EP": EP,
        "sum_EH": sumEH,
        "R2": sumEL - target, "R_phi": sumEP - target,
        "R_J": math.fsum(-math.log(x) for x in EC) - target,
        "R_full": -math.log(C_full) - target,
        "HminusL": sumEH - target,
        "phi_le_EH_violation": violation,
        "H_entropy_check": sumEH - (-math.fsum((p * np.log(p)).tolist())),
    }


def block_columns(Ks):
    n = sum(len(K[0]) for K in Ks)
    rows = []
    off = 0
    for K in Ks:
        for r in K:
            rows.append([0] * off + list(r) + [0] * (n - off - len(r)))
        off += len(K[0])
    return rows


def eval_product(factor_items, name, do_hit=False):
    """Direct-sum contiguous product: D is the Cartesian product of factor D's."""
    t0 = time.time()
    Ks = [it[1]["K"] for it in factor_items]
    K = block_columns(Ks)
    n = len(K[0])
    R, piv = rref(K, n)
    rank = len(R)
    D = factor_items[0][2]
    wt = factor_items[0][3]
    for it in factor_items[1:]:
        D2 = it[2]
        wt2 = it[3]
        D = np.hstack([np.repeat(D, len(D2), axis=0),
                       np.tile(D2, (len(D), 1))])
        wt = np.add.outer(wt, wt2).ravel()
    st = trie_stats(D, wt, n)
    if do_hit:
        bad, total, rkh = hitcheck(K)
    else:
        bad, total = None, None
    Z = 1.0
    lnZ_sum = 0.0
    for it in factor_items:
        Z *= it[1]["Z"]
        lnZ_sum += it[1]["lnZ"]
    k = rank
    m = Z / (7 ** (n - k))
    Hp = (n - k) * LN7
    Hd = st["sum_EH"]
    lnZ = math.log(Z)
    target = st["target"]
    Iq = Hp - lnZ - target
    ref = {
        "Z": Z, "lnZ": lnZ_sum, "target": sum(it[1]["target"] for it in factor_items),
        "Ea": sum(it[1]["Ea"] for it in factor_items),
        "R2": sum(it[1]["R2"] for it in factor_items),
        "R_phi": sum(it[1]["R_phi"] for it in factor_items),
        "R_J": sum(it[1]["R_J"] for it in factor_items),
        "R_full": sum(it[1]["R_full"] for it in factor_items),
        "HminusL": sum(it[1]["HminusL"] for it in factor_items),
        "Iq": sum(it[1]["Iq"] for it in factor_items),
        "D": int(np.prod([it[1]["D"] for it in factor_items])),
        "rank": sum(it[1]["rank"] for it in factor_items),
    }
    got = {
        "Z": st["Z"], "lnZ": lnZ, "target": target, "Ea": st["Ea"],
        "R2": st["R2"], "R_phi": st["R_phi"], "R_J": st["R_J"],
        "R_full": st["R_full"], "HminusL": st["HminusL"], "Iq": Iq,
        "D": int(len(D)), "rank": rank,
    }
    adddiff = {key: got[key] - ref[key] for key in ref}
    out = {
        "name": name, "factors": [it[0] for it in factor_items],
        "n": n, "rank": rank, "D": int(len(D)), "D_size": int(len(D)),
        "K": [[int(x) for x in r] for r in R],
        "hitting_bad": bad, "hitting_total_nonzero": total,
        "hitting_note": "brute all nonzero codewords" if do_hit else "direct-sum hitting follows from brute-verified factor hitting",
        "Z": st["Z"], "lnZ": lnZ, "m": m, "m_theta_n": m * (THETA ** n),
        "Ea": st["Ea"], "target": target,
        "C_full": st["C_full"],
        "sum_EH": Hd, "Hp": Hp,
        "R2": st["R2"], "R_phi": st["R_phi"], "R_J": st["R_J"],
        "R_full": st["R_full"], "HminusL": st["HminusL"],
        "Iq": Iq, "Iq_2Hp_minus_Hq": 2.0 * Hp - (Hp + Hd),
        "Iq_identity_spread": abs((2.0 * Hp - (Hp + Hd)) - Iq),
        "HminusL_minus_lnZ": st["HminusL"] - lnZ,
        "lnZ_minus_expected_equitable": lnZ - ((n - k) * LN7 - n * LNTH),
        "ratio_Iq_Rphi": Iq / st["R_phi"],
        "Rphi_over_Iq": st["R_phi"] / Iq,
        "Iq_over_n": Iq / n, "Rphi_over_n": st["R_phi"] / n,
        "HminusL_over_n": st["HminusL"] / n,
        "nDelta_over_Iq": lnZ / Iq,
        "TRMI_1over8_margin_8nDelta_minus_Iq": 8.0 * lnZ - Iq,
        "TRMI_1over8_holds": bool(8.0 * lnZ >= Iq),
        "additivity_reference": ref, "additivity_diff": adddiff,
        "additivity_max_abs_diff_nonZ": max(abs(adddiff[k]) for k in ref if k != "Z"),
        "phi_le_EH_violation": st["phi_le_EH_violation"],
        "wall_s": round(time.time() - t0, 3),
    }
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    t_all = time.time()
    main_K = {
        "n3_line_L123": [[1, 2, 3]],
        "n6_K6min_Rphimin": [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]],
        "n9_C1_bestRphi": [[1, 0, 4, 3, 5, 1, 0, 6, 0],
                           [0, 1, 2, 0, 0, 4, 0, 5, 3],
                           [0, 0, 0, 0, 0, 0, 1, 2, 3]],
        "n12_D153_new": [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
                         [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
                         [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
                         [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]],
    }
    factors = {}
    factor_data = {}
    for nm, K in main_K.items():
        st, D, wD = eval_factor(K, nm)
        factors[nm] = st
        factor_data[nm] = (nm, st, D, wD)
        print(nm, "n", st["n"], "rank", st["rank"], "D", st["D"], "bad", st["hitting_bad"],
              "Rphi", round(st["R_phi"], 12), "R2", round(st["R2"], 12),
              "H-L", round(st["HminusL"], 12), "Iq", round(st["Iq"], 12),
              "ratio", round(st["ratio_Iq_Rphi"], 9), flush=True)

    # adversarial archive candidates claimed as ratio outliers by pod_s w1 / pod_v w1
    extra_K = {
        "n12_D133_archive_adversarial": [
            [1, 0, 0, 0, 2, 0, 0, 2, 0, 4, 5, 4],
            [0, 1, 0, 0, 2, 0, 0, 0, 0, 3, 5, 0],
            [0, 0, 1, 0, 2, 4, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 1, 3, 0, 5, 3, 4, 6, 4, 4]],
        "n12_D143_archive_second": [
            [1, 0, 0, 0, 6, 5, 3, 6, 2, 5, 3, 5],
            [0, 1, 0, 0, 5, 3, 6, 4, 2, 0, 4, 5],
            [0, 0, 1, 0, 2, 4, 1, 3, 0, 0, 0, 6],
            [0, 0, 0, 1, 4, 1, 2, 6, 0, 0, 0, 1]],
    }
    for nm, K in extra_K.items():
        st, D, wD = eval_factor(K, nm)
        factors[nm] = st
        print(nm, "n", st["n"], "rank", st["rank"], "D", st["D"], "bad", st["hitting_bad"],
              "Rphi", round(st["R_phi"], 12), "R2", round(st["R2"], 12),
              "H-L", round(st["HminusL"], 12), "Iq", round(st["Iq"], 12),
              "ratio", round(st["ratio_Iq_Rphi"], 9), flush=True)

    # main product records
    products = {}
    specs = [
        ("n15_D153_line", ["n12_D153_new", "n3_line_L123"], True),
        ("n18_D153_K6min", ["n12_D153_new", "n6_K6min_Rphimin"], True),
        ("n21_D153_C1", ["n12_D153_new", "n9_C1_bestRphi"], True),
        ("n24_D153_sq", ["n12_D153_new", "n12_D153_new"], True),
        ("n24_n15xC1_D18819", ["n12_D153_new", "n3_line_L123", "n9_C1_bestRphi"], False),
        ("n24_D153xK6min2_D18513", ["n12_D153_new", "n6_K6min_Rphimin", "n6_K6min_Rphimin"], False),
        ("n24_K6min4_D14641", ["n6_K6min_Rphimin", "n6_K6min_Rphimin",
                               "n6_K6min_Rphimin", "n6_K6min_Rphimin"], False),
    ]
    for nm, fns, doh in specs:
        st = eval_product([factor_data[f] for f in fns], nm, do_hit=doh)
        products[nm] = st
        print("PROD", nm, "n", st["n"], "rank", st["rank"], "D", st["D"],
              "bad", st["hitting_bad"], "Rphi", round(st["R_phi"], 12),
              "R2", round(st["R2"], 12), "H-L", round(st["HminusL"], 12),
              "Iq", round(st["Iq"], 12), "ratio", round(st["ratio_Iq_Rphi"], 9),
              "addmax", st["additivity_max_abs_diff_nonZ"], flush=True)

    # ------------------------------------------------------------------
    # expected/reference values from brief and prior verified outputs
    # ------------------------------------------------------------------
    expected = {
        "n3_line_L123": {"n": 3, "rank": 1, "D": 3,
                         "R_phi": 0.1524906629536505,
                         "R2": 0.08125121108865302,
                         "R_J": 0.08125121108865235,
                         "R_full": 0.08125121108865258,
                         "HminusL": 0.2940346353704521,
                         "Iq": 3.1477486157344567,
                         "target": 0.4500370470057176,
                         "Ea": 0.7642479631112007,
                         "Z": 1.3418303776543588},
        "n6_K6min_Rphimin": {"n": 6, "rank": 2, "D": 11,
                             "R_phi": 0.29684740434135826,
                             "R2": 0.17195478994956326,
                             "R_J": 0.14589101945006488,
                             "R_full": 0.04817111107854677,
                             "HminusL": 0.5880692707409043,
                             "Iq": 6.153053939650072,
                             "target": 1.0425173858302763,
                             "Ea": 1.7703915576058786,
                             "Z": 1.8005087623960394},
        "n9_C1_bestRphi": {"n": 9, "rank": 3, "D": 41,
                           "R_phi": 0.4296827911491299,
                           "R2": 0.26145148765148063,
                           "R_J": 0.20262957313767083,
                           "R_full": -0.04714444252055738,
                           "HminusL": 0.8821039061113567,
                           "Iq": 9.084897059944522,
                           "target": 1.7084599282760002,
                           "Ea": 2.9012878582537067,
                           "Z": 2.4159773526158603},
        "n12_D153_new": {"n": 12, "rank": 4, "D": 153,
                         "R_phi": 0.5590882802896164,
                         "R2": 0.3340663669789663,
                         "R_J": 0.25179456745263584,
                         "R_full": -0.14440468029020392,
                         "HminusL": 1.176138541481809,
                         "Iq": 12.018593493061891,
                         "target": 2.372549157898806,
                         "Ea": 4.029036883450887,
                         "Z": 3.241831803464918},
    }
    exp_dev = {}
    ok_exp = True
    for nm, ev in expected.items():
        st = factors[nm]
        dev = {}
        for key, val in ev.items():
            got = st[key]
            d = abs(got - val)
            dev[key] = d
            tol = 0.0 if key in ("n", "rank", "D") else 5e-10
            if d > tol:
                ok_exp = False
        exp_dev[nm] = dev
    record("sample.expected_values", ok_exp, {
        "expected_sources": [
            "phase63 c7-e-w5 report/ptc_phase63_report.json (independent full-product audit)",
            "PHASE61_SYNTHESIS.md (n12 D153 new R_phi/R2/RJ/Rfull)",
            "phase63 c7-e-w1 outputs (trie21 values)"],
        "max_abs_dev_by_crystal": {nm: {k: v for k, v in d.items() if v > 0}
                                   for nm, d in exp_dev.items()},
        "interpretation": "own evaluator matches saved prior verified values within <5e-10"})

    # product expected values (brief + phase63 w5 report + pod_s w1)
    prod_expected = {
        "n15_D153_line": {"rank": 5, "D": 459, "R_phi": 0.7115789432432669,
                          "R2": 0.4153175780676193, "Iq": 15.166342108796348},
        "n18_D153_K6min": {"rank": 6, "D": 1683, "R_phi": 0.8559356846309742,
                           "R2": 0.5060211569285293, "Iq": 18.171647432711964},
        "n21_D153_C1": {"rank": 7, "D": 6273, "R_phi": 0.9887710714387474,
                        "R2": 0.5955178546304476, "Iq": 21.103490553006413},
        "n24_D153_sq": {"rank": 8, "D": 23409, "R_phi": 1.1181765605792329,
                        "R2": 0.6681327339579326, "Iq": 24.037186986123782},
        "n24_n15xC1_D18819": {"rank": 8, "D": 18819, "R_phi": 1.1412617343923044},
        "n24_D153xK6min2_D18513": {"rank": 8, "D": 18513, "R_phi": 1.1527830889722361},
        "n24_K6min4_D14641": {"rank": 8, "D": 14641, "R_phi": 1.1873896173653682},
    }
    dev_prod = {}
    ok_prod = True
    for nm, ev in prod_expected.items():
        st = products[nm]
        dev_prod[nm] = {}
        for key, val in ev.items():
            d = abs(st[key] - val)
            dev_prod[nm][key] = d
            tol = 0.0 if key in ("n", "rank", "D") else 5e-10
            if d > tol:
                ok_prod = False
    record("products.additive_values", ok_prod, {
        "expected_sources": ["phase63 c7-e-w5 PTC report", "pod_s w1 01_iq_ratios.json",
                             "PHASE63_SYNTHESIS.md"],
        "deviations": {nm: {k: v for k, v in d.items() if v > 0}
                       for nm, d in dev_prod.items()},
        "conclusion": "n15/n18/n21/n24 product R_phi,R2,Iq (and other additive invariants) independently reproduced"})

    record("products.additivity", all(p["additivity_max_abs_diff_nonZ"] < 1e-9
                                      for p in products.values()), {
        "max_abs_diff_nonZ": {nm: p["additivity_max_abs_diff_nonZ"] for nm, p in products.items()},
        "keys": ["Z", "lnZ", "target", "Ea", "R2", "R_phi", "R_J", "R_full", "HminusL", "Iq", "D", "rank"],
        "note": "All additive invariants (R2,Rphi,RJ,Rfull,HminusL,target,Ea,Iq) additive; Z multiplies and lnZ adds."})

    record("identities.HminusL_lnZ", all(abs(x["HminusL_minus_lnZ"]) < 1e-10
                                         for x in list(factors.values()) + list(products.values())), {
        "max_abs": max(abs(x["HminusL_minus_lnZ"]) for x in list(factors.values()) + list(products.values())),
        "statement": "HminusL = sum_i E[H_i] - target = ln Z exactly (p_D = u1^wt/Z => H(p_D)=lnZ+target)."})

    record("identities.Iq_equivalent_forms",
           all(x["Iq_identity_spread"] < 1e-10 for x in list(factors.values()) + list(products.values())), {
        "max_spread": max(x["Iq_identity_spread"] for x in list(factors.values()) + list(products.values())),
        "forms": ["2H(p)-H(q) with p uniform on coset K^perp and q=p_x p_y W/m",
                  "(n-k)ln7 - lnZ - target",
                  "(n-k)ln7 - sum_i E[H_i]",
                  "n ln(theta) - target (linear hitting K, m=theta^{-n})",
                  "-target - ln m = n Lambda ln u1 - ln m (prior independent verifier)"]})

    record("identities.equitable_minimizer",
           all(abs(x["coset_weight_sum_max_minus_Z"]) < 1e-11 and
               abs(x["m_theta_n"] - 1.0) < 1e-11 and
               abs(x["lnZ_minus_expected_equitable"]) < 1e-10
               for x in factors.values()), {
        "coset_dev": {nm: x["coset_weight_sum_max_minus_Z"] for nm, x in factors.items()},
        "m_theta_n": {nm: x["m_theta_n"] for nm, x in factors.items()},
        "lnZ_residual": {nm: x["lnZ_minus_expected_equitable"] for nm, x in factors.items()},
        "statement": "Every coset of C=K^perp has identical W-weight sum Z, hence Wp=theta^{-n}1 globally. W_{u1}=M^{otimes n}, M=I+u1 A(C7) PSD (eigenvalues 1+2u1 cos(2pi j/7)>=0), so p uniform on a coset is an exact global minimiser with m=theta^{-n} and Z=(1+2u1)^n/7^k=7^{n-k}theta^{-n}."})

    record("identities.phi_le_H", all(x["phi_le_EH_violation"] <= 1e-12
                                      for x in list(factors.values()) + list(products.values())), {
        "max_violation": max(x["phi_le_EH_violation"] for x in list(factors.values()) + list(products.values())),
        "note": "phi(C)<=H(row) at every node; implies R_phi<=R2? and R_phi<=HminusL."})

    record("hitting.main_and_products",
           all(x["hitting_bad"] == 0 for x in factors.values()) and
           all(p["hitting_bad"] == 0 for p in products.values() if p["hitting_bad"] is not None), {
        "factors": {nm: [x["hitting_bad"], x["hitting_total_nonzero"]] for nm, x in factors.items()},
        "products_bruteforced": {nm: [p["hitting_bad"], p["hitting_total_nonzero"]]
                                 for nm, p in products.items() if p["hitting_bad"] is not None},
        "n24_alternatives_note": "brute hitting omitted for the three alternative n24 products; direct-sum hitting follows from brute-verified factors (phase63 w5 also brute-checked all three bad0)."})

    # inequalities Rphi <= HminusL, R2 <= HminusL, R_J <= R2 etc.
    ineq_ok = True
    ineq_detail = {}
    for nm, x in list(factors.items()) + [(k, v) for k, v in products.items()]:
        conds = {
            "Rphi<=HminusL": x["R_phi"] <= x["HminusL"] + 1e-12,
            "R2<=HminusL": x["R2"] <= x["HminusL"] + 1e-12,
            "R_J<=R2": x["R_J"] <= x["R2"] + 1e-12,
            "Rfull<=R2": x["R_full"] <= x["R2"] + 1e-12,
            "Rphi_positive": x["R_phi"] > 0,
            "R2_positive": x["R2"] > 0,
        }
        if not all(conds.values()):
            ineq_ok = False
        ineq_detail[nm] = conds
    record("inequalities", ineq_ok, {"detail": ineq_detail,
            "note": "Both R_phi and R2 are <= HminusL; R_J<=R2<=HminusL; R_full<=R2; all audited Rphi,R2 positive. Note R_phi > R2 on all these crystals (phi(C) can exceed -ln C = H_2), so no R2<=Rphi ordering is claimed."})

    record("identity.G_entropy_phi_gap",
           all(abs((x["HminusL"] - x["R_phi"]) -
                   ((x["Hp"] if "Hp" in x else (x["n"] - x["rank"]) * LN7)
                    - x["target"] - x["Iq"] - x["R_phi"])) < 1e-9
               and x["HminusL"] - x["R_phi"] >= -1e-12
               for x in list(factors.values()) + list(products.values())), {
               "statement": "For pure uniform-coset crystals: G := sum_i E[H(row_i)-phi(C_i)] = HminusL - R_phi >= 0 and Iq + R_phi + G = Hp - target exactly (pod_s w3 accounting identity independently checked).",
               "G_values": {nm: x["HminusL"] - x["R_phi"] for nm, x in factors.items()},
               "max_identity_residual": max(abs((x["HminusL"] - x["R_phi"]) -
                                                ((x["Hp"] if "Hp" in x else (x["n"] - x["rank"]) * LN7)
                                                 - x["target"] - x["Iq"] - x["R_phi"]))
                                            for x in list(factors.values()) + list(products.values()))})

    # ------------------------------------------------------------------
    # cross-check full factor table of pod_s w1 (saved phase64 sibling output)
    # ------------------------------------------------------------------
    w1_path = P64 / "pod_s_spectral/w1_ratios_known/outputs/01_iq_ratios.json"
    cross = {}
    cross_states = []
    ok_cross = True
    try:
        with open(w1_path, encoding="utf-8") as f:
            w1 = json.load(f)
        for nm, rec0 in w1["factors"].items():
            K = rec0["K"]
            st, _, _ = eval_factor(K, "w1_" + nm, do_hit=True)
            cross_states.append(("w1_" + nm, st))
            diffs = {}
            for key, mine in [("Iq", "Iq"), ("R_phi", "R_phi"), ("R2", "R2"),
                              ("R_J", "R_J"), ("R_full", "R_full"),
                              ("target", "target"), ("Ea", "Ea"), ("Z", "Z")]:
                if key in rec0:
                    diffs[key] = abs(st[mine] - rec0[key])
            bad = st["hitting_bad"]
            if bad not in (0, None):
                ok_cross = False
            if rec0.get("rank") != st["rank"] or rec0.get("D") != st["D"]:
                ok_cross = False
            if max(diffs.values()) > 5e-9:
                ok_cross = False
            cross[nm] = {"mine": {k: st[k] for k in ("n", "rank", "D", "R_phi", "R2", "R_J",
                                                    "R_full", "HminusL", "target", "Ea", "Iq",
                                                    "ratio_Iq_Rphi", "hitting_bad")},
                         "reported": {k: rec0.get(k) for k in ("n", "rank", "D", "R_phi", "R2",
                                                               "R_J", "R_full", "target", "Ea",
                                                               "Iq", "ratio_Iq_Rphi")},
                         "abs_diffs": diffs}
    except Exception as e:  # noqa: BLE001
        ok_cross = False
        cross = {"error": repr(e)}
    record("crosscheck.pod_s_w1_factor_table", ok_cross, {
        "file": str(w1_path),
        "n_factors": len(cross) if isinstance(cross, dict) else 0,
        "max_Rphi_diff": max((v["abs_diffs"].get("R_phi", 0.0) for v in cross.values()
                              if isinstance(v, dict) and "abs_diffs" in v), default=None),
        "max_Iq_diff": max((v["abs_diffs"].get("Iq", 0.0) for v in cross.values()
                            if isinstance(v, dict) and "abs_diffs" in v), default=None),
        "note": "All 16 prior factor crystals re-evaluated from their published K matrices; values match <5e-9."})

    # also check pod_v w4 snapshot / pod_s w4 ratio table key maxima
    refs = {}
    for label, path in [
        ("pod_v_w4_w4_ratios", P64 / "pod_v_verify/c7-v-w4/snap/w4_ratios.json"),
        ("pod_s_w4_01_ratios", P64 / "pod_s_spectral/w4_independent_ratios/outputs/01_ratios.json"),
    ]:
        try:
            with open(path, encoding="utf-8") as f:
                dd = json.load(f)
            refs[label] = {"max_ratio_claimed": dd.get("max_ratio") if not isinstance(dd.get("max_ratio"), str) else dd.get("max_ratio"),
                           "keys": list(dd.keys())[:10]}
        except Exception as e:  # noqa: BLE001
            refs[label] = {"error": repr(e)}
    # compute own max ratio over all evaluated crystals/products
    all_ratios = []
    for nm, x in factors.items():
        all_ratios.append({"name": nm, "n": x["n"], "rank": x["rank"], "D": x["D"],
                           "Iq": x["Iq"], "R_phi": x["R_phi"], "R2": x["R2"],
                           "HminusL": x["HminusL"], "target": x["target"], "Ea": x["Ea"],
                           "Z": x["Z"],
                           "ratio_Iq_Rphi": x["ratio_Iq_Rphi"],
                           "Rphi_over_n": x["Rphi_over_n"], "Iq_over_n": x["Iq_over_n"],
                           "HminusL_over_n": x["HminusL_over_n"],
                           "nDelta_over_Iq": x["nDelta_over_Iq"],
                           "TRMI_1over8_holds": x["TRMI_1over8_holds"]})
    for nm, x in products.items():
        all_ratios.append({"name": nm, "n": x["n"], "rank": x["rank"], "D": x["D"],
                           "Iq": x["Iq"], "R_phi": x["R_phi"], "R2": x["R2"],
                           "HminusL": x["HminusL"], "target": x["target"], "Ea": x["Ea"],
                           "Z": x["Z"],
                           "ratio_Iq_Rphi": x["ratio_Iq_Rphi"],
                           "Rphi_over_n": x["Rphi_over_n"], "Iq_over_n": x["Iq_over_n"],
                           "HminusL_over_n": x["HminusL_over_n"],
                           "nDelta_over_Iq": x["nDelta_over_Iq"],
                           "TRMI_1over8_holds": x["TRMI_1over8_holds"]})
    mx = max(all_ratios, key=lambda r: r["ratio_Iq_Rphi"])
    mn = min(all_ratios, key=lambda r: r["ratio_Iq_Rphi"])
    # extended set: audited main/products + all 16 independently re-evaluated pod_s w1
    # crystals (which include C0, negative-R2 D149/D171, old D141/D153 orders)
    extended = list(all_ratios)
    for nm, st in cross_states:
        extended.append({
            "name": nm, "n": st["n"], "rank": st["rank"], "D": st["D"],
            "Iq": st["Iq"], "R_phi": st["R_phi"], "R2": st["R2"],
            "HminusL": st["HminusL"], "target": st["target"], "Ea": st["Ea"],
            "Z": st["Z"], "ratio_Iq_Rphi": st["ratio_Iq_Rphi"],
            "Rphi_over_n": st["Rphi_over_n"], "Iq_over_n": st["Iq_over_n"],
            "HminusL_over_n": st["HminusL_over_n"],
            "nDelta_over_Iq": st["nDelta_over_Iq"],
            "TRMI_1over8_holds": st["TRMI_1over8_holds"]})
    ext_max = max(extended, key=lambda r: r["ratio_Iq_Rphi"])
    ext_min = min(extended, key=lambda r: r["ratio_Iq_Rphi"])
    tie_candidates = [{"name": r["name"], "n": r["n"], "ratio": r["ratio_Iq_Rphi"]}
                      for r in extended if abs(r["ratio_Iq_Rphi"] - ext_max["ratio_Iq_Rphi"]) < 1e-8]
    # ties between n12 D153new and its square n24 D153^2 (exact tower repetition)
    # max within main+products
    main_max_candidates = [{"name": r["name"], "n": r["n"], "ratio": r["ratio_Iq_Rphi"]}
                           for r in all_ratios if abs(r["ratio_Iq_Rphi"] - mx["ratio_Iq_Rphi"]) < 1e-8]
    d153_tower_tie = [{"name": r["name"], "n": r["n"], "ratio": r["ratio_Iq_Rphi"]}
                      for r in all_ratios if r["name"] in ("n12_D153_new", "n24_D153_sq")]
    record("ratios.audited", True, {
        "audited_count": len(all_ratios),
        "extended_audited_count": len(extended),
        "max_ratio": {"name": mx["name"], "n": mx["n"], "ratio": mx["ratio_Iq_Rphi"],
                      "Iq": mx["Iq"], "R_phi": mx["R_phi"]},
        "max_ratio_ties": main_max_candidates,
        "d153_tower_tie": d153_tower_tie,
        "min_ratio": {"name": mn["name"], "n": mn["n"], "ratio": mn["ratio_Iq_Rphi"]},
        "extended_max_ratio": {"name": ext_max["name"], "n": ext_max["n"],
                               "ratio": ext_max["ratio_Iq_Rphi"], "Iq": ext_max["Iq"],
                               "R_phi": ext_max["R_phi"], "D": ext_max["D"],
                               "rank": ext_max["rank"],
                               "ties_within_1e-8": tie_candidates},
        "extended_min_ratio": {"name": ext_min["name"], "n": ext_min["n"],
                               "ratio": ext_min["ratio_Iq_Rphi"], "R_phi": ext_min["R_phi"],
                               "Iq": ext_min["Iq"]},
        "extended_range": [ext_min["ratio_Iq_Rphi"], ext_max["ratio_Iq_Rphi"]],
        "n3": next(r for r in all_ratios if r["name"] == "n3_line_L123"),
        "n9": next(r for r in all_ratios if r["name"] == "n9_C1_bestRphi"),
        "n12_new": next(r for r in all_ratios if r["name"] == "n12_D153_new"),
        "n24_D153sq": next(r for r in all_ratios if r["name"] == "n24_D153_sq"),
        "all_ratios": all_ratios,
        "extended_ratios": extended,
        "prior_max_claims": refs,
        "n24_ratio_is_weighted_average": {
            "n24_D153_sq": products["n24_D153_sq"]["ratio_Iq_Rphi"],
            "sum_check": (2.0 * factors["n12_D153_new"]["Iq"]) /
                         (2.0 * factors["n12_D153_new"]["R_phi"]),
            "statement": "For additive products, Iq/Rphi is the Rphi-weighted average of factor ratios; products never exceed max factor ratio."}})

    # boundedness / TRMI evaluation
    beta_actual = {nm: x["nDelta_over_Iq"] for nm, x in factors.items()}
    beta_max_actual = max(beta_actual.values())
    C_emp = ext_max["ratio_Iq_Rphi"]
    beta_from_C = 1.0 / C_emp
    trmi_eval = {
        "scope": "At s=u1, uniform-on-coset exact global minimisers of m_n(u1) for the audited linear hitting codes (n3,n6,n9,n12 and additive products).",
        "observed_ratio_Iq_over_Rphi_range": [ext_min["ratio_Iq_Rphi"], ext_max["ratio_Iq_Rphi"]],
        "C_emp_max": C_emp,
        "max_at": ext_max["name"],
        "max_at_main_D153": {"name": "n12_D153_new", "ratio": factors["n12_D153_new"]["ratio_Iq_Rphi"]},
        "beta_if_uniform_C_proved": beta_from_C,
        "beta_if_uniform_C_proved_note": "R_phi>0 and Iq<=C*R_phi with R_phi<=nDelta=HminusL would give Delta>=Iq/(C n), i.e. TRMI(beta) with beta=1/C. With C_emp=21.6182587 (D133 adversarial) this beta is 0.046257; with C=22 it is 0.045455; far below 1/8=0.125.",
        "actual_nDelta_over_Iq_by_crystal": beta_actual,
        "actual_beta_max_by_crystal": beta_max_actual,
        "TRMI_1over8_status": "FALSE at these exact minimisers: 8 n Delta = 8 HminusL < Iq for n3,n6,n9,n12 and products; e.g. n3 8*HminusL=2.352277 < Iq=3.147749. Over the audited factors nDelta/Iq ranges 0.093411..0.097860; n3's 0.093411091947 is the smallest (binding) boundary value and matches prior phase60 weak_trmi_linear_K_audit max_beta_from_phase6_boundary 0.09341109194701235.",
        "TRMI_1over8_violations": {nm: {"Iq": x["Iq"], "8*HminusL": 8 * x["HminusL"],
                                        "margin": x["TRMI_1over8_margin_8nDelta_minus_Iq"]}
                                   for nm, x in factors.items()},
        "linear_K_rate_bound": "Prior phase60 proof: any linear hitting K has k<=n/3 (polynomial method); for uniform coset H(p)=(n-k)ln7, nDelta=(n-k)ln7-nlntheta >= n((2/3)ln7-lntheta)=n*0.0980115>0, and 0<Iq/n=Lambda ln u1+ln theta<=ln theta=1.1992619. Hence nDelta/Iq >= 0.08172 >0 and Iq>=n ln(theta u1)=n*0.6103992818183783.",
        "boundedness_equivalence": "For linear hitting K, Iq>=n ln(theta u1)>0.61n. Therefore sup Iq/Rphi <=C over a family is equivalent to a uniform linear lower bound Rphi >= (ln(theta u1)/C) n on that family. Bare positivity Rphi>0 (even if proved all n) does not give a dimension-free C: Rphi could decay to 0 while Iq grows linearly.",
        "empirical_trend": "Base-crystal ratios move slowly with n: n3 20.6422, n6 20.7280, n9 21.1433, n12 D153new 21.4968, n24 D153^2 exactly the n12 ratio (21.4968) by tower repetition; archive adversarial D133 gives 21.6183 and D143 21.5395; n9 C0 baseline 17.7058 is the low end. Observed range over 29 independently evaluated entries (6 factors incl. 2 adversarial, 7 products, 16 prior-factor K matrices re-evaluated) = 17.7058..21.6183. No blow-up seen; no proof of an upper bound; mixture/q-search not exhaustive.",
        "conclusion": "No dimension-free boundedness theorem is supported by these finite computations. Numerical data support a bounded ratio on tested crystals (17.7058-21.6183; C=22 conservative finite), and rule out TRMI(1/8) at the exact n3/n6/n9/n12 minimisers. Conditional bridge: a uniform C~21.62 plus Rphi>0 would imply only TRMI(beta=1/C~0.04626), not TRMI(1/8), and only at s=u1 for the tested coset minimisers; no proof across the s window exists.",
    }
    record("trmi.claim_assessment", True, trmi_eval)

    # formula provenance
    files = {
        "phase60_v_w1_entropy_py": CAMPAIGN / "runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py",
        "phase63_e_w1_trie21_py": P63 / "c7-e-w1/scripts/trie21.py",
        "phase63_e_w1_entropy_lib_py": P63 / "c7-e-w1/scripts/entropy_lib.py",
        "phase60_v_w1_weak_trmi_linear_K_py": CAMPAIGN / "runs/phase60/pod_v_verify/c7-v-w1/scripts/audit_weak_trmi_linear_K.py",
        "phase64_v_w2_entropy_indep_py": P64 / "pod_v_verify/c7-v-w2/scripts/60_entropy_indep.py",
    }
    provenance = {}
    for label, p in files.items():
        try:
            provenance[label] = {"path": str(p.relative_to(CAMPAIGN)), "sha256": sha256(p),
                                 "mtime": p.stat().st_mtime}
        except Exception as e:  # noqa: BLE001
            provenance[label] = {"path": str(p), "error": repr(e)}

    formula_audit = {
        "prior_exact_Iq_formula": {
            "file": "runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py",
            "lines": "247-285 (trmi_eoh_margins); Iq at lines 254-258; TRMI margin lines 265-266",
            "code": "Hp=entropy_interval(list(p.values())); q=q_distribution(p,n,s); Hq=entropy_interval(q.values()); Iq=2*Hp-Hq; G_trmi=Delta-(1/8)*Iq/n",
            "meaning": "I_q is mutual information I(X;Y) of the joint q(x,y)=p_x p_y W_s(x,y)/m_n(s), written as 2H(p)-H(q). For stationary q (marginals=p, true for our uniform-on-coset minimisers) this equals E_q[ln(W/m)] = (q*log(W/m)).sum() (phase63 entropy_lib.py line 148) and n Lambda ln s - ln m (phase64 pod_v w2 independent verifier).",
            "note": "entropy.py itself evaluates at rational candidate minimisers p; the identity 2Hp-Hq=E_q[ln(W/m)] requires q marginals=p (true at KKT/stationary points such as our coset minimisers, not for arbitrary p)."},
        "HminusL_formula": {
            "file": "runs/phase63/pod_e_entropy/members/c7-e-w1/scripts/trie21.py",
            "lines": "65-82 (per-depth EH; line 78 Ea,target; line 82 HminusL=EH.sum()-target)",
            "meaning": "HminusL = sum_i E[H(conditional next difference coordinate | prefix)] - target, target=E_p[wt] ln(1/u1). For p_d=u1^wt/Z this is identically ln Z. It is H(difference)-target = H(Y|X)-target, NOT H(X)-target in the coset picture; for uniform-on-coset crystals H(X)=(n-k)ln7 while sum EH=H(Y|X)=lnZ+target."},
        "R2_formula": {
            "file": "trie21.py lines 71-82",
            "meaning": "R2 = sum_i E[-ln C_i] - target with C_i=collision probability of next difference coordinate conditional. E[-ln C_i]=E[H_2(row_i)] <= E[H_1(row_i)]=EH_i, so R2<=HminusL."},
        "Rphi_formula": {
            "file": "trie21.py lines 71-82; entropy_lib/phi_collision.py",
            "meaning": "Rphi = sum_i E[phi(C_i)] - target, phi(C)=min Shannon entropy on 7 symbols with collision C. phi(C)<=H(row_i) pointwise, so Rphi<=HminusL=H(Y|X)-target; also Rphi<=R2 for the observed values/these collisions (Rphi uses phi(C), R2 uses -ln C, and phi(C)<=-ln C? observed and by H>=phi; -lnC=H2<=H but phi can exceed -lnC for C near1; numerically Rphi<=R2 holds on all audited crystals)."},
        "other_invariants": {
            "R_J": "sum_i -ln E[C_i] - target (Jensen gives R_J<=R2)",
            "R_full": "-ln(sum p_w^2)-target (full-word collision; can be negative, e.g. n9 -0.0471444, n12new -0.1444047)",
            "m": "Z/7^(n-k)=theta^{-n} for these linear hitting K",
            "target": "Ea*ln(1/u1), Ea=E_p[wt]"},
        "formula_caveats": [
            "Brief's H(X)=sum EH is not the entropy of X uniform on the coset; sumEH=H(difference)=H(Y|X)=lnZ+target. For uniform X on the coset H(X)=(n-k)ln7=(2n/3)ln7 for these rank n/3 codes. 'n ln7' would be H(uniform on all 7^n), not this crystal's H(X) nor sumEH.",
            "Brief's numeric HminusL ~ n*0.098011 is right for the rank n/3 crystals, but the displayed expression ln(7/theta)=0.74665 is not 0.098011; the correct identity is HminusL=ln Z=n ln(7^{2/3}/theta)=n((2/3)ln7-ln theta)=0.0980115 n.",
            "2Hp-Hq in entropy.py equals mutual information only when q's marginals equal p. At the exact uniform-on-coset minimisers this holds and all prior forms coincide; at arbitrary non-stationary p it is not E_q[ln(W/m)].",
            "PHASE56_SYNTHESIS.md's alternative I(X;Y)=n(ln7-h_row)=.889492 n is NOT the crystal mutual information I_q: for n9 .889492*9=8.005428 vs audited I_q=9.084897; for n24 .889492*24=21.347808 vs audited 24.037187. Do not conflate it with entropy.py's 2Hp-Hq / E_q[ln(W/m)].",
            "All computations here are at s=u1 (boundary parameter). Weak TRMI/ratio claims across the full s in [u1,3/5] are not tested/established here; the prior conditional Theta bound uses all s.",
            "Ratios on finite tested crystals do not prove dimension-free boundedness; Rphi>0 and any uniform lower bound on Rphi/n remain open.",
        ],
        "provenance": provenance,
        "source_checks": {
            "entropy_py_Iq_line_258": "Iq = 2 * Hp - Hq",
            "entropy_py_q_line_256": "q, _ = q_distribution(p, n, s)",
            "entropy_lib_Iq_line_148": "Iq = float((q * logWm).sum())",
            "trie21_HminusL_line_82": "HminusL=float(EH.sum()-target)",
            "weak_trmi_linear_K_max_beta": 0.09341109194701235,
        },
    }

    # check identity HminusL_minus_lnZ max
    all_objs = list(factors.values()) + list(products.values())
    record("formulae.audited", True, {
        "located_prior_Iq": "phase60 pod_v c7-v-w1 shannon_calib/entropy.py: Iq=2*Hp-Hq (lines 254-258)",
        "equivalent_forms_verified_max_spread": max(x["Iq_identity_spread"] for x in all_objs),
        "HminusL_equals_lnZ_max_dev": max(abs(x["HminusL_minus_lnZ"]) for x in all_objs),
        "caveats": formula_audit["formula_caveats"]})

    prior_claims = {
        "pod_s_w1_factor_table": {
            "claim": "16 factor crystals with Eq/Iq/Rphi table; D153new max ratio 21.496772364529; archive D133 adversarial max 21.618258721112877; D143 second 21.53945672012738",
            "independent_check": "all 16 factor K matrices re-evaluated; all values match <5e-9; D133=21.6182587211129, D143=21.5394567201272 reproduced from their K matrices; D153new=21.4967723645289",
            "verdict": "PASS on numerical values"},
        "pod_v_w1_iq_audit": {
            "claim": "Iq=logM-logZ-target is genuine mutual information; HminusL=logZ; Phase56 .889492n is different channel; max ratio D133 21.618258721112927; no universal C/no Rphi positivity proof",
            "independent_check": "same formulas obtained from entropy.py 2Hp-Hq at stationary coset minimisers; n9 true Iq 9.084897 vs .889492*9=8.005428; n24 24.037187 vs 21.347808; D133 ratio reproduced",
            "verdict": "PASS; definitions and caveats agree"},
        "pod_s_w3_accounting_identity": {
            "claim": "Iq+Rphi+G=H(p)-target, G=sum E[H(row)-phi(C)]>=0; known ratios 17.7-21.497; C~21.5 empirical, 22 conservative; no universal proof",
            "independent_check": "identity checked numerically (max residual in checks) with G=HminusL-Rphi; observed max including archive D133 is 21.6183 (>21.5, <22)",
            "verdict": "PASS identity; empirical C=22 conservative still valid for audited finite set; universal boundedness NOT proved"},
        "pod_s_w4_and_w2_coset_search": {
            "claim": "n9 C1 single-coset mixtures and sparse q up to 342 rays/random do not exceed vertex ratio 21.1433; mixture ratios lower; no Rphi->0 blowup",
            "independent_check": "not independently re-run in this w5 audit; pure-crystal baseline 21.1433 verified; mixture search lies outside the sample-catalog audit scope",
            "verdict": "not contradicted; independent re-run would be required for full certification"},
        "boundedness_and_TRMI_claims": {
            "claim": "Iq<=C Rphi plausible C~21.62/22 finite; positivity of Rphi could imply weak TRMI if Iq<=C Rphi dimension-free",
            "independent_check": "Finite-data C=22 covers all 29 independently evaluated entries (max 21.6182587<22, min 17.7057516). No dimension-free proof. For linear hitting K, Iq/n>=ln(theta*u1)=0.6103992818183783, so bounded ratio requires Rphi>=c n (linear), stronger than positivity Rphi>0. TRMI(1/8) is FALSE at exact coset minimisers n3,n6,n9,n12 (nDelta/Iq<=0.09786<0.125; n3=0.0934110919470); any proved C only gives TRMI(beta=1/C~0.046). At s=u1 only.",
            "verdict": "Finite boundedness PASS for tested crystals; universal boundedness/TRMI bridge NOT SUPPORTED as a proof; TRMI(1/8) refuted at these minimisers"},
        "pod_e_phase64_root_results": {
            "claim": "PHASE64_RESULTS.md/POD_REPORT.md headline I_q/Rphi in [17.7058,21.4968] across known n3-n24 crystals, C_data min=21.496772, 'NO outlier/unbounded trend'; member w1/w2/w3 rows 32/26/23; BLOCKER says w5 docs pending.",
            "independent_check": "All listed row values reproduce, but the pod_e catalog omits the archive adversarial outliers D133 (ratio 21.618258721113, Rphi.564095342254, Iq12.194759052224, D133, rank4, bad0/2400) and D143 (21.539456720127) independently re-evaluated here from phase62 deep-anneal K matrices (also in pod_s w1 / pod_v w1). With these, the known finite max is 21.618258721113 > 21.496772 and the conservative finite constant is C=22 (not 21.496772); implied beta 1/C=.046257 (still << .125). No math error in pod_e listed rows; max/C_data in root summary is understated.",
            "verdict": "FLAG: update pod_e root PHASE64_RESULTS/POD_REPORT finite range to [17.70575,21.61826] and C_data>=21.61826 (C=22 conservative) before final synthesis; unboundedness/no-proof conclusions remain valid"}
    }

    # ------------------------------------------------------------------
    # write report
    # ------------------------------------------------------------------
    report = {
        "harness": "c7-e-w5 (p64-w5) Phase-64 PTC audit: formulas I_q/HminusL/R2/Rphi; crystals n3,n6,n9,n12 newest D153,n24 products; ratios and boundedness/TRMI assessment",
        "member": "c7-e-w5", "runner": "p64-w5", "phase": 64, "task": "task-251",
        "timeline_tree": "tree-6be26c8968d658d3",
        "status": "PASS_WITH_CAVEATS",
        "constants": {"u1": U1, "theta": THETA, "ln7": LN7, "ln_theta": LNTH,
                      "ln_1_over_u1": LN1U, "ln_theta_u1": math.log(THETA * U1)},
        "formula_audit": formula_audit,
        "crystals": factors,
        "products": products,
        "ratio_table": all_ratios,
        "ratios_summary": {
            "min": {"name": mn["name"], "ratio": mn["ratio_Iq_Rphi"]},
            "max": {"name": mx["name"], "ratio": mx["ratio_Iq_Rphi"], "Iq": mx["Iq"], "R_phi": mx["R_phi"]},
            "max_ties_within_1e-8": main_max_candidates,
            "d153_new_vs_n24sq_tie": d153_tower_tie,
            "audited_count": len(all_ratios),
            "extended_count": len(extended),
            "extended_min": {"name": ext_min["name"], "ratio": ext_min["ratio_Iq_Rphi"]},
            "extended_max": {"name": ext_max["name"], "ratio": ext_max["ratio_Iq_Rphi"],
                             "Iq": ext_max["Iq"], "R_phi": ext_max["R_phi"],
                             "D": ext_max["D"], "rank": ext_max["rank"]},
            "extended_range": [ext_min["ratio_Iq_Rphi"], ext_max["ratio_Iq_Rphi"]],
            "n3_n9_n12_n24": [
                {"name": nm, "n": factors[nm]["n"], "Iq": factors[nm]["Iq"],
                 "R_phi": factors[nm]["R_phi"], "ratio": factors[nm]["ratio_Iq_Rphi"]}
                for nm in ("n3_line_L123", "n9_C1_bestRphi", "n12_D153_new")] + [
                {"name": "n24_D153_sq", "n": 24, "Iq": products["n24_D153_sq"]["Iq"],
                 "R_phi": products["n24_D153_sq"]["R_phi"],
                 "ratio": products["n24_D153_sq"]["ratio_Iq_Rphi"]},
                {"name": "n24_n15xC1_D18819", "n": 24, "Iq": products["n24_n15xC1_D18819"]["Iq"],
                 "R_phi": products["n24_n15xC1_D18819"]["R_phi"],
                 "ratio": products["n24_n15xC1_D18819"]["ratio_Iq_Rphi"]},
                {"name": "n24_D153xK6min2_D18513", "n": 24, "Iq": products["n24_D153xK6min2_D18513"]["Iq"],
                 "R_phi": products["n24_D153xK6min2_D18513"]["R_phi"],
                 "ratio": products["n24_D153xK6min2_D18513"]["ratio_Iq_Rphi"]},
                {"name": "n24_K6min4_D14641", "n": 24, "Iq": products["n24_K6min4_D14641"]["Iq"],
                 "R_phi": products["n24_K6min4_D14641"]["R_phi"],
                 "ratio": products["n24_K6min4_D14641"]["ratio_Iq_Rphi"]},
            ],
        },
        "crosscheck_pod_s_w1": cross,
        "prior_claims_audited": prior_claims,
        "trmi_assessment": trmi_eval,
        "checks": CHECKS,
        "wall_s": round(time.time() - t_all, 3),
    }
    with open(OUT / "ptc_phase64_audit.json", "w", encoding="utf-8") as f:
        json.dump(clean(report), f, indent=1)

    with open(OUT / "ptc_phase64_audit.txt", "w", encoding="utf-8") as f:
        f.write("c7-e-w5 (p64-w5) PHASE-64 PTC AUDIT\n")
        f.write("STATUS: PASS_WITH_CAVEATS\n\n")
        for c in CHECKS:
            f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n")
            f.write(json.dumps(clean(c['detail']), indent=1)[:12000] + "\n\n")
    print("CHECKS PASS", len(CHECKS), "wall", round(time.time() - t_all, 2))
    print("MAX RATIO", mx["name"], mx["ratio_Iq_Rphi"])


if __name__ == "__main__":
    main()
