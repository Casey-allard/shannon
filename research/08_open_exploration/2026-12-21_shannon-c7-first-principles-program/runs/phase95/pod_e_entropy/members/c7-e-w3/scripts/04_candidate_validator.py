#!/usr/bin/env python3
"""Phase 95 c7-e-w3: candidate validator for lower n18 / n27 / n30 records.

Usage:
  python 04_candidate_validator.py --candidate path.json|.npy [--label name]
        [--prec 100] [--full-hits] [--projective] [--direct-mitm]
  python 04_candidate_validator.py --baseline 18|27|30 [--skip-full-hits]

Checks (record honestly what was and was not run):
  * shape/entries, rank, RREF pivots, is_rref;
  * hitting certificate:
      - F2 form [[U,Km],[K9,0]] with both factor matrices separately
        exhaustively hitting: theorem proof applies to every U;
      - block-diagonal direct sum of hitting factors: product theorem;
      - otherwise full brute scan of all 7^rank-1 nonzero words
        (default for rank<=9; rank 10 requires --full-hits), and optional
        projective-line certificate (--projective);
  * exact D=K^perp cap {0,+-1}^n:
      - F2: exhaustive T_m(-U y) over all y in D9 via MITM;
      - block-diagonal: exact Cartesian product of factor D sets;
      - generic: chunked MITM (n<=27; n30 requires --direct-mitm);
    plus rows-in-kernel/unique/weight hist/lex digest;
  * exact finite-level metrics R_phi,R2,R_J,R_full,HminusL,Ea,target,Z,C_full
      - F2 conditional decomposition (exact even when Z_m varies, with the
        q_y correction; here uses prefactor p9 and checks Z_m(t) constant),
      - block-diagonal additive exact Decimal via fresh factor tries,
      - generic direct Decimal trie of D at --prec;
  * classification LOWER/TIE/WORSE against current n18/n27/n30 pins and
    (if outputs/03_propagate_thresholds.json is present and candidate is
    lower at a tracked length) the lengths it would lower via all-copy
    thresholds.
No global / all-n claim is made.
"""
import argparse
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm30_lib as MC  # noqa: E402
import baseline_data_95 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)


def code_mod7(S):
    S = np.asarray(S, dtype=np.int64) % 7
    if S.ndim == 1:
        S = S.reshape(1, -1)
    w = np.array([7 ** (S.shape[1] - 1 - i) for i in range(S.shape[1])],
                 dtype=np.int64)
    return S @ w


def digest_lex(D):
    D = np.asarray(D, dtype=np.int8)
    vv = D.view(np.dtype((np.void, D.dtype.itemsize * D.shape[1]))).ravel()
    v = D[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def detect_blockdiag(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    for c in range(1, n):
        left_rows = [i for i in range(r) if not np.any(K[i, c:] != 0)]
        right_rows = [i for i in range(r) if not np.any(K[i, :c] != 0)]
        if not left_rows or not right_rows:
            continue
        if set(left_rows) & set(right_rows):
            continue
        if len(left_rows) + len(right_rows) != r:
            continue
        K1 = K[left_rows, :c]
        K2 = K[right_rows, c:]
        if L.rank_gf7(K1) + L.rank_gf7(K2) != r:
            continue
        # require a genuine split: both blocks have full row rank and all
        # rows accounted for
        if L.rank_gf7(K1) == len(left_rows) and L.rank_gf7(K2) == len(right_rows):
            return {"cut": c, "K1": K1, "K2": K2,
                    "left_rows": left_rows, "right_rows": right_rows}
    return None


def detect_f2(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    for ylen in range(1, n):
        m = n - ylen
        bot_idx = [i for i in range(r) if not np.any(K[i, ylen:] != 0)]
        if not bot_idx:
            continue
        top_idx = [i for i in range(r) if i not in bot_idx]
        if not top_idx:
            continue
        K9 = K[bot_idx, :ylen]
        U = K[top_idx, :ylen]
        Km = K[top_idx, ylen:]
        if L.rank_gf7(Km) != len(top_idx):
            continue
        if L.rank_gf7(K9) != len(bot_idx):
            continue
        if L.rank_gf7(K) != len(top_idx) + len(bot_idx):
            continue
        # F2 family certificate requires both factor matrices hitting;
        # this also rejects spurious padded splits (e.g. a generic code
        # with a zero column) that are not genuine F2 constructions.
        if H.scan_hitting(Km, chunk=300000, collect=False)["bad"] != 0:
            continue
        if H.scan_hitting(K9, chunk=200000, collect=False)["bad"] != 0:
            continue
        # also verify bottom-right block is exactly zero (by bot_idx construction)
        return {"ylen": ylen, "m": m, "K9": K9, "U": U, "Km": Km,
                "top_rows": top_idx, "bottom_rows": bot_idx}
    return None


def generic_mitm_D(K, split=None):
    r, n = K.shape
    if split is None:
        a = (n + 1) // 2
        b = n - a
        split = (a, b)
    D, wt, info = MC.mitm_D_chunked(K, split=split, chunk=1 << 20, progress=False)
    return D, wt, info


class CosetMITM:
    """T_m(t)={x in {0,+-1}^m : Km x=t} for arbitrary Km (r_m x m)."""

    def __init__(self, Km, split=None):
        Km = np.asarray(Km, dtype=np.int64) % 7
        self.Km = Km
        self.rm, self.m = Km.shape
        if split is None:
            a = (self.m + 1) // 2
        else:
            a = split[0]
        b = self.m - a
        self.a, self.b = a, b
        self.TA = MC.trits_signed_range(0, 3 ** a, a)
        self.TB = MC.trits_signed_range(0, 3 ** b, b)
        self.SL = (np.where(self.TA == -1, 6, self.TA).astype(np.int64) @
                   Km[:, :a].T) % 7
        SR = (np.where(self.TB == -1, 6, self.TB).astype(np.int64) @
              Km[:, a:].T) % 7
        self.codeR = code_mod7(SR)
        self.ordR = np.argsort(self.codeR, kind="stable")
        self.codeR_sorted = self.codeR[self.ordR]
        self.cache = {}

    def coset(self, target):
        target = np.asarray(target, dtype=np.int64).reshape(self.rm) % 7
        key = int(code_mod7(target[None, :])[0])
        if key in self.cache:
            return self.cache[key]
        need = (target[None, :] - self.SL) % 7
        ncode = code_mod7(need)
        lo = np.searchsorted(self.codeR_sorted, ncode, side="left")
        hi = np.searchsorted(self.codeR_sorted, ncode, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        total = int(cnt.sum())
        if total == 0:
            out = np.zeros((0, self.m), dtype=np.int8)
        else:
            rep_l = np.repeat(sel, cnt[sel])
            starts = np.repeat(lo[sel], cnt[sel])
            cum = np.cumsum(cnt[sel]) - cnt[sel]
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt[sel])
            ridx = self.ordR[starts + within]
            out = np.empty((total, self.m), dtype=np.int8)
            out[:, :self.a] = self.TA[rep_l]
            out[:, self.a:] = self.TB[ridx]
        self.cache[key] = out
        return out


def exact_from_D_decimal(D, prec):
    d = L.trie_decimal(D, prec=prec)
    return {k: d[k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL",
                               "Ea", "target", "Z", "C_full"]}


def exact_blockdiag(blocks_D, prec):
    getcontext().prec = prec
    parts = [L.trie_decimal(D, prec=prec) for D in blocks_D]
    out = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        out[k] = sum((p[k] for p in parts), Decimal(0))
    out["Z"] = Decimal(1)
    out["C_full"] = Decimal(1)
    for p in parts:
        out["Z"] *= p["Z"]
        out["C_full"] *= p["C_full"]
    return out


def exact_f2(K9, U, Km, prec):
    """Exact conditional decomposition for F2, valid for any Km/K9.

    q_y proportional u^{wt(y)} Z_m(-U y).  If Km hitting, Z_m(t) is
    constant and q_y=p9(y); we verify that numerically (Decimal) and still
    use the general q weights so the formula is exact either way.
    """
    getcontext().prec = prec
    rm, m = Km.shape
    r9, ylen = K9.shape
    D9, wt9, _ = MC.mitm_D_chunked(K9, split=(ylen // 2, ylen - ylen // 2),
                                     chunk=1 << 20, progress=False)
    u = L.dec_u(prec)
    ln1u = -u.ln()
    up = [Decimal(1)]
    for _ in range(ylen + m + 1):
        up.append(up[-1] * u)
    pref = L.trie_decimal(D9, prec=prec)
    eng = CosetMITM(Km)
    cos = {}
    t_of_y = []
    for i in range(len(D9)):
        y = D9[i].astype(np.int64)
        t = (-(U @ y)) % 7
        tkey = tuple(int(z) for z in t.tolist())
        t_of_y.append(tkey)
        if tkey not in cos:
            X = eng.coset(t)
            if len(X) == 0:
                cos[tkey] = None
            else:
                cos[tkey] = L.trie_decimal(X, prec=prec)
    # Z_m(t) constancy diagnostic
    Zs = [cos[k]["Z"] for k in cos if cos[k] is not None]
    Z_const = (len(Zs) > 0 and max(Zs) - min(Zs) < Decimal("1e-90"))
    # general q weights
    raw = []
    for i in range(len(D9)):
        cd = cos[t_of_y[i]]
        Zt = cd["Z"] if cd is not None else Decimal(0)
        raw.append(up[int(wt9[i])] * Zt)
    Ztot = sum(raw, Decimal(0))
    qy = [x / Ztot for x in raw]
    # prefix weights arbitrary q: compute weighted prefix metrics ourselves
    # (tiny prefix; use local Decimal trie with weights qy)
    prefq = trie_dec_weights(D9, qy, wt9, prec=prec, ln1u=ln1u)
    Ephi = sum(prefq["Ephi_levels"], Decimal(0))
    ELsum = sum(prefq["EL_levels"], Decimal(0))
    EHsum = sum(prefq["EH_levels"], Decimal(0))
    Ea = prefq["Ea"]
    ec_levels = list(prefq["EC"])
    Q = {}
    Q2 = {}
    for i, k in enumerate(t_of_y):
        Q[k] = Q.get(k, Decimal(0)) + qy[i]
        Q2[k] = Q2.get(k, Decimal(0)) + qy[i] * qy[i]
    for lev in range(m):
        ec_levels.append(sum((Q[k] * cos[k]["EC"][lev] for k in Q
                              if cos[k] is not None), Decimal(0)))
    Cfull = Decimal(0)
    for k in Q:
        if cos[k] is None:
            continue
        Ephi += Q[k] * sum(cos[k]["Ephi_levels"], Decimal(0))
        ELsum += Q[k] * sum(cos[k]["EL_levels"], Decimal(0))
        EHsum += Q[k] * sum(cos[k]["EH_levels"], Decimal(0))
        Ea += Q[k] * cos[k]["Ea"]
        Cfull += Q2[k] * cos[k]["C_full"]
    target = Ea * ln1u
    exact = {
        "R_phi": Ephi - target,
        "R2": ELsum - target,
        "R_J": -sum((x.ln() for x in ec_levels), Decimal(0)) - target,
        "R_full": -Cfull.ln() - target,
        "HminusL": EHsum - target,
        "Ea": Ea, "target": target, "Z": Ztot, "C_full": Cfull,
    }
    # p9 (unconditional) comparison if Z_m constant
    Z9 = sum((up[int(t)] for t in wt9), Decimal(0))
    p9 = [up[int(t)] / Z9 for t in wt9]
    Qp = {}
    for i, k in enumerate(t_of_y):
        Qp[k] = Qp.get(k, Decimal(0)) + p9[i]
    return exact, {"Z9": str(Z9), "Z_const_on_used_targets": bool(Z_const),
                   "Z_span": str(max(Zs) - min(Zs))[:25] if Zs else None,
                   "q_equals_p9_first_target_diff": str(
                       Q.get(t_of_y[0], Decimal(0)) -
                       Qp.get(t_of_y[0], Decimal(0)))[:25],
                   "distinct_targets": len(Q),
                   "targets_with_nonempty_coset": sum(
                       1 for k in Q if cos[k] is not None)}


def trie_dec_weights(D, p_list, wt_list, prec=100, ln1u=None):
    """Weighted-prefix Decimal trie metrics (same algorithm as 02)."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    ln7 = Decimal(7).ln()
    u = L.dec_u(prec)
    if ln1u is None:
        ln1u = -u.ln()
    ln_cache = {}
    phi_cache = {}

    def dln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dphi(x):
        v = phi_cache.get(x)
        if v is None:
            v = L.phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    p = list(p_list)
    wt = [int(t) for t in wt_list]
    Ea = sum((p[i] * wt[i] for i in range(m)), Decimal(0))
    target = Ea * ln1u
    dig = (D + 1).astype(np.int64).tolist()
    groups = [(list(range(m)), Decimal(1))]
    EC, EL, EP, EH = [], [], [], []
    for lev in range(n):
        newgroups = []
        ec = el = ep = eh = Decimal(0)
        for idxs, pm in groups:
            b0, b1, b2 = [], [], []
            for r in idxs:
                c = dig[r][lev]
                (b0 if c == 0 else b1 if c == 1 else b2).append(r)
            m0 = sum((p[r] for r in b0), Decimal(0))
            m1 = sum((p[r] for r in b1), Decimal(0))
            m2 = sum((p[r] for r in b2), Decimal(0))
            C = Decimal(0)
            for mm in (m0, m1, m2):
                if mm > 0:
                    qq = mm / pm
                    C += qq * qq
                    eh -= mm * dln(qq)
            ec += pm * C
            el += pm * (-dln(C))
            ep += pm * dphi(C)
            for bi, mm in ((b0, m0), (b1, m1), (b2, m2)):
                if mm > 0:
                    newgroups.append((bi, mm))
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        groups = newgroups
    Cfull = sum((x * x for x in p), Decimal(0))
    return {"Ea": Ea, "target": target, "C_full": Cfull,
            "EC": EC, "EL_levels": EL, "Ephi_levels": EP, "EH_levels": EH,
            "R2": sum(EL, Decimal(0)) - target,
            "R_phi": sum(EP, Decimal(0)) - target,
            "R_J": -sum((dln(x) for x in EC), Decimal(0)) - target,
            "R_full": -dln(Cfull) - target,
            "HminusL": sum(EH, Decimal(0)) - target}


def load_candidate(args):
    if args.baseline:
        n = int(args.baseline)
        if n == 18:
            return A.K18_NP.copy(), "baseline_n18"
        if n == 27:
            return A.K27.copy(), "baseline_n27"
        if n == 30:
            return A.K30NEW.copy(), "baseline_n30"
        raise ValueError("baseline must be 18/27/30")
    path = args.candidate
    if path.endswith(".npy"):
        K = np.load(path).astype(np.int64)
        return K, os.path.basename(path)
    with open(path) as fh:
        obj = json.load(fh)
    if isinstance(obj, dict):
        for key in ("K", "rows", "K_new", "candidate_rows", "matrix"):
            if key in obj:
                return np.array(obj[key], dtype=np.int64), os.path.basename(path)
        # maybe nested under 'candidate'
        if "candidate" in obj and isinstance(obj["candidate"], dict):
            for key in ("K", "rows"):
                if key in obj["candidate"]:
                    return np.array(obj["candidate"][key], dtype=np.int64), os.path.basename(path)
        raise ValueError("no K/rows key in " + path)
    return np.array(obj, dtype=np.int64), os.path.basename(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--baseline", default=None, choices=["18", "27", "30"])
    ap.add_argument("--label", default=None)
    ap.add_argument("--prec", type=int, default=100)
    ap.add_argument("--skip-full-hits", action="store_true")
    ap.add_argument("--full-hits", action="store_true")
    ap.add_argument("--projective", action="store_true")
    ap.add_argument("--direct-mitm", action="store_true")
    args = ap.parse_args()
    t_all = time.time()
    K, source = load_candidate(args)
    K = np.asarray(K, dtype=np.int64)
    label = args.label or source
    n = K.shape[1]
    checks = []

    def chk(name, cond, detail=None):
        checks.append({"check": name, "ok": bool(cond), "detail": detail})
        if not cond:
            print("FAIL", name, detail, flush=True)
        return bool(cond)

    chk("entries_0_to_6", bool(np.all((K >= 0) & (K <= 6))),
        {"shape": list(K.shape)})
    R, piv = L.rref_gf7(K)
    r = len(piv)
    chk("rank_equals_row_count", r == K.shape[0],
        {"rank": r, "rows": int(K.shape[0]), "pivots": [int(x) for x in piv]})
    is_rref = bool(R.shape == K.shape and np.array_equal(R, K))

    # structural detection
    bd = detect_blockdiag(K)
    f2 = detect_f2(K)
    structure = "generic"
    if f2 is not None:
        structure = "F2"
    elif bd is not None:
        structure = "blockdiag"
    print("candidate %s shape=%s rank=%d pivots=%s structure=%s" %
          (label, K.shape, r, [int(x) for x in piv], structure), flush=True)

    hitting = {"status": "unknown"}
    # factor scans / theorem
    if f2 is not None:
        K9, U, Km = f2["K9"], f2["U"], f2["Km"]
        h9 = H.scan_hitting(K9, chunk=200000, collect=False)
        hm = H.scan_hitting(Km, chunk=300000, collect=False)
        ok_factors = (h9["bad"] == 0 and hm["bad"] == 0)
        hitting = {
            "status": "structural_theorem" if ok_factors else "factor_not_hitting",
            "F2_factor_theorem": ("cK=(c1U+c2K9,c1Km); c1!=0 -> c1Km nonzero hits "
                                  "in last m coords; c1=0,c2!=0 -> c2K9 nonzero hits "
                                  "in first y coords; rank from Km,K9 full row rank."),
            "K9": {"shape": list(K9.shape), "bad": h9["bad"],
                   "nonzero": h9["nonzero"]},
            "Km": {"shape": list(Km.shape), "bad": hm["bad"],
                   "nonzero": hm["nonzero"]},
            "applies_to_every_U": True,
        }
        chk("F2_factor_matrices_both_hitting_bad0", ok_factors, hitting)
    elif bd is not None:
        h1 = H.scan_hitting(bd["K1"], chunk=300000, collect=False)
        h2 = H.scan_hitting(bd["K2"], chunk=300000, collect=False)
        ok_factors = (h1["bad"] == 0 and h2["bad"] == 0)
        hitting = {"status": "blockdiag_product_theorem" if ok_factors else "factor_not_hitting",
                   "blocks": {"K1": {"shape": list(bd["K1"].shape),
                                    "bad": h1["bad"], "nonzero": h1["nonzero"]},
                              "K2": {"shape": list(bd["K2"].shape),
                                    "bad": h2["bad"], "nonzero": h2["nonzero"]}},
                   "note": "blockdiag hitting product theorem: any nonzero word lies in one block; that block nonzero and hits."}
        chk("blockdiag_factor_matrices_both_hitting_bad0", ok_factors, hitting)
    # full hitting scan for generic or on request
    do_full = args.full_hits or args.projective or (structure == "generic" and r <= 9 and not args.skip_full_hits)
    if structure == "generic" and r == 10:
        do_full = args.full_hits or args.projective
    if do_full and not args.projective:
        t0 = time.time()
        hs = H.scan_hitting(K, chunk=500000, collect=False)
        hitting = {"status": "full_brute_scan" if hs["bad"] == 0 else "BAD",
                   "bad": hs["bad"], "nonzero": hs["nonzero"],
                   "hit_min": hs["hit_min"], "hit_max": hs["hit_max"],
                   "seconds": round(time.time() - t0, 2)}
        chk("full_brute_hitting_bad0", hs["bad"] == 0, hitting)
    if args.projective:
        # projective-line certificate: every coeff line meets all 3 +-classes
        t0 = time.time()
        miss = 0
        lines = 0
        for f in range(r):
            free = r - 1 - f
            total = 7 ** free
            lines += total
            for s in range(0, total, 1 << 20):
                e = min(total, s + (1 << 20))
                idx = np.arange(s, e, dtype=np.int64)
                c = np.zeros((len(idx), r), dtype=np.int64)
                c[:, f] = 1
                z = idx
                for j in range(r - 1, f, -1):
                    c[:, j] = z % 7
                    z = z // 7
                V = (c @ K) % 7
                p1 = ((V == 1) | (V == 6)).any(axis=1)
                p2 = ((V == 2) | (V == 5)).any(axis=1)
                p3 = ((V == 3) | (V == 4)).any(axis=1)
                miss += int(np.sum(~(p1 & p2 & p3)))
        hitting = {"status": "projective_line_certificate" if miss == 0 else "BAD",
                   "lines": int(lines), "missing_lines": int(miss),
                   "implies_nonzero_words": int(6 * lines),
                   "seconds": round(time.time() - t0, 2)}
        chk("projective_line_certificate_missing_0", miss == 0, hitting)

    # ================= D =================
    D = None
    D_kind = None
    exact = None
    d_extra = {}
    if f2 is not None:
        t0 = time.time()
        K9, U, Km = f2["K9"], f2["U"], f2["Km"]
        D9, wt9, _ = MC.mitm_D_chunked(K9, split=(K9.shape[1] // 2,
                                                   K9.shape[1] - K9.shape[1] // 2),
                                         chunk=1 << 20, progress=False)
        eng = CosetMITM(Km)
        parts = []
        for i in range(len(D9)):
            y = D9[i].astype(np.int64)
            t = (-(U @ y)) % 7
            X = eng.coset(t)
            if len(X):
                yy = np.repeat(y[None, :], len(X), axis=0).astype(np.int8)
                parts.append(np.hstack([yy, X]))
        D = np.vstack(parts).astype(np.int8) if parts else np.zeros((0, n), dtype=np.int8)
        D_kind = "F2_coset_formula"
        chk("D_rows_in_kernel", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
        chk("D_rows_unique", len(np.unique(L.row_keys_int(D))) == len(D))
        d_extra = {"F2_ylen": f2["ylen"], "F2_m": f2["m"],
                   "distinct_targets": len(eng.cache),
                   "seconds": round(time.time() - t0, 2),
                   "size_formula": "sum_{y in D9} |T_m(-U y)|"}
        print("  D via F2 cosets size=%d %.1fs" % (len(D), time.time() - t0),
              flush=True)
        if args.direct_mitm and K.shape[1] <= 30:
            t0 = time.time()
            Dd, wd, info = generic_mitm_D(K)
            eq = (Dd.shape == D.shape and L.set_equal_rows(Dd, D))
            chk("D_F2_formula_equals_direct_chunked_MITM", eq,
                {"direct_size": int(Dd.shape[0]), "formula_size": int(D.shape[0]),
                 "set_equal": bool(eq), "seconds": round(time.time() - t0, 2)})
    elif bd is not None:
        t0 = time.time()
        c = bd["cut"]
        blocks_D = []
        blocks_wt = []
        # generic MITM per block using MC (blocks small here)
        for B in (bd["K1"], bd["K2"]):
            bb = B.shape[1]
            Db, wb, info = MC.mitm_D_chunked(B, split=((bb + 1) // 2, bb // 2),
                                             chunk=1 << 20, progress=False)
            blocks_D.append(Db)
            blocks_wt.append(wb)
        D = L.cartesian_D(blocks_D[0], blocks_D[1])
        D_kind = "blockdiag_cartesian"
        d_extra = {"cut": c, "block_sizes": [int(len(b)) for b in blocks_D],
                   "seconds": round(time.time() - t0, 2)}
        chk("D_rows_in_kernel", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
        chk("D_rows_unique", len(np.unique(L.row_keys_int(D))) == len(D))
        print("  D via blockdiag Cartesian size=%d %.1fs" % (len(D), time.time() - t0),
              flush=True)
        if args.direct_mitm:
            t0 = time.time()
            Dd, wd, info = generic_mitm_D(K)
            eq = (Dd.shape == D.shape and L.set_equal_rows(Dd, D))
            chk("D_blockdiag_equals_direct_chunked_MITM", eq,
                {"direct_size": int(Dd.shape[0]), "formula_size": int(D.shape[0]),
                 "set_equal": bool(eq), "seconds": round(time.time() - t0, 2)})
    else:
        t0 = time.time()
        if n > 27 and not args.direct_mitm:
            raise SystemExit("generic candidate n>27: pass --direct-mitm explicitly")
        a = (n + 1) // 2
        D, wtD, info = generic_mitm_D(K, split=(a, n - a))
        D_kind = "direct_chunked_MITM"
        d_extra = {"split": [a, n - a], "seconds": round(time.time() - t0, 2),
                   "size": int(len(D))}
        print("  D via direct MITM size=%d %.1fs" % (len(D), time.time() - t0),
              flush=True)
    if len(D):
        chk("D_rows_in_kernel_final", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
        chk("D_rows_unique_final", len(np.unique(L.row_keys_int(D))) == len(D))
    wtD = np.count_nonzero(D, axis=1).astype(np.int64) if len(D) else np.zeros(0, dtype=np.int64)
    D_digest = digest_lex(D) if len(D) else None
    weight_hist = {str(i): int(c) for i, c in
                   enumerate(np.bincount(wtD, minlength=n + 1)) if c}
    print("  D size=%d digest=%s" % (len(D), D_digest), flush=True)

    # ================= exact metrics =================
    t0 = time.time()
    if f2 is not None:
        exact, f2x = exact_f2(f2["K9"], f2["U"], f2["Km"], args.prec)
        d_extra.update(f2x)
    elif bd is not None:
        exact = exact_blockdiag(blocks_D, args.prec)
    else:
        exact = exact_from_D_decimal(D, args.prec)
    print("  exact metrics prec=%d %.1fs R_phi=%s" %
          (args.prec, time.time() - t0, str(exact["R_phi"])[:60]), flush=True)

    # classification
    cur = {18: Decimal(A.FACTOR_DEC["n18"]),
           27: Decimal(A.FACTOR_DEC["n18"]) + Decimal(A.FACTOR_DEC["n9"]),
           30: Decimal(A.FACTOR_DEC["n30new"])}
    classification = "not_tracked_length"
    cls_detail = None
    if n in cur:
        diff = exact["R_phi"] - cur[n]
        if abs(diff) < Decimal("1e-60"):
            classification = "TIE"
        elif diff < 0:
            classification = "LOWER"
        else:
            classification = "WORSE"
        cls_detail = {"current_R_phi": str(cur[n]),
                      "candidate_minus_current": str(diff)}
    # propagation thresholds if lower
    prop = None
    thr_path = os.path.join(OUT, "03_propagate_thresholds.json")
    if classification == "LOWER" and n in (18, 27, 30) and os.path.exists(thr_path):
        with open(thr_path) as fh:
            T = json.load(fh)
        key = {18: "L18", 30: "L30", 27: "L27"}[n]
        th = T["thresholds"][key]
        x = exact["R_phi"]
        lowers = []
        for ns, d in th.items():
            if x < Decimal(d["T"]):
                lowers.append(int(ns))
        lowers.sort()
        prop = {"type": key, "lowers_lengths_le_NMAX": lowers,
                "note": "computed from outputs/03_propagate_thresholds.json all-copy thresholds; no construction/validation of composites performed here."}

    npass = sum(1 for c in checks if c["ok"])
    res = {
        "phase": 95, "member": "c7-e-w3", "script": "04_candidate_validator.py",
        "label": label, "source": source,
        "seconds": round(time.time() - t_all, 2),
        "shape": list(K.shape), "rank": r, "pivots": [int(x) for x in piv],
        "is_rref": is_rref, "structure": structure,
        "hitting": hitting, "D": {"size": int(len(D)), "kind": D_kind,
                                   "digest_lex_sha256": D_digest,
                                   "weight_hist": weight_hist, "extra": d_extra},
        "exact_metrics": {k: str(v) for k, v in exact.items()},
        "R_phi": str(exact["R_phi"]),
        "classification": classification, "classification_detail": cls_detail,
        "propagation_effects": prop,
        "checks_total": len(checks), "checks_passed": npass,
        "all_checks_ok": bool(all(c["ok"] for c in checks)),
        "checks": checks, "no_global_proof": True,
    }
    outname = "04_validate_%s.json" % label.replace("/", "_")
    with open(os.path.join(OUT, outname), "w") as fh:
        json.dump(res, fh, indent=1)
    print("RESULT %s: %s R_phi=%s checks %d/%d PASS all_ok=%s seconds=%.1f" %
          (label, classification, str(exact["R_phi"])[:70], npass, len(checks),
           res["all_checks_ok"], time.time() - t_all))
    if npass != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
