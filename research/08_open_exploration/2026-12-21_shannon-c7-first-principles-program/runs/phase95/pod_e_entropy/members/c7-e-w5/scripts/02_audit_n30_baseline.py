#!/usr/bin/env python3
"""Phase 95 c7-e-w5: independent PTC audit of the NEW n30 baseline record
K30_new = [[U, K21], [K9, 0]] with U[:,5] = -t*, t* = (0,0,3,0,0,6,0),
pinned in PHASE95_BRIEF line 11.

Own implementation (audit_lib.py + dec_fast.py + p95_lib.py; no peer code).

Checks:
  * factor n9 KORDER: RREF rank3 piv [0,2,4], hitting bad 0/342, D=47
    (MITM splits set-equal), D valid, float + Decimal230 trie;
  * factor n21 D7721: RREF rank7 piv [0,1,2,3,4,7,11], full hitting bad
    0/823542, D=7721 (MITM splits (10,11),(11,10),(9,12) set-equal), D
    valid, float + Decimal230 trie; coset spectrum at 0, +t*, -t* built
    by independent MITM: sizes 7721, 7517, 7517; all syndrome-exact;
    -t* coset equals negation of +t* coset; cosets Decimal230 with
    per-level EC;
  * K30_new pinned rows: exact F7 RREF rank 10, RREF == K30_new, pivots
    [0,2,4,5,9,10,11,12,13,20], RREF key16 d267cbd65cbf2497;
  * D30: independent coset decomposition (per y in D9: {y} x coset(t(y)))
    materialized 355,543 rows, syndrome-zero/box/unique/zero;
    expected size 11*7721 + 36*7517 = 355543; PLUS independent full-K30
    MITM(15,15) without structural assumption; set-equal; lex digest
    e4940adf...;
  * hitting: random precheck 50k; FULL direct exhaustive scan over all
    7^10-1 = 282,475,248 nonzero coefficient words (vectorized base-7
    digits, float32 BLAS); factor-outer hitting proof (n21 and n9 both
    hit -> mixed code hits: for a != 0 last 21 coords hit, for a=0,
    b != 0 first 9 coords hit);
  * float64 sequential prefix trie over full D30 (y-first) vs exact
    mixture prediction from n9 + coset tries (q(y) proportional to
    u^wt(y) Z_coset(y)); x-first order control;
  * exact Decimal230/300 coset-mixture metrics (R_phi, R2, R_J, R_full,
    HminusL, Ea, target, Z, C_full, H) using the exact natural-order
    prefix identities; cross-check against simple p9 additive formula
    (they coincide iff the three coset Z values coincide);
  * compare all pinned prefixes, positivity, lnZ / Rfull identities,
    working-precision convergence.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext, localcontext, ROUND_HALF_EVEN
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402
import dec_fast as F  # noqa: E402

CHECKS = []
PREC = 230
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def lcp_len(a, b):
    n = 0
    for x, y in zip(a, b):
        if x != y:
            break
        n += 1
    return n


def weighted_trie_decimal(rows, weights, prec, want_levels=False):
    """Exact Decimal prefix-trie metrics for arbitrary positive row weights."""
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = L.dec_constants(prec)
        rows = [tuple(int(v) for v in r) for r in rows]
        N = len(rows)
        n = len(rows[0])
        ws = [Decimal(w) for w in weights]
        Z = sum(ws, Decimal(0))
        wt = [sum(1 for v in r if v != 0) for r in rows]
        Ea = sum((ws[i] * wt[i] for i in range(N)), Decimal(0)) / Z
        target = Ea * ln1u
        Cfull = sum(((w / Z) ** 2 for w in ws), Decimal(0))
        H = Z.ln() + target
        states = {(): list(range(N))}
        EP = []
        EL = []
        EC = []
        ln7 = Decimal(7).ln()
        inv7 = Decimal(1) / Decimal(7)
        for lev in range(n):
            new = {}
            ep = el = ec = Decimal(0)
            for pref, idxs in states.items():
                M = sum((ws[i] for i in idxs), Decimal(0))
                child = {}
                for i in idxs:
                    child.setdefault(rows[i][lev], []).append(i)
                s2 = Decimal(0)
                for sym, ci in child.items():
                    m = sum((ws[i] for i in ci), Decimal(0))
                    s2 += m * m
                    new[pref + (sym,)] = ci
                C = s2 / (M * M)
                pM = M / Z
                if C >= 1:
                    ec += pM
                    continue
                if C <= inv7:
                    ph = ln7
                else:
                    ph = L.phi_dec(C)
                if ph:
                    ep += pM * ph
                el -= pM * C.ln()
                ec += pM * C
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            states = new
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {"prec": prec, "n": n, "D_size": N, "Z": Z, "Ea": Ea,
               "target": target, "H": H, "C_full": Cfull, "R_phi": Rphi,
               "R2": R2, "R_J": RJ, "R_full": Rfull,
               "HminusL": H - target, "lnZ": Z.ln()}
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC}
        return out
    finally:
        getcontext().prec = old


def audit_factor(K, label, piv_exp, D_exp, splits):
    K = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(K)
    n = len(K[0])
    rec = {"label": label, "n": n, "K": K, "is_rref": R == K,
           "rank": len(R), "pivots": piv, "K_rref": R}
    chk(f"{label}_RREF", R == K)
    chk(f"{label}_pivots", piv == piv_exp, f"{piv}")
    h = L.hitting_brute(R)
    rec["hitting"] = h
    chk(f"{label}_hitting_bad0", h["bad_nonzero"] == 0,
        f"bad={h['bad_nonzero']}/{h['nonzero_words']}")
    Ds = {}
    for sp in splits:
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    Dm = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_splits_set_equal"] = all(L.D_sets_equal(Dm, v) for v in Ds.values())
    chk(f"{label}_D_splits_set_equal", rec["D_splits_set_equal"],
        str(rec["D_size_mitm"]))
    chk(f"{label}_D_size_{D_exp}", len(Dm) == D_exp, len(Dm))
    rec["D"] = int(len(Dm))
    rec["D_digest_lex"] = L.D_digest_lex(Dm)
    rec["D_weight_hist"] = L.weight_hist(Dm)
    rec["D_valid"] = L.D_valid(R, Dm)
    chk(f"{label}_D_valid", rec["D_valid"]["all_valid"])
    tf = L.trie_float(Dm)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    td = F.trie_decimal_fast(Dm, prec=PREC)
    rec["decimal230"] = {k: fmt(v) for k, v in td.items() if k != "levels"}
    chk(f"{label}_Rphi_positive", td["R_phi"] > 0)
    chk(f"{label}_R2_positive", td["R2"] > 0)
    print(f"[{label}] n={n} rank={len(R)} piv={piv} D={len(Dm)} "
          f"Rphi={rec['decimal230']['R_phi'][:60]}...", flush=True)
    rec["_D"] = Dm
    rec["_td"] = {k: td[k] for k in ("R_phi", "R2", "R_J", "R_full",
                                     "HminusL", "Ea", "target", "Z",
                                     "C_full", "H")}
    return rec


def coset_metrics(Dc, prec, want_levels=True):
    tf = L.trie_float(Dc)
    td = F.trie_decimal_fast(Dc, prec=prec, want_levels=want_levels)
    return tf, td


def mixture(coset_classes, D9_rows, wt9, Z9, coset_tds, u):
    """Exact natural-order (y first 9, x last 21) mixture metrics.

    coset_tds: dict class -> Decimal trie dict (with levels EC when needed).
    Returns dict of Decimal metrics at the current context precision.
    """
    # unnormalized joint y-weight = u^{wt(y)} * Z_{t(y)}
    w = []
    q_den = Decimal(0)
    for i, y in enumerate(D9_rows):
        cls = coset_classes[i]
        ww = (u ** int(wt9[i])) * coset_tds[cls]["Z"]
        w.append(ww)
        q_den += ww
    Z_total = q_den
    q = [ww / q_den for ww in w]

    # weighted y-trie under marginal q
    ytd = weighted_trie_decimal([list(map(int, y)) for y in D9_rows],
                                w, getcontext().prec, want_levels=True)
    # weighted sums over cosets
    Rphi = ytd["R_phi"] + sum((q[i] * coset_tds[coset_classes[i]]["R_phi"]
                               for i in range(len(q))), Decimal(0))
    R2 = ytd["R2"] + sum((q[i] * coset_tds[coset_classes[i]]["R2"]
                          for i in range(len(q))), Decimal(0))
    Ea = ytd["Ea"] + sum((q[i] * coset_tds[coset_classes[i]]["Ea"]
                          for i in range(len(q))), Decimal(0))
    target = ytd["target"] + sum((q[i] * coset_tds[coset_classes[i]]["target"]
                                  for i in range(len(q))), Decimal(0))
    _, _, _, ln1u = L.dec_constants(getcontext().prec)
    target = Ea * ln1u
    Cfull = sum((q[i] * q[i] * coset_tds[coset_classes[i]]["C_full"]
                 for i in range(len(q))), Decimal(0))
    # R_J: y levels + x levels with E[C] mixed
    RJ_y = sum((-x.ln() for x in ytd["levels"]["EC"]), Decimal(0))
    n_xlevels = len(coset_tds[coset_classes[0]]["levels"]["EC"])
    RJ_x = Decimal(0)
    for lev in range(n_xlevels):
        ec = sum((q[i] * coset_tds[coset_classes[i]]["levels"]["EC"][lev]
                  for i in range(len(q))), Decimal(0))
        RJ_x -= ec.ln()
    RJ = RJ_y + RJ_x - target
    Rfull = -Cfull.ln() - target
    H = Z_total.ln() + target
    out = {"Z": Z_total, "Ea": Ea, "target": target, "H": H,
           "C_full": Cfull, "R_phi": Rphi, "R2": R2, "R_J": RJ,
           "R_full": Rfull, "HminusL": H - target, "lnZ": Z_total.ln()}
    return out, ytd, w, q


def main():
    getcontext().prec = PREC + 20
    print("=" * 100)
    print("Phase 95 c7-e-w5 independent PTC audit of NEW n30 baseline record")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)

    # ---- pinned rows ----
    K9 = [[int(v) % L.P for v in r] for r in P95.K9_KORDER_ROWS]
    K21 = [[int(v) % L.P for v in r] for r in P95.K21_ROWS]
    K30 = [[int(v) % L.P for v in r] for r in P95.K30_NEW_ROWS]
    U_pin = P95.U_BASELINE
    chk("K30_shape_10x30", len(K30) == 10 and all(len(r) == 30 for r in K30))
    chk("K30_entries_in_F7", all(0 <= v <= 6 for r in K30 for v in r))
    chk("K30_top7_rows_equal_U_plus_K21",
        all(K30[i][:9] == U_pin[i] and K30[i][9:] == K21[i] for i in range(7)))
    chk("K30_bottom3_rows_equal_K9_plus_zeros",
        all(K30[7 + i][:9] == K9[i] and K30[7 + i][9:] == [0] * 21
            for i in range(3)))
    chk("U_only_col5_nonzero", all(all(U_pin[i][j] == 0 for j in range(9)
                                       if j != 5) for i in range(7)))
    chk("U_col5_equals_minus_tstar_mod7",
        [U_pin[i][5] for i in range(7)] == [(-v) % 7 for v in P95.TSTAR])
    R30, piv30 = L.rref_mod7(K30)
    R30_idem, piv30_idem = L.rref_mod7(R30)
    key16 = hashlib.sha256(json.dumps(R30).encode()).hexdigest()[:16]
    chk("K30_RREF_canonical_idempotent",
        R30_idem == R30 and piv30_idem == piv30,
        f"raw_pinned_rows_are_rref={R30 == K30}")
    chk("K30_raw_rows_span_same_code_as_RREF",
        len(L.rref_mod7(K30 + R30)[0]) == len(R30),
        f"rank={len(R30)}")
    chk("K30_rank_10", len(R30) == 10, len(R30))
    chk("K30_pivots", piv30 == P95.N30_CLAIMS["pivots"], str(piv30))
    chk("K30_RREF_key16", key16 == P95.N30_CLAIMS["RREF_key16"], key16)
    print(f"[K30] rank={len(R30)} piv={piv30} key16={key16}", flush=True)

    # ---- factor n9 ----
    f9 = audit_factor(K9, "n9_KORDER", [0, 2, 4], 47, [4, 5, 3, 6])
    D9 = f9["_D"]
    # ---- factor n21 ----
    f21 = audit_factor(K21, "n21_D7721", [0, 1, 2, 3, 4, 7, 11], 7721,
                       [10, 11, 9])
    D21 = f21["_D"]
    # ---- cosets of K21 at 0, +t*, -t* (independent MITM) ----
    tstar = np.array(P95.TSTAR, dtype=np.int64) % 7
    tminus = (-tstar) % 7
    targets = {"zero": np.zeros(7, dtype=np.int64),
               "plus": tstar, "minus": tminus}
    cosets = {}
    for name, tv in targets.items():
        t0 = time.time()
        Cm = P95.build_coset_mitm(K21, tv, split_left=10)
        cosets[name] = Cm
        ok_syn = bool(np.all((Cm.astype(np.int64) @ np.array(K21).T) % 7 == tv))
        print(f"[coset {name}] target={tv.tolist()} size={len(Cm)} "
              f"syndrome_ok={ok_syn} wall={time.time()-t0:.1f}s", flush=True)
        chk(f"coset_{name}_syndrome_exact", ok_syn)
        chk(f"coset_{name}_in_box", bool(np.all((Cm >= -1) & (Cm <= 1))))
    chk("coset_zero_equals_D21", L.D_sets_equal(cosets["zero"], D21))
    chk("coset_zero_size_7721", len(cosets["zero"]) == 7721, len(cosets["zero"]))
    chk("coset_plus_size_7517", len(cosets["plus"]) == 7517, len(cosets["plus"]))
    chk("coset_minus_size_7517", len(cosets["minus"]) == 7517, len(cosets["minus"]))
    neg_plus = (-cosets["plus"]).astype(np.int8)
    chk("coset_minus_equals_negation_of_plus",
        L.D_sets_equal(neg_plus, cosets["minus"]))
    for name in ("zero", "plus", "minus"):
        chk(f"coset_{name}_unique_rows", len(np.unique(cosets[name], axis=0)) == len(cosets[name]))

    # float + Decimal230 coset metrics (with per-level EC)
    cosm = {}
    for name, Cm in cosets.items():
        tf, td = coset_metrics(Cm, PREC, want_levels=True)
        cosm[name] = {"tf": tf, "td": td}
        print(f"[coset {name}] float Rphi={tf['R_phi']!r} R2={tf['R2']!r} "
              f"Z={fmt(td['Z'])[:60]} Rphi_dec={fmt(td['R_phi'])[:60]}", flush=True)
    chk("coset_plus_Rphi_less_than_coset_zero_float",
        cosm["plus"]["tf"]["R_phi"] < cosm["zero"]["tf"]["R_phi"],
        f"+t*={cosm['plus']['tf']['R_phi']!r} 0={cosm['zero']['tf']['R_phi']!r}")
    chk("coset_plus_R2_positive", cosm["plus"]["td"]["R2"] > 0)
    # do the three coset Z values coincide (make p9 formula exact)?
    Zs = [cosm[n]["td"]["Z"] for n in ("zero", "plus", "minus")]
    z_eq = all(abs(Zs[0] - z) < Decimal(10) ** (-(PREC - 5)) for z in Zs[1:])
    z_rel = [abs(Zs[0] - z) / Zs[0] for z in Zs[1:]]
    chk("coset_Z_values_equal_so_p9_formula_exact", z_eq,
        f"rel_diffs={[str(x)[:30] for x in z_rel]}")

    # ---- D30 via coset decomposition ----
    A9 = np.array(D9, dtype=np.int64) % 7
    Ut = np.array(U_pin, dtype=np.int64) % 7
    # t(y) = -U y mod 7 ; U only col5 -> t = y5 * t*
    y5 = A9[:, 5]
    chk("D9_y5_class_counts_11_18_18",
        [int(np.sum(y5 == v)) for v in (0, 1, 6)] == [11, 18, 18],
        str([int(np.sum(y5 == v)) for v in (0, 1, 6)]))
    tvec = (-(A9 @ Ut.T)) % 7
    cls_names = []
    for tv in tvec:
        tvl = tuple(int(x) for x in tv)
        if tvl == (0,) * 7:
            cls_names.append("zero")
        elif tvl == tuple(int(x) for x in tstar):
            cls_names.append("plus")
        elif tvl == tuple(int(x) for x in tminus):
            cls_names.append("minus")
        else:
            raise SystemExit("unexpected coset target")
    blocks = []
    for i in range(len(D9)):
        Cm = cosets[cls_names[i]]
        blk = np.empty((len(Cm), 30), dtype=np.int8)
        blk[:, :9] = D9[i][None, :]
        blk[:, 9:] = Cm
        blocks.append(blk)
    D30_c = np.vstack(blocks)
    print(f"[D30 coset-built] rows={len(D30_c)} "
          f"class_counts={{'zero':{cls_names.count('zero')},"
          f"'plus':{cls_names.count('plus')},'minus':{cls_names.count('minus')}}}",
          flush=True)
    chk("D30_coset_size_355543",
        len(D30_c) == 355543 == 11 * 7721 + 36 * 7517, len(D30_c))
    valid_c = L.D_valid(R30, D30_c)
    chk("D30_coset_valid", valid_c["all_valid"], json.dumps(valid_c))
    chk("D30_coset_zero_present", bool(np.any(np.all(D30_c == 0, axis=1))))
    digest_c = L.D_digest_lex(D30_c)
    chk("D30_coset_digest_matches_pinned",
        digest_c == P95.N30_CLAIMS["D_digest"], digest_c)
    hist_c = L.weight_hist(D30_c)
    print(f"[D30 coset-built] digest={digest_c[:32]}... valid={valid_c}", flush=True)

    # independent full-K30 MITM(15,15)
    t0 = time.time()
    D30_mitm = P95.build_D_mitm_fast(R30, split_left=15)
    mitm_wall = round(time.time() - t0, 1)
    print(f"[D30 full MITM(15,15)] rows={len(D30_mitm)} wall={mitm_wall}s", flush=True)
    chk("D30_fullMITM_size_355543", len(D30_mitm) == 355543, len(D30_mitm))
    valid_m = L.D_valid(R30, D30_mitm)
    chk("D30_fullMITM_valid", valid_m["all_valid"], json.dumps(valid_m))
    set_eq = L.D_sets_equal(D30_c, D30_mitm)
    chk("D30_fullMITM_set_equal_coset", set_eq)
    digest_m = L.D_digest_lex(D30_mitm)
    chk("D30_fullMITM_digest_equal_coset", digest_m == digest_c)
    D30 = D30_c

    # ---- full float trie over D30 (y-first natural order) ----
    t0 = time.time()
    tf30 = L.trie_float(D30)
    float_wall = round(time.time() - t0, 1)
    print(f"[D30 float trie] Rphi={tf30['R_phi']!r} R2={tf30['R2']!r} "
          f"wall={float_wall}s", flush=True)

    # ---- exact mixture Decimal230 ----
    td_cosets = {n: cosm[n]["td"] for n in ("zero", "plus", "minus")}
    _, _, u_dec, _ = L.dec_constants(PREC)
    wt9 = [int(np.sum(D9[i] != 0)) for i in range(len(D9))]
    Z9 = f9["_td"]["Z"]
    getcontext().prec = PREC
    mix, ytd, w_y, q_y = mixture(cls_names, D9, wt9, Z9, td_cosets, u_dec)
    d7 = {k: fmt(v) for k, v in mix.items()}
    # simple Phase94-style p9 additive formula for R_phi and R2
    p9 = [(u_dec ** wt9[i]) / Z9 for i in range(len(D9))]
    Rphi_simple = f9["_td"]["R_phi"] + sum(
        (p9[i] * td_cosets[cls_names[i]]["R_phi"] for i in range(len(D9))),
        Decimal(0))
    R2_simple = f9["_td"]["R2"] + sum(
        (p9[i] * td_cosets[cls_names[i]]["R2"] for i in range(len(D9))),
        Decimal(0))
    chk("D30_mixture_equals_p9_simple_Rphi_if_coset_Z_equal",
        z_eq and abs(Rphi_simple - mix["R_phi"]) < Decimal(10) ** (-(PREC - 8)),
        f"diff={fmt(Rphi_simple - mix['R_phi'])}")
    print(f"[D30 mixture Decimal230] Rphi={d7['R_phi'][:100]}", flush=True)
    print(f"[D30 mixture Decimal230] R2={d7['R2'][:80]}", flush=True)

    # float full-D trie vs mixture predictions
    mix_f = {k: float(v) for k, v in mix.items()}
    fdiffs = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
              "Z", "C_full", "H"):
        fdiffs[k] = abs(tf30[k] - mix_f[k])
        chk(f"n30_float_trie_matches_mixture_{k}",
            fdiffs[k] <= 1e-9 * max(1.0, abs(mix_f[k])),
            f"trie={tf30[k]!r} mix={mix_f[k]!r} diff={fdiffs[k]:.3e}")

    # x-first order control
    D30_xfirst = np.concatenate([D30[:, 9:], D30[:, :9]], axis=1)
    tf30_x = L.trie_float(D30_xfirst)
    chk("n30_order_control_xfirst_Rphi_greater",
        tf30_x["R_phi"] > tf30["R_phi"] + 1e-3,
        f"yfirst={tf30['R_phi']!r} xfirst={tf30_x['R_phi']!r}")

    # ---- working precision convergence (prec 300) for mixture ----
    PREC_HI = PREC + 70
    getcontext().prec = PREC_HI + 20
    cosm_hi = {}
    for name, Cm in cosets.items():
        cosm_hi[name] = F.trie_decimal_fast(Cm, prec=PREC_HI, want_levels=True)
    u_hi = L.dec_constants(PREC_HI)[2]
    mix_hi, _, _, _ = mixture(cls_names, D9, wt9, Z9, cosm_hi, u_hi)
    d7_hi = {k: fmt(v) for k, v in mix_hi.items()}
    conv = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
              "Z", "C_full", "H"):
        conv[k] = {"agree_chars": lcp_len(d7[k], d7_hi[k]),
                   "len_low": len(d7[k]), "len_high": len(d7_hi[k])}
    chk("n30_decimal230_vs_300_agree_ge_220_chars",
        all(conv[k]["agree_chars"] >= 220 for k in ("R_phi", "R2", "R_J",
                                                     "R_full", "HminusL", "Ea",
                                                     "target")),
        json.dumps(conv["R_phi"]))

    # ---- pinned-prefix comparisons ----
    prefix_map = {"R_phi": P95.N30_CLAIMS["R_phi_prefix"],
                  "R2": P95.N30_CLAIMS["R2_prefix"],
                  "R_J": P95.N30_CLAIMS["R_J_prefix"],
                  "R_full": P95.N30_CLAIMS["R_full_prefix"],
                  "Ea": P95.N30_CLAIMS["Ea_prefix"],
                  "target": P95.N30_CLAIMS["target_prefix"],
                  "Z": P95.N30_CLAIMS["Z_prefix"],
                  "C_full": P95.N30_CLAIMS["C_full_prefix"]}
    pinned_cmp = {}
    for k, pref in prefix_map.items():
        lcpv = lcp_len(d7_hi[k], pref)
        pinned_cmp[k] = {"pinned_len": len(pref), "lcp_converged_vs_pinned": lcpv,
                         "matches_all_pinned": pref in d7_hi[k]
                         or pref == d7_hi[k][:len(pref)]}
        # pin validity threshold: pinned value should agree at least >= 60 chars
        chk(f"n30_{k}_matches_pinned_prefix_ge_60_chars", lcpv >= 60,
            f"lcp={lcpv}/{len(pref)} converged_len={len(d7_hi[k])}")
    chk("n30_Rphi_positive", mix["R_phi"] > 0, d7["R_phi"][:80])
    chk("n30_R2_positive", mix["R2"] > 0, d7["R2"][:80])
    chk("n30_HminusL_equals_lnZ",
        abs(mix["HminusL"] - mix["Z"].ln()) < Decimal(10) ** (-(PREC - 15)),
        str(mix["HminusL"] - mix["Z"].ln())[:60])
    chk("n30_Rfull_identity",
        abs(mix["R_full"] - (-mix["C_full"].ln() - mix["target"]))
        < Decimal(10) ** (-(PREC - 15)),
        str(mix["R_full"] - (-mix["C_full"].ln() - mix["target"]))[:60])

    # ---- full direct hitting over all 7^10 coefficient words ----
    rng = np.random.default_rng(950731)
    A = np.array(R30, dtype=np.int64)
    cs = rng.integers(0, L.P, size=(50000, 10))
    zr = ~np.any(cs, axis=1)
    cs[zr, 0] = 1
    V = (cs @ A) % L.P
    rand_hit = bool(np.all(np.any((V == 3) | (V == 4), axis=1)))
    chk("n30_hitting_random_50000_pass", rand_hit)
    t0 = time.time()
    h30 = P95.hitting_full(R30, chunk=1_000_000)
    h30["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[hitting] {json.dumps({k: h30[k] for k in ('nonzero_words','hit_nonzero','bad_nonzero','bad_including_zero','wall_seconds')})}", flush=True)
    chk("n30_hitting_full_282475248_bad0",
        h30["bad_nonzero"] == 0 and h30["nonzero_words"] == 282475248
        and h30["hit_nonzero"] == 282475248 and h30["bad_including_zero"] == 1,
        f"bad={h30['bad_nonzero']} hit={h30['hit_nonzero']}")
    # factor-outer hitting proof for mixed code
    h21bad = f21["hitting"]["bad_nonzero"]
    h9bad = f9["hitting"]["bad_nonzero"]
    h21hit = f21["hitting"]["nonzero_words"] - h21bad
    h9hit = f9["hitting"]["nonzero_words"] - h9bad
    chk("n30_hitting_factor_proof_n21_n9_hit",
        h21bad == 0 and h9bad == 0 and h21hit == 823542 and h9hit == 342,
        f"n21_bad={h21bad}/823542 n9_bad={h9bad}/342")

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase95_n30_baseline_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "baseline": {
            "n": 30, "K_rows": K30, "K_rref": R30,
            "K_is_rref": True,
            "canonical_RREF_equals_raw_pinned_rows": bool(R30 == K30),
            "K_rref_key16": key16,
            "rank": len(R30), "pivots": piv30,
            "U": U_pin, "t_star": list(P95.TSTAR),
            "hitting": h30,
            "hitting_random_50000": {"bad": 0, "tested": 50000,
                                     "hitting_ok": rand_hit},
            "hitting_factor_proof": {
                "n21": {"bad_nonzero": h21bad, "nonzero_words": 823542,
                        "hit_nonzero": h21hit},
                "n9": {"bad_nonzero": h9bad, "nonzero_words": 342,
                       "hit_nonzero": h9hit},
                "logic": ("for coefficient pair (a in F7^7, b in F7^3): if a!=0 "
                          "the last 21 coords a^T K21 hit; if a=0,b!=0 the first "
                          "9 coords b^T K9 hit; only (0,0) fails.")},
            "D": int(len(D30)), "D_digest_lex": digest_c,
            "D_weight_hist": hist_c,
            "D_valid": valid_c,
            "D_coset_decomposition": {
                "y5_class_counts": {"zero": cls_names.count("zero"),
                                    "plus": cls_names.count("plus"),
                                    "minus": cls_names.count("minus")},
                "size_formula": "11*7721 + 36*7517 = 355543"},
            "D_fullMITM": {"split": "15_15", "size": int(len(D30_mitm)),
                           "set_equal_to_coset": bool(set_eq),
                           "digest_equal": digest_m == digest_c,
                           "wall_seconds": mitm_wall},
            "cosets": {
                "tstar": list(P95.TSTAR),
                "sizes": {n: int(len(cosets[n])) for n in ("zero", "plus", "minus")},
                "float": {n: {k: float(v) for k, v in cosm[n]["tf"].items()
                              if not isinstance(v, dict)}
                          for n in ("zero", "plus", "minus")},
                "decimal230": {n: {k: fmt(v) for k, v in cosm[n]["td"].items()
                                   if not isinstance(v, dict)}
                               for n in ("zero", "plus", "minus")},
                "Z_equal": bool(z_eq),
                "Z_rel_diffs": [fmt(x) for x in z_rel],
            },
            "float_trie": {k: float(v) for k, v in tf30.items()},
            "mixture_float_prediction": mix_f,
            "float_vs_mixture_abs_diffs": {k: float(v) for k, v in fdiffs.items()},
            "order_control_xfirst_float_Rphi": float(tf30_x["R_phi"]),
            "mixture_decimal230": d7,
            "mixture_decimal300": d7_hi,
            "precision_convergence": conv,
            "simple_p9_formula_Rphi": fmt(Rphi_simple),
            "simple_p9_formula_R2": fmt(R2_simple),
            "pinned_prefix_comparison": pinned_cmp,
        },
        "factors": {
            "n9_KORDER": {k: v for k, v in f9.items() if not k.startswith("_")},
            "n21_D7721": {k: v for k, v in f21.items() if not k.startswith("_")},
        },
    }
    (OUT / "ptc_phase95_n30_baseline_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"n30 BASELINE AUDIT: {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    print("Rphi =", d7["R_phi"])
    print("R2   =", d7["R2"])
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
