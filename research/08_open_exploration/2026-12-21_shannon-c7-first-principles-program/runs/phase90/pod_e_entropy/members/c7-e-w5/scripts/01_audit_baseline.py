#!/usr/bin/env python3
"""Phase 90 c7-e-w5: independent full audit of the n9 D47 order-optimized
K_ORDER baseline (Phase-88 final record, pinned in PHASE90_BRIEF).

Pinned K_ORDER (rank 3, pivots [0,2,4], n=9):
  [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
  hitting bad 0/342 nonzero words, D=47, weight hist
  {0:1,3:2,4:2,5:4,6:10,7:18,8:10}, D digest e2ca55b3...
  Decimal180 Rphi .4189652872167109784..., R2>0.

Own implementation (audit_lib.py). Checks:
  * exact RREF/rank/pivots;
  * exhaustive hitting by TWO independent enumerations (vectorized base-7
    digits and pure-Python odometer);
  * D = {d in {-1,0,1}^9 : K d^T = 0 mod 7} by direct 3^9 box scan, five MITM
    splits, and an independent syndrome DP -- all sets set-equal;
  * D validity (syndrome zero, box entries, unique, zero included), weight hist,
    digest;
  * float64 trie metrics vs pinned values + independent dict trie;
  * Decimal80/100/120/180 metrics, precision stability, H - L = ln Z;
  * K_ID relation: K_ORDER = K_ID columns in [0,2,1,3,4,5,6,7,8], D permutes;
  * EXACT all-9! order subset DP (Decimal100) identity order optimal; float64
    subset-DP cross-check;
  * strict improvement vs Phase-88 n9 D41 baseline .427026129956...;
  * pinned K_ID / da555 same-metric cross-check strings.
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
PHASE88_PRIOR_N9_RPHI = (
    "0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655020"
)


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def alt_dict_trie(D, n):
    D = np.asarray(D, dtype=np.int8)
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = L.U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    node_mass = {(): 1.0}
    Rphi_alt = 0.0
    R2_alt = 0.0
    for lev in range(n):
        children = {}
        for i in range(len(D)):
            pref = tuple(int(x) for x in D[i, :lev + 1])
            children[pref] = children.get(pref, 0.0) + float(p[i])
        BY = {}
        for pref, m in children.items():
            BY.setdefault(pref[:-1], []).append(m)
        for pref, ms in BY.items():
            M = node_mass[pref]
            C = sum((x / M) ** 2 for x in ms)
            C = min(1.0, max(1.0 / 7.0, C))
            Rphi_alt += M * L.phi_float(C)
            R2_alt += M * (-np.log(C))
        node_mass = children
    return {"R_phi": Rphi_alt - target, "R2": R2_alt - target}


def exact_order_dp(D, prec=100):
    """Exact subset DP over all 2^n subsets -> all n! coordinate orders."""
    old = getcontext().prec
    getcontext().prec = prec + 20
    try:
        D = np.asarray(D, dtype=np.int8)
        N, n = D.shape
        pi, cosv, u, ln1u = L.dec_constants(prec)
        wt = (D != 0).sum(axis=1).astype(np.int64).tolist()
        wts = [u ** w for w in wt]
        Z = sum(wts, Decimal(0))
        Ea_num = sum((wts[i] * wt[i] for i in range(N)), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        n_masks = 1 << n
        block_id = []
        block_members = []
        block_mass = []
        for mask in range(n_masks):
            coords = [j for j in range(n) if (mask >> j) & 1]
            ids = {}
            row_block = [0] * N
            members = []
            for i in range(N):
                key = tuple(int(D[i, j]) for j in coords)
                b = ids.get(key)
                if b is None:
                    b = len(members)
                    ids[key] = b
                    members.append([])
                members[b].append(i)
                row_block[i] = b
            block_id.append(row_block)
            block_members.append(members)
            block_mass.append([sum((wts[i] for i in mem), Decimal(0))
                               for mem in members])
        Z_inv = Decimal(1) / Z
        phi_cache = {}

        def phi_cached(C):
            key = str(C)
            v = phi_cache.get(key)
            if v is None:
                v = L.phi_dec(C)
                phi_cache[key] = v
            return v

        min_one_seventh = Decimal(1) / 7
        cost = [[None] * n for _ in range(n_masks)]
        for mask in range(n_masks):
            for c in range(n):
                if (mask >> c) & 1:
                    continue
                mask2 = mask | (1 << c)
                b2 = block_id[mask2]
                mass2 = block_mass[mask2]
                bypar = {}
                for bi in range(len(mass2)):
                    pi_ = block_id[mask][block_members[mask2][bi][0]]
                    bypar.setdefault(pi_, []).append(bi)
                ep = Decimal(0)
                for pii, child_list in bypar.items():
                    M = block_mass[mask][pii]
                    s2 = sum((mass2[b] * mass2[b] for b in child_list), Decimal(0))
                    C = s2 / (M * M)
                    if C < min_one_seventh:
                        C = min_one_seventh
                    if C > 1:
                        C = Decimal(1)
                    ep += (M * Z_inv) * phi_cached(C)
                cost[mask][c] = ep

        dp = [None] * n_masks
        cnt = [0] * n_masks
        dp[0] = Decimal(0)
        cnt[0] = 1
        for mask in range(n_masks):
            if dp[mask] is None:
                continue
            for c in range(n):
                if (mask >> c) & 1:
                    continue
                mask2 = mask | (1 << c)
                cand = dp[mask] + cost[mask][c]
                if dp[mask2] is None or cand < dp[mask2]:
                    dp[mask2] = cand
                    cnt[mask2] = cnt[mask]
                elif cand == dp[mask2]:
                    cnt[mask2] += cnt[mask]
        full = n_masks - 1
        rphi_min = dp[full] - target
        optimal_orders = []

        def dfs(mask, path):
            if len(optimal_orders) >= 200:
                return
            if mask == full:
                optimal_orders.append(list(path))
                return
            for c in range(n):
                if (mask >> c) & 1:
                    continue
                mask2 = mask | (1 << c)
                if dp[mask] + cost[mask][c] == dp[mask2]:
                    path.append(c)
                    dfs(mask2, path)
                    path.pop()
        dfs(0, [])
        ident_cost = Decimal(0)
        m = 0
        for c in range(n):
            ident_cost += cost[m][c]
            m |= 1 << c
        ident_rphi = ident_cost - target
        return {
            "prec": prec, "n": int(n), "D_size": int(N),
            "n_permutations": int(__import__("math").factorial(n)),
            "min_Rphi_decimal": L.dec_to_str(rphi_min),
            "identity_order_Rphi_decimal": L.dec_to_str(ident_rphi),
            "identity_is_optimal": bool(ident_rphi == rphi_min),
            "delta_identity_minus_min": L.dec_to_str(ident_rphi - rphi_min),
            "optimal_order_count": int(cnt[full]),
            "optimal_orders_sample": optimal_orders,
            "n_phi_cache_entries": len(phi_cache),
            "target_decimal": L.dec_to_str(target),
            "Z_decimal": L.dec_to_str(Z),
            "Ea_decimal": L.dec_to_str(Ea),
        }
    finally:
        getcontext().prec = old


def float_order_dp(D):
    D = np.asarray(D, dtype=np.int8)
    N, n = D.shape
    wt = (D != 0).sum(axis=1)
    w = L.U ** wt.astype(np.float64)
    Z = float(w.sum())
    Ea = float(np.dot(w / Z, wt.astype(np.float64)))
    target = Ea * L.LN1U
    n_masks = 1 << n
    blk = []
    bm = []
    bmass = []
    for mask in range(n_masks):
        coords = [j for j in range(n) if (mask >> j) & 1]
        ids = {}
        rowb = []
        mem = []
        for i in range(N):
            key = tuple(int(x) for x in D[i, coords])
            b = ids.get(key)
            if b is None:
                b = len(mem)
                ids[key] = b
                mem.append([])
            mem[b].append(i)
            rowb.append(b)
        blk.append(rowb)
        bm.append(mem)
        bmass.append([float(sum(w[i] for i in mm)) for mm in mem])
    dp = [float("inf")] * n_masks
    dp[0] = 0.0
    for mask in range(n_masks):
        if not np.isfinite(dp[mask]):
            continue
        for c in range(n):
            if (mask >> c) & 1:
                continue
            m2 = mask | (1 << c)
            bypar = {}
            for bi in range(len(bmass[m2])):
                par = blk[mask][bm[m2][bi][0]]
                bypar.setdefault(par, []).append(bi)
            ep = 0.0
            for pii, cl in bypar.items():
                M = float(bmass[mask][pii])
                C = sum(bmass[m2][b] ** 2 for b in cl) / (M * M)
                C = min(1.0, max(1.0 / 7.0, C))
                ep += (M / Z) * float(L.phi_float(C))
            if dp[mask] + ep < dp[m2]:
                dp[m2] = dp[mask] + ep
    return {"min_Rphi_float": float(dp[n_masks - 1] - target),
            "target_float": float(target)}


def main():
    t_all = time.time()
    getcontext().prec = 400
    print("=" * 78)
    print("PTC Phase 90 baseline audit: n9 D47 order-optimized K_ORDER")
    print("=" * 78)
    K = [[int(v) % L.P for v in row] for row in L.K9_D47_PHASE90]
    KID = [[int(v) % L.P for v in row] for row in L.K9_D47_ID]
    ORDER = list(L.ORDER_ID_TO_ORDER)
    cl = L.BASELINE9_CLAIMS
    n = len(K[0])
    R, piv = L.rref_mod7(K)
    RID, pivID = L.rref_mod7(KID)
    is_rref = (R == K)
    print(f"[n9] n={n} rank={len(R)} pivots={piv} is_rref={is_rref}")
    rec = {"label": "n9_D47_phase90_baseline_K_ORDER", "n": n, "K": K,
           "K_id": KID, "order": ORDER, "is_rref": is_rref,
           "rank": len(R), "pivots": piv, "K_rref": R,
           "K_id_is_rref": RID == KID, "K_id_pivots": pivID}
    chk("baseline_rank_3", len(R) == cl["rank"] == 3, len(R))
    chk("baseline_pivots", piv == cl["pivots"], piv)
    chk("baseline_is_exact_RREF", is_rref)
    chk("K_id_rank_3_piv014_rref", len(RID) == 3 and RID == KID and pivID == [0, 1, 4],
        f"rank={len(RID)} piv={pivID}")
    permuted = [[KID[i][j] for j in ORDER] for i in range(3)]
    rec["K_id_permuted_by_order"] = permuted
    chk("K_order_equals_K_id_columns_in_order", permuted == K, str(permuted))

    # ---- hitting: two independent enumerations ----
    hA = L.hitting_brute(R)
    print(f"[n9] hitting A: bad={hA['bad_nonzero']}/{hA['nonzero_words']} method={hA['method']}")
    t0 = time.time()
    hB = L.hitting_brute_odometer(R)
    print(f"[n9] hitting B: bad={hB['bad_nonzero']}/{hB['nonzero_words']} method={hB['method']} ({time.time()-t0:.1f}s)")
    rec["hitting_A"] = hA
    rec["hitting_B"] = hB
    rec["hitting_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                            and hA["bad_including_zero"] == hB["bad_including_zero"]
                            and hA["rank"] == hB["rank"]
                            and hA["pivots"] == hB["pivots"])
    chk("baseline_hitting_bad0_A", hA["bad_nonzero"] == cl["bad"] == 0, hA["bad_nonzero"])
    chk("baseline_hitting_bad0_B", hB["bad_nonzero"] == cl["bad"] == 0, hB["bad_nonzero"])
    chk("baseline_hitting_nonzero_words_342", hA["nonzero_words"] == cl["nonzero_words"] == 342,
        hA["nonzero_words"])
    chk("baseline_hitting_total_words_343", hA["total_words"] == 343, hA["total_words"])
    chk("baseline_hitting_methods_agree", rec["hitting_agree"])
    chk("baseline_hitting_ok_flag", hA["hitting_ok"] and hB["hitting_ok"])

    # ---- D: direct 3^9 + five MITM splits + syndrome DP ----
    t0 = time.time()
    Dd = L.build_D_direct(R)
    print(f"[n9] D direct 3^9: |D|={len(Dd)} ({time.time()-t0:.2f}s)")
    rec["D_size_direct"] = int(len(Dd))
    Ds = {}
    for sp in (4, 3, 5, 2, 6):
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[n9] D MITM({sp},{n-sp}): |D|={len(D)} ({time.time()-t0:.2f}s)")
    Dmain = Dd
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    rec["D_mitm_each_size_47"] = all(len(v) == cl["D"] for v in Ds.values())
    t0 = time.time()
    Ddp = L.build_D_syndrome_dp(R)
    print(f"[n9] D syndrome DP: |D|={len(Ddp)} ({time.time()-t0:.2f}s)")
    rec["D_size_syndrome_dp"] = int(len(Ddp))
    rec["D_dp_equals_direct"] = L.D_sets_equal(Ddp, Dmain)
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    rec["D_zero_included"] = bool(np.any(np.all(Dmain == 0, axis=1)))
    chk("baseline_D_47_direct", len(Dmain) == cl["D"] == 47, len(Dmain))
    chk("baseline_D_mitm_sizes_47", rec["D_mitm_each_size_47"], rec["D_size_mitm"])
    chk("baseline_D_mitm_sets_equal_all", rec["D_mitm_sets_equal_all"])
    chk("baseline_D_syndrome_dp_equals_direct", rec["D_dp_equals_direct"], len(Ddp))
    chk("baseline_D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("baseline_D_zero_included", rec["D_zero_included"])
    chk("baseline_D_hist_matches_brief", rec["D_weight_hist"] == cl["D_weight_hist"],
        rec["D_weight_hist"])
    chk("baseline_D_digest_matches_brief", rec["D_digest_lex"] == cl["D_digest_lex"],
        rec["D_digest_lex"])

    # D of K_ID must be the same set with coordinates permuted by ORDER
    DID = L.build_D_mitm(RID)
    rec["D_id_size"] = int(len(DID))
    permD = np.asarray(DID, dtype=np.int8)[:, ORDER]
    rec["D_id_permuted_equals_D"] = L.D_sets_equal(permD, Dmain)
    chk("D_of_K_id_permuted_equals_D_order", rec["D_id_permuted_equals_D"])

    # ---- float metrics ----
    tf = L.trie_float(Dmain, want_levels=True)
    rec["float"] = tf
    alt = alt_dict_trie(Dmain, n)
    rec["float_alt_dict_trie"] = alt
    print(f"[n9] float: Z={tf['Z']!r} Ea={tf['Ea']!r} target={tf['target']!r}")
    print(f"[n9] float: Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r} H-L={tf['HminusL']!r}")
    chk("baseline_float_Rphi_reported", abs(tf["R_phi"] - cl["R_phi_float"]) <= 5e-14,
        f"{tf['R_phi']!r} vs {cl['R_phi_float']!r}")
    chk("baseline_float_R2_reported", abs(tf["R2"] - cl["R2_float"]) <= 5e-14,
        f"{tf['R2']!r} vs {cl['R2_float']!r}")
    chk("baseline_float_RJ_reported", abs(tf["R_J"] - cl["R_J_float"]) <= 5e-14,
        f"{tf['R_J']!r} vs {cl['R_J_float']!r}")
    chk("baseline_float_Rfull_reported", abs(tf["R_full"] - cl["R_full_float"]) <= 5e-14,
        f"{tf['R_full']!r} vs {cl['R_full_float']!r}")
    chk("baseline_float_HminusL_reported", abs(tf["HminusL"] - cl["HminusL_float"]) <= 5e-14,
        f"{tf['HminusL']!r} vs {cl['HminusL_float']!r}")
    chk("float_HminusL_equals_lnZ_identity", abs(tf["HminusL"] - tf["lnZ"]) <= 1e-13,
        f"{tf['HminusL']!r} vs {tf['lnZ']!r}")
    chk("float_Rphi_positive", tf["R_phi"] > 0, tf["R_phi"])
    chk("float_R2_positive", tf["R2"] > 0, tf["R2"])
    chk("float_Rphi_alt_recompute", abs(alt["R_phi"] - tf["R_phi"]) <= 1e-12,
        f"{alt['R_phi']!r} vs {tf['R_phi']!r}")
    chk("float_R2_alt_recompute", abs(alt["R2"] - tf["R2"]) <= 1e-12,
        f"{alt['R2']!r} vs {tf['R2']!r}")

    # ---- Decimal metrics at several precisions ----
    dec = {}
    for prec in (80, 100, 120, 180):
        t0 = time.time()
        td = L.trie_decimal(Dmain, prec=prec)
        dd = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
              for k, v in td.items() if k != "levels"}
        dec[str(prec)] = dd
        print(f"[n9] Decimal{prec} ({time.time()-t0:.1f}s): Rphi={dd['R_phi'][:95]}...")
    rec["decimal"] = dec
    rp80 = Decimal(dec["80"]["R_phi"])
    rp180 = Decimal(dec["180"]["R_phi"])
    stability = {
        "abs_diff_Rphi_80_vs_180": L.dec_to_str(abs(rp80 - rp180).quantize(Decimal("1e-70"))),
        "Rphi_180": dec["180"]["R_phi"],
        "R2_180": dec["180"]["R2"],
        "RJ_180": dec["180"]["R_J"],
        "Rfull_180": dec["180"]["R_full"],
        "HminusL_180": dec["180"]["HminusL"],
        "Ea_180": dec["180"]["Ea"],
        "target_180": dec["180"]["target"],
        "Z_180": dec["180"]["Z"],
        "C_full_180": dec["180"]["C_full"],
        "lnZ_180": dec["180"]["lnZ"],
    }
    rec["decimal_precision_stability"] = stability
    chk("decimal_Rphi_precision_stable_80_180", abs(rp80 - rp180) < Decimal(10) ** (-70),
        stability["abs_diff_Rphi_80_vs_180"])
    pref = dec["180"]["R_phi"][:72]
    chk("decimal_Rphi_all_precisions_share_prefix",
        all(dec[str(p)]["R_phi"].startswith(pref) for p in (80, 100, 120, 180)), pref)
    r2_180 = Decimal(dec["180"]["R2"])
    chk("decimal_Rphi_positive", rp180 > 0, str(rp180)[:80])
    chk("decimal_R2_positive", r2_180 > 0, str(r2_180)[:80])
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        want = Decimal(cl[key + "_decimal180"])
        got = Decimal(dec["180"][key])
        chk(f"baseline_decimal180_{key}_matches_brief",
            abs(got - want) < Decimal(10) ** (-160),
            f"|diff|={abs(got - want):.3e}")
    for key, field in (("R_phi", "R_phi_float"), ("R2", "R2_float"),
                       ("R_J", "R_J_float"), ("R_full", "R_full_float"),
                       ("HminusL", "HminusL_float")):
        dval = Decimal(dec["180"][key])
        fval = float(dval)
        chk(f"decimal_{key}_rounds_to_brief_float",
            abs(fval - cl[field]) <= 1e-13 * max(1.0, abs(cl[field])),
            f"float(Decimal)={fval!r} brief={cl[field]!r}")
    d180 = dec["180"]
    hm = Decimal(d180["HminusL"])
    lnz = Decimal(d180["lnZ"])
    diff_hm = abs(hm - lnz)
    rec["decimal_HminusL_minus_lnZ_abs"] = L.dec_to_str(diff_hm)
    chk("decimal_HminusL_equals_lnZ", diff_hm < Decimal(10) ** (-150), str(diff_hm)[:40])
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        fv = tf[key]
        dv = float(Decimal(dec["180"][key]))
        chk(f"decimal_vs_float_{key}", abs(fv - dv) <= 5e-14 * max(1.0, abs(dv)),
            f"float={fv!r} Decimal={dv!r}")
    chk("baseline_Rphi_matches_brief_decimal180_prefix",
        d180["R_phi"].startswith(
            "0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792"),
        d180["R_phi"][:100])

    # ---- strict improvement vs Phase-88 n9 D41 baseline ----
    prior = Decimal(PHASE88_PRIOR_N9_RPHI)
    delta_prior = rp180 - prior
    rec["comparison_vs_phase88_n9_D41"] = {
        "phase88_Rphi_decimal180": PHASE88_PRIOR_N9_RPHI,
        "phase90_baseline_Rphi_decimal180": d180["R_phi"],
        "delta": L.dec_to_str(delta_prior),
        "strictly_lower": bool(rp180 < prior),
        "D_prior": 41, "D_now": 47,
    }
    chk("phase90_baseline_strictly_lower_than_phase88_n9_D41", rp180 < prior,
        L.dec_to_str(delta_prior.quantize(Decimal("1e-120"))))
    chk("phase88_n9_delta_matches_brief_0080608427",
        delta_prior.quantize(Decimal("1e-60")) ==
        Decimal("-0.00806084273980717810662166856888623953831624660651423818352506727198617925702043340247762763").quantize(Decimal("1e-60")),
        L.dec_to_str(delta_prior.quantize(Decimal("1e-60"))))

    # ---- K_ID identity order metrics ----
    tfid = L.trie_float(DID)
    rec["K_id_float"] = tfid
    td_id = L.trie_decimal(DID, prec=180)
    rec["K_id_decimal180_R_phi"] = L.dec_to_str(td_id["R_phi"])
    print("K_ID float Rphi:", repr(tfid["R_phi"]), "Decimal180:", rec["K_id_decimal180_R_phi"][:100])
    chk("K_id_Rphi_matches_phase88_identity_value",
        rec["K_id_decimal180_R_phi"].startswith(
            "0.42467343680296188571677166106998242258501763819407725271953834088131507350992231482809204"),
        rec["K_id_decimal180_R_phi"][:100])
    delta_id = rp180 - td_id["R_phi"]
    rec["improvement_identity_to_order"] = L.dec_to_str(delta_id)
    chk("order_optimized_strictly_lower_than_identity",
        rp180 < td_id["R_phi"], L.dec_to_str(delta_id))
    chk("identity_to_order_delta_matches_phase88",
        delta_id.quantize(Decimal("1e-60")) ==
        Decimal("-0.00570814958625090731179770928343041252706168360695815809769130393650182246468092109857371").quantize(Decimal("1e-60")),
        L.dec_to_str(delta_id.quantize(Decimal("1e-60"))))

    # ---- EXACT order DP over all 9! ----
    print("-" * 78)
    t0 = time.time()
    dp = exact_order_dp(Dmain, prec=100)
    rec["exact_order_dp"] = dp
    print(f"[order DP Decimal100] min_Rphi={dp['min_Rphi_decimal'][:100]}... "
          f"optimal_orders={dp['optimal_order_count']} "
          f"identity_optimal={dp['identity_is_optimal']} ({time.time()-t0:.1f}s)")
    dp180 = Decimal(dp["min_Rphi_decimal"])
    chk("order_dp_min_matches_audited_decimal180",
        abs(dp180 - rp180) < Decimal(10) ** (-90),
        f"dp={dp['min_Rphi_decimal'][:90]} audit={d180['R_phi'][:90]}")
    chk("order_dp_identity_order_is_optimal", dp["identity_is_optimal"],
        f"optimal_orders={dp['optimal_order_count']}")
    chk("order_dp_all_9factorial_covered", dp["n_permutations"] == 362880
        and dp["optimal_order_count"] >= 1,
        f"{dp['n_permutations']} permutations, {dp['optimal_order_count']} optimal")
    chk("order_dp_no_order_below_audited_Rphi",
        dp180 >= rp180 - Decimal(10) ** (-90),
        L.dec_to_str(dp180 - rp180))
    fdp = float_order_dp(Dmain)
    rec["float_order_dp_crosscheck"] = fdp
    chk("order_dp_float64_matches_decimal",
        abs(fdp["min_Rphi_float"] - float(dp180)) <= 5e-12,
        f"float={fdp['min_Rphi_float']!r} decimal={float(dp180)!r}")

    out = {
        "label": "ptc_phase90_baseline_audit_n9_D47",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "baseline": rec,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = os.path.join(OUT, "ptc_phase90_baseline_audit.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
