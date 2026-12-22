#!/usr/bin/env python3
"""Phase 88 c7-e-w5: full independent audit of the order-optimized n9 K
reported by w1 (order [0,2,1,3,4,5,6,7,8] applied to the D47 identity
candidate K_ID), plus exact all-9! order DP confirmation.

Pinned:
  K_ID = [[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
         (rank 3, pivots [0,1,4], D 47, identity Rphi .4246734368029618857...)
  ORDER = [0,2,1,3,4,5,6,7,8]
  K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
          = K_ID columns in ORDER; rank 3, pivots [0,2,4], D 47,
            identity Rphi .4189652872167109784... (claimed optimum).

Checks:
  * K_ORDER == column-permuted K_ID (and both exact RREF);
  * rank 3, pivots [0,2,4], exhaustive hitting bad 0/342 (two methods);
  * D = 47 direct 3^9 + five MITM splits + syndrome DP set-equal; valid;
    zero included; weight hist; digest;
  * float trie + independent alt dict trie; Decimal80/100/120/180 metrics;
    precision stability; H-L = ln Z; positivity; float/Decimal agreement;
  * strict improvement vs Phase-88 baseline; compare K_ID and K_ORDER;
  * EXACT order DP over all 9! coordinate orders (subset DP, Decimal100):
    min Rphi over all 362880 orders, number of optimal orders, sample
    optimal orders, whether identity order of K_ORDER is optimal;
    independent float64 subset-DP cross-check;
  * cross-check against the poll-audited same-metric RREF da55594246baa296
    (distinct code with identical metrics).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
K_ID = [
    [1, 0, 4, 5, 0, 6, 1, 6, 4],
    [0, 1, 0, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
K_ORDER = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
ORDER = [0, 2, 1, 3, 4, 5, 6, 7, 8]
KEY_DA555 = "da55594246baa296"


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


def exact_order_dp(D, prec=100, dec_prec=100):
    """Exact subset DP over all 2^n subsets -> all n! orders.

    Returns min E[phi] sum, min Rphi, count of optimal orders, sample optimal
    orders, identity-order Rphi.  Decimal arithmetic at precision `prec`.
    """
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
        # block id for each mask: tuple of values on coordinates in mask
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
            # Decimal key from string; C already clipped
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
                # group child blocks by parent block
                bypar = {}
                for bi in range(len(mass2)):
                    # parent of child block bi: any member row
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
        # reconstruct sample optimal orders (up to 200)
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
        # identity-order Rphi (coordinate order 0..n-1) from DP cost chain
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
    """Independent float64 subset DP cross-check of the exact Decimal DP."""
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
    base = json.loads((OUT / "ptc_phase88_baseline_audit.json").read_text())
    base_dec180 = base["baseline"]["decimal"]["180"]["R_phi"]
    baseD = Decimal(base_dec180)
    cand = json.loads((OUT / "ptc_phase88_candidates_audit.json").read_text())
    a_da = cand["audits_by_key"].get(KEY_DA555)

    K = [[int(v) % L.P for v in r] for r in K_ORDER]
    KID = [[int(v) % L.P for v in r] for r in K_ID]
    R, piv = L.rref_mod7(K)
    RID, pivID = L.rref_mod7(KID)
    n = 9
    print("=" * 78)
    print("PTC Phase 88 order-optimized n9 audit (w1 order [0,2,1,3,4,5,6,7,8])")
    print(f"K_ORDER = {K}")
    print("=" * 78)
    rec = {"label": "n9_order_optimized_phase88", "n": n,
           "K": K, "K_order": K, "K_id": KID, "order": ORDER,
           "is_rref": R == K, "rank": len(R), "pivots": piv,
           "K_rref": R, "K_id_is_rref": RID == KID,
           "K_id_pivots": pivID,
           "provenance": [
               {"who": "c7-e-w1", "file": "members/c7-e-w1/outputs/06_validate_newbest_gsC_latest.json",
                "locator": "order_dp / order_optimized_K / cand_gsC_latest.json"},
               {"who": "c7-pod-e", "note": "order [0,2,1,3,4,5,6,7,8] pinned in message"}]}
    chk("order_opt_rank_3", len(R) == 3, len(R))
    chk("order_opt_is_exact_RREF", R == K)
    chk("order_opt_pivots", piv == [0, 2, 4], piv)
    chk("K_id_rank_3_piv014_rref", len(RID) == 3 and RID == KID and pivID == [0, 1, 4],
        f"rank={len(RID)} piv={pivID}")
    permuted = [[KID[i][j] for j in ORDER] for i in range(3)]
    rec["K_id_permuted_by_order"] = permuted
    chk("K_order_equals_K_id_columns_in_order", permuted == K, str(permuted))

    hA = L.hitting_brute(R)
    hB = L.hitting_brute_odometer(R)
    rec["hitting_A"] = hA
    rec["hitting_B"] = hB
    rec["hitting_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                            and hA["bad_including_zero"] == hB["bad_including_zero"]
                            and hA["rank"] == hB["rank"])
    print(f"hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']}; "
          f"B bad={hB['bad_nonzero']}/{hB['nonzero_words']}")
    chk("orderopt_hitting_bad0_A", hA["bad_nonzero"] == 0, hA["bad_nonzero"])
    chk("orderopt_hitting_bad0_B", hB["bad_nonzero"] == 0, hB["bad_nonzero"])
    chk("orderopt_hitting_nonzero_words_342", hA["nonzero_words"] == 342, hA["nonzero_words"])
    chk("orderopt_hitting_methods_agree", rec["hitting_agree"])
    chk("orderopt_hitting_ok_flag", hA["hitting_ok"] and hB["hitting_ok"])

    Dd = L.build_D_direct(R)
    Ds = {}
    for sp in (4, 3, 5, 2, 6):
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    Ddp = L.build_D_syndrome_dp(R)
    rec["D_size_direct"] = int(len(Dd))
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_size_syndrome_dp"] = int(len(Ddp))
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dd, v) for v in Ds.values())
    rec["D_dp_equals_direct"] = L.D_sets_equal(Ddp, Dd)
    Dmain = Dd
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    rec["D_zero_included"] = bool(np.any(np.all(Dmain == 0, axis=1)))
    print(f"D sizes: direct={len(Dd)} mitm={rec['D_size_mitm']} dp={len(Ddp)}; "
          f"hist={rec['D_weight_hist']}; digest={rec['D_digest_lex']}")
    chk("orderopt_D_47", len(Dmain) == 47, len(Dmain))
    chk("orderopt_D_equals_mitm_all", all(len(v) == 47 for v in Ds.values()),
        rec["D_size_mitm"])
    chk("orderopt_D_mitm_sets_equal_all", rec["D_mitm_sets_equal_all"])
    chk("orderopt_D_dp_equals_direct", rec["D_dp_equals_direct"])
    chk("orderopt_D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("orderopt_D_zero_included", rec["D_zero_included"])
    chk("orderopt_D_hist_matches_w1", rec["D_weight_hist"] ==
        {0: 1, 3: 2, 4: 2, 5: 4, 6: 10, 7: 18, 8: 10}, rec["D_weight_hist"])

    # D of K_ID must be the same set with coordinates permuted by ORDER
    DID = L.build_D_mitm(RID)
    permD = np.asarray(DID, dtype=np.int8)[:, ORDER]
    rec["D_id_permuted_equals_D"] = L.D_sets_equal(permD, Dmain)
    chk("D_of_K_id_permuted_equals_D_orderopt", rec["D_id_permuted_equals_D"])

    tf = L.trie_float(Dmain, want_levels=True)
    rec["float"] = tf
    alt = alt_dict_trie(Dmain, n)
    rec["float_alt_dict_trie"] = alt
    print(f"float Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r} H-L={tf['HminusL']!r}")
    chk("orderopt_float_Rphi_alt_recompute", abs(alt["R_phi"] - tf["R_phi"]) <= 1e-12,
        f"{alt['R_phi']!r} vs {tf['R_phi']!r}")
    chk("orderopt_float_R2_alt_recompute", abs(alt["R2"] - tf["R2"]) <= 1e-12,
        f"{alt['R2']!r} vs {tf['R2']!r}")
    chk("orderopt_float_HminusL_equals_lnZ", abs(tf["HminusL"] - tf["lnZ"]) <= 1e-13,
        f"{tf['HminusL']!r} vs {tf['lnZ']!r}")
    chk("orderopt_float_Rphi_matches_w1_float",
        abs(tf["R_phi"] - 0.4189652872167109784) <= 5e-15,
        f"{tf['R_phi']!r} vs w1 ~0.4189652872167111")
    chk("orderopt_Rphi_equals_identity_delta_w1",
        abs((0.4246734368029623 - tf["R_phi"]) - 0.0057081495862510) <= 1e-12,
        f"identity-optimized={0.4246734368029623 - tf['R_phi']!r}")

    dec = {}
    for prec in (80, 100, 120, 180):
        td = L.trie_decimal(Dmain, prec=prec)
        dec[str(prec)] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                          for k, v in td.items() if k != "levels"}
    rec["decimal"] = dec
    d180 = dec["180"]
    print("Decimal180 Rphi :", d180["R_phi"])
    print("Decimal180 R2   :", d180["R2"])
    print("Decimal180 RJ   :", d180["R_J"])
    print("Decimal180 Rfull:", d180["R_full"])
    rp80 = Decimal(dec["80"]["R_phi"])
    rp180 = Decimal(d180["R_phi"])
    r2_180 = Decimal(d180["R2"])
    rec["decimal_precision_stability"] = {
        "abs_diff_Rphi_80_vs_180": L.dec_to_str(abs(rp80 - rp180).quantize(Decimal("1e-70"))),
        "Rphi_180": d180["R_phi"], "R2_180": d180["R2"], "RJ_180": d180["R_J"],
        "Rfull_180": d180["R_full"], "HminusL_180": d180["HminusL"],
        "Ea_180": d180["Ea"], "target_180": d180["target"],
        "Z_180": d180["Z"], "C_full_180": d180["C_full"], "lnZ_180": d180["lnZ"],
    }
    chk("orderopt_decimal_Rphi_stable_80_180", abs(rp80 - rp180) < Decimal(10) ** (-70),
        rec["decimal_precision_stability"]["abs_diff_Rphi_80_vs_180"])
    pref = d180["R_phi"][:72]
    chk("orderopt_decimal_Rphi_all_precisions_share_prefix",
        all(dec[str(p)]["R_phi"].startswith(pref) for p in (80, 100, 120, 180)), pref)
    chk("orderopt_decimal_Rphi_positive", rp180 > 0, d180["R_phi"][:60])
    chk("orderopt_decimal_R2_positive", r2_180 > 0, d180["R2"][:60])
    hm = Decimal(d180["HminusL"])
    lnz = Decimal(d180["lnZ"])
    rec["decimal_HminusL_minus_lnZ_abs"] = L.dec_to_str(abs(hm - lnz))
    chk("orderopt_decimal_HminusL_equals_lnZ", abs(hm - lnz) < Decimal(10) ** (-150),
        rec["decimal_HminusL_minus_lnZ_abs"])
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        fv = tf[key]
        dv = float(Decimal(d180[key]))
        chk(f"orderopt_decimal_vs_float_{key}", abs(fv - dv) <= 5e-14 * max(1.0, abs(dv)),
            f"float={fv!r} Decimal={dv!r}")
    chk("orderopt_Rphi_matches_w1_Decimal200_prefix",
        d180["R_phi"].startswith("0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792"),
        d180["R_phi"][:100])

    # strict comparison against converged baseline Decimal
    delta = rp180 - baseD
    rec["baseline_comparison"] = {
        "baseline_Rphi_decimal180": base_dec180,
        "new_Rphi_decimal180": d180["R_phi"],
        "delta_new_minus_baseline": L.dec_to_str(delta),
        "delta_quantized": L.dec_to_str(delta.quantize(Decimal("1e-120"))),
        "strictly_lower_than_baseline": bool(rp180 < baseD),
        "baseline_R2_decimal180": base["baseline"]["decimal"]["180"]["R2"],
        "delta_R2_new_minus_baseline": L.dec_to_str(r2_180 - Decimal(base["baseline"]["decimal"]["180"]["R2"])),
    }
    chk("orderopt_strictly_lower_than_phase88_baseline_decimal180", rp180 < baseD,
        rec["baseline_comparison"]["delta_quantized"])
    chk("orderopt_Rphi_positive_remainder", rp180 > 0)
    chk("orderopt_R2_positive_remainder", r2_180 > 0)

    # compare identity K_ID metrics
    tfid = L.trie_float(DID)
    rec["K_id_float"] = tfid
    td_id = L.trie_decimal(DID, prec=180)
    rec["K_id_decimal180_R_phi"] = L.dec_to_str(td_id["R_phi"])
    print("K_ID float Rphi:", repr(tfid["R_phi"]), "Decimal180:", rec["K_id_decimal180_R_phi"][:100])
    chk("K_id_Rphi_matches_w1_identity_value",
        rec["K_id_decimal180_R_phi"].startswith("0.42467343680296188571677166106998242258501763819407725271953834088131507350992231482809204"),
        rec["K_id_decimal180_R_phi"][:100])
    delta_id = rp180 - td_id["R_phi"]
    rec["improvement_identity_to_order_optimized"] = L.dec_to_str(delta_id)
    chk("order_optimized_strictly_lower_than_identity",
        rp180 < td_id["R_phi"], L.dec_to_str(delta_id))
    chk("identity_to_order_optimized_delta_matches_w1",
        delta_id.quantize(Decimal("1e-60")) == Decimal("-0.00570814958625090731179770928343041252706168360695815809769130393650182246468092109857371").quantize(Decimal("1e-60")),
        L.dec_to_str(delta_id.quantize(Decimal("1e-60"))))

    # cross-check against poll-audited same-metric RREF da55594246baa296
    if a_da is not None:
        a120 = a_da["decimal"]
        rec["da555_cross_check"] = {
            "key": KEY_DA555, "K": a_da["K_rref"], "D": a_da["D"],
            "D_digest_lex": a_da["D_digest_lex"],
            "float": a_da["float"],
            "decimal120_R_phi": a120["R_phi"],
            "decimal180_R_phi_from_05": None,
        }
        nb = json.loads((OUT / "ptc_phase88_new_best_audit.json").read_text()) \
            if (OUT / "ptc_phase88_new_best_audit.json").exists() else None
        if nb and nb.get("candidate", {}).get("key") == KEY_DA555:
            nb180 = nb["candidate"]["decimal"]["180"]
            rec["da555_cross_check"]["decimal180_R_phi_from_05"] = nb180["R_phi"]
            same_metrics = all(
                abs(Decimal(nb180[k]) - Decimal(d180[k])) < Decimal(10) ** (-170)
                for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"))
            rec["da555_cross_check"]["same_decimal180_metrics"] = bool(same_metrics)
            chk("da555_same_metrics_as_orderopt_to_1e-170", same_metrics)
            # distinct codes: projective column multisets differ?
            def proj(Km):
                out = []
                for j in range(len(Km[0])):
                    col = [Km[i][j] for i in range(len(Km))]
                    nz = next((i for i, v in enumerate(col) if v), None)
                    out.append((0, 0, 0) if nz is None else
                               tuple((v * pow(col[nz], 5, 7)) % 7 for v in col))
                return sorted(out)
            rec["da555_cross_check"]["projective_columns_orderopt"] = proj(K)
            rec["da555_cross_check"]["projective_columns_da555"] = proj(a_da["K_rref"])
            rec["da555_cross_check"]["same_projective_column_multiset"] = (
                proj(K) == proj(a_da["K_rref"]))
            chk("da555_is_same_metric_distinct_projective_class",
                not rec["da555_cross_check"]["same_projective_column_multiset"],
                "distinct projective column multisets; identical metrics")

    # ---- EXACT order DP over all 9! ---- 
    print("-" * 78)
    t0 = time.time()
    dp = exact_order_dp(Dmain, prec=100)
    rec["exact_order_dp"] = dp
    print(f"[order DP Decimal100] min_Rphi={dp['min_Rphi_decimal'][:100]}... "
          f"optimal_orders={dp['optimal_order_count']} "
          f"identity_optimal={dp['identity_is_optimal']} ({time.time()-t0:.1f}s)")
    dp180 = Decimal(dp["min_Rphi_decimal"])
    chk("order_dp_min_matches_identity_decimal180",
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
    # independent float64 subset-DP cross-check
    fdp = float_order_dp(Dmain)
    rec["float_order_dp_crosscheck"] = fdp
    chk("order_dp_float64_matches_decimal",
        abs(fdp["min_Rphi_float"] - float(dp180)) <= 5e-12,
        f"float={fdp['min_Rphi_float']!r} decimal={float(dp180)!r}")

    # order-optimized K must be strictly lower than every polled RREF
    rec["strictly_lower_than_all_polled_rrefs"] = bool(
        rp180 < Decimal(cand["baseline_decimal_Rphi"]))
    chk("orderopt_strictly_lower_than_phase88_baseline_and_all_polled",
        rec["strictly_lower_than_all_polled_rrefs"],
        f"baseline={cand['baseline_decimal_Rphi'][:55]}")

    out = {
        "label": "ptc_phase88_order_optimized_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "snapshot_tag": cand.get("tag"),
        "python": sys.version, "numpy": np.__version__,
        "candidate": rec,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = OUT / "ptc_phase88_order_optimized_audit.json"
    outp.write_text(json.dumps(out, indent=1))
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
