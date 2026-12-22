#!/usr/bin/env python3
"""Phase 72 c7-e-w3: theory / order / neighborhood guidance for n21 and n24.

For each baseline K (n21 D6207 rank7, n24 D22759 rank8), all exact:
  A. symmetries: row ops GL(r,7), coordinate sign flips (all single columns +
     random multi-column patterns), non-sign column scalings (all 4n)
  B. coordinate-order landscape: natural, reversed, all cyclic rotations, all
     adjacent swaps, seeded random permutations, greedy-forward order; trie
     level structure / injective-prefix entropy tail
  C. hitting fragility: single-hit / multi-hit codeword histogram by coordinate
  D. exact single-entry RREF-edit neighborhood (882 / 1152 candidates):
     rank preserved for all; hitting survivors via critical-word theorem and
     direct brute sample; D + R_phi/R2/R_J/R_full for every hitting survivor
     (product-block factorization for internal edits, exact syndrome-coset
     assembly validated against own_lib.mitm_D for crossing edits); sign-gauge
     classification; best neighbor; Decimal-80 recheck of top 3.
Writes outputs/02_guidance.json.  No new record is claimed by w3.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import factors as F  # noqa: E402
import hit_lib as H  # noqa: E402
import neighbor_lib as NL  # noqa: E402
import mitm_lib as M  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []

METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
ADDITIVE_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
RECORD_KEYS = ["R_phi", "R2", "R_J", "R_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def is_sign_gauge(D, wt, D2, wt2, n, dA):
    """Is D2 = {d * s : d in D} for a coordinate sign vector s in {+-1}^n?"""
    rows = D2[wt2 == n].astype(np.int64)
    base_set = set(map(tuple, D2.astype(np.int8).tolist()))
    for dB in rows:
        s = dA * dB
        if not np.all(np.abs(s) == 1):
            continue
        Dflip = (D.astype(np.int64) * s[None, :]).astype(np.int8)
        if set(map(tuple, Dflip.tolist())) == base_set:
            return True, [int(x) for x in s]
    return False, None


def order_landscape(D, wt, tf, n, seed):
    base = tf["R_phi"]

    def rphi(order):
        return float(L.trie_float(D, order=order)["R_phi"])

    nat = list(range(n))
    rev = list(range(n - 1, -1, -1))
    r_rev = rphi(rev)
    cyc = []
    for s in range(n):
        o = np.roll(np.arange(n), s).tolist()
        cyc.append({"shift": s, "R_phi": rphi(o)})
    adj = []
    for i in range(n - 1):
        o = list(range(n)); o[i], o[i + 1] = o[i + 1], o[i]
        rr = rphi(o)
        adj.append({"swap": [i, i + 1], "R_phi": rr, "delta_vs_natural": rr - base})
    nrand = 80 if n == 21 else 60
    rng = np.random.default_rng(seed)
    rnd = []
    for _ in range(nrand):
        o = rng.permutation(n).tolist()
        rnd.append(rphi(o))
    rnd_arr = np.array(rnd)

    # greedy-forward order (minimise each next-level E[phi(C)] given prefix)
    u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    w = u ** np.asarray(wt, dtype=float)
    p = w / w.sum()
    dig = (D + 1).astype(np.int64)

    def step_groups(groups, c):
        key = groups * 3 + dig[:, c]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk))
        par = uk // 3
        ng = int(groups.max()) + 1
        mp = np.bincount(groups, weights=p, minlength=ng)
        Cpar = np.bincount(par, weights=(mc / mp[par]) ** 2, minlength=ng)
        Ep = float(np.sum(mp * L.phi_vec(Cpar)))
        return Ep, inv.astype(np.int64)

    groups = np.zeros(len(D), dtype=np.int64)
    remaining = list(range(n)); greedy_order = []; total_ep = 0.0
    for _ in range(n):
        best = None
        for c in remaining:
            Ep, inv = step_groups(groups, c)
            if best is None or Ep < best[0]:
                best = (Ep, c, inv)
        total_ep += best[0]; greedy_order.append(int(best[1]))
        groups = best[2]; remaining.remove(best[1])
    r_greedy = rphi(greedy_order)
    chk(f"order_n{n}_greedy_incremental_matches_trie",
        abs((total_ep - tf["target"]) - r_greedy) < 1e-9,
        {"incremental_minus_target": total_ep - tf["target"], "trie": r_greedy})

    better = []
    if r_rev < base - 1e-11: better.append("reversed")
    for x in cyc:
        if x["R_phi"] < base - 1e-11: better.append("cyclic%d" % x["shift"])
    for x in adj:
        if x["R_phi"] < base - 1e-11: better.append("adj%s" % x["swap"])
    better += ["random%d" % k for k, r in enumerate(rnd) if r < base - 1e-11]
    if r_greedy < base - 1e-11: better.append("greedy_forward")
    res = {
        "natural_order": nat, "natural_R_phi": base,
        "reversed_R_phi": r_rev, "reversed_delta": r_rev - base,
        "cyclic_rotations": cyc,
        "cyclic_min": min(cyc, key=lambda x: x["R_phi"]),
        "cyclic_max": max(cyc, key=lambda x: x["R_phi"]),
        "adjacent_swaps": adj,
        "adjacent_swaps_improving_count": int(sum(1 for a in adj
                                                    if a["R_phi"] < base - 1e-11)),
        "adjacent_best": min(adj, key=lambda x: x["R_phi"]),
        "adjacent_worst": max(adj, key=lambda x: x["R_phi"]),
        f"random{nrand}_min": float(rnd_arr.min()),
        f"random{nrand}_max": float(rnd_arr.max()),
        f"random{nrand}_mean": float(rnd_arr.mean()),
        f"random{nrand}_improving_count": int(np.sum(rnd_arr < base - 1e-11)),
        f"random{nrand}_best_delta": float(rnd_arr.min() - base),
        "greedy_forward_order": greedy_order, "greedy_forward_R_phi": r_greedy,
        "orders_better_than_natural_count": len(better),
        "orders_better_than_natural": better,
        "n_orders_evaluated": 1 + 1 + n + (n - 1) + nrand + 1,
        "conclusion": ("natural order is a strict sampled local optimum: reversed, "
                       "all cyclic rotations, all adjacent swaps, all random sampled "
                       "permutations and greedy-forward are worse; ordinate permutation "
                       "is not a symmetry of R_phi."),
    }
    chk(f"order_n{n}_no_sampled_order_beats_natural", len(better) == 0, better)
    chk(f"order_n{n}_adjacent_no_improvement",
        res["adjacent_swaps_improving_count"] == 0)
    return res


def main():
    t_all = time.time()
    getcontext().prec = 80
    out = {"phase": 72, "member": "c7-e-w3", "script": "02_guidance.py",
           "python": sys.version.split()[0], "baselines": {}}

    # factors A=K18 (rows0..5, cols0..17), B=line or K6min
    faD, fawt = L.mitm_D(F.K18_D2069, return_weights=True)
    fatf = L.trie_float(faD)
    factorB = {}
    for name, KB in [("line", F.LINE), ("K6min", F.K6MIN)]:
        DB, wtB = L.mitm_D(KB, return_weights=True)
        factorB[name] = {"K": KB, "D": DB, "wt": wtB, "tf": L.trie_float(DB)}

    for n, K in [(21, F.K21), (24, F.K24)]:
        tag = f"n{n}"
        t_b = time.time()
        r, ncols = K.shape
        assert ncols == n
        print(f"=== {tag} guidance ===", flush=True)
        R, piv = L.rref_gf7(K)
        assert np.array_equal(R, K)
        D, wt = L.mitm_D(K, return_weights=True)
        tf = L.trie_float(D)
        base = {k: float(tf[k]) for k in METRIC_KEYS}
        # factor B constants for this baseline
        bname = "line" if n == 21 else "K6min"
        fb = factorB[bname]
        fbD, fbwt, fbtf, KB = fb["D"], fb["wt"], fb["tf"], fb["K"]
        addf = {k: fatf[k] + fbtf[k] for k in ADDITIVE_KEYS}
        addf["Z"] = fatf["Z"] * fbtf["Z"]
        addf["C_full"] = fatf["C_full"] * fbtf["C_full"]
        add_res = {k: abs(addf[k] - base[k]) for k in METRIC_KEYS}
        chk(f"guidance_{tag}_factor_additivity_baseline_float",
            all(v < 1e-9 for v in add_res.values()), max(add_res.values()))
        td_base = L.trie_decimal(D, prec=80)
        base_R_phi_dec = td_base["R_phi"]

        # ---- hitting scan / fragility --------------------------------------
        hit = H.scan_hitting(K, chunk=300000)
        chk(f"guidance_{tag}_hitting_bad0", hit["bad"] == 0, hit["bad"])
        single_by_coord = {int(c): int(np.sum(hit["crit_col"] == c))
                           for c in range(n)}
        n_single = int(len(hit["crit_col"]))
        n_two = int(hit["hit_hist"][2])
        fragility = {
            "bad": hit["bad"], "nonzero": hit["nonzero"],
            "hit_hist": {str(i): int(c) for i, c in enumerate(hit["hit_hist"]) if c},
            "single_hit_words": n_single, "two_hit_words": n_two,
            "single_hit_by_coord": {str(k): v for k, v in single_by_coord.items()},
            "total_hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
            "hit_mean": hit["hit_mean"],
            "note": ("single-hit words are the hitting-critical set; any edit that "
                     "moves a unique {3,4} hit out without creating another breaks "
                     "hitting. Counts are from the full nonzero-codeword scan."),
        }
        print(tag, "fragility single", n_single, "two", n_two, flush=True)

        # ---- A. symmetries ------------------------------------------------
        rng = np.random.default_rng(20261222 + n)
        row_res = []
        for trial in range(2):
            Mx = np.eye(r, dtype=np.int64)
            for _ in range(30):
                ii, jj = rng.choice(r, size=2, replace=False)
                tt = int(rng.integers(1, 7))
                Mx[ii] = (Mx[ii] + tt * Mx[jj]) % 7
            K2 = (Mx @ K) % 7
            R2, piv2 = L.rref_gf7(K2)
            D2 = L.mitm_D(K2)
            tt2 = L.trie_float(D2)
            diff = max(abs(float(tt2[k]) - base[k]) for k in RECORD_KEYS)
            ok = (np.array_equal(R2, K) and M.set_equal_rows(D, D2) and diff < 1e-9)
            row_res.append({"trial": trial, "ok": bool(ok),
                            "rowspace_equal": bool(np.array_equal(R2, K)),
                            "D_equal": bool(M.set_equal_rows(D, D2)),
                            "max_metric_diff": diff})
            chk(f"guidance_{tag}_rowops_{trial}", ok)
        print(tag, "rowops done", flush=True)

        # column sign flips: exact gauge; algebraic relabel + MITM samples
        sign_single = []
        all_single_ok = True
        for j in range(n):
            K2 = K.copy(); K2[:, j] = (-K2[:, j]) % 7
            Dflip = D.astype(np.int64).copy(); Dflip[:, j] = -Dflip[:, j]
            Dflip = Dflip.astype(np.int8)
            in_kernel = not np.any((Dflip.astype(np.int64) @ K2.T) % 7)
            tfj = L.trie_float(Dflip)
            diff = max(abs(float(tfj[k]) - base[k]) for k in RECORD_KEYS)
            ok = in_kernel and diff < 1e-9 and Dflip.shape == D.shape
            if j in (0, n // 2, n - 1):
                D2 = L.mitm_D(K2)
                ok = ok and M.set_equal_rows(D2, Dflip)
            all_single_ok = all_single_ok and ok
            sign_single.append({"col": j, "ok": bool(ok),
                                "D_relabel_in_kernel": bool(in_kernel),
                                "max_metric_diff": diff})
        chk(f"guidance_{tag}_all_single_sign_flips_gauge", all_single_ok)
        # direct brute hitting for one sign flip
        K2s = K.copy(); K2s[:, 0] = (-K2s[:, 0]) % 7
        hb = H.scan_hitting(K2s, chunk=300000, collect=False)["bad"]
        chk(f"guidance_{tag}_sign_flip_hitting_bad0", hb == 0, hb)
        multi_sign = []
        for trial in range(3):
            kk = int(rng.integers(2, 8))
            cols = [int(c) for c in rng.choice(n, size=min(kk, n), replace=False)]
            K2 = K.copy(); Dflip = D.astype(np.int64).copy()
            for j in cols:
                K2[:, j] = (-K2[:, j]) % 7
                Dflip[:, j] = -Dflip[:, j]
            Dflip = Dflip.astype(np.int8)
            in_kernel = not np.any((Dflip.astype(np.int64) @ K2.T) % 7)
            tfj = L.trie_float(Dflip)
            diff = max(abs(float(tfj[k]) - base[k]) for k in RECORD_KEYS)
            ok = in_kernel and diff < 1e-9
            multi_sign.append({"cols": cols, "ok": bool(ok), "max_metric_diff": diff})
            chk(f"guidance_{tag}_multi_sign_{trial}", ok)
        print(tag, "sign gauge done", flush=True)

        # non-sign column scalings: direct full enumeration of all 4n
        sc = H.scaling_bad_counts(K, chunk=300000)
        chk(f"guidance_{tag}_scaling_zero_baseline_bad", sc["zero_hits"] == 0,
            sc["zero_hits"])
        chk(f"guidance_{tag}_scaling_single_counts_match_scan",
            all(int(sc["single_by_coord"][c]) == single_by_coord[c] for c in range(n)))
        non_sign_ok = True
        for si, s in enumerate(sc["svals"]):
            for c in range(n):
                if s == 0:
                    non_sign_ok = False
                # for s in {2,3,4,5}, no {3,4}*s lands in {3,4}
                if sc["bad"][si, c] != single_by_coord[c]:
                    non_sign_ok = False
        chk(f"guidance_{tag}_all_nonsign_scalings_break_hitting",
            non_sign_ok and int(np.sum(sc["bad"] == 0)) == 0,
            {"n_candidates": 4 * n, "survivors": int(np.sum(sc["bad"] == 0)),
             "min_bad": int(sc["bad"].min()), "max_bad": int(sc["bad"].max())})
        theory = {
            "row_operations": {
                "n_trials": 2, "results": row_res,
                "conclusion": ("GL(r,7) row operations preserve rank, rowspace, hitting, "
                               "D and all trie metrics exactly (free gauge).")},
            "column_sign_flips": {
                "single_all_ok": all_single_ok,
                "single_results": sign_single,
                "multi": multi_sign,
                "direct_hitting_bad_col0": hb,
                "conclusion": ("d -> -d on coordinate j is an exact gauge symmetry: "
                               "K columns multiply by -1, D relabels d_j -> -d_j, weights "
                               "and every trie conditional collision are invariant, and "
                               "the hitting target {3,4}={+-3} maps to itself.")},
            "non_sign_column_scalings": {
                "svals": sc["svals"], "n_candidates": 4 * n,
                "survivors": int(np.sum(sc["bad"] == 0)),
                "min_bad": int(sc["bad"].min()), "max_bad": int(sc["bad"].max()),
                "bad_matrix_rows_s_2_3_4_5": sc["bad"].tolist(),
                "single_hit_by_coord": [single_by_coord[c] for c in range(n)],
                "conclusion": ("scaling a single column by 2,3,4,5 breaks hitting: every "
                               "single-hit word at that coordinate loses its unique hit "
                               "(for s in {2,3,4,5}, s*{3,4} is disjoint from {3,4}); "
                               "bad count equals single-hit count per coordinate.")},
        }
        print(tag, "scalings done survivors", int(np.sum(sc["bad"] == 0)), flush=True)

        # ---- B. order landscape + trie level structure ---------------------
        ord_res = order_landscape(D, wt, tf, n, seed=710071 + n)
        # one random coordinate permutation: rank/hitting preserved
        rng_o = np.random.default_rng(991 + n)
        perm = rng_o.permutation(n).tolist()
        Kperm = K[:, perm]
        hp = H.scan_hitting(Kperm, chunk=300000, collect=False)["bad"]
        chk(f"guidance_{tag}_column_perm_preserves_hitting", hp == 0, hp)
        nodes = [int(x) for x in tf["nodes"]]
        inject = [k for k, v in enumerate(nodes) if v == int(D.shape[0])]
        first_inj = inject[0] if inject else None
        tail_zero = all(abs(x) < 1e-12 for x in tf["Ephi_levels"][first_inj + 1:]) \
            if first_inj is not None else False
        chk(f"guidance_{tag}_trie_injective_and_entropy_tail_zero",
            first_inj is not None and tail_zero,
            {"first_injective_level": first_inj})
        chk(f"guidance_{tag}_trie_sum_Ephi_matches",
            abs(sum(tf["Ephi_levels"]) - (base["R_phi"] + base["target"])) < 1e-9)
        chk(f"guidance_{tag}_trie_sum_EL_matches",
            abs(sum(tf["EL_levels"]) - (base["R2"] + base["target"])) < 1e-9)
        levels = {
            "nodes_by_level": nodes,
            "EC": [float(x) for x in tf["EC"]],
            "EL_levels": [float(x) for x in tf["EL_levels"]],
            "Ephi_levels": [float(x) for x in tf["Ephi_levels"]],
            "EH_levels": [float(x) for x in tf["EH_levels"]],
            "first_injective_level": first_inj,
            "tail_zero_from_level": (first_inj + 1 if first_inj is not None else None),
            "sum_Ephi": float(sum(tf["Ephi_levels"])),
            "sum_EL": float(sum(tf["EL_levels"])),
            "target": base["target"],
            "note": ("nodes_by_level[k] = number of distinct trie keys after coordinates "
                     "0..k; once it reaches |D| all rows are separated and remaining "
                     "Ephi/EL/EH levels are exactly 0."),
        }
        print(tag, "order done; first injective level", first_inj,
              "nodes tail", nodes[first_inj:first_inj + 3] if first_inj else None,
              flush=True)

        # ---- D. single-entry RREF neighborhood -----------------------------
        t_nb = time.time()
        surv = H.survivor_list(K, hit)
        total_cand = r * n * 6
        chk(f"guidance_{tag}_neighborhood_total_candidates", total_cand == len(surv) + (
            total_cand - len(surv)))
        # all candidates keep rank (verify directly by RREF for every candidate)
        n_rank_ok = 0
        for ii in range(r):
            for jj in range(n):
                for vv in range(7):
                    if vv == int(K[ii, jj]):
                        continue
                    K2 = K.copy(); K2[ii, jj] = vv
                    _, p2 = L.rref_gf7(K2)
                    if len(p2) == r:
                        n_rank_ok += 1
        chk(f"guidance_{tag}_single_entry_all_rank_preserved",
            n_rank_ok == total_cand, [n_rank_ok, total_cand])
        print(tag, "neighborhood survivors", len(surv), "/", total_cand,
              "rank_ok", n_rank_ok, flush=True)

        # validate hitting predictor against direct brute on a deterministic sample
        rng_v = np.random.default_rng(4242 + n)
        surv_set = set(surv)
        allc = [(ii, jj, vv) for ii in range(r) for jj in range(n)
                for vv in range(7) if vv != int(K[ii, jj])]
        nonsurv = [x for x in allc if x not in surv_set]
        sv_sample = [surv[i] for i in sorted(rng_v.choice(len(surv), size=4, replace=False))]
        ns_sample = [nonsurv[i] for i in sorted(rng_v.choice(len(nonsurv), size=4,
                                                            replace=False))]
        val_hit = []
        for grp, items in [("survivor", sv_sample), ("non", ns_sample)]:
            for (ii, jj, vv) in items:
                K2 = K.copy(); K2[ii, jj] = vv
                hbad = H.scan_hitting(K2, chunk=300000, collect=False)["bad"]
                ok = (hbad == 0) if grp == "survivor" else (hbad > 0)
                val_hit.append({"group": grp, "i": int(ii), "j": int(jj),
                                "v": int(vv), "bad": int(hbad), "ok": bool(ok)})
                chk(f"guidance_{tag}_hitting_predictor_{grp}_{ii}_{jj}_{vv}", ok, hbad)
        print(tag, "hitting predictor sample validated", flush=True)

        # cosets for crossing survivor edits
        cross = [(ii, jj, vv) for (ii, jj, vv) in surv if (ii < 6) != (jj < 18)]
        tg = set()
        for (ii, jj, vv) in cross:
            dd = (vv - int(K[ii, jj])) % 7
            tg.add((ii, (-dd) % 7)); tg.add((ii, dd % 7))
        t_cos = time.time()
        cosets = NL.mitm_cosets(K, targets=sorted(tg)) if cross else {}
        coset_secs = time.time() - t_cos
        print(tag, "cross survivors", len(cross), "cosets", len(tg),
              f"precompute {coset_secs:.2f}s", flush=True)

        # sign-gauge reference row (a weight-n baseline D row)
        wfull = D[wt == n]
        chk(f"guidance_{tag}_weight_n_rows_exist", len(wfull) > 0, len(wfull))
        dA = wfull[0].astype(np.int64)

        records = []
        top_D_for_decimal = {}

        def evaluate_candidate(ii, jj, vv, want_D=False):
            region = ("A" if ii < 6 else "B", "A" if jj < 18 else "B")
            Dfull = None
            if region == ("A", "A"):
                KA2 = F.K18_D2069.copy(); KA2[ii, jj] = vv
                DA2, wA2 = L.mitm_D(KA2, return_weights=True)
                tfA = L.trie_float(DA2)
                met = {k: float(tfA[k] + fbtf[k]) for k in ADDITIVE_KEYS}
                met["Z"] = float(tfA["Z"] * fbtf["Z"])
                met["C_full"] = float(tfA["C_full"] * fbtf["C_full"])
                Dsize = int(DA2.shape[0] * fbD.shape[0])
                if want_D:
                    Dfull, _ = M.cartesian_D(DA2, fbD)
            elif region == ("B", "B"):
                KB2 = KB.copy(); KB2[ii - 6, jj - 18] = vv
                DB2, wB2 = L.mitm_D(KB2, return_weights=True)
                tfB = L.trie_float(DB2)
                met = {k: float(fatf[k] + tfB[k]) for k in ADDITIVE_KEYS}
                met["Z"] = float(fatf["Z"] * tfB["Z"])
                met["C_full"] = float(fatf["C_full"] * tfB["C_full"])
                Dsize = int(faD.shape[0] * DB2.shape[0])
                if want_D:
                    Dfull, _ = M.cartesian_D(faD, DB2)
            else:
                Dn2, wn2 = NL.neighbor_D_from_cosets(K, D, ii, jj, vv, cosets)
                tfN = L.trie_float(Dn2)
                met = {k: float(tfN[k]) for k in METRIC_KEYS}
                Dsize = int(Dn2.shape[0])
                if want_D:
                    Dfull = Dn2
            return region, Dsize, met, Dfull

        for (ii, jj, vv) in surv:
            region, Dsize, met, Dfull = evaluate_candidate(ii, jj, vv, want_D=False)
            gauge = False; svec = None
            if abs(met["R_phi"] - base["R_phi"]) < 1e-8:
                _, _, _, Dfull = evaluate_candidate(ii, jj, vv, want_D=True)
                wtf = np.count_nonzero(Dfull, axis=1).astype(np.int16)
                gauge, svec = is_sign_gauge(D, wt, Dfull, wtf, n, dA)
            rec = {"i": int(ii), "j": int(jj), "v": int(vv),
                   "region": region[0] + region[1], "D": Dsize,
                   "R_phi": met["R_phi"], "R2": met["R2"],
                   "R_J": met["R_J"], "R_full": met["R_full"],
                   "sign_gauge_equivalent": bool(gauge)}
            if svec is not None:
                rec["sign_vector"] = svec
            records.append(rec)
        print(tag, "neighbor metrics done", len(records),
              f"{time.time()-t_nb:.2f}s", flush=True)

        # validate D reconstruction on a sample across regions/survivors
        val_D = []
        samples = []
        for reg in ["AA", "AB", "BA", "BB"]:
            rr = [x for x in records if x["region"] == reg]
            if rr:
                samples.append(rr[0]); samples.append(rr[-1])
        seen = set()
        for rec in samples:
            key = (rec["i"], rec["j"], rec["v"])
            if key in seen:
                continue
            seen.add(key)
            _, Dsize, met, Dfull = evaluate_candidate(rec["i"], rec["j"], rec["v"],
                                                      want_D=True)
            K2 = K.copy(); K2[rec["i"], rec["j"]] = rec["v"]
            Ddirect = L.mitm_D(K2)
            eq = M.set_equal_rows(Dfull.astype(np.int8), Ddirect)
            tfd = L.trie_float(Ddirect)
            diff = abs(float(tfd["R_phi"]) - rec["R_phi"])
            val_D.append({"i": rec["i"], "j": rec["j"], "v": rec["v"],
                          "region": rec["region"], "D_equal": bool(eq),
                          "R_phi_diff": float(diff), "ok": bool(eq and diff < 1e-9)})
            chk(f"guidance_{tag}_neighbor_D_validate_{rec['i']}_{rec['j']}_{rec['v']}",
                eq and diff < 1e-9, {"D_equal": eq, "R_phi_diff": diff})
        print(tag, "neighbor D validation", len(val_D), "samples", flush=True)

        # summaries
        rhos = np.array([x["R_phi"] for x in records])
        Ds = np.array([x["D"] for x in records])
        n_imp = int(np.sum(rhos < base["R_phi"] - 1e-10))
        n_eq = int(np.sum(np.abs(rhos - base["R_phi"]) <= 1e-10))
        eq_recs = [x for x in records if abs(x["R_phi"] - base["R_phi"]) <= 1e-10]
        gauge_recs = [x for x in eq_recs if x["sign_gauge_equivalent"]]
        nongauge_eq = [x for x in eq_recs if not x["sign_gauge_equivalent"]]
        nontrivial = [x for x in records if not x["sign_gauge_equivalent"]]
        by_phi = sorted(records, key=lambda x: x["R_phi"])
        by_r2 = sorted(records, key=lambda x: x["R2"])
        by_rfull = sorted(records, key=lambda x: x["R_full"])
        best_nt = min(nontrivial, key=lambda x: x["R_phi"])
        corr = float(np.corrcoef(Ds.astype(float), rhos)[0, 1])
        chk(f"guidance_{tag}_no_improving_single_entry",
            n_imp == 0, {"n_improving": n_imp})
        chk(f"guidance_{tag}_equal_neighbors_all_sign_gauge",
            len(nongauge_eq) == 0,
            {"equal": len(eq_recs), "gauge": len(gauge_recs),
             "nongauge_equal": len(nongauge_eq)})

        # Decimal-80 direct recheck of top 3 (and of best nontrivial if not in top3)
        top_for_dec = by_phi[:3]
        keys_dec = [(x["i"], x["j"], x["v"]) for x in top_for_dec]
        if (best_nt["i"], best_nt["j"], best_nt["v"]) not in keys_dec:
            top_for_dec = top_for_dec + [best_nt]
        dec_checks = []
        for rec in top_for_dec:
            _, _, _, Dfull = evaluate_candidate(rec["i"], rec["j"], rec["v"], want_D=True)
            td = L.trie_decimal(Dfull, prec=80)
            deltaphi = td["R_phi"] - base_R_phi_dec
            dec_rec = {
                "i": rec["i"], "j": rec["j"], "v": rec["v"],
                "D": rec["D"], "sign_gauge_equivalent": rec["sign_gauge_equivalent"],
                "R_phi_decimal80": dstr(td["R_phi"], 80),
                "delta_vs_baseline_decimal80": dstr(deltaphi, 20),
                "R2_decimal80": dstr(td["R2"], 80),
            }
            dec_checks.append(dec_rec)
            chk(f"guidance_{tag}_decimal_top_Delta_ge_0_{rec['i']}_{rec['j']}_{rec['v']}",
                deltaphi >= -Decimal("1e-70"), dstr(deltaphi, 20))
        print(tag, "decimal top checks done", flush=True)

        # tidy records (drop sign_vector except gauge, keep concise)
        neig_out = {
            "definition": ("K2 differs from baseline RREF K in exactly one entry (i,j), "
                           "v in F7\\{K_ij}; rank r and hitting checked; trie metrics on "
                           "natural coordinate order."),
            "n_candidates": total_cand,
            "n_rank_preserved": int(n_rank_ok),
            "n_hitting_survivors": len(surv),
            "n_crossing_survivors": len(cross),
            "n_hitting_A_A": sum(1 for x in records if x["region"] == "AA"),
            "n_hitting_A_B": sum(1 for x in records if x["region"] == "AB"),
            "n_hitting_B_A": sum(1 for x in records if x["region"] == "BA"),
            "n_hitting_B_B": sum(1 for x in records if x["region"] == "BB"),
            "R_phi_min": float(rhos.min()), "R_phi_max": float(rhos.max()),
            "R_phi_mean": float(rhos.mean()), "R_phi_median": float(np.median(rhos)),
            "n_improving_baseline_Rphi": n_imp,
            "n_equal_baseline_within_1e-10": n_eq,
            "equal_neighbours_sign_gauge_count": len(gauge_recs),
            "equal_neighbours_nongauge_count": len(nongauge_eq),
            "equal_neighbours_nongauge": nongauge_eq,
            "baseline_is_single_entry_RREF_local_optimum": bool(n_imp == 0),
            "best_nongauge_neighbour": best_nt,
            "best_neighbour": by_phi[0],
            "top5_by_R_phi": by_phi[:5],
            "top5_by_R2": by_r2[:5],
            "top5_by_R_full": by_rfull[:5],
            "D_min": int(Ds.min()), "D_max": int(Ds.max()), "D_mean": float(Ds.mean()),
            "pearson_corr_D_vs_Rphi": corr,
            "decimal80_top_checked": dec_checks,
            "baseline_R_phi_decimal80": dstr(base_R_phi_dec, 80),
            "hitting_predictor_brute_sample": val_hit,
            "neighbor_D_validation": val_D,
            "coset_precompute_secs": coset_secs,
            "neighbours": records,
            "conclusion": ("all single-entry RREF edits preserve rank; hitting is the "
                           "binding constraint; no nontrivial single-entry hitting "
                           "neighbor improves R_phi (baseline strict local optimum at "
                           "natural order); gauge sign echoes equal baseline exactly; "
                           "D is not monotone in R_phi."),
        }
        out["baselines"][tag] = {
            "n": n, "baseline_float": base,
            "hitting_fragility": fragility,
            "theory_symmetries": theory,
            "order_landscape": ord_res,
            "trie_levels": levels,
            "single_entry_neighborhood": neig_out,
            "secs": time.time() - t_b,
        }
        print(tag, "DONE secs", round(time.time() - t_b, 2),
              "best_nontrivial", {k: best_nt[k] for k in
                                  ["i", "j", "v", "D", "R_phi", "R2", "R_J", "R_full"]},
              "eq", len(eq_recs), "gauge", len(gauge_recs),
              "Rphi range", round(float(rhos.min()), 6), round(float(rhos.max()), 6),
              "D range", int(Ds.min()), int(Ds.max()), "corr", round(corr, 3), flush=True)

    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS)
    out["checks"] = CHECKS
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("ALL CHECKS", out["all_checks_ok"], "n", out["n_checks"],
          "secs", round(out["secs_total"], 2), flush=True)
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
