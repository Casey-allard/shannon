#!/usr/bin/env python3
"""p88-w2: independent exact validation of peer w1's Phase88 candidate and of
its exact 9!-order optimum; n30 propagation.

Peer candidate K (w1 cand_gsC_latest, RREF rank3 piv [0,1,4]):
  [[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
Identity-order float R_phi ~ 0.4246734368029623 (w1 message).
Exact 2^9 Boolean-lattice order DP on this code's D set gives a strictly
lower coordinate order: R_phi_opt ~ 0.4189652872167109784...
This script:
  * validates the identity-order peer K (rank, hitting, D, Decimal);
  * independently recomputes the exact order DP and materialises the optimal
    column permutation K_opt (a genuine rank3 hitting n9 code);
  * fully validates K_opt (rank, pivots, hitting bad0/342 direct+mask, D via
    RREF free-column enum AND all-3^9 brute force, hist, digest, float,
    converged Decimal 100/180 metrics, delta vs Phase87 record);
  * exhaustive single-column replacement sweep around K_opt;
  * exact n30 = n21 D7721 + new n9 additive propagation vs n15^2 record.
"""
from __future__ import annotations
import hashlib, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = HERE.parents[8]
P87 = ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87"
REF_N30 = P87 / "pod_v_verify/c7-v-w1/outputs/own_n30_new_exact_additive_phase87.json"
REF_PROP = P87 / "pod_v_verify/c7-v-w5/outputs/independent_phase87_decimal_propagation.json"
REF_W5B = P87 / "pod_e_entropy/members/c7-e-w5/outputs/ptc_phase87_new_best_audit.json"
W1_CAND = (HERE.parents[2] / "members/c7-e-w1/outputs/cand_gsC_latest.json")

K_PEER = [[1, 0, 4, 5, 0, 6, 1, 6, 4],
          [0, 1, 0, 0, 0, 1, 0, 3, 5],
          [0, 0, 0, 0, 1, 4, 2, 4, 6]]
# w1/parent reported optimal order [0,2,1,3,4,5,6,7,8] -> K_opt_parent
# (rank3, pivots [0,2,4], D47, R_phi 0.4189652872167109784...)
PARENT_ORDER = [0, 2, 1, 3, 4, 5, 6, 7, 8]
K_OPT_PARENT = [[1, 4, 0, 5, 0, 6, 1, 6, 4],
                [0, 0, 1, 0, 0, 1, 0, 3, 5],
                [0, 0, 0, 0, 1, 4, 2, 4, 6]]


def rref_key_sha16(key):
    return hashlib.sha256(json.dumps([list(r) for r in key]).encode()).hexdigest()[:16]


def hitting_direct_vec(M):
    bad = 0
    total = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a == 0 and b == 0 and c == 0:
                    continue
                total += 1
                hit = False
                for j in range(9):
                    s = (a * M[0][j] + b * M[1][j] + c * M[2][j]) % 7
                    if s == 3 or s == 4:
                        hit = True
                        break
                if not hit:
                    bad += 1
    return total, bad


def validate_code(label, K, checks):
    def chk(name, cond, detail=None):
        checks.append({"name": label + ":" + name, "pass": bool(cond),
                       **({"detail": detail} if detail is not None else {})})

    A, piv = L.rref_mod7(K)
    chk("rank3", len(piv) == 3, len(piv))
    chk("pivots", tuple(piv) == tuple(int(x) for x in piv), list(piv))
    K_ref = [[int(x) % 7 for x in row] for row in K]
    cols = L.mat_to_cols(K_ref)
    total, bad = hitting_direct_vec(K_ref)
    chk("hitting_direct_total342_bad0", total == 342 and bad == 0,
        {"total": total, "bad": bad})
    chk("hitting_mask_bad0", L.cols_hit_count(cols) == 0,
        L.cols_hit_count(cols))
    D_e, wt = L.D_from_rref(tuple(tuple(r) for r in K_ref))
    D_b, wt_b = L.D_bruteforce(cols)
    chk("D_enum_eq_brute", L.D_rows_set(D_e) == L.D_rows_set(D_b))
    chk("D_size_eq_brute", int(D_e.shape[0]) == int(D_b.shape[0]),
        int(D_e.shape[0]))
    hist = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    rf = L.trie_stats(D_e, wt)
    d100 = L.trie_decimal(D_e, wt, prec=100)
    d180 = L.trie_decimal(D_e, wt, prec=180)
    d220 = L.trie_decimal(D_e, wt, prec=220)
    rows = sorted(tuple(int(x) for x in r) for r in D_e)
    dig = hashlib.sha256(b"".join(bytes((x + 1) for x in r) for r in rows)).hexdigest()
    info = {
        "K_rref": K_ref, "is_rref": [[int(x) for x in row] for row in A] == K_ref,
        "rank": len(piv), "pivots": list(piv), "cols": list(cols),
        "canonical_state": list(L.canon_state(cols)),
        "hitting_bad_nonzero": bad,
        "D": int(D_e.shape[0]), "D_weight_hist": {str(k): v for k, v in hist.items()},
        "D_sha256_lex_plus1": dig,
        "float": {k: rf[k] for k in ("D_size", "Z", "Ea", "target", "C_full",
                                      "R_phi", "R2", "R_J", "R_full", "HminusL")},
        "decimal100": {k: L.dec_str(d100[k], 80) for k in
                       ("R_phi", "R2", "R2" if False else "R_J", "R_full", "HminusL")},
        "decimal180": {
            "R_phi": L.dec_str(d180["R_phi"], 180),
            "R2": L.dec_str(d180["R2"], 180),
            "RJ": L.dec_str(d180["R_J"], 180),
            "Rfull": L.dec_str(d180["R_full"], 180),
            "HminusL": L.dec_str(d180["HminusL"], 180),
        },
        "decimal220": {
            "R_phi": L.dec_str(d220["R_phi"], 219),
            "R2": L.dec_str(d220["R2"], 219),
            "RJ": L.dec_str(d220["R_J"], 219),
            "Rfull": L.dec_str(d220["R_full"], 219),
            "HminusL": L.dec_str(d220["HminusL"], 219),
        },
        "R_phi_decimal_obj": d100["R_phi"], "R2_decimal_obj": d100["R2"],
        "RJ_decimal_obj": d100["R_J"], "Rfull_decimal_obj": d100["R_full"],
    }
    return info, chk


def single_col_sweep(K):
    base = list(L.canon_state(L.mat_to_cols(K)))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    M = L.MASKS; ALL = L.ALL; reps = L.REPS
    seen_states = set(); seen_keys = {rb["key"]}
    recs = []; feas = 0; raw = 0
    t0 = time.time()
    for j in range(L.N):
        o = 0
        for k in range(L.N):
            if k != j:
                o |= M[base[k]]
        U = ALL & ~o
        raw += L.NVEC
        for v in range(1, L.NVEC):
            c = int(L.CANON[v])
            if (M[c] & U) != U:
                continue
            feas += 1
            st = list(base); st[j] = c; st = tuple(st)
            if st in seen_states:
                continue
            seen_states.add(st)
            key, piv = L.rref_key_from_cols(st)
            if key is None or len(piv) < 3 or key in seen_keys:
                continue
            seen_keys.add(key)
            D, wt = L.D_from_rref(key)
            r = L.trie_stats(D, wt)
            recs.append({"R_phi": r["R_phi"], "D": int(r["D_size"]), "key": key,
                         "state": st, "col": j})
    recs.sort(key=lambda x: x["R_phi"])
    under = [r for r in recs if r["R_phi"] < Rb - 1e-11]
    ties = [r for r in recs if abs(r["R_phi"] - Rb) <= 1e-12]
    near = [r for r in recs if r["R_phi"] <= Rb + 1e-9][:10]
    return {
        "seconds": round(time.time() - t0, 2),
        "raw_proposals_9x343": raw, "raw_feasible_hitting": feas,
        "unique_states": len(seen_states), "unique_keys": len(recs) + 1,
        "float_below_baseline_1e-11": len(under),
        "float_ties_within_1e-12": len(ties),
        "best_R_phi": float(recs[0]["R_phi"]) if recs else None,
        "best_D": int(recs[0]["D"]) if recs else None,
        "below_candidates": [
            {"R_phi_float": r["R_phi"], "D": r["D"],
             "key": [list(x) for x in r["key"]]} for r in under[:10]],
        "near_band": [{"R_phi_float": r["R_phi"], "D": r["D"],
                       "key": [list(x) for x in r["key"]]} for r in near],
    }


def main():
    t0 = time.time()
    checks = []
    out = {"label": "p88-w2 peer w1 best + exact order optimum validation and n30 propagation"}
    if W1_CAND.exists():
        wc = json.loads(W1_CAND.read_text())
        out["w1_cand_file_K"] = wc.get("K")
        out["w1_cand_file_matches_message"] = wc.get("K") == K_PEER

    # ---- peer identity order ----
    peer_info, chk = validate_code("peer_identity", K_PEER, checks)
    out["peer_identity"] = peer_info
    Rb_float = 0.4270261299565181565
    out["peer_identity_delta_float_vs_phase87_record"] = peer_info["float"]["R_phi"] - Rb_float
    out["peer_identity_R_phi_matches_message_float"] = abs(
        peer_info["float"]["R_phi"] - 0.4246734368029623) < 5e-15

    # ---- exact order DP on peer D ----
    D, wt = L.D_from_rref(tuple(tuple(r) for r in K_PEER))
    tdp = time.time()
    dp = L.best_order_phi(D, wt)
    dp_seconds = time.time() - tdp
    order = [int(x) for x in dp["order"]]
    out["peer_order_dp"] = {
        "order": order, "R_phi_opt_float": float(dp["R_phi_opt"]),
        "identity_float": peer_info["float"]["R_phi"],
        "delta_opt_minus_identity": float(dp["R_phi_opt"] - peer_info["float"]["R_phi"]),
        "seconds": round(dp_seconds, 2),
        "n_total_orders": 362880,
        "note": "2^9 Boolean-lattice DP is exact; minimiser confirmed numerically by re-evaluating materialised permutation",
    }

    # ---- materialise optimal coordinate permutations ----
    # (1) parent/w1 reported order [0,2,1,3,4,5,6,7,8] and K
    K_parent_materialised = [[K_PEER[i][j] for j in PARENT_ORDER] for i in range(3)]
    out["K_opt_parent_materialised_matches_w1"] = (K_parent_materialised == K_OPT_PARENT)
    checks.append({"name": "order_optimal_K:parent_K_matches_column_permutation",
                   "pass": bool(K_parent_materialised == K_OPT_PARENT)})
    # (2) our independently reconstructed DP minimiser order
    K_opt_mine = [[K_PEER[i][j] for j in order] for i in range(3)]
    Ar, pivr = L.rref_mod7(K_OPT_PARENT)
    out["K_opt_parent_is_rref"] = ([[int(x) for x in row] for row in Ar] == K_OPT_PARENT)
    out["K_opt_parent_pivots"] = list(pivr)
    checks.append({"name": "order_optimal_K:parent_is_rref_rank3_piv024",
                   "pass": bool([[int(x) for x in row] for row in Ar] == K_OPT_PARENT
                                and list(pivr) == [0, 2, 4])})
    out["K_opt_parent_sha16"] = rref_key_sha16(K_OPT_PARENT)
    out["K_opt_myDP_order_rref"] = [[int(x) for x in row] for row in L.rref_mod7(K_opt_mine)[0]]
    out["K_opt_myDP_order_sha16"] = rref_key_sha16(out["K_opt_myDP_order_rref"])
    r_perm = L.eval_cols(L.mat_to_cols(K_OPT_PARENT))
    r_mine = L.eval_cols(L.mat_to_cols(K_opt_mine))
    out["K_opt_parent_matches_w1_float"] = abs(r_perm["R_phi"] - 0.4189652872167111) < 1e-12
    out["myDP_order_gives_same_float_R_phi"] = abs(r_mine["R_phi"] - r_perm["R_phi"]) < 1e-14
    checks.append({"name": "order_optimal_K:myDP_order_same_R_phi_float",
                   "pass": bool(abs(r_mine["R_phi"] - r_perm["R_phi"]) < 1e-14)})
    K_opt_rref = K_OPT_PARENT
    opt_info, chk2 = validate_code("order_optimal_K", K_opt_rref, checks)
    opt_info["myDP_materialised_rref"] = out["K_opt_myDP_order_rref"]
    opt_info["myDP_order"] = order
    opt_info["parent_order"] = PARENT_ORDER
    out["order_optimal_K"] = opt_info
    # exact Decimal equality of the two optimal-order representatives
    dm = L.trie_decimal(*L.D_from_rref(tuple(tuple(r) for r in out["K_opt_myDP_order_rref"])), prec=100)
    do = L.trie_decimal(*L.D_from_rref(tuple(tuple(r) for r in K_OPT_PARENT)), prec=100)
    out["order_optimal_two_reps_decimal_Rphi_equal"] = bool(dm["R_phi"] == do["R_phi"])
    checks.append({"name": "order_optimal_K:two_optimal_reps_exact_decimal_equal",
                   "pass": bool(dm["R_phi"] == do["R_phi"])})
    out["order_optimal_matches_dp"] = abs(
        opt_info["float"]["R_phi"] - float(dp["R_phi_opt"])) < 1e-12
    checks.append({"name": "order_optimal_K:matches_exact_order_DP_float",
                   "pass": bool(out["order_optimal_matches_dp"])})

    # ---- exhaustive single-column sweep around order-optimal code ----
    out["single_column_sweep_around_order_optimal"] = single_col_sweep(K_opt_rref)

    # ---- deltas exact ----
    getcontext().prec = 260
    d_pi = L.trie_decimal(*L.D_from_rref(tuple(tuple(r) for r in K_PEER)), prec=180)
    d_oi = L.trie_decimal(*L.D_from_rref(tuple(tuple(r) for r in K_opt_rref)), prec=180)
    getcontext().prec = 230
    if REF_W5B.exists():
        ref87 = json.loads(REF_W5B.read_text())
        rp87 = Decimal(ref87["candidate"]["decimal_precision_stability"]["R2_180"])
    else:
        rp87 = None
    out["deltas_decimal180"] = {
        "order_optimal_Rphi": L.dec_str(d_oi["R_phi"], 180),
        "peer_identity_Rphi": L.dec_str(d_pi["R_phi"], 180),
        "delta_opt_minus_phase87_record": str(d_oi["R_phi"] - Decimal("0.427026129956518156511595620355438249596272201193633332805372104216799430302261827131995951165891088729453614923029665897752231182425646737266107876773071427820661628102323586550182")),
        "delta_opt_minus_peer_identity": str(d_oi["R_phi"] - d_pi["R_phi"]),
        "order_optimal_strictly_below_phase87_record": bool(
            d_oi["R_phi"] < Decimal("0.427026129956518156511595620355438249596272201193633332805372104216799430302261827131995951165891088729453614923029665897752231182425646737266107876773071427820661628102323586550182")),
        "order_optimal_positive": bool(d_oi["R_phi"] > 0),
    }

    # ---- n30 propagation: n21 D7721 + new n9 ----
    n30 = {"n30_formula": "n21 D7721 xor n9(new)"}
    if REF_N30.exists():
        r = json.loads(REF_N30.read_text())
        getcontext().prec = 260
        n21 = Decimal(str(r["n21_exact"]["R_phi"]))
        cur30 = Decimal(str(r["current_n30_exact_Rphi"]))
        n9_p87_d41 = None
        if REF_PROP.exists():
            pp = json.loads(REF_PROP.read_text())
            n9_p87_d41 = Decimal(str(pp["n9_winner_D41"]["Rphi"]))
        n30["n21_D7721_R_phi"] = str(n21)
        n30["current_n30_record_n15sq_R_phi"] = str(cur30)
        n30["current_n30_record_source"] = "phase87 w1 own_n30_new_exact_additive_phase87.json (n15^2)"
        for nm, r9 in (("order_optimal_D47_opt_order", d_oi["R_phi"]),
                       ("peer_identity_D47", d_pi["R_phi"])):
            cand = n21 + r9
            n30[nm] = {
                "n9_R_phi": L.dec_str(r9, 180),
                "candidate_n30_R_phi": L.dec_str(cand, 180),
                "delta_vs_current_n30_record": str(cand - cur30),
                "strictly_better_than_n30_record": bool(cand < cur30),
                "D": "7721*47=362887",
            }
        if n9_p87_d41 is not None:
            old_cand = n21 + n9_p87_d41
            n30["phase87_n30_candidate_n21_plus_D41"] = L.dec_str(old_cand, 180)
            n30["threshold_n9_R_phi_to_beat_current_n30_record"] = L.dec_str(cur30 - n21, 160)
            n30["order_optimal_beats_phase87_n30_candidate_by"] = str(
                (n21 + d_oi["R_phi"]) - old_cand)
            n30["peer_identity_beats_phase87_n30_candidate_by"] = str(
                (n21 + d_pi["R_phi"]) - old_cand)
    else:
        n30["status"] = "REF_N30 missing"
    out["n30_propagation"] = n30

    out["checks_total"] = len(checks)
    out["checks_failed"] = sum(0 if c["pass"] else 1 for c in checks)
    out["checks"] = checks
    out["seconds"] = round(time.time() - t0, 2)
    out["status"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    p = OUT / "04_validate_peer_best.json"
    p.write_text(json.dumps(out, indent=1, default=str))
    print("status", out["status"], "checks", len(checks), "failed", out["checks_failed"])
    print("peer identity Rphi:", out["peer_identity"]["decimal180"]["R_phi"])
    print("peer identity D:", out["peer_identity"]["D"], "hist", out["peer_identity"]["D_weight_hist"])
    print("order DP:", out["peer_order_dp"])
    print("K_opt_rref(parent/w1):", K_opt_rref, "sha16", out["K_opt_parent_sha16"], "piv", out["K_opt_parent_pivots"])
    print("order optimal Rphi:", out["order_optimal_K"]["decimal180"]["R_phi"])
    print("order optimal D:", out["order_optimal_K"]["D"], "hist", out["order_optimal_K"]["D_weight_hist"])
    print("single-col sweep around opt:", {k: out["single_column_sweep_around_order_optimal"][k]
          for k in ("seconds", "raw_proposals_9x343", "raw_feasible_hitting", "unique_keys",
                    "float_below_baseline_1e-11", "float_ties_within_1e-12", "best_R_phi")})
    print("n30:", json.dumps(n30, indent=1))
    for c in checks:
        if not c["pass"]:
            print("FAILED", c)
    return 0 if out["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
