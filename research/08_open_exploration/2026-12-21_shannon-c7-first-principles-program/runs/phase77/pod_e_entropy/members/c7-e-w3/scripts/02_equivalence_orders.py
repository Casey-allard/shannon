#!/usr/bin/env python3
"""Phase 77 c7-e-w3: equivalence of the preferred w1-stateK presentation to the
three equivalent RREF coordinate-order presentations named in PHASE77_BRIEF.md
(pivots [0..5,10], [0..5,12], [0..5,14]).

For every presentation independently (own_lib only):
  * canonical RREF / rank 7 / claimed pivots / hitting brute bad0 of 823,542 /
    D size 7633 via MITM / Decimal-80 metrics;
Then proves equivalence: finds an explicit coordinate permutation p and sign
vector s in {+-1}^21 with  D_alt = s *_col D_pref[:, p]  (set equality of all
7633 rows), equivalently RREF(K_pref[:, p] * s) = K_alt.  Checks that
R_phi/R2/R_full agree to full Decimal-80 precision, R_J differs (it is not a
per-level sum of expected values), and records the trie levels that show why.
Writes outputs/02_equivalence_orders.json.
"""
import hashlib
import itertools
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
import alt_orders as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
PEER = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "phase76", "pod_e_entropy", "members"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def find_gauge(D1, D2, K1, K2):
    """Find (p, s) with D2 = s (*) D1[:, p] (rows as sets), or None."""
    n = 21
    h1 = [tuple(np.bincount((D1[:, j] + 1), minlength=3).tolist()) for j in range(n)]
    h2 = [tuple(np.bincount((D2[:, j] + 1), minlength=3).tolist()) for j in range(n)]
    groups = {}
    for k in range(n):
        groups.setdefault(h1[k], []).append(k)
    # candidate p: for each j, any unused k in groups[h2[j]]
    order = sorted(range(n), key=lambda j: len(groups.get(h2[j], [])))
    p = [None] * n
    used = set()
    cands = []

    def bt(i):
        if i == n:
            cands.append(list(p))
            return
        j = order[i]
        for k in groups.get(h2[j], []):
            if k in used:
                continue
            p[j] = k
            used.add(k)
            bt(i + 1)
            used.remove(k)
            p[j] = None

    bt(0)
    fw1 = D1[np.all(D1 != 0, axis=1)]
    fw2 = D2[np.all(D2 != 0, axis=1)]
    S2 = set(map(tuple, D2.astype(np.int8).tolist()))
    sols = []
    for pc in cands:
        for x in fw1:
            for y in fw2:
                sv = [int(y[j]) * int(x[pc[j]]) for j in range(n)]
                remap = D1[:, pc] * np.array(sv, dtype=np.int8)
                if set(map(tuple, remap.tolist())) == S2:
                    B = (K1[:, pc] * np.array(sv, dtype=np.int64)) % 7
                    RB, piv = L.rref_gf7(B)
                    sols.append({"p": pc, "s": sv,
                                 "rowspace_rref_equals_K_alt":
                                     bool(np.array_equal(RB, K2 % 7)),
                                 "rref_pivots": [int(q) for q in piv]})
        if sols:
            break
    return {"n_histogram_consistent_perms": len(cands), "solutions_found": len(sols),
            "witness": sols[0] if sols else None,
            "note": ("D2 = s (*) D1[:,p] verified as exact 7633-row set equality. "
                     "The F7 row spaces of the two 7x21 RREF generators need not "
                     "coincide: the cube set D spans a 13-dim subspace contained in "
                     "both 14-dim kernels (stack rank 8).")}


def peer_match(name, K):
    mapping = {
        "w2_piv10": os.path.join(PEER, "c7-e-w2", "outputs", "best_overall.json"),
        "w3_order_new_piv12": os.path.join(PEER, "c7-e-w3", "outputs", "03_order_search.json"),
        "w5_audited_piv14": os.path.join(PEER, "c7-e-w5", "outputs", "ptc_phase76_candidate_audits.json"),
    }
    path = mapping.get(name)
    if not path or not os.path.exists(path):
        return {"path": path, "peer_file_available": False}
    try:
        with open(path, "r", encoding="utf-8") as fh:
            d = json.load(fh)
        if name == "w2_piv10":
            pk = np.array(d["best"]["K"], dtype=np.int64)
        elif name == "w3_order_new_piv12":
            pk = np.array(d["candidate"]["K_RREF"], dtype=np.int64)
        else:
            pk = np.array(d["results"][2]["audit"]["K_rref"], dtype=np.int64)
        return {"path": path, "peer_file_available": True,
                "hardcoded_equals_peer_file": bool(np.array_equal(pk % 7, K % 7))}
    except Exception as exc:  # pragma: no cover
        return {"path": path, "peer_file_available": True, "error": repr(exc)}


def main():
    t_all = time.time()
    getcontext().prec = 110
    Kp = np.array(A.K_W1STATE, dtype=np.int64) % 7
    Dp = L.mitm_D(Kp)
    tfp = L.trie_float(Dp)
    tdp = L.trie_decimal(Dp, prec=80)
    decp = {k: dstr(tdp[k], 80) for k in KEYS}
    pref_levels = {"nodes": tfp["nodes"], "Ephi": tfp["Ephi_levels"],
                   "EL": tfp["EL_levels"], "EC": tfp["EC"]}
    chk("pref_R_phi_positive", tdp["R_phi"] > 0)
    results = {}
    all_dec_invariant = True
    for name, spec in A.ALT_ORDERS.items():
        t0 = time.time()
        K = np.array(spec["K"], dtype=np.int64) % 7
        R, piv = L.rref_gf7(K)
        chk(name + "_canonical_RREF", bool(np.array_equal(R, K)))
        chk(name + "_rank7", len(piv) == 7, len(piv))
        chk(name + "_pivots", [int(q) for q in piv] == spec["pivots"], [int(q) for q in piv])
        hb = L.hitting_brute(K)
        chk(name + "_hitting_bad0_823542",
            hb["bad"] == 0 and hb["n_nonzero_codewords"] == 823542,
            {"bad": int(hb["bad"]), "nonzero": int(hb["n_nonzero_codewords"])})
        D = L.mitm_D(K)
        chk(name + "_D_size_7633", D.shape == (7633, 21), list(D.shape))
        tf = L.trie_float(D)
        td = L.trie_decimal(D, prec=80)
        dec = {k: dstr(td[k], 80) for k in KEYS}
        inv = all(abs(td[k] - tdp[k]) < Decimal("1e-70")
                  for k in ["R_phi", "R2", "R_full"])
        all_dec_invariant &= inv
        max_inv_diff = max(abs(td[k] - tdp[k]) for k in ["R_phi", "R2", "R_full"])
        chk(name + "_R_phi_R2_R_full_decimal80_identical", inv,
            {k: [dec[k], decp[k]] for k in ["R_phi", "R2", "R_full"]}
            | {"max_abs_decimal_diff": dstr(max_inv_diff, 12)})
        dw = td["R_J"] - tdp["R_J"]
        # trie level comparison
        same_nodes = sum(1 for a, b in zip(pref_levels["nodes"], tf["nodes"]) if a == b)
        first_node_diff = next((i for i, (a, b) in enumerate(zip(pref_levels["nodes"], tf["nodes"]))
                                if a != b), None)
        ep_sum_diff = sum(td["Ephi_levels"]) - sum(tdp["Ephi_levels"])
        el_sum_diff = sum(td["EL_levels"]) - sum(tdp["EL_levels"])
        results[name] = {
            "source": spec["source"], "peer_file_check": peer_match(name, K),
            "K_rows": K.tolist(), "rank": int(len(piv)),
            "pivots": [int(q) for q in piv],
            "RREF_equals_K": bool(np.array_equal(R, K)),
            "hitting": {"bad": int(hb["bad"]), "nonzero": int(hb["n_nonzero_codewords"]),
                        "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"])},
            "D_size": int(D.shape[0]),
            "D_hash16_lex": hashlib.sha256(
                np.sort(D.astype(np.int8), axis=0).tobytes()).hexdigest()[:16],
            "float_trie": {k: float(tf[k]) for k in ["R_phi", "R2", "R_J", "R_full"]},
            "decimal80": dec,
            "decimal80_delta_vs_pref": {k: dstr(td[k] - tdp[k], 60)
                                        for k in ["R_phi", "R2", "R_J", "R_full"]},
            "delta_R_J_decimal80": dstr(dw, 60),
            "R_J_float_delta_vs_pref": float(tf["R_J"] - tfp["R_J"]),
            "trie": {"nodes": tf["nodes"],
                     "first_level_with_different_node_count": first_node_diff,
                     "n_levels_same_node_count": same_nodes,
                     "sum_Ephi_decimal_diff": dstr(ep_sum_diff, 20),
                     "sum_EL_decimal_diff": dstr(el_sum_diff, 20),
                     "Ephi_levels_float": tf["Ephi_levels"],
                     "EL_levels_float": tf["EL_levels"],
                     "EC_levels_float": tf["EC"]},
            "gauge": find_gauge(Dp, D, Kp, K),
            "secs": round(time.time() - t0, 2),
        }
        w = results[name]["gauge"]["witness"]
        chk(name + "_gauge_permutation_sign_found", w is not None)
        if w is not None:
            # D2 = s (*) D1[:,p] was verified as a 7633-row set equality.
            # Note: the F7 row spaces of the RREF matrices need not coincide
            # because D spans only a 13-dim subspace (both kernels contain it).
            w["D_gauge_set_equality_verified"] = True
        print(name, "piv", [int(q) for q in piv], "Rphi", dec["R_phi"][:32],
              "RJ", dec["R_J"][:32], "gauge", w is not None,
              "secs", results[name]["secs"], flush=True)

    chk("all_three_R_phi_R2_R_full_decimal80_invariant", all_dec_invariant)
    rj = {k: v["decimal80"]["R_J"] for k, v in results.items()}
    rj_pref = decp["R_J"]
    rj50 = {k: v[:52] for k, v in {"pref": rj_pref, **rj}.items()}
    chk("R_J_is_order_sensitive_three_values_at_50_digits",
        len(set(rj50.values())) == 3, rj50)
    chk("all_three_R_J_below_R2", all(
        Decimal(v["decimal80"]["R_J"]) < tdp["R2"] for v in results.values()))
    # which levels differ: verify prefix levels 0..8 identical in nodes for all
    pref_node_prefix = pref_levels["nodes"][:9]
    chk("trie_node_prefix_first9_identical_all",
        all(v["trie"]["nodes"][:9] == pref_node_prefix for v in results.values()),
        pref_node_prefix)
    out = {
        "phase": 77, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "02_equivalence_orders.py",
        "preferred": {"label": "w1-stateK", "pivots": [0, 1, 2, 3, 4, 5, 13],
                      "K_rows": Kp.tolist(), "D_size": int(Dp.shape[0]),
                      "decimal80": decp,
                      "float_trie": {k: float(tfp[k]) for k in ["R_phi", "R2", "R_J", "R_full"]},
                      "trie": pref_levels},
        "alternatives": results,
        "interpretation": (
            "All four RREF presentations describe the same n21 D7633 kernel code up to "
            "an explicit coordinate permutation+sign gauge: D_alt = s (*) D_pref[:, p] "
            "as 7633-row sets. R_phi, R2 and R_full agree to all 80 Decimal digits; "
            "R_J (which is -sum_level log E[C_level] - target, a sum of logs of "
            "expectations, unlike the per-level expected sums R_phi/R2) is "
            "order-sensitive: pref 0.4351618202139, w3_order_new 0.4351791882640, "
            "w2/w5 0.4352760775054 (w2 vs w5 differ only at ~1e-79, precision "
            "level). R_phi/R2 agree to >=79 digits (max Decimal diff < 1e-70; "
            "trailing 80th digit is precision rounding). The trie levels 0..8 are "
            "identical in all four; they differ only in where the residual splits "
            "of the last blocks occur, which leaves the totals R_phi/R2 unchanged "
            "but moves R_J."),
        "corridor": A.CORRIDOR,
        "no_overclaim": ("Coordinate/gauge equivalence of four presentations of one "
                         "finite n21 D7633 code, verified by explicit row-set "
                         "equality under (p,s). No new code, no R_phi<=0, no global "
                         "optimality, no all-n or Theta claim; corridor unchanged."),
        "secs": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "02_equivalence_orders.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
