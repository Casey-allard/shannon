#!/usr/bin/env python3
"""Phase 69 c7-e-w3: exact invariance theory, product/interleaving theorem,
and coordinate-order landscape around the n15 D563 / n18 D1689 records.

Float trie values are used for the large order sweeps; exact values are in
01_verify_records.json (Decimal-80).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
P = 7
rng = np.random.default_rng(69)

K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
], dtype=np.int64)
KLINE = np.array([[1, 2, 3]], dtype=np.int64)
K18 = L.block_diag_product(K15, KLINE)

checks = []


def chk(name, cond, detail=None):
    checks.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL:", name, detail, flush=True)
    return bool(cond)


def key(K):
    return L.rref_key(K)


def metrics(D, order=None):
    t = L.trie_float(D, order=order)
    return {k: t[k] for k in ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J",
                              "R_full", "HminusL")}


M_KEYS = ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")


def maxdiff(a, b, keys=M_KEYS):
    return max(abs(float(a[k]) - float(b[k])) for k in keys)


def random_invertible_U(r, steps=25):
    U = np.eye(r, dtype=np.int64)
    for _ in range(steps):
        op = int(rng.integers(0, 3))
        i, j = rng.choice(r, size=2, replace=False)
        if op == 0:
            U[i] = (U[i] + int(rng.integers(1, 6)) * U[j]) % P
        elif op == 1:
            U[i] = (int(rng.integers(1, 6)) * U[i]) % P
        else:
            U[[i, j]] = U[[j, i]]
    assert L.rank_gf7(U) == r
    return U


def order_search(tag, D, n_random, n_sa_restarts=8, n_sa_steps=300):
    n = D.shape[1]
    base = metrics(D)
    base_phi = base["R_phi"]
    ident = list(range(n))
    res = {"baseline_identity": base, "adjacent_transpositions": {}, "all_transpositions": {},
           "random_permutations": {}, "hillclimb": {}, "sa": {}}
    # adjacent transpositions
    rows = []
    for i in range(n - 1):
        o = ident.copy()
        o[i], o[i + 1] = o[i + 1], o[i]
        rows.append((o, metrics(D, o)))
    res["adjacent_transpositions"] = summarize(rows, base_phi)
    res["adjacent_transpositions"]["best_order"] = rows[int(np.argmin([r[1]["R_phi"] for r in rows]))][0]
    # all transpositions
    rows2 = []
    for i in range(n):
        for j in range(i + 1, n):
            o = ident.copy()
            o[i], o[j] = o[j], o[i]
            rows2.append((o, metrics(D, o)))
    res["all_transpositions"] = summarize(rows2, base_phi)
    res["all_transpositions"]["best_order"] = rows2[int(np.argmin([r[1]["R_phi"] for r in rows2]))][0]
    # random permutations
    rows3 = []
    for _ in range(n_random):
        o = rng.permutation(n).tolist()
        rows3.append((o, metrics(D, o)))
    res["random_permutations"] = summarize(rows3, base_phi)
    res["random_permutations"]["best_order"] = rows3[int(np.argmin([r[1]["R_phi"] for r in rows3]))][0]
    # greedy all-transposition descent from identity
    cur = ident.copy()
    curm = base
    steps = 0
    while True:
        best = None
        bestm = curm
        for i in range(n):
            for j in range(i + 1, n):
                o = cur.copy()
                o[i], o[j] = o[j], o[i]
                m = metrics(D, o)
                if m["R_phi"] < bestm["R_phi"] - 1e-12:
                    bestm = m
                    best = o
        if best is None:
            break
        cur, curm = best, bestm
        steps += 1
        if steps > 30:
            break
    res["hillclimb"] = {"neighborhood": "all_transpositions", "start": "identity",
                        "steps": steps, "final_order": cur, "final_R_phi": curm["R_phi"],
                        "initially_local_min": steps == 0}
    # multi-start hillclimb (all transpositions) from 10 random orders
    finals = []
    for r in range(10):
        cur = rng.permutation(n).tolist()
        curm = metrics(D, cur)
        for _ in range(40):
            improved = False
            for i in range(n):
                for j in range(i + 1, n):
                    o = cur.copy()
                    o[i], o[j] = o[j], o[i]
                    m = metrics(D, o)
                    if m["R_phi"] < curm["R_phi"] - 1e-12:
                        cur, curm = o, m
                        improved = True
                        break
                if improved:
                    break
            if not improved:
                break
        finals.append({"final_R_phi": curm["R_phi"], "below_record": bool(curm["R_phi"] < base_phi - 1e-12),
                       "final_order": cur})
    res["hillclimb_multistart_10"] = {
        "min": min(f["final_R_phi"] for f in finals),
        "max": max(f["final_R_phi"] for f in finals),
        "below_record": sum(f["below_record"] for f in finals),
        "finals": finals,
    }
    # simulated annealing (random transpositions), multiplicative cooling
    sa_best = base_phi
    sa_best_order = ident.copy()
    sa_below = 0
    sa_hits = []
    for r in range(n_sa_restarts):
        cur = rng.permutation(n).tolist()
        curm = metrics(D, cur)
        T0, T1 = 0.15, 0.01
        for it in range(n_sa_steps):
            i, j = rng.choice(n, size=2, replace=False)
            o = cur.copy()
            o[i], o[j] = o[j], o[i]
            m = metrics(D, o)
            T = T0 * (T1 / T0) ** (it / max(1, n_sa_steps - 1))
            if m["R_phi"] < curm["R_phi"] or rng.random() < np.exp(-(m["R_phi"] - curm["R_phi"]) / T):
                cur, curm = o, m
            if curm["R_phi"] < sa_best - 1e-15:
                sa_best = curm["R_phi"]
                sa_best_order = cur.copy()
            if curm["R_phi"] < base_phi - 1e-12:
                sa_below += 1
        sa_hits.append(curm["R_phi"])
    res["sa"] = {"restarts": n_sa_restarts, "steps_per_restart": n_sa_steps,
                 "T0": 0.15, "T1": 0.01, "move": "random_transposition",
                 "best_R_phi": sa_best, "best_order": sa_best_order,
                 "below_record_observations": sa_below,
                 "restart_final_min": float(min(sa_hits)), "restart_final_max": float(max(sa_hits))}
    res["any_order_below_record"] = bool(
        res["adjacent_transpositions"]["below_record"] > 0 or
        res["all_transpositions"]["below_record"] > 0 or
        res["random_permutations"]["below_record"] > 0 or
        res["hillclimb"]["steps"] > 0 or
        res["hillclimb_multistart_10"]["below_record"] > 0 or
        res["sa"]["below_record_observations"] > 0)
    return res


def summarize(rows, base_phi):
    ph = np.array([r[1]["R_phi"] for r in rows])
    r2 = np.array([r[1]["R2"] for r in rows])
    rj = np.array([r[1]["R_J"] for r in rows])
    rf = np.array([r[1]["R_full"] for r in rows])
    i = int(np.argmin(ph))
    return {
        "count": int(len(rows)),
        "R_phi_min": float(ph.min()), "R_phi_median": float(np.median(ph)),
        "R_phi_max": float(ph.max()),
        "below_record": int(np.sum(ph < base_phi - 1e-12)),
        "min_below_by": float(base_phi - ph.min()),
        "best_R_phi_order": rows[i][0],
        "best_order_metrics": rows[i][1],
        "R2_min": float(r2.min()), "R2_argmin_order": rows[int(np.argmin(r2))][0],
        "RJ_min": float(rj.min()), "RJ_argmin_order": rows[int(np.argmin(rj))][0],
        "Rfull_min": float(rf.min()),
    }


def main():
    t_all = time.time()
    out = {"phase": 69, "member": "c7-e-w3", "rng_seed": 69}
    D15 = L.mitm_D(K15)
    D18 = L.mitm_D(K18)
    D3 = L.mitm_D(KLINE)
    base15 = metrics(D15)
    base18 = metrics(D18)
    out["baseline_identity_float"] = {"n15": base15, "n18": base18, "line3": metrics(D3)}
    ref = {"K15": key(K15), "K18": key(K18)}

    # ---------- 1. Row GL(r,7) invariance ----------
    gl = {"n15": [], "n18": []}
    for tag, K, D in [("n15", K15, D15), ("n18", K18, D18)]:
        mb = metrics(D)
        for t in range(6):
            U = random_invertible_U(K.shape[0])
            Kp = (U @ K) % P
            kp = key(Kp)
            hit = L.hitting_brute(Kp)["bad"] if tag == "n15" else L.hitting_brute(Kp, coeffs=L.coefficient_vectors(K.shape[0]))["bad"]
            Dp = L.mitm_D(Kp)
            md = maxdiff(mb, metrics(Dp))
            ok = bool(kp == ref["K" + tag[1:]] and hit == 0 and L.set_equal_rows(Dp, D) and md < 1e-12)
            gl[tag].append({"trial": t, "rref_key_same": kp == ref["K" + tag[1:]], "hitting_bad": hit,
                            "D_set_same": L.set_equal_rows(Dp, D), "max_metric_diff": md, "ok": ok})
            chk(f"rowGL_{tag}_{t}", ok)
    out["row_GL_invariance"] = gl

    # ---------- 2. Column sign-flip invariance ----------
    sg = {"n15": [], "n18": []}
    for tag, K, D in [("n15", K15, D15), ("n18", K18, D18)]:
        mb = metrics(D)
        n = K.shape[1]
        for t in range(6):
            eps = rng.choice(np.array([-1, 1], dtype=np.int64), size=n)
            Kp = (K * eps) % P
            Dp = L.mitm_D(Kp)
            expected = D * eps.astype(np.int8)
            hit = L.hitting_brute(Kp, coeffs=L.coefficient_vectors(K.shape[0]))["bad"]
            md = maxdiff(mb, metrics(Dp))
            ok = bool(L.set_equal_rows(Dp, expected) and hit == 0 and md < 1e-12)
            sg[tag].append({"trial": t, "eps": eps.tolist(), "D_set_equals_eps_times_D": L.set_equal_rows(Dp, expected),
                            "hitting_bad": hit, "max_metric_diff": md, "ok": ok})
            chk(f"signflip_{tag}_{t}", ok)
    out["column_sign_flip_invariance"] = sg

    # ---------- 3. Coordinate permutation equivariance / order split ----------
    pm = {"n15": [], "n18": []}
    for tag, K, D in [("n15", K15, D15), ("n18", K18, D18)]:
        mb = metrics(D)
        n = K.shape[1]
        for t in range(8):
            perm = rng.permutation(n).tolist()
            Kp = K[:, perm]
            Dp = L.mitm_D(Kp)
            relabel_ok = L.set_equal_rows(Dp, D[:, perm])
            mbp = metrics(Dp)
            inv_diff = max(abs(mb[k] - mbp[k]) for k in ("Z", "Ea", "target", "C_full", "R_full", "HminusL"))
            mo = metrics(D, order=perm)
            ord_diff = max(abs(mo[k] - mbp[k]) for k in ("R_phi", "R2", "R_J"))
            hit = L.hitting_brute(Kp, coeffs=L.coefficient_vectors(K.shape[0]))["bad"]
            ok = bool(relabel_ok and hit == 0 and inv_diff < 1e-11 and ord_diff < 1e-11)
            pm[tag].append({"trial": t, "perm": perm, "D_equivariant": relabel_ok,
                            "invariant_metric_diff": inv_diff, "RphiR2RJ_order_split_diff": ord_diff,
                            "hitting_bad": hit, "ok": ok})
            chk(f"coord_perm_{tag}_{t}", ok)
    out["coordinate_permutation_equivariance"] = pm

    # ---------- 4. non-sign column scalings are not symmetries (info) ----------
    ns = {"n15": {"trials": 0, "hitting_fail": 0, "D_changed": 0, "Rphi_changed": 0, "examples": []},
          "n18": {"trials": 0, "hitting_fail": 0, "D_changed": 0, "Rphi_changed": 0, "examples": []}}
    for tag, K, D, mb in [("n15", K15, D15, base15), ("n18", K18, D18, base18)]:
        n = K.shape[1]
        for t in range(6):
            j = int(rng.integers(0, n))
            lam = int(rng.integers(2, 7))
            Kp = K.copy()
            Kp[:, j] = (lam * Kp[:, j]) % P
            hit = L.hitting_brute(Kp, coeffs=L.coefficient_vectors(K.shape[0]))["bad"]
            Dp = L.mitm_D(Kp)
            mp = metrics(Dp)
            e = {"col": j, "lam": lam, "hitting_bad": hit, "D": int(Dp.shape[0]),
                 "R_phi": mp["R_phi"]}
            ns[tag]["trials"] += 1
            ns[tag]["hitting_fail"] += int(hit != 0)
            ns[tag]["D_changed"] += int(Dp.shape[0] != D.shape[0])
            ns[tag]["Rphi_changed"] += int(abs(mp["R_phi"] - mb["R_phi"]) > 1e-12)
            ns[tag]["examples"].append(e)
    out["nonsign_scaling_info"] = ns

    # ---------- 5. product / interleaving theorem ----------
    prod = {"random_trials": 0, "max_abs_diff": {k: 0.0 for k in ("R_phi", "R2", "R_J", "R_full", "HminusL")},
            "trials": []}
    for t in range(16):
        o15 = rng.permutation(15).tolist()
        o3 = rng.permutation(3).tolist()
        inter = sorted(rng.choice(18, size=15, replace=False).tolist())
        order = [None] * 18
        pos15 = [i for i in range(18) if i in inter]
        pos3 = [i for i in range(18) if i not in inter]
        for a, oi in enumerate(pos15):
            order[oi] = o15[a]
        for a, oi in enumerate(pos3):
            order[oi] = 15 + o3[a]
        full = L.trie_float(D18, order)
        a15 = L.trie_float(D15, o15)
        a3 = L.trie_float(D3, o3)
        ds = {k: full[k] - (a15[k] + a3[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL")}
        for k in ds:
            prod["max_abs_diff"][k] = max(prod["max_abs_diff"][k], abs(ds[k]))
        prod["trials"].append({"order": order, "order15": o15, "order3": o3, "diffs": ds})
        prod["random_trials"] += 1
    prod["ok"] = all(v < 1e-11 for v in prod["max_abs_diff"].values())
    chk("product_interleaving_additivity", prod["ok"], prod["max_abs_diff"])
    out["product_interleaving_theorem"] = prod

    # ---------- 6. order landscape around each record ----------
    out["order_search_n15"] = order_search("n15", D15, n_random=2000)
    out["order_search_n18"] = order_search("n18", D18, n_random=2000)
    for tag in ("n15", "n18"):
        chk(f"order_search_{tag}_no_below_record", not out[f"order_search_{tag}"]["any_order_below_record"])

    out["all_checks_ok"] = all(c["ok"] for c in checks)
    out["n_checks"] = len(checks)
    out["checks"] = checks
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "02_order_theory.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({
        "all_checks_ok": out["all_checks_ok"], "n_checks": out["n_checks"],
        "order_n15": {k: out["order_search_n15"][k] for k in ("adjacent_transpositions", "all_transpositions", "random_permutations", "hillclimb", "sa")},
        "order_n18": {k: out["order_search_n18"][k] for k in ("adjacent_transpositions", "all_transpositions", "random_permutations", "hillclimb", "sa")},
        "product_maxdiff": prod["max_abs_diff"],
        "secs_total": round(out["secs_total"], 2),
    }, indent=1, default=str))
    if not out["all_checks_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
