#!/usr/bin/env python3
"""03_order.py -- order/gauge SA-ILS on n24 D and order-polish of best K from
structural workers / w1 peer states.  Fast exact C++ order evaluator.
Any strict order improvement yields a new K (columns permuted) written to
outputs/states/state_order_<tag>.json and queue."""
from __future__ import annotations
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24_lib as L
import n24_fast as F
import search_common as C

IDENT = list(range(24))


def rand_move(rng, o, n=24):
    oo = list(map(int, o)); mode = int(rng.integers(0, 5))
    if mode == 0:
        a = int(rng.integers(0, n - 1)); oo[a], oo[a + 1] = oo[a + 1], oo[a]
    elif mode == 1:
        a, b = rng.choice(n, size=2, replace=False); a = int(a); b = int(b)
        oo[a], oo[b] = oo[b], oo[a]
    elif mode == 2:
        a = int(rng.integers(0, n)); b = int(rng.integers(0, n))
        x = oo.pop(a); oo.insert(b, x)
    elif mode == 3:
        a = int(rng.integers(0, n - 1)); b = int(rng.integers(a + 1, n))
        oo[a:b + 1] = oo[a:b + 1][::-1]
    else:
        pts = sorted(rng.choice(np.arange(1, n), size=3, replace=False).tolist())
        a, b, c = pts
        oo = oo[:a] + oo[c:] + oo[b:c] + oo[a:b]
    return oo


def adj_descent(fo, o, tol=1e-11, max_sweeps=30, counts=None):
    o = list(map(int, o)); cur = fo.rphi(o)
    for _ in range(max_sweeps):
        bestv = cur; besto = None
        for a in range(23):
            oo = list(o); oo[a], oo[a + 1] = oo[a + 1], oo[a]
            v = fo.rphi(oo)
            if counts is not None:
                counts["order_evals"] = counts.get("order_evals", 0) + 1
            if v < bestv - tol:
                bestv = v; besto = oo
        if besto is None:
            break
        o = besto; cur = bestv
    return o, cur


def ins_descent(fo, o, tol=1e-11, max_sweeps=6, counts=None):
    o = list(map(int, o)); cur = fo.rphi(o)
    for _ in range(max_sweeps):
        bestv = cur; besto = None
        for a in range(24):
            for b in range(24):
                if a == b:
                    continue
                oo = list(o); x = oo.pop(a); oo.insert(b, x)
                v = fo.rphi(oo)
                if counts is not None:
                    counts["order_evals"] = counts.get("order_evals", 0) + 1
                if v < bestv - tol:
                    bestv = v; besto = oo
        if besto is None:
            break
        o = besto; cur = bestv
    return o, cur


def make_stats_record_from_order(K, D, wt, perm, tag, role):
    st = L.stats_from_D(D, wt, perm=perm)
    rec = {"K": [[int(x) for x in row] for row in np.asarray(K).tolist()],
           "pivots": list(map(int, L.rref_mod7(K)[1])), "D": int(len(D))}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z"):
        rec[k] = float(st[k])
    rec["R_phi_cpp"] = float(st["R_phi"])
    rec["order_perm"] = [int(x) for x in perm]
    rec["tag"] = tag; rec["role"] = role; rec["ts"] = time.time()
    return rec


def evaluate_order_candidate(K, perm, role, tag):
    """Check whether order perm of K strictly improves; if so return new point+record."""
    pt = C.prepare(K, with_structs=False)
    if pt is None:
        return None
    fo = pt["fo"]
    cpp = fo.rphi(perm)
    basecpp = pt["rphi"]
    if cpp >= basecpp - 1e-9:
        return None
    D, wt = pt["D"], pt["wt"]
    st = L.stats_from_D(D, wt, perm=perm)
    if st["R_phi"] >= pt["rphi"] - 1e-10:
        return None
    Knew_raw = pt["K"][:, list(perm)]
    rr = L.rref_mod7(Knew_raw)
    if rr is None:
        return None
    Knew = rr[0]
    # order perm of Knew's kernel == permuted D; evaluate stats directly from D_new
    Dnew = D[:, list(perm)]
    st2 = L.stats_from_D(Dnew, wt)
    rec = {"K": [[int(x) for x in row] for row in Knew.tolist()],
           "pivots": [int(x) for x in rr[1]], "D": int(len(Dnew))}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z"):
        rec[k] = float(st2[k])
    rec["R_phi_cpp"] = float(fo.rphi(perm))
    rec["order_perm"] = [int(x) for x in perm]
    rec["tag"] = tag; rec["role"] = role; rec["ts"] = time.time()
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", default="order1")
    ap.add_argument("--seed", type=int, default=82007)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--polish-seconds", type=float, default=1.5)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    role = args.role
    st = C.make_state(role, args.seed, args.seconds, extra={"kind": "order", "args": vars(args)})
    st["complete"] = False
    C.save_json(C.STATES / f"state_{role}.json", st)
    counts = st["counts"]
    base = C.prepare(C.BASE_K.copy(), with_structs=False)
    base_cpp = base["rphi"]
    st["baseline_rphi_cpp"] = base_cpp
    C.log(role, "baseline cpp", base_cpp, "D", len(base["D"]))
    # baseline point as incumbent best if not improved
    st["best"] = C.full_record(base, extra={"tag": "baseline_order", "role": role})
    C.update_archive(st, st["best"])
    seen_orders = {}       # K hash -> best order list (global best order for that K)
    polished = set()
    curK = base["K"].copy(); curD = base["D"]; curwt = base["wt"]; curfo = base["fo"]
    curO = IDENT[:]; curcpp = base_cpp
    bestO = curO[:]; bestcpp = curcpp; bestK = curK.copy()
    T0, T1, cycle = 0.02, 0.00005, 12.0
    last_poll = 0.0
    t0 = time.time()
    # one-time exhaustive basic order neighborhood of baseline
    for tag, moves in [
        ("adjacent", [[a if i != a else a + 1 for i in range(24)] for a in range(0)]),
    ]:
        pass
    while time.time() < st["deadline_epoch"]:
        # --- order SA on current D ---
        tcyc = (time.time() - t0) % cycle
        T = T0 * (T1 / T0) ** (tcyc / cycle)
        o = rand_move(rng, curO)
        v = curfo.rphi(o)
        counts["order_evals"] = counts.get("order_evals", 0) + 1
        delta = v - curcpp
        if delta < 0 or rng.random() < math.exp(-min(delta / max(T, 1e-12), 50.0)):
            curO = o; curcpp = v
            if v < bestcpp - 1e-10:
                bestO = list(o); bestcpp = v
                counts["order_improvements"] = counts.get("order_improvements", 0) + 1
                # exact numpy stats check
                stt = L.stats_from_D(curD, curwt, perm=bestO)
                C.log(role, "order candidate", repr(v), "stats Rphi", repr(stt["R_phi"]))
                if stt["R_phi"] < st["best"]["R_phi"] - 1e-10:
                    rec = evaluate_order_candidate(curK, bestO, role, "order_sa")
                    if rec is not None:
                        st["best"] = rec
                        C.update_archive(st, rec)
                        with open(C.QUEUE / f"{role}.jsonl", "a") as f:
                            f.write(json.dumps(rec) + "\n")
                        C.log(role, "*** ORDER NEW BEST stats", rec["R_phi"], "cpp", rec["R_phi_cpp"], "D", rec["D"])
        # periodic descent polish of current best order on current D
        if counts["order_evals"] % 400 < 3:
            o2, v2 = adj_descent(curfo, bestO, counts=counts)
            if v2 < bestcpp - 1e-10:
                bestO = o2; bestcpp = v2
                stt = L.stats_from_D(curD, curwt, perm=bestO)
                if stt["R_phi"] < st["best"]["R_phi"] - 1e-10:
                    rec = evaluate_order_candidate(curK, bestO, role, "order_adj")
                    if rec is not None:
                        st["best"] = rec; C.update_archive(st, rec)
                        with open(C.QUEUE / f"{role}.jsonl", "a") as f:
                            f.write(json.dumps(rec) + "\n")
                        C.log(role, "*** ORDER DESCENT NEW BEST", rec["R_phi"], rec["R_phi_cpp"])
        # cycle boundary: random restart from random permutation of baseline D
        if int((time.time() - t0) / cycle) != int((time.time() - t0 - 0.02) / cycle):
            curK = base["K"].copy(); curD = base["D"]; curwt = base["wt"]; curfo = base["fo"]
            curO = rng.permutation(24).tolist(); curcpp = curfo.rphi(curO)
            bestO = list(curO); bestcpp = curcpp
            counts["order_restarts"] = counts.get("order_restarts", 0) + 1
        # --- poll peers/structural states and order-polish their best K ---
        if time.time() - last_poll > 3.0:
            last_poll = time.time()
            cands = C.poll_peer_candidates()
            # gather unique K with reported rp
            uniq = {}
            for rp, Klist in cands:
                K = np.array(Klist, dtype=np.int64)
                kk = C.key_of(K)
                if kk in uniq:
                    continue
                uniq[kk] = (rp, K)
                if len(uniq) >= 40:
                    break
            items = sorted([(rp if rp is not None else 9.0, kk, K) for kk, (rp, K) in uniq.items()])
            for rp, kk, K in items:
                if time.time() >= st["deadline_epoch"]:
                    break
                if kk in polished:
                    continue
                if rp > 1.13:
                    polished.add(kk); continue
                pt2 = C.prepare(K, with_structs=False)
                polished.add(kk)
                if pt2 is None:
                    continue
                D2, wt2, fo2 = pt2["D"], pt2["wt"], pt2["fo"]
                # quick exhaustive transpositions + adjacent descent + short SA
                o = IDENT[:]; v = fo2.rphi(o)
                over_budget_end = time.time() + args.polish_seconds
                bestv = v; besto = list(o)
                # adjacent descent
                o, v = adj_descent(fo2, o, counts=counts)
                if v < bestv - 1e-11:
                    bestv = v; besto = list(o)
                # random SA / transposition local
                while time.time() < over_budget_end:
                    oo = rand_move(rng, o)
                    v2 = fo2.rphi(oo); counts["order_evals"] = counts.get("order_evals", 0) + 1
                    if v2 < v + 1e-4 * rng.random():
                        o = oo; v = v2
                    if v2 < bestv - 1e-11:
                        bestv = v2; besto = list(oo)
                stt = L.stats_from_D(D2, wt2, perm=besto)
                if stt["R_phi"] < pt2["rphi"] - 1e-10 and stt["R_phi"] < st["best"]["R_phi"] - 1e-10:
                    rec = evaluate_order_candidate(K, besto, role, f"polish:{kk[:8]}")
                    if rec is not None:
                        st["best"] = rec; C.update_archive(st, rec)
                        with open(C.QUEUE / f"{role}.jsonl", "a") as f:
                            f.write(json.dumps(rec) + "\n")
                        C.log(role, "*** POLISH NEW BEST", repr(rec["R_phi"]), "cpp", rec["R_phi_cpp"], "D", rec["D"], "from", kk[:8])
        # checkpoint
        if time.time() - st.get("last_save", 0) > 2.0:
            st["updated"] = C.now(); st["updated_epoch"] = time.time(); st["last_save"] = time.time()
            st["current_order_rphi_cpp"] = bestcpp
            st["current_K_hash"] = C.key_of(curK)
            C.save_json(C.STATES / f"state_{role}.json", st)
    st["complete"] = True
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    C.save_json(C.STATES / f"state_{role}.json", st)
    C.log(role, "DONE", C.summarise_state(st))


if __name__ == "__main__":
    main()
