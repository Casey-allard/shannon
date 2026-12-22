#!/usr/bin/env python3
"""Phase 89 w1: exhaustive + constructive local probes around K_ORDER.

Sections:
  A  exhaustive single-column replacements: 9 x 343 = 3,087 candidates.
  B  exhaustive two-column replacements: all 36 column pairs; for every vector
     v in F7^3 the second column ranges over the exact covering set
     allowed_bits(trans, U0 & ~mask[v]); every hitting rank-3 pair is
     evaluated.  (Exact enumeration of all hitting 2-column replacements.)
  C  exhaustive single-entry edits: 3*9*6 = 162.
  D  exhaustive column shears (432), scalings (45), swaps (36).
  E  exhaustive elementary row gauge ops (54): canonical RREF unchanged.
  F  exhaustive column sign flips: 2^9 = 512.
  G  exhaustive sparse row additions / replacements with support <= 3.
  H  fresh-seed constructive multi-column replacements: k = 3 and k = 4
     columns replaced by exact covering vectors (rank-3 hitting enforced),
     seeds 890001/890002; 25,000 accepted constructions each (attempt-bounded
     by a deterministic attempt count, not wall time).
All candidates are canonicalized RREF and evaluated exactly by fast9; any
float value below baseline-1e-12 is re-evaluated with Decimal160.
"""
from __future__ import annotations
import itertools
import json
import random
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
getcontext().prec = 240
N = 9


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    return o


def main():
    t0 = time.time()
    ev = L.Eval88()
    K = L.K_ORDER
    base = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    base_f = base["R_phi"]
    hm = ev.hm
    ALL = hm.ALL
    trans = L.transpose_masks(hm)
    cm = L.col_masks(hm, K)
    top = []
    below = []

    def add_top(rec, meta):
        top.append((rec["R_phi"], rec["K"], rec, meta))
        if len(top) > 900:
            top.sort(key=lambda x: x[0])
            del top[500:]

    def consider(rec, meta):
        add_top(rec, meta)
        if rec["R_phi"] < base_f - 1e-12:
            below.append((rec, meta))
            return True
        return False

    results = {}
    print("BASE", base_f, "D", base["D"], "K", K, flush=True)

    # ---------------- (A) exhaustive single-column replacements -------------
    tA = time.time()
    per_col = {}
    cntA = {"tested": 0, "hitting": 0, "feasible": 0}
    for j in range(9):
        tc = time.time()
        ntest = nhit = nfeas = 0
        bestj = None
        Dset = {}
        for v in range(343):
            digs = vec_digits(v)
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][j] = digs[i]
            ntest += 1
            union = 0
            for c in range(9):
                vv = K2[0][c] + 7 * K2[1][c] + 49 * K2[2][c]
                union |= hm.masks[vv]
            if union != ALL:
                continue
            nhit += 1
            rec, info = ev.eval_K(K2, check_hit=False)
            if rec is None:
                continue
            nfeas += 1
            Dset[str(rec["D"])] = Dset.get(str(rec["D"]), 0) + 1
            consider(rec, {"kind": "colrepl", "col": j, "v": v})
            if bestj is None or rec["R_phi"] < bestj["R_phi"]:
                bestj = rec
        cntA["tested"] += ntest
        cntA["hitting"] += nhit
        cntA["feasible"] += nfeas
        per_col[str(j)] = {"tested": ntest, "hitting": nhit, "feasible": nfeas,
                           "D_histogram": Dset,
                           "best_float_Rphi": bestj["R_phi"] if bestj else None,
                           "best_D": bestj["D"] if bestj else None,
                           "seconds": round(time.time() - tc, 2)}
        print("COL", j, per_col[str(j)], flush=True)
    print("(A) done", round(time.time() - tA, 2), cntA, flush=True)
    results["A_single_column"] = {"summary": cntA, "per_col": per_col,
                                  "seconds": round(time.time() - tA, 2)}

    # ---------------- (B) exhaustive two-column replacements ----------------
    tB = time.time()
    pair = {"pairs": 0, "tested": 0, "rank_fail": 0, "feasible": 0,
            "unique_keys": 0, "D_histogram": {}, "distinct_D": [],
            "best_float": None, "best_D": None, "below_count": 0,
            "hit_pairs_seen": 0}
    seenB = set()
    # precompute mask table and digits list
    masks = hm.masks
    for j in range(9):
        for k in range(j + 1, 9):
            tp = time.time()
            pair["pairs"] += 1
            U0 = 0
            for m in range(9):
                if m != j and m != k:
                    U0 |= cm[m]
            Uun = ALL ^ U0  # words still uncovered by the other 7 columns
            ntest = 0
            nfeas = 0
            for v in range(343):
                mj = masks[v]
                rem = Uun & ~mj
                if rem == 0:
                    wlist = range(343)
                else:
                    aw = L.allowed_bits(trans, rem)
                    if aw == 0:
                        continue
                    wlist = L.bits_to_list(aw)
                dj = vec_digits(v)
                for w in wlist:
                    ntest += 1
                    dw = vec_digits(w)
                    K2 = [row[:] for row in K]
                    for i in range(3):
                        K2[i][j] = dj[i]
                        K2[i][k] = dw[i]
                    key, piv = L.rref_key(K2)
                    if key is None:
                        pair["rank_fail"] += 1
                        continue
                    nfeas += 1
                    pair["hit_pairs_seen"] += 1
                    if key in seenB:
                        # cached/duplicate pair; still count as feasible
                        continue
                    seenB.add(key)
                    rec, info = ev.eval_K(K2, check_hit=False)
                    if rec is None:
                        continue
                    Dk = str(rec["D"])
                    pair["D_histogram"][Dk] = pair["D_histogram"].get(Dk, 0) + 1
                    if consider(rec, {"kind": "colpair", "j": j, "k": k,
                                      "v": v, "w": w}):
                        pair["below_count"] += 1
                    if pair["best_float"] is None or rec["R_phi"] < pair["best_float"]:
                        pair["best_float"] = rec["R_phi"]
                        pair["best_D"] = rec["D"]
            pair["tested"] += ntest
            pair["feasible"] += nfeas
            print("PAIR", j, k, "tested", ntest, "feasible", nfeas,
                  "unique_so_far", len(seenB),
                  "sec", round(time.time() - tp, 2), flush=True)
    pair["unique_keys"] = len(seenB)
    pair["distinct_D"] = sorted(int(x) for x in pair["D_histogram"])
    print("(B) done", round(time.time() - tB, 2), {k: pair[k] for k in (
        "pairs", "tested", "feasible", "rank_fail", "unique_keys",
        "below_count", "best_float", "best_D")}, flush=True)
    results["B_two_column_exhaustive"] = {"summary": pair,
                                          "seconds": round(time.time() - tB, 2)}

    # ---------------- (C) exhaustive single-entry edits ----------------------
    tC = time.time()
    cntC = {"tested": 0, "hitting": 0, "feasible": 0}
    for i in range(3):
        for j in range(9):
            for d in range(1, 7):
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                cntC["tested"] += 1
                union = 0
                for c in range(9):
                    vv = K2[0][c] + 7 * K2[1][c] + 49 * K2[2][c]
                    union |= masks[vv]
                if union != ALL:
                    continue
                cntC["hitting"] += 1
                rec, info = ev.eval_K(K2, check_hit=False)
                if rec is None:
                    continue
                cntC["feasible"] += 1
                consider(rec, {"kind": "entry", "row": i, "col": j, "delta": d})
    print("(C) single-entry edits", cntC, "sec", round(time.time() - tC, 2), flush=True)
    results["C_entry_edits"] = {"summary": cntC, "seconds": round(time.time() - tC, 2)}

    # ---------------- (D) exhaustive column shears/scalings/swaps ------------
    tD = time.time()
    shear = {"tested": 0, "hitting": 0, "feasible": 0, "below_count": 0,
             "best_float": None}
    for j in range(9):
        for k in range(9):
            if j == k:
                continue
            for a in range(1, 7):
                K2 = [row[:] for row in K]
                for i in range(3):
                    K2[i][j] = (K2[i][j] + a * K2[i][k]) % 7
                shear["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is None:
                    continue
                shear["feasible"] += 1
                if consider(rec, {"kind": "shear", "j": j, "k": k, "a": a}):
                    shear["below_count"] += 1
                if shear["best_float"] is None or rec["R_phi"] < shear["best_float"]:
                    shear["best_float"] = rec["R_phi"]
    print("(D1) shears", shear, "sec", round(time.time() - tD, 2), flush=True)
    scale = {"tested": 0, "feasible": 0, "D_histogram": {}, "below_count": 0}
    for j in range(9):
        for a in range(2, 7):
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][j] = (K2[i][j] * a) % 7
            scale["tested"] += 1
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            scale["feasible"] += 1
            scale["D_histogram"][str(rec["D"])] = scale["D_histogram"].get(str(rec["D"]), 0) + 1
            if consider(rec, {"kind": "scale", "j": j, "a": a}):
                scale["below_count"] += 1
    swaps = {"tested": 0, "feasible": 0, "best_float": None, "best_D": None,
             "below_count": 0}
    for a in range(9):
        for b in range(a + 1, 9):
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][a], K2[i][b] = K2[i][b], K2[i][a]
            swaps["tested"] += 1
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            swaps["feasible"] += 1
            if consider(rec, {"kind": "swap", "a": a, "b": b}):
                swaps["below_count"] += 1
            if swaps["best_float"] is None or rec["R_phi"] < swaps["best_float"]:
                swaps["best_float"] = rec["R_phi"]
                swaps["best_D"] = rec["D"]
    print("(D2) scalings", scale, "swaps", swaps,
          "sec", round(time.time() - tD, 2), flush=True)
    results["D_column_shears"] = {"summary": shear, "seconds": round(time.time() - tD, 2)}
    results["D_column_scalings"] = {"summary": scale}
    results["D_coordinate_swaps"] = {"summary": swaps}

    # ---------------- (E) exhaustive elementary row gauge ops ----------------
    tE = time.time()
    rowops = {"tested": 0, "rref_identical": 0, "deviations": []}
    ops = []
    for i in range(3):
        for j in range(i + 1, 3):
            ops.append(("swap", i, j, None))
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            for a in range(1, 7):
                ops.append(("shear", i, j, a))
    for i in range(3):
        for a in range(2, 7):
            ops.append(("scale", i, None, a))
    for typ, i, j, a in ops:
        M = [row[:] for row in K]
        if typ == "swap":
            M[i], M[j] = M[j], M[i]
        elif typ == "shear":
            M[i] = [(M[i][c] + a * M[j][c]) % 7 for c in range(9)]
        else:
            M[i] = [(M[i][c] * a) % 7 for c in range(9)]
        key, piv = L.rref_key(M)
        rowops["tested"] += 1
        if key == tuple(tuple(r) for r in K) and list(piv) == [0, 2, 4]:
            rowops["rref_identical"] += 1
        else:
            rowops["deviations"].append([typ, i, j, a])
    print("(E) row elementary ops", rowops, "sec", round(time.time() - tE, 2), flush=True)
    results["E_row_elementary_gauge"] = {"summary": rowops, "seconds": round(time.time() - tE, 2)}

    # ---------------- (F) exhaustive column sign flips ------------------------
    tF = time.time()
    sign = {"tested": 0, "feasible": 0, "max_abs_float_delta": 0.0,
            "D_histogram": {}, "below_count": 0}
    for maskbits in range(512):
        K2 = [row[:] for row in K]
        for j in range(9):
            if (maskbits >> j) & 1:
                for i in range(3):
                    K2[i][j] = (-K2[i][j]) % 7
        sign["tested"] += 1
        rec, info = ev.eval_K(K2)
        if rec is None:
            continue
        sign["feasible"] += 1
        sign["D_histogram"][str(rec["D"])] = sign["D_histogram"].get(str(rec["D"]), 0) + 1
        sign["max_abs_float_delta"] = max(sign["max_abs_float_delta"],
                                          abs(rec["R_phi"] - base_f))
        if consider(rec, {"kind": "signflip", "mask": maskbits}):
            sign["below_count"] += 1
    print("(F) sign flips", sign, "sec", round(time.time() - tF, 2), flush=True)
    results["F_column_sign_flips"] = {"summary": sign, "seconds": round(time.time() - tF, 2)}

    # ---------------- (G) sparse row additions / replacements ---------------
    tG = time.time()
    supports = []
    for w in (1, 2, 3):
        for S in itertools.combinations(range(9), w):
            for vals in itertools.product(range(1, 7), repeat=w):
                supports.append((S, vals))
    print("sparse supports", len(supports), flush=True)
    sparse = {"supports_per_row": len(supports)}
    for mode in ("add", "replace"):
        tmode = time.time()
        tested = hitting = feas = below_count = 0
        best_f = None
        best_meta = None
        for i in range(3):
            for S, vals in supports:
                K2 = [row[:] for row in K]
                if mode == "replace":
                    K2[i] = [0] * 9
                for c, val in zip(S, vals):
                    K2[i][c] = (K2[i][c] + val) % 7
                tested += 1
                union = 0
                for j in range(9):
                    vv = K2[0][j] + 7 * K2[1][j] + 49 * K2[2][j]
                    union |= masks[vv]
                if union != ALL:
                    continue
                hitting += 1
                rec, info = ev.eval_K(K2, check_hit=False)
                if rec is None:
                    continue
                feas += 1
                if consider(rec, {"kind": f"sparse_row_{mode}", "row": i,
                                  "support": list(S), "vals": list(vals)}):
                    below_count += 1
                if best_f is None or rec["R_phi"] < best_f:
                    best_f = rec["R_phi"]
                    best_meta = {"row": i, "support": list(S), "vals": list(vals),
                                 "D": rec["D"]}
        sparse[mode] = {"tested": tested, "hitting": hitting, "feasible": feas,
                        "best_float": best_f, "best_meta": best_meta,
                        "below_count": below_count,
                        "seconds": round(time.time() - tmode, 2)}
        print("sparse", mode, sparse[mode], flush=True)
    results["G_H_sparse_row_add_replace"] = {"summary": sparse,
                                             "seconds": round(time.time() - tG, 2)}

    # ---------------- (H) constructive multi-column replacements -----------
    tH = time.time()
    multi = {}
    for kk, seed, target_n in ((3, 890001, 25000), (4, 890002, 25000)):
        rng = random.Random(seed)
        tm = time.time()
        stat = {"k": kk, "seed": seed, "target_evaluated": target_n,
                "attempts": 0, "constructed_hitting": 0, "rank_fail": 0,
                "evaluated": 0, "D_histogram": {}, "below_count": 0,
                "best_float": None, "best_K": None, "best_meta": None,
                "distinct_keys": 0}
        dset = set()
        while stat["evaluated"] < target_n:
            stat["attempts"] += 1
            cols = rng.sample(range(9), kk)
            U = ALL
            for m in range(9):
                if m not in cols:
                    U &= ~cm[m]
            # U = words uncovered by the 9-kk untouched columns
            Rm = [row[:] for row in K]
            ok = True
            for idx in range(kk - 1):
                if rng.random() < 0.55:
                    a = L.allowed_bits(trans, U)
                    if a:
                        v = L.pick_set_bit(a, rng)
                    else:
                        v = rng.randrange(343)
                else:
                    v = rng.randrange(343)
                dg = vec_digits(v)
                for i in range(3):
                    Rm[i][cols[idx]] = dg[i]
                U &= ~masks[v]
            # last column must cover everything still uncovered
            if U == 0:
                v = rng.randrange(343)
            else:
                a = L.allowed_bits(trans, U)
                if a == 0:
                    ok = False
                else:
                    v = L.pick_set_bit(a, rng)
            if not ok:
                continue
            dg = vec_digits(v)
            for i in range(3):
                Rm[i][cols[-1]] = dg[i]
            stat["constructed_hitting"] += 1
            key, piv = L.rref_key(Rm)
            if key is None:
                stat["rank_fail"] += 1
                continue
            rec, info = ev.eval_K(Rm, check_hit=False)
            if rec is None:
                continue
            stat["evaluated"] += 1
            dset.add(key)
            Dk = str(rec["D"])
            stat["D_histogram"][Dk] = stat["D_histogram"].get(Dk, 0) + 1
            if consider(rec, {"kind": f"colmulti{kk}", "cols": cols,
                              "seed": seed, "attempt": stat["attempts"]}):
                stat["below_count"] += 1
            if stat["best_float"] is None or rec["R_phi"] < stat["best_float"]:
                stat["best_float"] = rec["R_phi"]
                stat["best_K"] = [[int(x) for x in row] for row in rec["K"]]
                stat["best_D"] = rec["D"]
                stat["best_meta"] = {"cols": cols, "attempt": stat["attempts"]}
        stat["distinct_keys"] = len(dset)
        stat["seconds"] = round(time.time() - tm, 2)
        multi[str(kk)] = stat
        print("MULTI", kk, {k: stat[k] for k in (
            "attempts", "constructed_hitting", "rank_fail", "evaluated",
            "distinct_keys", "below_count", "best_float", "best_D",
            "seconds")}, flush=True)
    results["H_constructive_multi_column"] = multi

    # ---------------- Decimal audit of top + all float-below ---------------
    tZ = time.time()
    top.sort(key=lambda x: x[0])
    checks = []
    seen = set()
    seen_bucket = set()
    for rf, key, rec, meta in top:
        if key in seen:
            continue
        seen.add(key)
        bucket = (int(rec["D"]), round(rf, 12))
        if bucket in seen_bucket:
            continue
        seen_bucket.add(bucket)
        if len(checks) >= 30:
            break
        ds = L.decimal_stats(key, prec=160)
        delta = ds["R_phi"] - base_dec
        checks.append({
            "meta": meta, "R_phi_float": rf, "D": rec["D"],
            "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower": bool(delta < Decimal("-1e-60")),
            "K": [[int(x) for x in row] for row in key],
        })
        print("CHECK", len(checks), meta.get("kind"), "float", rf, "D", rec["D"],
              "delta", L.dec_to_str(delta)[:55], flush=True)
    below_out = []
    seen_b = set()
    for rec, meta in below:
        if rec["K"] in seen_b:
            continue
        seen_b.add(rec["K"])
        ds = L.decimal_stats(rec["K"], prec=160)
        delta = ds["R_phi"] - base_dec
        below_out.append({
            "meta": meta, "R_phi_float": rec["R_phi"], "D": rec["D"],
            "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower": bool(delta < Decimal("-1e-60")),
            "K": [[int(x) for x in row] for row in rec["K"]],
        })
        print("BELOW", meta, "delta", L.dec_to_str(delta)[:55], flush=True)
    any_strict = any(c["strictly_lower"] for c in checks + below_out)
    best_D = base_dec
    best_K = [[int(x) for x in row] for row in K]
    for c in checks + below_out:
        dd = Decimal(c["R_phi_decimal"])
        if dd < best_D - Decimal("1e-60"):
            best_D = dd
            best_K = c["K"]
    res = {
        "phase": 89, "worker": "c7-pod-e/p89-w1",
        "kind": "K_ORDER_local_probes",
        "K_baseline": K, "baseline_float": base_f, "baseline_D": base["D"],
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "sections": results,
        "counts_total": dict(ev.counts),
        "eval_seconds_total": round(ev.eval_seconds, 2),
        "float_below_baseline_1e-12": len(below),
        "top_decimal_checks": checks,
        "below_float_decimal_checks": below_out,
        "any_strict_decimal_lower": bool(any_strict),
        "best_decimal_R_phi": L.dec_to_str(best_D),
        "best_decimal_is_baseline": bool(not any_strict),
        "best_K": best_K,
        "top_archive": [{"R_phi": r["R_phi"], "D": r["D"],
                         "K": [[int(x) for x in row] for row in r["K"]],
                         "meta": m} for rf, key, r, m in top[:200]],
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "02_local.json").write_text(json.dumps(clean(res), indent=1))
    print("DONE local", round(time.time() - t0, 2), "s", "strict_lower", any_strict,
          "best_is_baseline", res["best_decimal_is_baseline"], flush=True)


if __name__ == "__main__":
    main()
