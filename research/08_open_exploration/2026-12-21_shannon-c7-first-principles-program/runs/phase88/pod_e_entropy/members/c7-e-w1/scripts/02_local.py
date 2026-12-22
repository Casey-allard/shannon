#!/usr/bin/env python3
"""Phase 88 w1: exhaustive local neighborhoods of NEW n9 record baseline K4d73 D41.

(A) exhaustive single-column replacements: every column x every v in F7^3
    (343 vectors incl 0), exact 342-bit hitting masks.
(B) exhaustive single-entry edits of canonical RREF K9: 3*9*6 = 162.
(C) exhaustive column shears K[:,j] += a K[:,k]: 9*8*6 = 432.
(D) exhaustive elementary row operations (gauge): row swaps, row shears,
    row scalings; verify canonical RREF unchanged.
(E) exhaustive column sign flips (all 2^9); hitting + metric invariance.
(F) exhaustive coordinate swaps (36).
(G) sparse row additions support <= 3: 3 * (54+1296+18144) = 58,482.
(H) sparse row replacements weight <= 3: same count.
Any float candidate below baseline-1e-12 or in the top list is re-evaluated
with Decimal80/160 and compared against the converged exact baseline.
"""
from __future__ import annotations
import itertools
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (Decimal,)):
        return L.dec_to_str(o)
    return o


def main():
    t0 = time.time()
    ev = L.Eval88()
    K = L.K9
    base = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    base_f = base["R_phi"]
    hm = ev.hm
    ALL = hm.ALL
    trans = L.transpose_masks(hm)
    cm = L.col_masks(hm, K)
    top = []            # (R_phi, key, rec, meta)
    below = []          # (rec, meta)
    top_seen = set()

    def add_top(rec, meta):
        top.append((rec["R_phi"], rec["K"], rec, meta))
        if len(top) > 600:
            top.sort(key=lambda x: x[0])
            del top[400:]

    def consider(rec, meta):
        add_top(rec, meta)
        if rec["R_phi"] < base_f - 1e-12:
            below.append((rec, meta))
        return rec["R_phi"] < base_f - 1e-12

    results = {}
    print("BASE", base_f, "D", base["D"], flush=True)

    # ---------------- (A) exhaustive single-column replacements -------------
    tA = time.time()
    per_col = {}
    for j in range(9):
        tc = time.time()
        u = 0
        for k in range(9):
            if k != j:
                u |= cm[k]
        U = ALL ^ u
        allowed = L.allowed_bits(trans, U)
        feas_v = L.bits_to_list(allowed)
        tested = feas_v
        evals = 0
        bestj = None
        belowj = 0
        Dset = {}
        for v in tested:
            digs = vec_digits(v)
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][j] = digs[i]
            rec, info = ev.eval_K(K2, check_hit=False)
            if rec is None:
                continue
            evals += 1
            Dset[str(rec["D"])] = Dset.get(str(rec["D"]), 0) + 1
            consider(rec, {"kind": "colrepl", "col": j, "v": v})
            if bestj is None or rec["R_phi"] < bestj["R_phi"]:
                bestj = rec
            if rec["R_phi"] < base_f - 1e-12:
                belowj += 1
        per_col[str(j)] = {
            "uncovered_before_replacement": U.bit_count(),
            "mask_covering_vectors": len(tested),
            "distinct_feasible_rank3_hitting": evals,
            "D_histogram": Dset,
            "float_below_baseline_by_1e-12": belowj,
            "best_float_Rphi_this_col": bestj["R_phi"] if bestj else None,
            "best_D_this_col": bestj["D"] if bestj else None,
            "seconds": round(time.time() - tc, 2),
        }
        print("COL", j, per_col[str(j)], flush=True)
    print("(A) done", round(time.time() - tA, 2), "counts", ev.counts, flush=True)
    results["A_single_column"] = {"per_col": per_col, "counts": dict(ev.counts),
                                  "seconds": round(time.time() - tA, 2)}

    # ---------------- (B) exhaustive single-entry edits ----------------------
    tB = time.time()
    cntB = {"tested": 0, "hitting": 0, "feasible": 0}
    for i in range(3):
        for j in range(9):
            for d in range(1, 7):
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                cntB["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is None:
                    continue
                cntB["hitting"] += 1
                cntB["feasible"] += 1
                consider(rec, {"kind": "entry", "row": i, "col": j, "delta": d})
    print("(B) single-entry edits", cntB, "sec", round(time.time() - tB, 2), flush=True)
    results["B_entry_edits"] = {"summary": cntB, "seconds": round(time.time() - tB, 2)}

    # ---------------- (C) exhaustive column shears ---------------------------
    tC = time.time()
    shear = {"tested": 0, "feasible": 0, "bad_hist": {}}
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
                consider(rec, {"kind": "shear", "j": j, "k": k, "a": a})
    print("(C) shears", shear, "sec", round(time.time() - tC, 2), flush=True)
    results["C_column_shears"] = {"summary": shear, "seconds": round(time.time() - tC, 2)}

    # ---------------- (D) exhaustive elementary row operations (gauge) ------
    tD = time.time()
    rowops = {"tested": 0, "rref_identical": 0, "deviations": []}
    # row swaps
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
        if key == tuple(tuple(r) for r in K) and list(piv) == [0, 1, 2]:
            rowops["rref_identical"] += 1
        else:
            rowops["deviations"].append([typ, i, j, a])
    print("(D) row elementary ops", rowops, "sec", round(time.time() - tD, 2), flush=True)
    results["D_row_elementary_gauge"] = {"summary": rowops, "seconds": round(time.time() - tD, 2)}

    # ---------------- (E) exhaustive column sign flips -----------------------
    tE = time.time()
    sign = {"tested": 0, "feasible": 0, "max_abs_float_delta": 0.0,
            "D_histogram": {}}
    for mask in range(512):
        K2 = [row[:] for row in K]
        for j in range(9):
            if (mask >> j) & 1:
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
        consider(rec, {"kind": "signflip", "mask": mask})
    print("(E) sign flips", sign, "sec", round(time.time() - tE, 2), flush=True)
    results["E_column_sign_flips"] = {"summary": sign, "seconds": round(time.time() - tE, 2)}

    # ---------------- (F) exhaustive coordinate swaps ------------------------
    tF = time.time()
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
            isb = consider(rec, {"kind": "swap", "a": a, "b": b})
            if isb:
                swaps["below_count"] += 1
            if swaps["best_float"] is None or rec["R_phi"] < swaps["best_float"]:
                swaps["best_float"] = rec["R_phi"]
                swaps["best_D"] = rec["D"]
    print("(F) coordinate swaps", swaps, "sec", round(time.time() - tF, 2), flush=True)
    results["F_coordinate_swaps"] = {"summary": swaps, "seconds": round(time.time() - tF, 2)}

    # ---------------- (G)/(H) sparse row additions / replacements -----------
    supports = []
    for w in (1, 2, 3):
        for S in itertools.combinations(range(9), w):
            for vals in itertools.product(range(1, 7), repeat=w):
                supports.append((S, vals))
    print("sparse supports", len(supports), flush=True)
    tG = time.time()
    sparse = {"supports_per_row": len(supports), "tested": 0, "hitting": 0,
              "feasible": 0, "best_float": None, "best_meta": None,
              "below_count": 0}
    for mode in ("add", "replace"):
        tmode = time.time()
        tested = hitting = feas = 0
        best_f = None; best_meta = None; below_count = 0
        for i in range(3):
            for S, vals in supports:
                K2 = [row[:] for row in K]
                if mode == "replace":
                    K2[i] = [0] * 9
                for c, val in zip(S, vals):
                    K2[i][c] = (K2[i][c] + val) % 7
                tested += 1
                # fast hitting screen on raw rows (basis invariant)
                union = 0
                for j in range(9):
                    v = K2[0][j] + 7 * K2[1][j] + 49 * K2[2][j]
                    union |= hm.masks[v]
                if union != ALL:
                    continue
                hitting += 1
                rec, info = ev.eval_K(K2, check_hit=False)
                if rec is None:
                    continue
                feas += 1
                isb = consider(rec, {"kind": f"sparse_row_{mode}", "row": i,
                                     "support": list(S), "vals": list(vals)})
                if isb:
                    below_count += 1
                if best_f is None or rec["R_phi"] < best_f:
                    best_f = rec["R_phi"]
                    best_meta = {"row": i, "support": list(S),
                                 "vals": list(vals), "D": rec["D"]}
        sparse[mode] = {"tested": tested, "hitting": hitting, "feasible": feas,
                        "best_float": best_f, "best_meta": best_meta,
                        "below_count": below_count,
                        "seconds": round(time.time() - tmode, 2)}
        print("sparse", mode, sparse[mode], flush=True)
    sparse["tested"] = sparse["add"]["tested"] + sparse["replace"]["tested"]
    sparse["hitting"] = sparse["add"]["hitting"] + sparse["replace"]["hitting"]
    sparse["feasible"] = sparse["add"]["feasible"] + sparse["replace"]["feasible"]
    results["G_H_sparse_row_add_replace"] = {"summary": sparse,
                                             "seconds": round(time.time() - tG, 2)}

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
        # skip exact-tie gauge copies (sign flips etc.) when auditing top rows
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
            "strict_lower_gt_1e-80": bool(delta < Decimal("-1e-80")),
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
    # best by exact Decimal among top check rows + baseline
    best_D = base_dec
    best_K = [[int(x) for x in row] for row in K]
    for c in checks + below_out:
        dd = Decimal(c["R_phi_decimal"])
        if dd < best_D - Decimal("1e-60"):
            best_D = dd
            best_K = c["K"]

    res = {
        "phase": 88, "worker": "c7-pod-e/p88-w1", "kind": "new_best_local_probes",
        "K_baseline": K,
        "baseline_float": base_f, "baseline_D": base["D"],
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "sections": results,
        "counts_total": dict(ev.counts),
        "float_below_baseline_1e-12": len(below),
        "top_decimal_checks": checks,
        "below_float_decimal_checks": below_out,
        "any_strict_decimal_lower": bool(any_strict),
        "best_decimal_R_phi": L.dec_to_str(best_D),
        "best_decimal_is_baseline": bool(not any_strict),
        "best_K": best_K,
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "02_local.json").write_text(json.dumps(clean(res), indent=1))
    print("DONE local", round(time.time() - t0, 2), "s", "strict_lower", any_strict,
          "best_is_baseline", res["best_decimal_is_baseline"], flush=True)


if __name__ == '__main__':
    main()
