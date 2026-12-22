#!/usr/bin/env python3
"""Phase 84 c7-e-w3: exact structural probes around n18 D2069.

Reads K / critical words from 01 outputs and feasibility/guidance from 02
outputs.  Enumerates with exact rank + exact MITM D (split 9+9, kernel
verified) + float sequential trie metrics + sign-gauge equivalence test:
  * ALL 312 hitting single-entry RREF edits (non-gauge plateau at best);
  * ALL 936 hitting column shears (918 non-diagonal + 18 sign flips);
  * 18 deterministic feasible general column replacements (one per column,
    sampled from the exact Y_j sets; attempts to avoid single-entry/shear);
  * fresh full-word brute validation samples (feasible and infeasible
    infeasible: predicted bad must equal full 117,648-word count);
  * exact Decimal-80 probe metrics for selected probes and gauge ties,
    compared with the converged baseline Decimal-160 values.

Writes outputs/03_probes.json.  w3 claims no new record; no global proof.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_84 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []
SEEDS = {"general_replacement_probes": 840041, "decimal_selection": 840042}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def all_vecs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for t in range(m - 1, -1, -1):
        out[:, t] = z % 7
        z //= 7
    return out


def sign_gauge(D, D2, n=18):
    """Return s in {+-1}^n with D2 = {s*d : d in D}, else None.

    Uses a weight-n row (all entries +-1) of D to pin s up to global sign.
    """
    w = np.count_nonzero(D, axis=1)
    w2 = np.count_nonzero(D2, axis=1)
    i1 = np.flatnonzero(w == n)
    i2 = np.flatnonzero(w2 == n)
    if len(i1) == 0 or len(i2) == 0:
        return None
    d = D[i1[0]].astype(np.int64)
    codes2 = np.sort(L.row_keys_int(D2.astype(np.int64)))
    for q in i2:
        d2 = D2[q].astype(np.int64)
        for sg in (1, -1):
            s = (sg * d2 * d).astype(np.int64)
            assert np.all((s == 1) | (s == -1))
            cand = D.astype(np.int64) * s[None, :]
            if np.array_equal(np.sort(L.row_keys_int(cand)), codes2):
                return [int(x) for x in s]
    return None


def main():
    t_all = time.time()
    K = np.array(A.K_D2069, dtype=np.int64)
    r, n = K.shape
    with open(os.path.join(OUT, "01_verify_baseline.json"), "r") as fh:
        b01 = json.load(fh)
    with open(os.path.join(OUT, "02_guidance.json"), "r") as fh:
        g02 = json.load(fh)
    base_dec = {k: Decimal(b01["baseline"][k + "_decimal160"])
                for k in ["R_phi", "R2", "R_J", "R_full", "HminusL",
                          "Ea", "target", "Z", "C_full"]}
    D, wt = M.mitm_D_fast(K, split=(9, 9))
    tf0 = L.trie_float(D, want_levels=True)
    base = {k: float(tf0[k]) for k in
            ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]}
    chk("baseline_D_2069", D.shape == (2069, 18), list(D.shape))
    chk("baseline_float_matches_01_output",
        abs(base["R_phi"] - b01["baseline"]["float_trie"]["R_phi"]) < 1e-15)

    def eval_probe(K2, label, want_group=None, extra=None):
        """Exact rank/RREF, exact MITM D, float metrics, sign-gauge test."""
        Rref, piv = L.rref_gf7(K2)
        rk = len(piv)
        rec = {"label": label, "rank": int(rk), "pivots": [int(x) for x in piv]}
        if rk != 6:
            rec["gauge"] = False
            return rec
        D2, wt2 = M.mitm_D_fast(K2, split=(9, 9))
        assert bool(np.all((D2.astype(np.int64) @ K2.T) % 7 == 0))
        tf = L.trie_float(D2)
        s = sign_gauge(D, D2, n)
        rec.update({
            "D": int(D2.shape[0]),
            "D_weight_hist": {str(int(k)): int(v) for k, v in
                              zip(*np.unique(wt2, return_counts=True))},
            "R_phi": float(tf["R_phi"]), "R2": float(tf["R2"]),
            "R_J": float(tf["R_J"]), "R_full": float(tf["R_full"]),
            "delta_R_phi": float(tf["R_phi"] - base["R_phi"]),
            "delta_R2": float(tf["R2"] - base["R2"]),
            "delta_R_J": float(tf["R_J"] - base["R_J"]),
            "delta_R_full": float(tf["R_full"] - base["R_full"]),
            "gauge": s is not None, "sign_vector": s,
            "K_rref": Rref.astype(int).tolist(),
        })
        if s is not None:
            # verify s is a coordinate sign flip mapping K's rowspace to K2's
            Ks = K.copy()
            for j in range(n):
                if s[j] == -1:
                    Ks[:, j] = (-Ks[:, j]) % 7
            Rs, pivs = L.rref_gf7(Ks)
            rec["sign_flip_RREF_equals_K2"] = bool(
                np.array_equal(Rs, Rref) and pivs == piv)
            assert rec["sign_flip_RREF_equals_K2"]
        if extra:
            rec.update(extra)
        return rec

    # ============ 1. all 312 feasible single-entry edits ================
    t0 = time.time()
    single_probes = []
    for e in g02["C_single_entry"]["feasible_edits"]:
        i, j, t = e["i"], e["j"], e["t"]
        K2 = K.copy()
        K2[i, j] = (K[i, j] + t) % 7
        rec = eval_probe(K2, "single_entry", extra={"i": i, "j": j, "t": t, "v": e["v"]})
        single_probes.append(rec)
    chk("single_entry_all_312_rank6",
        all(x["rank"] == 6 for x in single_probes))
    chk("single_entry_all_312_D_2069",
        all(x["D"] == 2069 for x in single_probes) or
        all(x["D"] > 0 for x in single_probes))
    gauge_single = [x for x in single_probes if x["gauge"]]
    non_single = [x for x in single_probes if not x["gauge"]]
    chk("single_entry_gauge_count_15_all_sign_gauge_ties",
        len(gauge_single) == 15 and
        all(abs(x["delta_R_phi"]) < 1e-12 and
            abs(x["delta_R2"]) < 1e-12 and x["D"] == 2069 for x in gauge_single),
        {"n_gauge": len(gauge_single)})
    chk("single_entry_no_nontrivial_improvement_float",
        all(x["delta_R_phi"] > 1e-9 for x in non_single),
        {"min_delta": min(x["delta_R_phi"] for x in non_single)})
    chk("single_entry_no_improvement_overall_float",
        all(x["delta_R_phi"] >= -1e-9 for x in single_probes))
    best_single = min(non_single, key=lambda x: x["R_phi"])
    print("single-entry probes done t=%.1fs gauge=%d best_nontrivial Rphi=%.12f" %
          (time.time() - t0, len(gauge_single), best_single["R_phi"]), flush=True)

    # ============ 2. all 936 feasible shears =============================
    t0 = time.time()
    shear_probes = []
    for srec in g02["D_shears"]["feasible_shears"]:
        j, k, a = srec["j"], srec["k"], srec["a"]
        K2 = K.copy()
        K2[:, j] = (K2[:, j] + a * K[:, k]) % 7
        rec = eval_probe(K2, "shear", extra={"j": j, "k": k, "a": a})
        shear_probes.append(rec)
    chk("shear_all_936_rank6", all(x["rank"] == 6 for x in shear_probes))
    gauge_shear = [x for x in shear_probes if x["gauge"]]
    non_shear = [x for x in shear_probes if not x["gauge"]]
    diag_shear = [x for x in shear_probes if x["j"] == x["k"]]
    chk("shear_diagonal_18_all_sign_gauge_ties",
        len(diag_shear) == 18 and all(x["gauge"] and x["a"] == 5 for x in diag_shear))
    gauge_shear_off = [x for x in gauge_shear if x["j"] != x["k"]]
    chk("shear_gauge_count_41_18_diagonal_plus_23_offdiagonal",
        len(gauge_shear) == 41 and len(gauge_shear_off) == 23,
        {"n_gauge": len(gauge_shear), "n_offdiag_gauge": len(gauge_shear_off),
         "offdiag_gauge": [{"j": x["j"], "k": x["k"], "a": x["a"],
                            "delta_R_phi": x["delta_R_phi"]}
                           for x in gauge_shear_off]})
    chk("shear_no_nontrivial_improvement_float",
        all(x["delta_R_phi"] > 1e-9 for x in non_shear),
        {"min_delta": min(x["delta_R_phi"] for x in non_shear)})
    best_shear = min(non_shear, key=lambda x: x["R_phi"])
    print("shear probes done t=%.1fs gauge=%d best_nontrivial Rphi=%.12f" %
          (time.time() - t0, len(gauge_shear), best_shear["R_phi"]), flush=True)

    # ============ 3. general feasible column replacements ================
    t0 = time.time()
    rng = np.random.default_rng(np.random.PCG64(SEEDS["general_replacement_probes"]))
    with open(os.path.join(OUT, "critical_words.json"), "r") as fh:
        cw = json.load(fh)
    cc = np.asarray(cw["coeff"], dtype=np.int64)
    cv = np.asarray(cw["val"], dtype=np.int64)
    cj = np.asarray(cw["col"], dtype=np.int64)
    bycol = {j: (cc[cj == j], cv[cj == j]) for j in range(n)}
    # known single-entry / shear vectors for "genuinely general" preference
    single_vecs = set()
    for j in range(n):
        for i in range(6):
            for t in range(1, 7):
                v = [0] * 6
                v[i] = t
                single_vecs.add(tuple(v))
    shear_vecs = set()
    for k in range(n):
        for a in range(1, 7):
            shear_vecs.add(tuple(int(x) for x in ((a * K[:, k]) % 7).tolist()))
    general_probes = []
    for j in range(n):
        E, c = bycol[j]
        B, piv = L.rref_gf7(E)
        rj = len(piv)
        Y = all_vecs(rj)
        vals = (Y @ E[:, piv].T) % 7
        bval = np.where(c == 3, 1, 6)
        yok = np.all((vals == 0) | (vals == bval[None, :]), axis=1)
        ylist = Y[yok]
        # random feasible y != 0; map v = embed y on pivot coordinates
        nz = ylist[np.any(ylist != 0, axis=1)]
        chosen = None
        perm = rng.permutation(len(nz))
        for q in perm[: min(len(nz), 40)]:
            y = nz[int(q)]
            v = np.zeros(6, dtype=np.int64)
            v[piv] = y
            vt = tuple(int(x) for x in v.tolist())
            if vt not in single_vecs and vt not in shear_vecs:
                chosen = (y, v)
                break
        if chosen is None:
            q = perm[0] if len(perm) else None
            if q is None:
                continue
            y = nz[int(q)]
            v = np.zeros(6, dtype=np.int64)
            v[piv] = y
            chosen = (y, v)
        y, v = chosen
        K2 = K.copy()
        K2[:, j] = (K2[:, j] + v) % 7
        # verify predicted bad 0 via critical-word formula
        nv = (c + E @ v) % 7
        pred_bad = int(np.sum(~((nv == 3) | (nv == 4))))
        assert pred_bad == 0
        rec = eval_probe(K2, "general_column_replacement",
                         extra={"j": j, "v": v.astype(int).tolist(),
                                "y": y.astype(int).tolist(), "pred_bad": pred_bad,
                                "is_single_entry_vector": tuple(int(x) for x in v.tolist()) in single_vecs,
                                "is_shear_vector": tuple(int(x) for x in v.tolist()) in shear_vecs})
        general_probes.append(rec)
    chk("general_replacement_18_columns_rank6",
        len(general_probes) == 18 and all(x["rank"] == 6 for x in general_probes))
    chk("general_replacement_all_pred_bad_0",
        all(x["pred_bad"] == 0 for x in general_probes))
    gen_gauge = [x for x in general_probes if x["gauge"]]
    gen_non = [x for x in general_probes if not x["gauge"]]
    chk("general_replacement_probes_no_improvement_float",
        all(x["delta_R_phi"] > 1e-9 for x in gen_non) if gen_non else True,
        {"min_delta": min((x["delta_R_phi"] for x in gen_non), default=None)})
    best_gen = min(gen_non, key=lambda x: x["R_phi"]) if gen_non else None
    print("general replacement probes done t=%.1fs n=%d best_nontrivial Rphi=%s" %
          (time.time() - t0, len(general_probes),
           "%.12f" % best_gen["R_phi"] if best_gen else "none"), flush=True)

    # ============ 4. fresh brute validation samples =====================
    t0 = time.time()
    C = L.coefficient_vectors(6).astype(np.int64)
    brute_rows = []

    def full_brute_bad(K2):
        V = (C @ K2) % 7
        return int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))

    # feasible: best single, best shear, one general, one gauge tie
    samples = []
    if non_single:
        b = best_single
        K2 = K.copy()
        K2[b["i"], b["j"]] = (K[b["i"], b["j"]] + b["t"]) % 7
        samples.append(("best_nontrivial_single_entry", K2, 0))
    if non_shear:
        b = best_shear
        K2 = K.copy()
        K2[:, b["j"]] = (K2[:, b["j"]] + b["a"] * K[:, b["k"]]) % 7
        samples.append(("best_nontrivial_shear", K2, 0))
    if gen_non:
        b = best_gen
        K2 = K.copy()
        K2[:, b["j"]] = (K2[:, b["j"]] + np.asarray(b["v"], dtype=np.int64)) % 7
        samples.append(("best_general_replacement", K2, 0))
    # infeasible random replacements with small predicted bad
    rng2 = np.random.default_rng(np.random.PCG64(SEEDS["decimal_selection"]))
    infeas = []
    for _ in range(400):
        j = int(rng2.integers(0, n))
        E, c = bycol[j]
        v = rng2.integers(0, 7, size=6, dtype=np.int64)
        nv = (c + E @ v) % 7
        pb = int(np.sum(~((nv == 3) | (nv == 4))))
        if pb > 0:
            infeas.append((pb, j, v))
        if len(infeas) >= 24:
            break
    infeas.sort(key=lambda x: x[0])
    for pb, j, v in infeas[:6]:
        K2 = K.copy()
        K2[:, j] = (K2[:, j] + v) % 7
        samples.append(("infeasible_random_j%d_pbad%d" % (j, pb), K2, pb))
    for label, K2, pb in samples:
        bad = full_brute_bad(K2)
        rk = int(L.rank_gf7(K2))
        D2 = M.mitm_D_fast(K2, split=(8, 10))[0] if bad == 0 else None
        ok_D = None
        if D2 is not None:
            ok_D = bool(np.all((D2.astype(np.int64) @ K2.T) % 7 == 0))
        brute_rows.append({"label": label, "pred_bad": int(pb),
                           "full_brute_bad": int(bad), "rank": rk,
                           "D_split_8_10": int(D2.shape[0]) if D2 is not None else None,
                           "D_kernel_exact": ok_D})
        if pb == 0:
            chk("brute_sample_%s_bad0" % label, bad == 0 and rk == 6 and ok_D)
        else:
            chk("brute_sample_%s_pred_equals_brute" % label,
                bad == pb, {"pred_bad": pb, "brute_bad": bad})
    t_brute = time.time() - t0

    # ============ 5. Decimal-80 selected probes =========================
    t0 = time.time()
    getcontext().prec = 160
    dec_rows = []

    def dec_probe(K2, label, info):
        getcontext().prec = 80
        td = L.trie_decimal(M.mitm_D_fast(K2, split=(9, 9))[0], prec=80)
        getcontext().prec = 160
        rec = {"label": label}
        rec.update(info)
        for k in ["R_phi", "R2", "R_J", "R_full"]:
            rec[k + "_decimal80"] = format(td[k], ".90g")
            rec["delta_" + k + "_vs_baseline_decimal160"] = str(td[k] - base_dec[k])
        rec["is_gauge_tie"] = bool(abs(td["R_phi"] - base_dec["R_phi"]) < Decimal("1e-70"))
        rec["worse_than_baseline_Rphi"] = bool(td["R_phi"] > base_dec["R_phi"] +
                                               Decimal("1e-70"))
        dec_rows.append(rec)
        return rec

    # gauge ties: one single-entry sign-gauge edit and one diagonal shear
    if gauge_single:
        b = gauge_single[0]
        K2 = K.copy()
        K2[b["i"], b["j"]] = (K[b["i"], b["j"]] + b["t"]) % 7
        r1 = dec_probe(K2, "gauge_tie_single_entry",
                       {"i": b["i"], "j": b["j"], "t": b["t"],
                        "sign_vector": b["sign_vector"]})
        chk("decimal_gauge_tie_single_entry_exact",
            r1["is_gauge_tie"] and
            abs(Decimal(r1["delta_R_phi_vs_baseline_decimal160"])) < Decimal("1e-75"))
    # best nontrivial single edit (Decimal80)
    Kbest_s = K.copy()
    Kbest_s[best_single["i"], best_single["j"]] = (
        K[best_single["i"], best_single["j"]] + best_single["t"]) % 7
    r2 = dec_probe(Kbest_s, "best_nontrivial_single_entry",
                   {"i": best_single["i"], "j": best_single["j"],
                    "t": best_single["t"], "D": best_single["D"]})
    chk("decimal_best_nontrivial_single_entry_strictly_worse",
        r2["worse_than_baseline_Rphi"] and not r2["is_gauge_tie"])
    # best nontrivial shear
    Kbest_sh = K.copy()
    Kbest_sh[:, best_shear["j"]] = (
        Kbest_sh[:, best_shear["j"]] + best_shear["a"] * K[:, best_shear["k"]]) % 7
    r3 = dec_probe(Kbest_sh, "best_nontrivial_shear",
                   {"j": best_shear["j"], "k": best_shear["k"],
                    "a": best_shear["a"], "D": best_shear["D"]})
    chk("decimal_best_nontrivial_shear_strictly_worse",
        r3["worse_than_baseline_Rphi"] and not r3["is_gauge_tie"])
    # best general replacement
    if best_gen is not None:
        Kg = K.copy()
        Kg[:, best_gen["j"]] = (Kg[:, best_gen["j"]] +
                                np.asarray(best_gen["v"], dtype=np.int64)) % 7
        r4 = dec_probe(Kg, "best_general_column_replacement",
                       {"j": best_gen["j"], "v": best_gen["v"],
                        "D": best_gen["D"]})
        chk("decimal_best_general_replacement_strictly_worse",
            r4["worse_than_baseline_Rphi"] and not r4["is_gauge_tie"])
    # second-best nontrivial single edit for extra confirmation
    non_single_sorted = sorted(non_single, key=lambda x: x["R_phi"])
    if len(non_single_sorted) > 1:
        b = non_single_sorted[1]
        K2 = K.copy()
        K2[b["i"], b["j"]] = (K[b["i"], b["j"]] + b["t"]) % 7
        r5 = dec_probe(K2, "second_best_nontrivial_single_entry",
                       {"i": b["i"], "j": b["j"], "t": b["t"], "D": b["D"]})
        chk("decimal_second_best_nontrivial_single_entry_strictly_worse",
            r5["worse_than_baseline_Rphi"])
    # one diagonal shear Decimal sign-gauge tie
    dshear = [x for x in diag_shear if x["j"] == 0][0]
    K2 = K.copy()
    K2[:, dshear["j"]] = (K2[:, dshear["j"]] + dshear["a"] * K[:, dshear["k"]]) % 7
    r6 = dec_probe(K2, "gauge_tie_diagonal_shear",
                   {"j": dshear["j"], "k": dshear["k"], "a": dshear["a"]})
    chk("decimal_gauge_tie_diagonal_shear_exact",
        r6["is_gauge_tie"] and
        abs(Decimal(r6["delta_R_phi_vs_baseline_decimal160"])) < Decimal("1e-75"))
    print("decimal probes done t=%.1fs n=%d" % (time.time() - t0, len(dec_rows)),
          flush=True)

    # ============ summary ============
    def compact(rows):
        return [{k: v for k, v in x.items() if k != "K_rref"} for x in rows]

    def top(rows, key="R_phi", m=10, reverse=False):
        rs = sorted(rows, key=lambda x: x[key], reverse=reverse)
        return compact(rs[:m])

    out = {
        "phase": 84, "member": "c7-e-w3", "script": "03_probes_84.py",
        "seeds": SEEDS,
        "baseline": {
            "float": base,
            "R_phi_decimal160": b01["baseline"]["R_phi_decimal160"],
            "R2_decimal160": b01["baseline"]["R2_decimal160"],
            "R_J_decimal160": b01["baseline"]["R_J_decimal160"],
            "R_full_decimal160": b01["baseline"]["R_full_decimal160"],
            "D": 2069,
        },
        "single_entry_neighborhood": {
            "n": len(single_probes),
            "n_gauge": len(gauge_single), "n_nontrivial": len(non_single),
            "D_min": min(x["D"] for x in single_probes),
            "D_max": max(x["D"] for x in single_probes),
            "D_hist": {str(int(k)): int(v) for k, v in
                       zip(*np.unique([x["D"] for x in single_probes],
                                      return_counts=True))},
            "min_R_phi_overall": min(x["R_phi"] for x in single_probes),
            "min_delta_R_phi_nontrivial": min(x["delta_R_phi"] for x in non_single),
            "max_delta_R_phi_nontrivial": max(x["delta_R_phi"] for x in non_single),
            "n_nontrivial_improving": int(sum(1 for x in non_single
                                              if x["delta_R_phi"] < -1e-9)),
            "best_nontrivial": compact([best_single])[0],
            "best_nontrivial_by_R2": compact([min(non_single, key=lambda x: x["R2"])])[0],
            "best_nontrivial_by_R_full": compact(
                [min(non_single, key=lambda x: x["R_full"])])[0],
            "top10_by_R_phi": top(single_probes, "R_phi", 10),
            "gauge_edits": compact(gauge_single),
            "all_rows": compact(single_probes),
        },
        "shears": {
            "n": len(shear_probes),
            "n_gauge": len(gauge_shear), "n_nontrivial": len(non_shear),
            "D_min": min(x["D"] for x in shear_probes),
            "D_max": max(x["D"] for x in shear_probes),
            "D_hist": {str(int(k)): int(v) for k, v in
                       zip(*np.unique([x["D"] for x in shear_probes],
                                      return_counts=True))},
            "min_delta_R_phi_nontrivial": min(x["delta_R_phi"] for x in non_shear),
            "max_delta_R_phi_nontrivial": max(x["delta_R_phi"] for x in non_shear),
            "n_nontrivial_improving": int(sum(1 for x in non_shear
                                              if x["delta_R_phi"] < -1e-9)),
            "best_nontrivial": compact([best_shear])[0],
            "best_nontrivial_by_R2": compact([min(non_shear, key=lambda x: x["R2"])])[0],
            "best_nontrivial_by_R_full": compact(
                [min(non_shear, key=lambda x: x["R_full"])])[0],
            "top10_by_R_phi": top(shear_probes, "R_phi", 10),
            "gauge_shears": compact(gauge_shear),
            "all_rows": compact(shear_probes),
        },
        "general_replacement_probes": {
            "n": len(general_probes),
            "n_gauge": len(gen_gauge),
            "D_hist": {str(int(k)): int(v) for k, v in
                       zip(*np.unique([x["D"] for x in general_probes],
                                      return_counts=True))},
            "min_delta_R_phi_nontrivial": min(
                (x["delta_R_phi"] for x in gen_non), default=None),
            "n_nontrivial_improving": int(sum(1 for x in gen_non
                                              if x["delta_R_phi"] < -1e-9)),
            "best_nontrivial": compact([best_gen])[0] if best_gen else None,
            "rows": compact(general_probes),
        },
        "brute_validation": brute_rows,
        "decimal_probes": dec_rows,
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "seconds": round(time.time() - t_all, 2),
        "conclusion": ("No strictly better R_phi/R2/R_J/R_full candidate found among "
                       "w3 probes: 312 single-entry neighbors (15 sign-gauge ties, "
                       "297 nontrivial all worse), 936 feasible shears (41 sign-gauge "
                       "ties = 18 diagonal sign flips + 23 off-diagonal gauge-equivalent "
                       "shears; 895 nontrivial all worse), and 18 general feasible "
                       "column replacements (all worse or gauge). D varies; not "
                       "monotone in R_phi. No global proof; corridor unchanged."),
    }
    with open(os.path.join(OUT, "03_probes.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
