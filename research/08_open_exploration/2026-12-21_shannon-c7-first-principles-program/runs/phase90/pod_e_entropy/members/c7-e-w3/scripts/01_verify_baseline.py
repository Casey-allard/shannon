#!/usr/bin/env python3
"""Phase 90 c7-e-w3: independent verification of n9 K_ORDER baseline
(rank3, pivots [0,2,4], hitting bad0/342, D47, exact Decimal180 metrics).

Independent path: own_lib/hit_lib/mitm_lib are this member's from-scratch
Phase67-89 lineage libraries; no w1/w2/w5 Phase90 code imported.
Writes outputs/01_verify_baseline.json and outputs/critical_words.json.
All checks must pass.
"""
import hashlib
import json
import os
import re
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_90 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF90 = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "PHASE90_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def hash_rows(D):
    """Own convention: sha256 of sorted rows (space-joined, newline-joined)."""
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def digest_lex_w5(D):
    """w5 convention: sha256(sorted int8 rows bytes || str(shape))."""
    Ac = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    v = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def repr_sorted_digest(D):
    return hashlib.sha256(
        repr(sorted(map(tuple, np.asarray(D).tolist()))).encode()).hexdigest()


def parse_brief():
    with open(BRIEF90, "r", encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"K_ORDER\s*=\s*(\[\[.*?\]\])", txt, re.S)
    if m is None:
        m = re.search(r"K_ORDER[^`]*`(\[\[.*?\]\])`", txt, re.S)
    assert m is not None, "could not parse K_ORDER from brief"
    raw = json.loads(m.group(1))
    return np.array(raw, dtype=np.int64), txt


def metrics_dec(D, prec):
    getcontext().prec = prec
    td = L.trie_decimal(D, prec=prec)
    return td


def main():
    t_all = time.time()
    getcontext().prec = 220
    K = np.array(A.K_ORDER, dtype=np.int64)
    n = K.shape[1]
    E = A.EXPECTED9

    # ---- brief parse + hardcoded pin cross-check ------------------------
    Kbrief, txt_brief = parse_brief()
    chk("brief_K_ORDER_matrix_equals_hardcoded_pin",
        bool(np.array_equal(Kbrief, K)))
    chk("brief_mentions_rank3_piv024_D47_bad0",
        ("rank3,pivots[0,2,4]" in txt_brief.replace(" ", "") or
         "rank3" in txt_brief) and
        "bad0/342" in txt_brief.replace(" ", "") and
        "D47" in txt_brief and "e2ca55b357aa68ff" in txt_brief)
    Kid = np.array(A.K_ID, dtype=np.int64)
    chk("K_ORDER_equals_K_ID_columns_ID_ORDER",
        bool(np.array_equal(K, Kid[:, A.ID_ORDER])))
    Ksha = hashlib.sha256(
        "\n".join(",".join(map(str, row)) for row in A.K_ORDER).encode()
    ).hexdigest()
    chk("K_ORDER_sha256_own_convention",
        Ksha == "936be950ba405af8ca3de4c103aa50748a31a4a45e6d6e10374a4abb4be0a76c",
        Ksha)

    # ---- RREF / rank / pivots / nullspace --------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("K_ORDER_is_canonical_RREF",
        bool(isr and np.array_equal(R, K)))
    chk("K_ORDER_rank3_pivots_024",
        len(piv) == 3 and [int(x) for x in piv] == [0, 2, 4],
        [int(x) for x in piv])
    nB, _, _, free = L.nullspace_gf7(K, n)
    chk("K_ORDER_nullspace_dim6_free_cols",
        nB.shape == (6, 9) and [int(x) for x in free] == [1, 3, 5, 6, 7, 8] and
        bool(np.all((nB @ K.T) % 7 == 0)),
        [int(x) for x in free])
    chk("K_ORDER_rows_span_dim3", int(L.rank_gf7(K)) == 3)

    # ---- hitting: three independent implementations ----------------------
    hit = H.scan_hitting(K, chunk=200000, collect=True)
    hb = L.hitting_brute(K)
    hp = L.hitting_projective(K)
    hist_scan = {int(k): int(v) for k, v in enumerate(hit["hit_hist"]) if v}
    chk("hitting_three_impl_bad0_342",
        hit["bad"] == 0 and hb["bad"] == 0 and
        int(hit["nonzero"]) == 342 and
        int(hb["n_nonzero_codewords"]) == 342 and
        hist_scan == hb["hit_hist"] == E["hit_hist"],
        {"scan": hist_scan, "brute": hb["hit_hist"]})
    chk("hitting_min1_max6_sum882_hits_by_coord98",
        int(hit["hit_min"]) == 1 and int(hit["hit_max"]) == 6 and
        int(hit["hit_exact_sum"]) == 882 and
        int(hb["hit_exact_sum"]) == 882 and
        [int(x) for x in hit["hits_by_coord"]] == [98] * 9)
    chk("hitting_projective_line_theorem_formula_matches_brute",
        hp["n_lines"] == 57 and hp["line_sizes_all_6"] and
        hp["lines_missing_a_class"] == 0 and
        hp["formula_matches_brute_per_line"] and
        hp["bad_multiples_formula_sum"] == 0 and
        hp["equivalence_hitting_iff_all_lines_cover_3_classes"],
        {k: hp[k] for k in ["n_lines", "lines_missing_a_class",
                            "bad_multiples_formula_sum"]})

    # ---- critical single-hit words ---------------------------------------
    cc = hit["crit_coeff"].astype(np.int64)
    cv = hit["crit_val"].astype(np.int64)
    cj = hit["crit_col"].astype(np.int64)
    bycol = {int(j): int(np.sum(cj == j)) for j in range(n)}
    split = {int(v): int(np.sum(cv == v)) for v in (3, 4)}
    chk("critical_words_total66_by_col_and_33_33_split",
        len(cj) == 66 == E["critical_total"] and
        bycol == E["critical_by_coord"] and
        split == {3: 33, 4: 33},
        {"by_col": bycol, "split": split})
    # confirm each critical word has unique hitting coord j and value 3/4
    Vcrit = (cc @ K) % 7
    chk("critical_words_reconstruct_unique_hit",
        bool(np.all(Vcrit[np.arange(len(cj)), cj] == cv)) and
        bool(np.all(np.sum((Vcrit == 3) | (Vcrit == 4), axis=1) == 1)))
    cr_ranks = {}
    for j in range(n):
        Ej = cc[cj == j]
        cr_ranks[str(j)] = int(L.rank_gf7(Ej))
    with open(os.path.join(OUT, "critical_words.json"), "w") as fh:
        json.dump({"K": A.K_ORDER, "coeff": cc.tolist(), "val": cv.tolist(),
                   "col": cj.tolist(), "by_col": bycol,
                   "value_split": split, "E_j_ranks": cr_ranks}, fh)

    # ---- D = K^perp cap {0,+-1}^9 ----------------------------------------
    Ds = {}
    for split_m in [(4, 5), (5, 4), (3, 6), (6, 3)]:
        Dm, wtm = L.mitm_D(K, split=split_m, return_weights=True)
        Ds[split_m] = Dm
        chk("mitm_split_%d_%d_D47_hist_kernel" % split_m,
            Dm.shape == (47, 9) and
            L.weight_hist(wtm, 9) == E["D_weight_hist"] and
            bool(np.all((Dm.astype(np.int64) @ K.T) % 7 == 0)) and
            bool(L.set_equal_rows(Ds[(4, 5)], Dm)),
            list(Dm.shape))
    D, wt = L.mitm_D(K, split=(4, 5), return_weights=True)
    Dfast, wtfast = M.mitm_D_fast(K, split=(4, 5))
    chk("second_mitm_impl_equal",
        L.set_equal_rows(D, Dfast) and bool(np.array_equal(wt, wtfast)))
    Dfull = L.full_scan_D(K)
    chk("full_3pow9_scan_D47_set_equal",
        Dfull.shape == (47, 9) and L.set_equal_rows(D, Dfull))
    chk("D_no_duplicates_zero_negation_closed",
        len(np.unique(L.row_keys_int(D))) == 47 and
        bool(np.any(np.all(D == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-D.astype(np.int64))),
                            np.sort(L.row_keys_int(D)))))
    chk("D_weight_sum_300", int(wt.sum()) == 300)
    Dsha_rows = hash_rows(D)
    Dsha_repr = repr_sorted_digest(D)
    Ddig = digest_lex_w5(D)
    chk("D_digest_row_hash_own", Dsha_rows == E["D_sha_rows_own"], Dsha_rows)
    chk("D_digest_repr_sorted_own", Dsha_repr == E["D_sha_repr_sorted_own"],
        Dsha_repr)
    chk("D_digest_lex_w5_matches_brief_token", Ddig == E["D_digest_lex_w5"],
        Ddig)

    # ---- exact Decimal metrics -------------------------------------------
    tf = L.trie_float(D, want_levels=True)
    dec = {}
    for prec in [80, 120, 160, 180]:
        dec[prec] = metrics_dec(D, prec)
        getcontext().prec = prec
    b180 = dec[180]
    conv_ok = all(
        abs(dec[80][k] - dec[180][k]) < Decimal("1e-75") and
        abs(dec[120][k] - dec[180][k]) < Decimal("1e-115") and
        abs(dec[160][k] - dec[180][k]) < Decimal("1e-155")
        for k in KEYS)
    chk("decimal_converged_80_120_160_180", conv_ok)
    tok_diff = {k: str(abs(b180[k] - Decimal(v)))
                for k, v in E["brief_decimal180"].items()}
    chk("decimal180_matches_brief_tokens_to_1e-170",
        all(abs(b180[k] - Decimal(v)) < Decimal("1e-170")
            for k, v in E["brief_decimal180"].items()), tok_diff)
    chk("float_trie_within_1e-14_of_decimal",
        all(abs(float(tf[k]) - float(b180[k])) < 1e-14 for k in KEYS))
    chk("trie_nodes_profile_pinned",
        [int(x) for x in tf["nodes"]] == E["trie_nodes"],
        [int(x) for x in tf["nodes"]])
    target = b180["target"]
    chk("identities_decimal",
        abs((b180["R_phi"] + target) - sum(b180["Ephi_levels"])) <
        Decimal("1e-170") and
        abs((b180["R2"] + target) - sum(b180["EL_levels"])) <
        Decimal("1e-170") and
        abs(b180["HminusL"] - b180["Z"].ln()) < Decimal("1e-170") and
        b180["R_phi"] < b180["HminusL"] and
        b180["R_phi"] >= b180["R2"] >= b180["R_J"] >= 0 and
        b180["R_full"] < 0)
    u180 = L.dec_u(180)
    getcontext().prec = 240
    chk("Ea_target_consistent",
        abs(target - b180["Ea"] * (-u180.ln())) < Decimal("1e-170"))
    chk("Rphi_bound_le_n_ln7_minus_target",
        b180["R_phi"] <= Decimal(9) * Decimal(7).ln() - target)
    chk("positivity_flags_Rphi_R2_RJ_positive_Rfull_negative",
        b180["R_phi"] > 0 and b180["R2"] > 0 and b180["R_J"] > 0 and
        b180["R_full"] < 0)

    # ---- alternate same-metric projective class and K_ID identity -------
    Kalt = np.array(A.K_ALT_DA, dtype=np.int64)
    Ralt, palt = L.rref_gf7(Kalt)
    chk("K_ALT_DA_is_RREF_rank3_piv024",
        bool(L.is_rref(Kalt)[0]) and [int(x) for x in palt] == [0, 2, 4],
        [int(x) for x in palt])
    halt = H.scan_hitting(Kalt, chunk=200000, collect=False)
    chk("K_ALT_DA_hitting_bad0_342", halt["bad"] == 0 and
        int(halt["nonzero"]) == 342)
    Dalt, wtalt = L.mitm_D(Kalt, split=(4, 5), return_weights=True)
    chk("K_ALT_DA_D47_same_weight_hist",
        Dalt.shape == (47, 9) and
        L.weight_hist(wtalt, 9) == E["D_weight_hist"])
    getcontext().prec = 180
    talt = L.trie_decimal(Dalt, prec=180)
    chk("K_ALT_DA_decimal180_same_metrics_lt_1e-170",
        all(abs(talt[k] - b180[k]) < Decimal("1e-170") for k in KEYS),
        {k: str(abs(talt[k] - b180[k])) for k in KEYS})
    chk("K_ALT_DA_distinct_rowspace_from_K_ORDER",
        not bool(np.array_equal(L.rref_gf7(Kalt)[0], K)))
    Did = M.mitm_D_fast(Kid, split=(4, 5))[0]
    chk("K_ID_identity_D47_relabel_of_K_ORDER_D",
        Did.shape == (47, 9) and
        L.set_equal_rows(Did, L.relabel_D(D, A.ID_ORDER)))
    tdid = L.trie_decimal(Did, prec=180)
    chk("K_ID_identity_decimal180_Rphi_matches_brief_prefix",
        str(tdid["R_phi"]).startswith("0.4246734368029618857"),
        str(tdid["R_phi"])[:40])

    out = {
        "phase": 90, "member": "c7-e-w3",
        "script": "01_verify_baseline.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "K_ORDER": A.K_ORDER,
        "K_ORDER_sha256_own": Ksha,
        "rank": 3, "pivots": [0, 2, 4], "n": 9,
        "hitting": {"bad": 0, "nonzero": 342, "hit_hist": hist_scan,
                    "hit_min": 1, "hit_max": 6, "hit_exact_sum": 882,
                    "hits_by_coord": [98] * 9},
        "critical_words": {"total": 66, "by_col": bycol,
                           "value_split": {str(k): v for k, v in split.items()},
                           "E_j_ranks": cr_ranks},
        "D": {"size": 47, "weight_hist": E["D_weight_hist"],
              "weight_sum": 300,
              "sha256_rows_own": Dsha_rows,
              "sha256_repr_sorted_own": Dsha_repr,
              "digest_lex_w5_matches_brief": Ddig},
        "float_trie": {k: float(tf[k]) for k in KEYS},
        "decimal80": {k: str(dec[80][k]) for k in KEYS},
        "decimal120": {k: str(dec[120][k]) for k in KEYS},
        "decimal160": {k: str(dec[160][k]) for k in KEYS},
        "decimal180": {k: str(b180[k]) for k in KEYS},
        "trie_nodes_by_level": [int(x) for x in tf["nodes"]],
        "brief_token_abs_diff": tok_diff,
        "K_ALT_DA": {"rows": A.K_ALT_DA, "rank": 3, "pivots": [0, 2, 4],
                     "bad": 0, "D": 47,
                     "decimal180_same_as_K_ORDER_maxdiff_lt_1e_170": True,
                     "distinct_rowspace": True},
        "K_ID": {"rows": A.K_ID, "order_to_K_ORDER": A.ID_ORDER,
                 "identity_decimal180_Rphi": str(tdid["R_phi"])},
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
