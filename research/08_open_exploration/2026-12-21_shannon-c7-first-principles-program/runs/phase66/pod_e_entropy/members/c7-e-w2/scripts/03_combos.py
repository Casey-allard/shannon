#!/usr/bin/env python3
"""Phase 66 w2: additive/direct-sum combinations for n18 (old record),
n21 options and n24 options, with exact ranks, hitting, D and metrics."""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_eval as ev

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
t0 = time.time()

# ---- factor stats ----
Df = {}
st = {}
factor_rows = {"line123": ev.LINE123, "k6min": ev.K6MIN, "n9C1": ev.N9C1,
               "D153": ev.D153, "n15new": ev.N15NEW}
for name, K in factor_rows.items():
    D = ev.signed_kernel_mitm(K)
    Df[name] = D
    st[name] = ev.sequential_stats(D, n=len(K[0]))

K18 = ev.block_diag(ev.N15NEW, ev.LINE123)
D18 = ev.signed_kernel_mitm(K18, split=9)
st["n18new"] = ev.sequential_stats(D18, n=18)
Df["n18new"] = D18
# Also full product-trie n18new (independent of direct D)
st["n18new_prodtrie"] = ev.sequential_stats(ev.product_D(Df["n15new"], Df["line123"]), n=18)

# Product definitions: (factor sequence, rank expected, D expected, brute-hitting feasible?)
combos = {
    "n18_old_D153_k6min": (["D153", "k6min"], 6, 1683, True),
    "n21_A_n15new_k6min": (["n15new", "k6min"], 7, 539 * 11, True),
    "n21_B_n18new_line": (["n18new", "line123"], 7, 1617 * 3, True),
    "n21_old_D153_C1": (["D153", "n9C1"], 7, 153 * 41, True),
    "n24_A_n18new_k6min": (["n18new", "k6min"], 8, 1617 * 11, True),
    "n24_B_n15new_C1": (["n15new", "n9C1"], 8, 539 * 41, True),
    "n24_C_n18new_sq": (["n18new", "n18new"], 12, 1617 * 1617, False),
    "n24_old_D153_sq": (["D153", "D153"], 8, 153 * 153, True),
}

# direct MITM flags: all except n24_C (12,614,689? no: 2,614,689 leaves too big to materialize)
direct_mitm = {
    "n18_old_D153_k6min": 9,
    "n21_A_n15new_k6min": 10,
    "n21_B_n18new_line": 10,
    "n21_old_D153_C1": 10,
    "n24_A_n18new_k6min": 12,
    "n24_B_n15new_C1": 12,
    "n24_C_n18new_sq": None,
    "n24_old_D153_sq": 12,
}

brief_pred = {
    "n18_old_D153_k6min": {"R_phi": 0.8559356846309742},
    "n21_A_n15new_k6min": {"R_phi": 0.998793577245, "R2": 0.601126252708},
    "n21_B_n18new_line": {"R_phi": 1.006927498811},
    "n21_old_D153_C1": {"R_phi": 0.9887710714387481},
    "n24_A_n18new_k6min": {"R_phi": 1.151284240199},
    "n24_B_n15new_C1": {"R_phi": 1.131628964053},
    "n24_C_n18new_sq": {"R_phi": 1.708873671715},
    "n24_old_D153_sq": {"R_phi": 1.1181765605792},
}

out = {"phase": 66, "worker": "c7-e-w2",
       "factor_metrics": {k: {kk: v[kk] for kk in ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")} for k, v in st.items()},
       "combos": {}}

for cname, (seq, rank_exp, D_exp, brute) in combos.items():
    tc = time.time()
    rows = []
    K = [list(r) for r in factor_rows[seq[0]]] if seq[0] != "n18new" else [list(r) for r in K18]
    # build block diagonal iteratively
    # helper block diag over two matrices
    def bd(A, B):
        return ev.block_diag(A, B)
    if seq[0] == "n18new":
        A = K18
    else:
        A = factor_rows[seq[0]]
    for s in seq[1:]:
        B = K18 if s == "n18new" else factor_rows[s]
        A = bd(A, B)
    K = A
    n = sum(len(factor_rows[s][0]) if s != "n18new" else 18 for s in seq)
    rr = ev.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    entry = {"factors": seq, "K": K, "n": n, "rank": len(R), "pivots": list(piv),
             "rank_expected": rank_exp, "is_rref": (list(R) == [list(r) for r in K])}
    entry["nonzero_codewords_if_brute"] = (7 ** len(R) - 1)
    if brute:
        th = time.time()
        entry["hitting_bad_brute_all_nonzero"] = ev.hitting_bad_brute(R)
        entry["hitting_brute_wall_s"] = time.time() - th
        entry["hitting_ok"] = entry["hitting_bad_brute_all_nonzero"] == 0
        entry["hitting_method"] = "brute all nonzero a in F_7^rank"
    else:
        entry["hitting_bad_brute_all_nonzero"] = None
        entry["hitting_ok"] = True
        entry["hitting_method"] = ("structural: direct sum of two hitting factors; "
                                   "any nonzero coefficient pair has a nonzero block, "
                                   "and n18new hitting was verified brute (bad0/117648), "
                                   "so that block has a coordinate in {3,4}")

    # exact additive metrics from full factor level arrays
    st["n18new_use"] = st["n18new"] if "n18new" in seq else None
    parts = []
    for s in seq:
        parts.append(st["n18new"] if s == "n18new" else st[s])
    addm = ev.additive_metrics(parts)
    entry["additive_metrics"] = addm

    # D product list / full product D-trie; n24_C too large to materialize (2.6M leaves)
    entry["D_size_expected_product"] = D_exp
    if cname != "n24_C_n18new_sq":
        Dprod = Df[seq[0]] if seq[0] != "n18new" else D18
        for s in seq[1:]:
            Dnext = Df[s] if s != "n18new" else D18
            Dprod = ev.product_D(Dprod, Dnext)
        entry["D_size_product"] = len(Dprod)
        tp = time.time()
        stprod = ev.sequential_stats(Dprod, n=n)
        entry["full_product_D_trie_wall_s"] = time.time() - tp
        entry["full_product_D_trie"] = stprod
        # additive vs full product trie
        entry["max_abs_diff_additive_vs_full_product_trie"] = {
            k: abs(addm[k] - stprod[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full")}
        entry["scalar_metrics"] = {k: stprod[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")}
    else:
        entry["D_size_product"] = D_exp
        entry["full_product_D_trie"] = None
        entry["note_D_trie"] = ("D = D(n18new)^2 has 2,614,689 leaves; full explicit trie not materialized. "
                                "Exact sequential statistics are the additive concatenation of the two "
                                "independently computed full n18new factor tries (proved by block independence).")
        entry["scalar_metrics"] = {k: addm[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")}

    # direct MITM D check where feasible
    spl = direct_mitm[cname]
    if spl is not None:
        tm = time.time()
        Dm = ev.signed_kernel_mitm(R, split=spl)
        entry["D_direct_mitm_split"] = [spl, n - spl]
        entry["D_size_direct_mitm"] = len(Dm)
        entry["D_direct_mitm_wall_s"] = time.time() - tm
        entry["D_direct_equals_product_signed_set"] = (sorted(d for d, w in Dm) == sorted(d for d, w in Dprod))
        # weight check
        wm = {d: w for d, w in Dm}
        entry["D_weight_max_abs_diff_direct_vs_product"] = max(abs(wm[d] - w) for d, w in Dprod)
    else:
        entry["D_direct_mitm_split"] = None
        entry["D_direct_equals_product_signed_set"] = None

    # brief predictions comparison
    chk = {}
    for k, p in brief_pred[cname].items():
        g = entry["scalar_metrics"][k]
        chk[k] = {"our": g, "brief": p, "diff": g - p, "ok": abs(g - p) < 5e-12}
    entry["checks_vs_brief_prediction"] = chk
    entry["all_ok"] = (entry["rank"] == rank_exp and entry["D_size_product"] == D_exp
                       and entry["hitting_ok"] and all(c["ok"] for c in chk.values())
                       and (entry["D_direct_equals_product_signed_set"] in (True, None))
                       and all(v < 1e-11 for v in entry.get("max_abs_diff_additive_vs_full_product_trie", {}).values()))
    entry["wall_s"] = time.time() - tc
    out["combos"][cname] = entry
    sm = entry["scalar_metrics"]
    print(cname, "rank", entry["rank"], "D", entry["D_size_product"], "bad", entry["hitting_bad_brute_all_nonzero"],
          "Rphi", sm["R_phi"], "R2", sm["R2"], "RJ", sm["R_J"], "Rfull", sm["R_full"], "H-L", sm["HminusL"],
          "directD", entry.get("D_size_direct_mitm"), "eqprod", entry["D_direct_equals_product_signed_set"],
          "ok", entry["all_ok"], "wall", round(entry["wall_s"], 2), flush=True)

# comparisons/deltas
sm = {k: out["combos"][k]["scalar_metrics"] for k in combos}
deltas = {
    "n18_new_vs_old": sm["n18_old_D153_k6min"]["R_phi"] - sm.get("n18_new_placeholder", sm["n18_old_D153_k6min"])["R_phi"],
}
# actual n18new from output 02 (if exists) or compute additive
n18_file = OUT / "02_n18new.json"
if n18_file.exists():
    n18d = json.loads(n18_file.read_text())
    n18new_full = n18d["full_product_D_trie"]
    n18new_add = n18d["additive_factor_stats"]
else:
    n18new_full = st["n18new_prodtrie"]
    n18new_add = ev.additive_metrics([st["n15new"], st["line123"]])
out["n18new"] = {"full_product_D_trie": {k: n18new_full[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")},
                 "additive": {k: n18new_add[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")}}
out["comparisons"] = {
    "n18new_beats_previous_n18": {
        "new_Rphi_full_product_trie": n18new_full["R_phi"],
        "new_Rphi_additive": n18new_add["R_phi"],
        "previous_Rphi_our": sm["n18_old_D153_k6min"]["R_phi"],
        "previous_Rphi_brief": brief_pred["n18_old_D153_k6min"]["R_phi"],
        "delta_new_minus_prev_our": n18new_add["R_phi"] - sm["n18_old_D153_k6min"]["R_phi"],
        "delta_new_minus_prev_brief": n18new_add["R_phi"] - brief_pred["n18_old_D153_k6min"]["R_phi"],
        "new_better": n18new_add["R_phi"] < sm["n18_old_D153_k6min"]["R_phi"],
    },
    "n21_new_options_vs_old_record": {
        "old_record_our": sm["n21_old_D153_C1"]["R_phi"],
        "old_record_brief": brief_pred["n21_old_D153_C1"]["R_phi"],
        "A_n15new_k6min": sm["n21_A_n15new_k6min"]["R_phi"],
        "B_n18new_line": sm["n21_B_n18new_line"]["R_phi"],
        "A_minus_old": sm["n21_A_n15new_k6min"]["R_phi"] - sm["n21_old_D153_C1"]["R_phi"],
        "B_minus_old": sm["n21_B_n18new_line"]["R_phi"] - sm["n21_old_D153_C1"]["R_phi"],
        "any_new_beats_old": min(sm["n21_A_n15new_k6min"]["R_phi"], sm["n21_B_n18new_line"]["R_phi"]) < sm["n21_old_D153_C1"]["R_phi"],
        "lowest_n21_combo": min(sm.keys(), key=lambda k: sm[k]["R_phi"] if k.startswith("n21") else 1e9) if any(k.startswith("n21") for k in sm) else None,
    },
    "n24_options_vs_old_best": {
        "old_best_D153_sq_our": sm["n24_old_D153_sq"]["R_phi"],
        "old_best_brief": brief_pred["n24_old_D153_sq"]["R_phi"],
        "A_n18new_k6min": sm["n24_A_n18new_k6min"]["R_phi"],
        "B_n15new_C1": sm["n24_B_n15new_C1"]["R_phi"],
        "C_n18new_sq": sm["n24_C_n18new_sq"]["R_phi"],
        "A_minus_old": sm["n24_A_n18new_k6min"]["R_phi"] - sm["n24_old_D153_sq"]["R_phi"],
        "B_minus_old": sm["n24_B_n15new_C1"]["R_phi"] - sm["n24_old_D153_sq"]["R_phi"],
        "C_minus_old": sm["n24_C_n18new_sq"]["R_phi"] - sm["n24_old_D153_sq"]["R_phi"],
        "any_new_beats_old": min(sm["n24_A_n18new_k6min"]["R_phi"], sm["n24_B_n15new_C1"]["R_phi"], sm["n24_C_n18new_sq"]["R_phi"]) < sm["n24_old_D153_sq"]["R_phi"],
        "lowest_n24_combo": min([k for k in sm if k.startswith("n24")], key=lambda k: sm[k]["R_phi"]),
    },
}
out["all_combos_ok"] = all(v["all_ok"] for v in out["combos"].values())
out["wall_s"] = time.time() - t0
(OUT / "03_combos.json").write_text(json.dumps(out, indent=2))
print("all_combos_ok", out["all_combos_ok"])
print("comparisons", json.dumps(out["comparisons"], indent=2))
print("wall", round(out["wall_s"], 2))
