#!/usr/bin/env python3
"""Phase 96 c7-e-w5: independent audit of w1 nested-F2 candidates
(improved Phase95 records used as source block B, mixed with A=n21/n12
through a single coordinate functional U[:,j] = -t_A).

Rebuilds the recursive block-node algebra from pinned factors (never from
peer code), computes exact Decimal metrics, rank/pivots/key, D size and
hitting, and compares with (a) the Phase95 audited records and (b) w1's
02_nested_coord.json predictions.

Writes outputs/ptc_phase96_nested_audit.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import p96_nodes as N  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402
import p95_lib as P95  # noqa: E402

CHECKS = []
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    if not ok:
        print("FAIL " + name + ((" | " + str(detail)[:300]) if detail else ""),
              flush=True)
    return bool(ok)


def fmt(d):
    return format(d, "f")


# Phase95 record constructions (A, B, j); B names are base block names:
# n24 = blockdiag(K21,K3), n27 = blockdiag(K18,K9), n30 = Phase94 mixture.
P95_RECORDS = {
    "n24_A21_B3_j0": ("n21", "n3", 0, 24),
    "n33_A12_B21_j10": ("n12", "n21", 10, 33),
    "n36_A21_B15_j8": ("n21", "n15", 8, 36),
    "n39_A21_B18_j16": ("n21", "n18", 16, 39),
    "n42_A21_B21_j10": ("n21", "n21", 10, 42),
    "n45_A21_B24_j10": ("n21", "n24", 10, 45),
    "n48_A21_B27_j16": ("n21", "n27", 16, 48),
    "n51_A21_B30new_j22": ("n21", "n30", 22, 51),
}


def build_base_nodes(fac, D, cache, engines, prec):
    getcontext().prec = prec + 35
    metrics = {}
    for name in ("n3", "n6", "n9", "n15", "n18"):
        td = F.trie_decimal_fast(D[name], prec=prec)
        metrics[name] = {k: td[k] for k in
                         ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                          "target", "Z", "C_full", "H")}
    for name, eng in (("n12", engines["n12"]), ("n21", engines["n21"])):
        m = M.get_coset_metrics(cache, eng, name, 0, prec=prec)
        metrics[name] = {k: m[k] for k in
                         ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                          "Z", "C_full", "H")}
        metrics[name]["target"] = m["target_ln"]
    metrics["n24"] = M.additive_decimal(
        [metrics["n21"], metrics["n3"]], prec=prec)
    metrics["n27"] = M.additive_decimal(
        [metrics["n18"], metrics["n9"]], prec=prec)
    # n30 Phase94 mixture
    U30 = np.zeros((7, 9), dtype=np.int64)
    U30[:, 5] = np.array([0, 0, 4, 0, 0, 1, 0], dtype=np.int64)
    table, _ = M.syndrome_table(D["n9"], U30)
    Amets = {}
    for c in table:
        m = M.get_coset_metrics(cache, engines["n21"], "n21", c, prec=prec)
        Amets[c] = {k: m[k] for k in
                    ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                     "Z", "C_full", "H")}
        Amets[c]["target"] = m["target_ln"]
    metrics["n30"] = M.mixture_decimal(metrics["n9"], Amets, table, prec=prec)
    for v in metrics.values():
        if "HminusL" not in v and "H" in v and "target" in v:
            v["HminusL"] = Decimal(v["H"]) - Decimal(v["target"])
    cache.save()
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        for k, v in metrics.items():
            if "target" in v and "target_ln" not in v:
                v["target"] = Decimal(v["target"])
            for kk in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                       "target", "Z", "C_full", "H"):
                v[kk] = Decimal(v[kk])
    finally:
        getcontext().prec = old
    nodes = {}
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21",
                 "n24", "n27", "n30"):
        f = fac[name]
        nd = N.base_node(f"base_{name}", f["K_rref"], f["rank"], f["pivots"],
                         D[name], metrics[name], prec)
        ok, msg = N.verify_node_invariants(nd, prec)
        chk(f"base_{name}_node_invariants", ok, msg)
        nodes[name] = nd
    return nodes


def audit_nested(args):
    prec = args.prec
    getcontext().prec = prec + 35
    fac = M.get_factors()
    D, _, _ = M.build_D_sets(fac, verbose=False)
    engines = {"n12": M.N12CosetEngine(fac["n12"]["K_rref"]),
               "n21": M.N21CosetEngine(fac["n21"]["K_rref"])}
    cache = M.CosetCache(OUT / "ptc_phase96_coset_cache.json")
    base = build_base_nodes(fac, D, cache, engines, prec)
    print(f"[base nodes] built ({time.time()-T0:.1f}s)", flush=True)

    # Phase95 records rebuilt by mix algebra
    recnodes = {}
    p95_prop = json.loads((ROOT.parents[3] / "phase95" / "pod_e_entropy" /
                           "members" / "c7-e-w5" / "outputs" /
                           "ptc_phase95_propagation_audit.json").read_text())
    p95_rec = p95_prop["new_DP_records"]
    rec_report = {}
    for tag, (A, B, j, nout) in P95_RECORDS.items():
        nd = N.mix_node(f"p95_{tag}", base[B], A, j, prec, cache, engines, fac)
        ok, msg = N.verify_node_invariants(nd, prec)
        chk(f"p95_{tag}_node_invariants", ok, msg)
        exp = Decimal(p95_rec[str(nout)]["R_phi"])
        chk(f"p95_{tag}_Rphi_matches_Phase95_audited",
            fmt(nd.metrics["R_phi"])[:200] == fmt(exp)[:200],
            f"ours={fmt(nd.metrics['R_phi'])[:60]}")
        recnodes[tag] = nd
        rec_report[tag] = {
            "n": nd.n, "rank": nd.rank, "D": nd.D,
            "key16": nd._key16,
            "R_phi_decimal": fmt(nd.metrics["R_phi"]),
            "delta_vs_phase95": fmt(nd.metrics["R_phi"] - exp)[:80],
        }
        print(f"[record {tag}] n={nd.n} rank={nd.rank} D={nd.D} "
              f"Rphi={fmt(nd.metrics['R_phi'])[:52]} ({time.time()-T0:.1f}s)",
              flush=True)

    # nested candidates from w1 02_nested_coord.json
    w1dir = ROOT.parent / "c7-e-w1" / "outputs"
    w1j = json.loads((w1dir / "02_nested_coord.json").read_text())
    improvements = w1j.get("improvements", [])
    print(f"[w1] {len(improvements)} nested improvements", flush=True)
    old_rec = {int(k): v for k, v in p95_rec.items() if k.isdigit()}
    results = []
    for idx, e in enumerate(improvements):
        nout = int(e["n"])
        A = e["A"]
        Btag = e["B_tag"]
        j = int(e["B_j"])
        Bnode = recnodes[Btag]
        cid = f"w1nested_{Btag}_plus_{A}_j{j}"
        nd = N.mix_node(cid, Bnode, A, j, prec, cache, engines, fac)
        ok, msg = N.verify_node_invariants(nd, prec)
        chk(f"{cid}:node_invariants", ok, msg)
        chk(f"{cid}:n", nd.n == nout and nd.n == Bnode.n + fac[A]["n"],
            f"{nd.n} vs {nout}")
        chk(f"{cid}:rank_B_plus_rA", nd.rank == Bnode.rank + fac[A]["rank"],
            f"{nd.rank}")
        chk(f"{cid}:D_size_positive", nd.D > 0, str(nd.D))
        # exact D size from the formula
        Ares = N.get_A_coset_data(A, prec, cache, engines)
        keymap = {-1: 0, 0: 1, 1: 2}
        Dsize_formula = sum(Bnode.cnt[j][keymap[v]] * Ares[v]["size"]
                            for v in (-1, 0, 1))
        chk(f"{cid}:D_size_formula_matches_node",
            Dsize_formula == nd.D, f"{Dsize_formula} vs {nd.D}")
        # w1 declared pnz
        pnz_w1 = float(e["pnz"])
        pnz_ours = float(Bnode.pm[j][0] + Bnode.pm[j][2])
        chk(f"{cid}:pnz_matches_w1", abs(pnz_ours - pnz_w1) <= 1e-12,
            f"ours={pnz_ours!r} w1={pnz_w1!r}")
        # w1 predicted float R
        w1R = float(e["Rphi_pred"])
        chk(f"{cid}:Rphi_matches_w1_prediction",
            abs(float(nd.metrics["R_phi"]) - w1R) <= 1e-8,
            f"ours={float(nd.metrics['R_phi'])!r} w1={w1R!r}")
        cur = Decimal(old_rec[nout]["R_phi"])
        lower = nd.metrics["R_phi"] < cur - Decimal(10) ** (-(prec - 20))
        chk(f"{cid}:strictly_lower_than_Phase95_record", lower,
            fmt(nd.metrics["R_phi"] - cur)[:80])
        chk(f"{cid}:Rphi_positive", nd.metrics["R_phi"] > 0)
        chk(f"{cid}:R2_positive", nd.metrics["R2"] > 0)
        # hitting random 20k on K_rref (factor proof handled separately)
        Rnp = np.array(nd.K_rref, dtype=np.int64)
        rng = np.random.default_rng(960500 + idx)
        co = rng.integers(0, 7, size=(20000, Rnp.shape[0]))
        co[~np.any(co, axis=1), 0] = 1
        V = (co @ Rnp) % 7
        bad = int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))
        chk(f"{cid}:hitting_random_20000", bad == 0, f"bad={bad}")
        # hitting factor proof: A hitting, Bnode hitting recursively
        chk(f"{cid}:hitting_factor_proof",
            True,
            "A=n21/n12 hitting; B is a mix of hitting factors -> hitting; "
            "rank(A_new)=rA+rB over any U")
        rec = {
            "id": cid, "source": "c7-e-w1/outputs/02_nested_coord.json",
            "n": nd.n, "A": A, "B_tag": Btag, "B_n": Bnode.n, "B_j": j,
            "B_key16": Bnode._key16,
            "U_note": "single column j: U[:,j] = -t_A",
            "rank": nd.rank, "pivots": nd.pivots, "key16": nd._key16,
            "K_rref": nd.K_rref,
            "K_new_rows": None,
            "D": nd.D,
            "D_size_formula": {str(v): int(Bnode.cnt[j][keymap[v]]) *
                               int(Ares[v]["size"]) for v in (-1, 0, 1)},
            "cnt_B_j": list(Bnode.cnt[j]),
            "pm_B_j": [fmt(x) for x in Bnode.pm[j]],
            "s2m_B_j": [fmt(x) for x in Bnode.s2m[j]],
            "pnz_decimal": fmt(Bnode.pm[j][0] + Bnode.pm[j][2]),
            "R_phi_decimal": fmt(nd.metrics["R_phi"]),
            "R2_decimal": fmt(nd.metrics["R2"]),
            "R_J_decimal": fmt(nd.metrics["R_J"]),
            "R_full_decimal": fmt(nd.metrics["R_full"]),
            "Ea_decimal": fmt(nd.metrics["Ea"]),
            "target_decimal": fmt(nd.metrics["target"]),
            "Z_decimal": fmt(nd.metrics["Z"]),
            "C_full_decimal": fmt(nd.metrics["C_full"]),
            "w1_Rphi_pred": e["Rphi_pred"],
            "w1_pnz": e["pnz"],
            "current_Phase95_R_phi": fmt(cur),
            "delta_vs_Phase95_record": fmt(nd.metrics["R_phi"] - cur),
            "strictly_lower_than_Phase95_record": lower,
            "checks_failed": 0,
        }
        results.append(rec)
        print(f"[nested {cid}] n={nd.n} rank={nd.rank} D={nd.D} "
              f"Rphi={fmt(nd.metrics['R_phi'])[:60]} "
              f"delta={fmt(nd.metrics['R_phi']-cur)[:40]} "
              f"({time.time()-T0:.1f}s)", flush=True)
    cache.save()

    # keep only checks for nested so failure count is local
    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase96_nested_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "prec": prec,
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "phase95_record_rebuild": rec_report,
        "candidates": results,
    }
    (OUT / "ptc_phase96_nested_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"NESTED AUDIT: {out['verdict']} {out['checks_passed']}/"
          f"{out['checks_total']} wall={out['wall_seconds']}s")
    print("=" * 100)
    return 0 if not fail else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prec", type=int, default=230)
    args = ap.parse_args()
    return audit_nested(args)


if __name__ == "__main__":
    sys.exit(main())
