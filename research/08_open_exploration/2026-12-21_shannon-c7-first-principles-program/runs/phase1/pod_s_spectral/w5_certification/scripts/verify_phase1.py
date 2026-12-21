#!/usr/bin/env python3
"""w5 Phase-1 verification helper.

Builds on the copied Phase-0 `verify_candidate.py` (never modifying the Phase-0 file)
and adds:
  * rho_2 validity checks  rho_2(G) >= alpha(G)  on a supplied rho_2 table;
  * closure-candidate checks (C5 >= sqrt5, G27 <= 7, W32.3 window, monotonicity,
    submultiplicativity/multiplicativity tolerances) by delegating to
    verify_candidate.check_candidate;
  * monotonicity (H2) and submultiplicativity (H3) table auditors with explicit
    absolute/relative tolerances;
  * a zero-shared-code independent counterexample checker: given two adjacency
    matrices (and optionally a proposed cohomomorphism map), evaluates rho_2 with
    our independent rho2_eval implementation (CLARABEL and SCS, primal + dual
    residuals), verifies the map, computes exact alpha for small graphs, and
    classifies a reported "violation" as numerical or a candidate genuine violation.

Usage:
  python -B -W error scripts/verify_phase1.py --selftest --json-out outputs/verify_phase1_selftest.json
  python -B -W error scripts/verify_phase1.py --candidate candidate.json --json-out out.json
  python -B -W error scripts/verify_phase1.py --rho2-table rho2_values.json --json-out out.json
  python -B -W error scripts/verify_phase1.py --recheck pair.json --json-out out.json
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_candidate as vc  # noqa: E402
import rho2_eval as reval  # noqa: E402
from graphs import max_independent_exact_bnb  # noqa: E402


# exact alpha lower anchors for the phase-1 graph list
ALPHA_EXACT = {
    "K1": 1, "K2": 1, "K3": 1, "K4": 1, "K5": 1,
    "Kbar2": 2, "Kbar3": 3, "Kbar4": 4, "Kbar5": 5,
    "P3": 2, "P4": 2, "P5": 3, "P6": 3,
    "C4": 2, "C5": 2, "C6": 3, "C7": 3, "C7bar": 2,
    "C5^2": 5, "C5^3": 10, "C5^4": 25,
    "C7^2": 10, "C7^3": 33,
    "C5xC7": 7, "C5xC7bar": 4, "C7xC7bar": 7,
    "G27": 6,
}
# known upper anchors theta for sanity (level-2 rho <= theta)
THETA_KNOWN = {
    "K1": 1.0, "K2": 1.0, "K3": 1.0, "K4": 1.0, "K5": 1.0,
    "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0, "Kbar5": 5.0,
    "P3": 2.0, "P4": 2.0, "P5": 3.0, "P6": 3.0,
    "C4": 2.0, "C5": math.sqrt(5.0), "C6": 3.0, "C7": vc.THETA_C7,
    "C7bar": vc.THETA_C7BAR,
    "C5^2": 5.0, "C7^2": vc.THETA_C7 ** 2, "G27": 9.0,
    "C5xC7": math.sqrt(5.0) * vc.THETA_C7,
}
NAME_ALIASES = {
    "k1": "K1", "k2": "K2", "k3": "K3", "k4": "K4", "k5": "K5",
    "kbar1": "K1", "kbar2": "Kbar2", "kbar3": "Kbar3", "kbar4": "Kbar4", "kbar5": "Kbar5",
    "p3": "P3", "p4": "P4", "p5": "P5", "p6": "P6",
    "c4": "C4", "c5": "C5", "c6": "C6", "c7": "C7",
    "c7bar": "C7bar", "c5bar": "C5",
    "c5^2": "C5^2", "c5sq": "C5^2", "c5xc5": "C5^2",
    "c5^3": "C5^3", "c5^4": "C5^4",
    "c7^2": "C7^2", "c7sq": "C7^2", "c7xc7": "C7^2",
    "c7^3": "C7^3",
    "c5xc7": "C5xC7", "c5xc7bar": "C5xC7bar",
    "c7xc7bar": "C7xC7bar", "g27": "G27", "haemers27": "G27",
    "c7bar^2": "C7bar^2", "c5bar2": "C5^2",
}


def norm_graph_name(k):
    s = k.strip().lower().replace(" ", "").replace("_", "")
    s = s.replace("boxtimes", "x").replace("⊠", "x").replace("×", "x")
    return NAME_ALIASES.get(s, k.strip())


def extract_value(obj):
    if isinstance(obj, dict):
        for key in ("value", "value_mean", "rho2", "rho_2", "rho2_plain"):
            if key in obj and obj[key] is not None:
                return float(obj[key])
        if "solvers" in obj:
            vals = []
            for s in obj["solvers"].values():
                if isinstance(s, dict) and "primal" in s and s["primal"].get("value") is not None:
                    vals.append(float(s["primal"]["value"]))
            if vals:
                return sum(vals) / len(vals)
    if isinstance(obj, (int, float)):
        return float(obj)
    return None


def check_rho2_table(values, tol=1e-4):
    """Check rho_2 table lower bounds rho_2(G)>=alpha(G) and upper sanity <=theta."""
    checks = []
    vals = {}
    for k, v in values.items():
        name = norm_graph_name(k)
        val = extract_value(v)
        if val is None:
            continue
        vals[name] = val
    for name, val in vals.items():
        if name in ALPHA_EXACT:
            low = float(ALPHA_EXACT[name])
            slack = tol * max(1.0, abs(low))
            checks.append({
                "id": f"RHO2_VALID_{name}", "status": "pass" if val >= low - slack else "fail",
                "detail": f"rho_2({name})={val:.12g} >= alpha({name})={low} (tol={tol})",
            })
        if name in THETA_KNOWN:
            up = THETA_KNOWN[name]
            slack = tol * max(1.0, abs(up))
            checks.append({
                "id": f"RHO2_LE_THETA_{name}", "status": "pass" if val <= up + slack else "fail",
                "detail": f"rho_2({name})={val:.12g} <= theta({name})={up:.12g} (level-2 <= level-1=theta)",
            })
    fails = [c for c in checks if c["status"] == "fail"]
    return {"kind": "rho2_table", "tol": tol, "values": vals, "checks": checks,
            "n_fail": len(fails), "all_pass": len(fails) == 0,
            "failing": [c["id"] for c in fails]}


def check_candidate_closure(values, claim="spectral_point", tol=1e-9, name="candidate",
                            monotonicity_pairs=None):
    """Delegate to the copied Phase-0 independent filter, plus a rho2 note."""
    rep = vc.check_candidate(values, claim=claim, tol=tol,
                             monotonicity_pairs=monotonicity_pairs, name=name)
    rep["note_phase1"] = ("Closure candidate F_2 or any all-n upper-bound functional must satisfy the same "
                          "necessary conditions as a spectral point/upper bound; passing is necessary only.")
    # if the table explicitly contains rho_2 values or the candidate is rho_2 itself, add rho2 checks
    rho_keys = [k for k in values if "rho" in k.lower()]
    if rho_keys:
        rep["rho2_table_check"] = check_rho2_table({k: values[k] for k in rho_keys}, tol=max(tol, 1e-4))
    return rep


def check_monotonicity_table(pairs, tol=1e-4, rel=0.0):
    """Audit H2 table: pairs are dicts {G,H,rho_G,rho_H}. Violation if rho_G > rho_H + tol."""
    rows = []
    viol = []
    min_margin = None
    for i, p in enumerate(pairs):
        rg = float(p.get("rho_G", p.get("rhoG", p.get("rho_g"))))
        rh = float(p.get("rho_H", p.get("rhoH", p.get("rho_h"))))
        margin = rh - rg
        allowed = tol + rel * max(1.0, abs(rh), abs(rg))
        bad = margin < -allowed
        row = {"index": i, "G": p.get("G", p.get("g", "")), "H": p.get("H", p.get("h", "")),
               "rho_G": rg, "rho_H": rh, "margin": margin, "allowed": allowed,
               "status": "fail" if bad else "pass"}
        rows.append(row)
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if bad:
            viol.append(row)
    return {"kind": "H2_monotonicity", "tol": tol, "rel": rel, "n_pairs": len(rows),
            "n_violations": len(viol), "min_margin": min_margin, "violations": viol[:50],
            "all_pass": len(viol) == 0}


def check_submultiplicativity_table(rows, tol=1e-4, rel=1e-4):
    """Audit H3 table: rows dicts {label,rho_G,rho_H,rho_prod}; check rho_prod <= rho_G*rho_H*(1+rel)+tol."""
    out = []
    worst = None
    viol = []
    for i, r in enumerate(rows):
        rg = float(r["rho_G"])
        rh = float(r["rho_H"])
        rp = float(r["rho_prod"])
        allowed = rg * rh * (1.0 + rel) + tol
        ratio = rp / (rg * rh) if rg * rh != 0 else float("nan")
        bad = rp > allowed
        row = {"index": i, "label": r.get("label", r.get("name", str(i))),
               "rho_G": rg, "rho_H": rh, "rho_prod": rp, "ratio": ratio,
               "excess": rp - rg * rh, "allowed": allowed, "status": "fail" if bad else "pass"}
        out.append(row)
        if worst is None or ratio > worst["ratio"]:
            worst = row
        if bad:
            viol.append(row)
    return {"kind": "H3_submultiplicativity", "tol": tol, "rel": rel, "n_rows": len(out),
            "n_violations": len(viol), "worst": worst, "violations": viol[:50],
            "all_pass": len(viol) == 0}


def _check_hom_complement(G, H, phi):
    """Check phi: V(G)->V(H) maps non-edges (distinct) of G to non-edges of H.

    If phi is non-injective, distinct non-adjacent vertices may map to the same
    vertex (allowed in a homomorphism).  Returns (ok, detail)."""
    nG, nH = len(G), len(H)
    if len(phi) != nG:
        return False, "map length != |V(G)|"
    for a in range(nG):
        if not (0 <= phi[a] < nH):
            return False, "map value out of range"
    for a in range(nG):
        for b in range(a + 1, nG):
            if G[a][b] == 0:  # a,b non-adjacent in G -> edge in Gbar
                u, v = phi[a], phi[b]
                if u != v and H[u][v] == 1:
                    return False, f"non-edge ({a},{b}) of G maps to edge ({u},{v}) of H"
                # if u==v: loop absent in Hbar; a homomorphism to a loopless graph
                # cannot send an edge of Gbar to a single vertex, so this fails:
                if u == v:
                    return False, f"non-edge ({a},{b}) of G maps to the same vertex {u}"
    return True, "valid homomorphism Gbar -> Hbar"


def recheck_pair(G_adj, H_adj, phi=None, tol=1e-4, solvers=("CLARABEL", "SCS"),
                 label_G="G", label_H="H", recompute_rho=True):
    """Independent zero-shared-code recheck of an H2 candidate pair.

    Verifies the cohomomorphism (if map given), computes exact alpha for small
    graphs and (optionally) rho_2 with our independent evaluator.
    """
    G = [list(map(int, row)) for row in G_adj]
    H = [list(map(int, row)) for row in H_adj]
    out = {"tol": tol, "label_G": label_G, "label_H": label_H,
           "nG": len(G), "nH": len(H)}
    if phi is not None:
        ok, detail = _check_hom_complement(G, H, phi)
        out["hom_complement_check"] = {"ok": ok, "detail": detail, "phi": phi}
    # exact alpha for small graphs (<=12)
    try:
        if len(G) <= 12:
            A_adjlist = [{j for j in range(len(G)) if G[i][j]} for i in range(len(G))]
            out["alpha_G"] = max_independent_exact_bnb(A_adjlist)["value"]
        if len(H) <= 12:
            H_adjlist = [{j for j in range(len(H)) if H[i][j]} for i in range(len(H))]
            out["alpha_H"] = max_independent_exact_bnb(H_adjlist)["value"]
    except Exception as exc:
        out["alpha_error"] = repr(exc)
    if recompute_rho:
        rG = reval.evaluate_rho2(G, solvers=solvers, solve_dual_flag=True, label=label_G)
        rH = reval.evaluate_rho2(H, solvers=solvers, solve_dual_flag=True, label=label_H)
        out["rho2_G"] = rG
        out["rho2_H"] = rH
        # collect primal values and upper/lower status
        def primal_vals(r):
            return [e["primal"]["value"] for e in r["solvers"].values() if e["primal"]["value"] is not None]
        vG = primal_vals(rG)
        vH = primal_vals(rH)
        out["rho2_G_primal_values"] = vG
        out["rho2_H_primal_values"] = vH
        if vG and vH:
            diff = max(vG) - min(vH)
            out["raw_margin_rhoH_minus_rhoG"] = min(vH) - max(vG)
            out["exceeds_tol"] = diff > tol
            # classify: if alpha_H is known and min(vH) < alpha_H - tol then
            # any ordering violation is a numerical underestimate of rho2(H)
            if "alpha_H" in out and min(vH) < out["alpha_H"] - tol:
                out["verdict"] = "numerical artifact: at least one solver value for H is below its exact alpha(H)"
            elif "alpha_G" in out and min(vG) < out["alpha_G"] - tol:
                out["verdict"] = "numerical artifact: at least one solver value for G is below its exact alpha(G)"
            elif out.get("hom_complement_check", {}).get("ok", True) and diff > tol:
                out["verdict"] = "candidate violation: recomputed rho_2(G) exceeds rho_2(H) beyond tol; needs exact certification"
            else:
                out["verdict"] = "no violation at this tolerance"
    return out


def selftest():
    results = {}
    # 1. closure candidate: good in-window table from phase-0 example
    good = {"C5": vc.SQRT5, "G27": 7.0, "C7": 3.30, "C7bar": 2.13,
            "C5^2": 5.0, "C7^2": 10.89, "C5xC7": vc.SQRT5 * 3.30,
            "C7xC7bar": 7.029, "C5xC7bar": vc.SQRT5 * 2.13,
            "g7_3": 2.13, "g5_2": vc.SQRT5, "g3": 3.0, "g7_2": 3.30}
    r = check_candidate_closure(good, claim="general", name="selftest_closure_good")
    assert r["summary"]["all_checks_pass"], r["summary"]
    results["closure_good"] = r
    # 2. rho2 table validity
    rho = {"C5": 2.0, "C7": 3.0, "G27": 6.0, "C5^2": 5.0, "C7bar": 2.0000024,
           "K2": 1.0, "Kbar3": 3.0, "P3": 2.0, "C4": 2.0, "C6": 3.0}
    r2 = check_rho2_table(rho, tol=1e-4)
    assert r2["all_pass"], r2["failing"]
    results["rho2_good"] = r2
    rho_bad = dict(rho); rho_bad["C5"] = 1.9
    r3 = check_rho2_table(rho_bad, tol=1e-4)
    assert any(c["id"] == "RHO2_VALID_C5" and c["status"] == "fail" for c in r3["checks"])
    results["rho2_bad"] = r3
    # 3. H2 tolerance behavior on the lead-flagged pair values
    pair = [{"G": "Kbar5", "H": "cone(Kbar5)", "rho_G": 5.000000007374592,
             "rho_H": 4.999949014009717}]
    h2_loose = check_monotonicity_table(pair, tol=1e-4)
    h2_tight = check_monotonicity_table(pair, tol=1e-5)
    assert h2_loose["all_pass"] and not h2_tight["all_pass"]
    results["H2_loose"] = h2_loose
    results["H2_tight"] = h2_tight
    # 4. H3 tolerance
    h3_bad = check_submultiplicativity_table(
        [{"label": "bad", "rho_G": 2.0, "rho_H": 3.0, "rho_prod": 6.1},
         {"label": "good", "rho_G": 2.0, "rho_H": 3.0, "rho_prod": 6.0}], tol=1e-4, rel=1e-4)
    assert h3_bad["n_violations"] == 1 and not h3_bad["all_pass"]
    results["H3_test"] = h3_bad
    # 5. tiny counterexample recheck: Kbar2 -> Kbar3
    G = [[0, 0], [0, 0]]
    H = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    rc = recheck_pair(G, H, phi=[0, 1], tol=1e-4, solvers=("CLARABEL", "SCS"))
    assert rc["hom_complement_check"]["ok"]
    assert rc["verdict"] == "no violation at this tolerance", rc.get("verdict")
    results["recheck_tiny"] = rc
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--rho2-table", default=None)
    ap.add_argument("--recheck", default=None)
    ap.add_argument("--claim", default=None)
    ap.add_argument("--tol", type=float, default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    out = None
    if args.selftest:
        out = selftest()
        print("[verify_phase1 selftest] cases:", list(out.keys()))
        print("PASS")
    elif args.candidate:
        with open(args.candidate) as fh:
            raw = json.load(fh)
        if isinstance(raw, dict) and "values" in raw:
            values = raw["values"]; claim = args.claim or raw.get("claim", "spectral_point")
            name = raw.get("name", os.path.basename(args.candidate)); mono = raw.get("monotonicity_pairs")
        else:
            values = raw; claim = args.claim or "spectral_point"; name = os.path.basename(args.candidate); mono = None
        tol = args.tol if args.tol is not None else 1e-9
        out = check_candidate_closure(values, claim=claim, tol=tol, name=name, monotonicity_pairs=mono)
        print(json.dumps(out["summary"], indent=2))
        for c in out["checks"]:
            print(f"[{c['status']:4s}] {c['id']}: {c['detail']}")
    elif args.rho2_table:
        with open(args.rho2_table) as fh:
            raw = json.load(fh)
        values = raw.get("small_graphs", raw.get("values", raw))
        if isinstance(values, dict) and "graphs" in values and isinstance(values["graphs"], dict):
            values = values["graphs"]
        tol = args.tol if args.tol is not None else 1e-4
        out = check_rho2_table(values, tol=tol)
        print(json.dumps({k: out[k] for k in ("n_fail", "all_pass", "failing")}, indent=2))
        for c in out["checks"]:
            if c["status"] == "fail" or c["id"].startswith("RHO2_VALID"):
                print(f"[{c['status']:4s}] {c['id']}: {c['detail']}")
    elif args.recheck:
        with open(args.recheck) as fh:
            raw = json.load(fh)
        G = raw["G_adj"] if "G_adj" in raw else raw["G"]
        H = raw["H_adj"] if "H_adj" in raw else raw["H"]
        out = recheck_pair(G, H, phi=raw.get("phi", raw.get("map")),
                           tol=args.tol if args.tol is not None else float(raw.get("tol", 1e-4)),
                           solvers=tuple(raw.get("solvers", ("CLARABEL", "SCS"))),
                           label_G=raw.get("label_G", "G"), label_H=raw.get("label_H", "H"))
        print(json.dumps({k: out[k] for k in out if k not in ("rho2_G", "rho2_H")}, indent=2))
    else:
        ap.error("choose --selftest, --candidate, --rho2-table or --recheck")
    if args.json_out:
        os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
        with open(args.json_out, "w") as fh:
            json.dump(out, fh, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
