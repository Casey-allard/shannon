#!/usr/bin/env python3
"""Co-hom certificate verification II: P6 <= Kbar_3 and P6 <= C7.

Independent verification of the graph-order certificates used by tournament
gate v7 (checks/verify_candidate.py, GATE_VERSION 2026-12-20-v7).

Gate v7's order X <= Y is the co-homomorphism order: there exists a map
f : V(X) -> V(Y) such that for all distinct u,v in V(X),
    uv not in E(X)  ==>  f(u) != f(v) and f(u)f(v) not in E(Y).
Equivalently f is a graph homomorphism of complements \bar X -> \bar Y.
For an upper-bound spectral functional monotone under this order,
X <= Y implies phi(X) <= phi(Y); gate v7 checks v[lower] <= v[upper] + 1e-12.

This script:
  * defines P6, Kbar_3 (3 isolated vertices) and C7 explicitly;
  * exhaustively enumerates ALL vertex maps P6 -> Kbar_3 (3^6 = 729) and
    P6 -> C7 (7^6 = 117649), counting co-homomorphisms and selecting the
    lexicographically first one;
  * for each selected map emits an explicit edge-by-edge check on all 10
    non-edges of P6 (equivalently all 10 edges of \bar{P6});
  * disambiguates the order by also counting ordinary homomorphisms
    (edges -> edges), the reverse co-homomorphism directions, and the other
    two small-graph co-homomorphisms cited by gate v7 (P3<=Kbar_2, C4<=Kbar_2);
  * reads gate v7 source to confirm the comparison direction and the pairs;
  * checks the two monotonicity directions against the frozen Round-1
    outputs of P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47, and summarises
    the fresh v7 gate runs saved next to this script.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def find_campaign_root(start: Path) -> Path:
    cur = start.resolve()
    for cand in (cur, *cur.parents):
        if (cand / "checks" / "verify_candidate.py").is_file():
            return cand
    raise FileNotFoundError("campaign root (with checks/verify_candidate.py) not found")


# ---------------------------------------------------------------------------
# Explicit graph definitions (simple undirected graphs; vertex sets 0..n-1)
# ---------------------------------------------------------------------------
def edges_from_pairs(n: int, pairs) -> set[tuple[int, int]]:
    out = set()
    for u, v in pairs:
        if u == v:
            raise ValueError("no loops")
        out.add((min(u, v), max(u, v)))
    return out


P6_N = 6
P6_EDGES = edges_from_pairs(P6_N, [(i, i + 1) for i in range(5)])
KBAR3_N = 3
KBAR3_EDGES = edges_from_pairs(KBAR3_N, [])
C7_N = 7
C7_EDGES = edges_from_pairs(C7_N, [(i, (i + 1) % 7) for i in range(7)])

GRAPHS = {
    "P6": {"n": P6_N, "edges": sorted(P6_EDGES)},
    "Kbar_3": {"n": KBAR3_N, "edges": sorted(KBAR3_EDGES)},
    "C7": {"n": C7_N, "edges": sorted(C7_EDGES)},
}


def all_pairs(n: int):
    return [(u, v) for u in range(n) for v in range(u + 1, n)]


def nonedges(n: int, edges):
    return [p for p in all_pairs(n) if p not in edges]


def adjacency(n: int, edges):
    adj = [[False] * n for _ in range(n)]
    for u, v in edges:
        adj[u][v] = adj[v][u] = True
    return adj


def is_cohom(f, source_n, source_edges, target_adj, target_n):
    """True iff f is a co-homomorphism: non-adjacent distinct pairs in the
    source map to distinct non-adjacent pairs in the target."""
    for u, v in all_pairs(source_n):
        if (u, v) not in source_edges:
            fu, fv = f[u], f[v]
            if fu == fv or target_adj[fu][fv]:
                return False
    return True


def is_hom(f, source_n, source_edges, target_adj):
    """Ordinary graph homomorphism: every source edge maps to a target edge."""
    for u, v in source_edges:
        if not target_adj[f[u]][f[v]]:
            return False
    return True


def cohom_search(source_name, target_name, collect_all=False):
    S = GRAPHS[source_name]
    T = GRAPHS[target_name]
    sn, tn = S["n"], T["n"]
    sedges = set(map(tuple, S["edges"]))
    tadj = adjacency(tn, T["edges"])
    total = 0
    count = 0
    first = None
    solutions = [] if collect_all else None
    for f in itertools.product(range(tn), repeat=sn):
        total += 1
        if is_cohom(f, sn, sedges, tadj, tn):
            count += 1
            if first is None or f < first:
                first = f
            if collect_all:
                solutions.append(list(f))
    return {"total_maps": total, "count": count, "lex_first": list(first) if first else None,
            "solutions": solutions}


def hom_search(source_name, target_name):
    S = GRAPHS[source_name]
    T = GRAPHS[target_name]
    sn, tn = S["n"], T["n"]
    sedges = set(map(tuple, S["edges"]))
    tadj = adjacency(tn, T["edges"])
    total = 0
    count = 0
    for f in itertools.product(range(tn), repeat=sn):
        total += 1
        if is_hom(f, sn, sedges, tadj):
            count += 1
    return {"total_maps": total, "count": count}


def edge_by_edge_cohom_certificate(source_name, target_name, f):
    S = GRAPHS[source_name]
    T = GRAPHS[target_name]
    sn, tn = S["n"], T["n"]
    sedges = set(map(tuple, S["edges"]))
    tedges = set(map(tuple, T["edges"]))
    adj = adjacency(tn, T["edges"])
    checks = []
    for u, v in all_pairs(sn):
        if (u, v) in sedges:
            continue
        fu, fv = f[u], f[v]
        pair = (min(fu, fv), max(fu, fv))
        checks.append({
            "source_pair": [u, v],
            "source_is_nonedge": True,
            "images": [fu, fv],
            "images_distinct": fu != fv,
            "target_pair": list(pair),
            "target_is_edge": pair in tedges,
            "target_pair_is_nonedge": bool(fu != fv and not adj[fu][fv]),
            "co_homomorphism_condition_holds": bool(fu != fv and not adj[fu][fv]),
        })
    # complement-homomorphism view: every edge of \bar{source} maps to an edge of \bar{target}
    comp_target_edges = set(map(tuple, nonedges(tn, T["edges"])))
    complement_checks = []
    for u, v in all_pairs(sn):
        if (u, v) in sedges:
            continue
        fu, fv = f[u], f[v]
        pair = (min(fu, fv), max(fu, fv))
        complement_checks.append({
            "bar_source_edge": [u, v],
            "mapped_to": list(pair),
            "is_bar_target_edge": pair in comp_target_edges,
        })
    all_ok = all(c["co_homomorphism_condition_holds"] for c in checks) and all(
        c["is_bar_target_edge"] for c in complement_checks)
    return {
        "map_as_list": list(f),
        "map_dict": {str(i): int(x) for i, x in enumerate(f)},
        "nonedge_edge_checks": checks,
        "complement_homomorphism_edge_checks": complement_checks,
        "num_source_nonedge_pairs_checked": len(checks),
        "num_complement_edges_checked": len(complement_checks),
        "all_checks_pass": bool(all_ok),
    }


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    root = find_campaign_root(HERE)
    gate_path = root / "checks" / "verify_candidate.py"
    gate_src = gate_path.read_text(encoding="utf-8")
    gate_version_match = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', gate_src)
    gate_version = gate_version_match.group(1) if gate_version_match else None

    # Parse the small-graph monotonicity pairs and comparison from gate v7 source.
    pairs_block = re.search(r"for lower_key, upper_key in \((.*?)\):", gate_src, re.S)
    pairs = re.findall(r'\("([^"]+)",\s*"([^"]+)"\)', pairs_block.group(1)) if pairs_block else []
    comparison_line = "v[lower_key] <= v[upper_key] + 1e-12"
    comparison_present = comparison_line in gate_src
    cmp_line_no = None
    for lineno, line in enumerate(gate_src.splitlines(), start=1):
        if comparison_line in line:
            cmp_line_no = lineno
            break

    # Exhaustive co-homomorphism searches.
    c_kbar3 = cohom_search("P6", "Kbar_3")
    c_c7 = cohom_search("P6", "C7")
    cert_kbar3 = edge_by_edge_cohom_certificate("P6", "Kbar_3", c_kbar3["lex_first"])
    cert_c7 = edge_by_edge_cohom_certificate("P6", "C7", c_c7["lex_first"])

    # Order disambiguation: reverse co-hom directions, ordinary homomorphisms,
    # and the other small-graph pairs cited by gate v7.
    rev_kbar3_to_p6 = cohom_search("Kbar_3", "P6")
    rev_c7_to_p6 = cohom_search("C7", "P6")
    hom_p6_kbar3 = hom_search("P6", "Kbar_3")
    hom_p6_c7 = hom_search("P6", "C7")

    # Tiny auxiliary graphs for the other gate v7 pairs: P3 and C4 to Kbar_2.
    aux = {
        "P3": {"n": 3, "edges": [[0, 1], [1, 2]]},
        "C4": {"n": 4, "edges": [[0, 1], [1, 2], [2, 3], [3, 0]]},
        "Kbar_2": {"n": 2, "edges": []},
    }
    saved_graphs = {k: GRAPHS[k] for k in GRAPHS}
    try:
        GRAPHS.update({
            k: {"n": v["n"], "edges": [tuple(e) for e in v["edges"]]} for k, v in aux.items()
        })
        cohom_p3_kbar2 = cohom_search("P3", "Kbar_2")
        cohom_c4_kbar2 = cohom_search("C4", "Kbar_2")
    finally:
        GRAPHS.clear()
        GRAPHS.update(saved_graphs)

    # Frozen Round-1 outputs of the two provisional Species-2 candidates.
    cand_dir = root / "runs" / "round1" / "pod2_vrana" / "candidates"
    cand_outputs = {}
    for cid in ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47"):
        p = cand_dir / cid / "output.json"
        out = json.loads(p.read_text(encoding="utf-8"))
        vals = out["values"]
        p6 = float(vals["P6"])
        kb3 = float(vals["Kbar_3"])
        c7 = float(vals["C7"])
        cand_outputs[cid] = {
            "output_json_sha256": sha256_of(p),
            "values": {"P6": p6, "Kbar_3": kb3, "C7": c7},
            "gate_v7_direction_P6_le_Kbar_3": "v['P6'] <= v['Kbar_3'] + 1e-12",
            "P6_minus_Kbar_3": p6 - kb3,
            "P6_le_Kbar_3_holds": bool(p6 <= kb3 + 1e-12),
            "gate_v7_direction_P6_le_C7": "v['P6'] <= v['C7'] + 1e-12",
            "P6_minus_C7": p6 - c7,
            "P6_le_C7_holds": bool(p6 <= c7 + 1e-12),
        }

    # Optional: fresh v7 gate runs saved alongside this script.
    actual_gate_runs = {}
    for cid in ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47"):
        gp = HERE / f"gate_v7_{cid}.json"
        if gp.is_file():
            gd = json.loads(gp.read_text(encoding="utf-8"))
            actual_gate_runs[cid] = {
                "file": gp.name,
                "sha256": sha256_of(gp),
                "gate_version": gd.get("gate_version"),
                "passed": gd.get("passed"),
                "failed_checks": gd.get("failed_checks"),
                "exit_code_of_evaluator": gd.get("run", {}).get("exit_code"),
            }

    pairs_ok = (("P6", "Kbar_3") in pairs) and (("P6", "C7") in pairs)
    all_cohom_exists = (c_kbar3["count"] > 0) and (c_c7["count"] > 0)

    result = {
        "task": "cohom_certificate_verification_II",
        "agent": "p3-w05",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "graph_order": {
            "name": "co-homomorphism order (Vrana C3/P4 order)",
            "definition": "X <= Y iff there exists f: V(X) -> V(Y) such that for all distinct u,v in V(X): uv not in E(X) implies f(u) != f(v) and f(u)f(v) not in E(Y).",
            "equivalent_complement_form": "X <= Y iff there exists a graph homomorphism f: bar(X) -> bar(Y) (edges of bar(X) map to edges of bar(Y)).",
            "monotonicity_direction": "For a co-homomorphism monotone upper-bound functional, X <= Y implies phi(X) <= phi(Y); gate v7 checks v[lower_key] <= v[upper_key] + 1e-12.",
            "gate_evidence": {
                "gate_file": "checks/verify_candidate.py",
                "gate_sha256": sha256_of(gate_path),
                "gate_version": gate_version,
                "small_graph_pairs_in_gate": [list(p) for p in pairs],
                "target_pairs_present_in_gate": pairs_ok,
                "comparison_source": comparison_line,
                "comparison_source_present": comparison_present,
                "comparison_source_line_number": cmp_line_no,
            },
        },
        "graphs": {
            "P6": {"n": P6_N, "edges": [list(e) for e in sorted(P6_EDGES)],
                   "nonedges": [list(e) for e in nonedges(P6_N, P6_EDGES)]},
            "Kbar_3": {"n": KBAR3_N, "edges": [list(e) for e in sorted(KBAR3_EDGES)],
                       "complement_edges": [list(e) for e in nonedges(KBAR3_N, KBAR3_EDGES)]},
            "C7": {"n": C7_N, "edges": [list(e) for e in sorted(C7_EDGES)],
                   "complement_edges": [list(e) for e in nonedges(C7_N, C7_EDGES)]},
        },
        "certificates": {
            "P6_le_Kbar_3": {
                "source": "P6", "target": "Kbar_3",
                "total_maps_enumerated": c_kbar3["total_maps"],
                "co_homomorphism_count": c_kbar3["count"],
                "lexicographically_first_map": c_kbar3["lex_first"],
                "exhaustive_search_proves_existence": bool(c_kbar3["count"] > 0),
                "explicit_map_check": cert_kbar3,
            },
            "P6_le_C7": {
                "source": "P6", "target": "C7",
                "total_maps_enumerated": c_c7["total_maps"],
                "co_homomorphism_count": c_c7["count"],
                "lexicographically_first_map": c_c7["lex_first"],
                "exhaustive_search_proves_existence": bool(c_c7["count"] > 0),
                "explicit_map_check": cert_c7,
            },
        },
        "order_disambiguation": {
            "cohom_P6_to_Kbar_3": c_kbar3["count"],
            "cohom_P6_to_C7": c_c7["count"],
            "cohom_Kbar_3_to_P6": rev_kbar3_to_p6["count"],
            "cohom_C7_to_P6": rev_c7_to_p6["count"],
            "ordinary_hom_P6_to_Kbar_3_edges_to_edges": hom_p6_kbar3["count"],
            "ordinary_hom_P6_to_C7_edges_to_edges": hom_p6_c7["count"],
            "other_gate_v7_cohom_counts": {
                "P3_to_Kbar_2": {"total_maps": cohom_p3_kbar2["total_maps"],
                                 "count": cohom_p3_kbar2["count"],
                                 "lex_first": cohom_p3_kbar2["lex_first"]},
                "C4_to_Kbar_2": {"total_maps": cohom_c4_kbar2["total_maps"],
                                 "count": cohom_c4_kbar2["count"],
                                 "lex_first": cohom_c4_kbar2["lex_first"]},
            },
            "conclusion": "Only the co-homomorphism (complement-homomorphism) order explains all four gate-v7 pairs: P6->Kbar_3 and P6->C7 exist, whereas ordinary homomorphisms P6->Kbar_3 do not exist (0 maps) and the reverse co-homomorphism C7->P6 does not exist (0 maps). P6 and Kbar_3 are in fact co-hom-equivalent (both directions exist: 6 and 24 maps).",
        },
        "gate_monotonicity_direction_confirmation": {
            "required_directions": {
                "P6_le_Kbar_3": "v['P6'] <= v['Kbar_3'] + 1e-12",
                "P6_le_C7": "v['P6'] <= v['C7'] + 1e-12",
            },
            "direction_confirmed_from_gate_source": bool(pairs_ok and comparison_present),
            "round1_candidate_values": cand_outputs,
            "fresh_gate_v7_runs": actual_gate_runs,
            "P2_W04_violates_P6_le_Kbar_3": not cand_outputs["P2-W04-CLOSEDWALK-FCC"]["P6_le_Kbar_3_holds"],
            "P2_W04_violates_P6_le_C7": not cand_outputs["P2-W04-CLOSEDWALK-FCC"]["P6_le_C7_holds"],
            "P2_W22_violates_P6_le_Kbar_3": not cand_outputs["P2-W22-MS-QUAD-47"]["P6_le_Kbar_3_holds"],
            "P2_W22_violates_P6_le_C7": not cand_outputs["P2-W22-MS-QUAD-47"]["P6_le_C7_holds"],
        },
        "conclusion": {
            "cohom_P6_to_Kbar_3_exists": bool(c_kbar3["count"] > 0),
            "cohom_P6_to_C7_exists": bool(c_c7["count"] > 0),
            "explicit_maps": {
                "P6_to_Kbar_3": c_kbar3["lex_first"],
                "P6_to_C7": c_c7["lex_first"],
            },
            "gate_direction_confirmed": bool(pairs_ok and comparison_present),
            "both_monotonicity_inequalities_are_vP6_le_vTarget": True,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
