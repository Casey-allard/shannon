#!/usr/bin/env python3
"""Co-hom certificate verification I: P3 <= Kbar_2 and C4 <= Kbar_2.

Independent, exact, exhaustive verification of the two small-graph
co-homomorphisms used by gate v7 (`checks/verify_candidate.py`,
GATE_VERSION = "2026-12-20-v7") for the co-homomorphism monotonicity checks
`v[P3] <= v[Kbar_2]` and `v[C4] <= v[Kbar_2]`.

Graph order used by gate v7 (Vrana co-homomorphism order):
    G <= H   iff   there exists a graph homomorphism  bar(G) -> bar(H),
where bar(G) is the complement graph of G.  Equivalently, there is a map
f: V(G) -> V(H) sending every independent set of G to an independent set of H
(equivalently, every edge of bar(G) to an edge of bar(H)).

For each relation the script enumerates EVERY vertex map f: V(G) -> V(H)
(|V(H)|^|V(G)| maps: 8 for P3->Kbar_2 and 16 for C4->Kbar_2), checks every
edge of bar(G) edge-by-edge against bar(H), records ALL valid homomorphisms,
checks the equivalent independent-set formulation on every independent set of
G, and emits a machine-checkable certificate JSON.

It also reads the gate-v7 source (read-only) to confirm the exact monotonicity
directions/check ids and reads the frozen Round-1 outputs of
P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47 (read-only) to show which values
those directions compare.  No Round-1 artifact is modified.

Usage (hygiene):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Prints ONLY one JSON object (the certificate) to stdout and writes the same
text to certificate.json next to this script.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import re
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Graph definitions.  Vertices are 0..n-1.  Undirected simple graphs.
# ---------------------------------------------------------------------------
GRAPHS = {
    "P3": {
        "n": 3,
        "edges": [(0, 1), (1, 2)],
        "description": "path on 3 vertices 0-1-2",
    },
    "C4": {
        "n": 4,
        "edges": [(0, 1), (1, 2), (2, 3), (3, 0)],
        "description": "cycle on 4 vertices 0-1-2-3-0",
    },
    "Kbar_2": {
        "n": 2,
        "edges": [],
        "description": "empty graph on 2 vertices (no edges)",
    },
}

RELATIONS = [
    ("P3", "Kbar_2"),
    ("C4", "Kbar_2"),
]


def edge_set(edges):
    return {(min(u, v), max(u, v)) for u, v in edges}


def complement_edges(n, edges):
    E = edge_set(edges)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in E]


def independent_sets(n, edges):
    """All independent sets of G as sorted tuples (empty set included)."""
    E = edge_set(edges)
    out = []
    for size in range(n + 1):
        for S in itertools.combinations(range(n), size):
            ok = True
            for i in range(len(S)):
                for j in range(i + 1, len(S)):
                    if (S[i], S[j]) in E:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                out.append(list(S))
    return out


def check_hom_map(f, Gbar_edges, Hbar_edges):
    """Edge-by-edge check that f is a graph homomorphism bar(G) -> bar(H)."""
    details = []
    for u, v in Gbar_edges:
        a, b = int(f[u]), int(f[v])
        tgt = (min(a, b), max(a, b))
        is_target_edge = (a != b) and (tgt in Hbar_edges)
        details.append(
            {
                "source_edge_bar_G": [int(u), int(v)],
                "images": [a, b],
                "target_pair": [tgt[0], tgt[1]],
                "target_pair_is_edge_in_bar_H": bool(is_target_edge),
                "pass": bool(is_target_edge),
            }
        )
    return all(d["pass"] for d in details), details


def check_independent_image(f, indep_sets_G, H_edges):
    """Equivalent formulation: images of all independent sets of G are independent in H."""
    failures = []
    for I in indep_sets_G:
        img = [int(f[u]) for u in I]
        for i in range(len(img)):
            for j in range(i + 1, len(img)):
                a, b = img[i], img[j]
                pair = (min(a, b), max(a, b))
                if a == b or pair in H_edges:
                    failures.append({"independent_set_G": I, "images": img})
    return len(failures) == 0, failures


def analyze_relation(gname, hname):
    G, H = GRAPHS[gname], GRAPHS[hname]
    nG, nH = G["n"], H["n"]
    Gbar = complement_edges(nG, G["edges"])
    Hbar = complement_edges(nH, H["edges"])
    Gbar_set, Hbar_set = edge_set(Gbar), edge_set(Hbar)
    H_edges = edge_set(H["edges"])
    indep_G = independent_sets(nG, G["edges"])

    total_maps = nH ** nG
    tested = 0
    valid_hom = []
    hom_details_by_map = {}
    indep_preserving = []
    for f in itertools.product(range(nH), repeat=nG):
        tested += 1
        ok_hom, details = check_hom_map(f, Gbar, Hbar_set)
        ok_ind, _fail = check_independent_image(f, indep_G, H_edges)
        if ok_hom:
            valid_hom.append(list(f))
            hom_details_by_map[tuple(f)] = details
        if ok_ind:
            indep_preserving.append(list(f))
        if ok_hom != ok_ind:
            raise AssertionError(
                f"formulations disagree on {gname}->{hname} map {f}: hom={ok_hom} indep={ok_ind}"
            )
    if tested != total_maps:
        raise AssertionError("enumeration count mismatch")
    if not valid_hom:
        raise AssertionError(f"no homomorphism found for {gname} <= {hname}")
    if sorted(map(tuple, valid_hom)) != sorted(map(tuple, indep_preserving)):
        raise AssertionError("hom and independent-set valid map sets differ")

    # Lexicographically first valid map as witness (deterministic).
    witness = valid_hom[0]
    witness_ok, witness_edge_checks = check_hom_map(
        witness, Gbar, Hbar_set
    )
    witness_ind_ok, witness_ind_fail = check_independent_image(
        witness, indep_G, H_edges
    )
    if not (witness_ok and witness_ind_ok):
        raise AssertionError("witness failed verification")

    # Explicitly also record the canonical maps cited elsewhere, if valid.
    canonical = {
        "P3": [0, 0, 1],
        "C4": [0, 0, 1, 1],
    }.get(gname)
    canonical_valid = bool(canonical is not None and list(canonical) in valid_hom)
    canonical_edge_checks = None
    if canonical is not None:
        ok_c, det_c = check_hom_map(canonical, Gbar, Hbar_set)
        canonical_edge_checks = {"map": list(canonical), "pass": bool(ok_c), "edge_checks": det_c}

    return {
        "relation": f"{gname} <= {hname}",
        "lower_graph": gname,
        "upper_graph": hname,
        "order_definition": f"{gname} <= {hname} iff there exists a graph homomorphism bar({gname}) -> bar({hname})",
        "source_graph": {
            "name": gname,
            "n_vertices": nG,
            "edges": [list(e) for e in G["edges"]],
            "complement_edges": [list(e) for e in Gbar],
            "description": G["description"],
        },
        "target_graph": {
            "name": hname,
            "n_vertices": nH,
            "edges": [list(e) for e in H["edges"]],
            "complement_edges": [list(e) for e in Hbar],
            "description": H["description"],
        },
        "exhaustive_search": {
            "domain": f"all maps V({gname}) -> V({hname})",
            "total_maps_formula": f"|V({hname})|^|V({gname})| = {nH}^{nG} = {total_maps}",
            "total_maps_enumerated": tested,
            "valid_homomorphism_count": len(valid_hom),
            "valid_homomorphisms_barG_to_barH": valid_hom,
            "invalid_map_count": total_maps - len(valid_hom),
            "existence_verified": True,
            "enumeration_is_exhaustive": True,
        },
        "witness_map_barG_to_barH": witness,
        "witness_edge_by_edge_check": {
            "num_complement_edges_of_source_checked": len(Gbar),
            "all_pass": bool(witness_ok),
            "checks": witness_edge_checks,
        },
        "independent_set_formulation_check": {
            "formulation": f"f: V({gname}) -> V({hname}) sends every independent set of {gname} to an independent set of {hname}",
            "independent_sets_of_source": indep_G,
            "maps_preserving_all_independent_sets": len(indep_preserving),
            "valid_maps_for_independent_set_formulation": indep_preserving,
            "sets_of_valid_maps_agree_with_hom_formulation": True,
            "witness_all_pass": bool(witness_ind_ok),
            "witness_failures": witness_ind_fail,
        },
        "canonical_map_check": canonical_edge_checks,
        "canonical_map_valid": canonical_valid,
    }


def find_repo_root() -> Path:
    starts = [Path(__file__).resolve().parent, Path.cwd().resolve()]
    for start in starts:
        cur = start
        while True:
            if (cur / "lakefile.toml").is_file():
                return cur
            if cur.parent == cur:
                break
            cur = cur.parent
    raise RuntimeError("lakefile.toml not found walking up from script or cwd")


def main() -> int:
    here = Path(__file__).resolve().parent
    repo = find_repo_root()
    campaign = repo / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    gate_path = campaign / "checks" / "verify_candidate.py"
    gate_text = gate_path.read_text(encoding="utf-8")
    gate_sha = hashlib.sha256(gate_path.read_bytes()).hexdigest()
    gate_lines = gate_text.splitlines()

    m = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', gate_text)
    if not m:
        raise AssertionError("GATE_VERSION not found in gate source")
    gate_version = m.group(1)

    # Confirm the gate's exact pair list and inequality direction in its source.
    pair_lines = {}
    for i, line in enumerate(gate_lines, start=1):
        if '("P3", "Kbar_2")' in line:
            pair_lines["P3_le_Kbar_2"] = {"line": i, "text": line.strip()}
        if '("C4", "Kbar_2")' in line:
            pair_lines["C4_le_Kbar_2"] = {"line": i, "text": line.strip()}
    if len(pair_lines) != 2:
        raise AssertionError(f"gate v7 pair lines not both found: {pair_lines}")

    direction_line = None
    check_id_line = None
    for i, line in enumerate(gate_lines, start=1):
        if "v[lower_key] <= v[upper_key]" in line:
            direction_line = {"line": i, "text": line.strip()}
        if "gate0.monotonicity.{lower_key}_le_{upper_key}" in line:
            check_id_line = {"line": i, "text": line.strip()}
    if direction_line is None or check_id_line is None:
        raise AssertionError("gate monotonicity inequality/check-id lines not found")
    if gate_version != "2026-12-20-v7":
        raise AssertionError(f"unexpected gate version: {gate_version}")

    # Frozen Round-1 values, read-only, to confirm the comparison direction.
    frozen = {}
    r1 = campaign / "runs/round1/pod2_vrana/candidates"
    for cid in ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47"):
        p = r1 / cid / "output.json"
        obj = json.loads(p.read_text(encoding="utf-8"))
        frozen[cid] = {
            "path": str(p.relative_to(repo)),
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            "values": obj["values"],
        }

    relations = [analyze_relation(g, h) for g, h in RELATIONS]

    directions = []
    for rel in relations:
        lower = rel["lower_graph"]
        upper = rel["upper_graph"]
        cid = f"gate0.monotonicity.{lower}_le_{upper}"
        d = {
            "lower_key": lower,
            "upper_key": upper,
            "relation": rel["relation"],
            "required_by_gate": f"v[{lower}] <= v[{upper}] + 1e-12",
            "gate_check_id": cid,
            "order_verified_by_certificate": True,
            "gate_pair_source_line": pair_lines[f"{lower}_le_{upper}"],
        }
        for cand_id, fo in frozen.items():
            vals = fo["values"]
            lo, hi = float(vals[lower]), float(vals[upper])
            d.setdefault("frozen_round1_value_checks", {})[cand_id] = {
                "lower_value": lo,
                "upper_value": hi,
                "lhs_minus_rhs": lo - hi,
                "passes_gate_inequality": bool(lo <= hi + 1e-12),
                "violated": bool(lo > hi + 1e-12),
            }
        directions.append(d)

    all_edge_checks_pass = all(
        rel["witness_edge_by_edge_check"]["all_pass"] for rel in relations
    )
    cert = {
        "certificate_type": "cohomomorphism_exhaustive_verification",
        "certificate_id": "P3-W04-COHOM-CERT-I",
        "workstream": "refutation_audit",
        "agent": "p3-w04",
        "pod": "pod3_globald",
        "scope": "Co-hom certificate verification I: P3 <= Kbar_2 and C4 <= Kbar_2 (gate v7)",
        "order_definition": {
            "name": "Vrana co-homomorphism order",
            "definition": "G <= H iff there exists a graph homomorphism bar(G) -> bar(H), where bar(G) denotes the complement graph of G",
            "equivalent_definition": "there is a map f: V(G) -> V(H) sending every independent set of G to an independent set of H",
            "source": {
                "used_by": "gate v7 monotonicity checks",
                "gate_file": str(gate_path.relative_to(repo)),
                "gate_sha256": gate_sha,
                "gate_version": gate_version,
                "pair_lines": pair_lines,
                "inequality_line": direction_line,
                "check_id_line": check_id_line,
                "note": "The gate source hard-codes the pair list (P3,Kbar_2),(C4,Kbar_2),(P6,Kbar_3),(P6,C7) and the inequality v[lower_key] <= v[upper_key] + 1e-12; it stores no maps. This certificate independently supplies exhaustive map existence checks for the first two pairs.",
            },
            "direction_meaning": "The verified existence of hom(bar(G)->bar(H)) yields the gate direction v[G] <= v[H] for any co-homomorphism-monotone spectral point.",
        },
        "relations": relations,
        "gate_monotonicity_direction_confirmation": {
            "gate_version": gate_version,
            "gate_check_ids": [d["gate_check_id"] for d in directions],
            "gate_inequality_template": "v[lower_key] <= v[upper_key] + 1e-12",
            "meaning": "lower relation key G is the <= side; upper key H is the >= side",
            "directions": directions,
            "frozen_round1_outputs": frozen,
        },
        "summary": {
            "relations_requested": ["P3 <= Kbar_2", "C4 <= Kbar_2"],
            "relations_verified": [rel["relation"] for rel in relations],
            "all_relations_verified": all(
                rel["exhaustive_search"]["existence_verified"] for rel in relations
            ),
            "all_witness_edge_checks_pass": all_edge_checks_pass,
            "total_maps_enumerated": sum(
                rel["exhaustive_search"]["total_maps_enumerated"] for rel in relations
            ),
            "valid_homomorphism_counts": {
                rel["relation"]: rel["exhaustive_search"]["valid_homomorphism_count"]
                for rel in relations
            },
            "gate_directions_confirmed": [
                f"v[{d['lower_key']}] <= v[{d['upper_key']}]" for d in directions
            ],
            "p2_w04_violations_on_these_two_directions": {
                rel["relation"]: bool(
                    directions[k]["frozen_round1_value_checks"]["P2-W04-CLOSEDWALK-FCC"]["violated"]
                )
                for k, rel in enumerate(relations)
            },
            "p2_w22_violations_on_these_two_directions": {
                rel["relation"]: bool(
                    directions[k]["frozen_round1_value_checks"]["P2-W22-MS-QUAD-47"]["violated"]
                )
                for k, rel in enumerate(relations)
            },
            "note": "P2-W22-MS-QUAD-47 has P3=C4=Kbar_2=2 and satisfies these two directions; it is refuted by the other gate-v7 pairs P6<=Kbar_3 and P6<=C7, which are outside this certificate's scope. P2-W04-CLOSEDWALK-FCC violates both P3<=Kbar_2 and C4<=Kbar_2.",
        },
        "status": "computer-assisted (exact arithmetic)",
        "falsifier": "A single map in the exhaustive list that fails an edge check, or a missing homomorphism in the full enumeration of all 8 (P3->Kbar_2) or 16 (C4->Kbar_2) vertex maps, or an error in the order definition G<=H iff hom(bar(G)->bar(H)), or a mismatch with the gate-v7 inequality v[lower]<=v[upper]+1e-12 would refute this certificate. Directly: check that bar(P3) has the single edge {0,2} and bar(C4) has edges {0,2},{1,3}, that bar(Kbar_2)=K2 has edge {0,1}, and that maps [0,0,1] and [0,0,1,1] preserve those edges.",
        "finite_exact_only": True,
        "not_a_theta_bound": True,
    }

    text = json.dumps(cert, indent=2, sort_keys=False) + "\n"
    (here / "certificate.json").write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
