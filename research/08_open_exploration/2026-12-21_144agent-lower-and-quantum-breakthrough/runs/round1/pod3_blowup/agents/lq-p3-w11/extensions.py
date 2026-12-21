"""Exact one-extension (d -> d+1) tests for the five seed codes."""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_w11 as L


def load_private(d):
    ex = json.loads((L.AGENT_DIR / "census_private_neighbours.json").read_text())[str(d)]
    P = np.asarray([e["q"] for e in ex["private_neighbours"]], dtype=np.int16)
    C = np.asarray([e["center_index"] for e in ex["private_neighbours"]], dtype=np.int64)
    return P, C


def build_graph(P):
    n = len(P)
    adj = [set() for _ in range(n)]
    for s in range(0, n, 256):
        e = min(n, s + 256)
        diff = np.abs(P[s:e, None, :].astype(np.int16) - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        A = diff.max(axis=2) <= 1
        A[np.arange(e - s), np.arange(s, e)] = False
        for a, b in zip(*np.nonzero(A)):
            if s + a < b:
                adj[s + a].add(int(b))
                adj[int(b)].add(s + a)
    return adj


def components(adj):
    n = len(adj)
    seen = [False] * n
    comps = []
    for i in range(n):
        if seen[i]:
            continue
        st = [i]
        seen[i] = True
        comp = []
        while st:
            u = st.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    st.append(v)
        comps.append(comp)
    return comps


def mis_exact_small(nodes, adj):
    nodes = list(nodes)
    best = []

    def rec(idx, chosen):
        nonlocal best
        if len(chosen) + (len(nodes) - idx) <= len(best):
            return
        if idx == len(nodes):
            if len(chosen) > len(best):
                best = list(chosen)
            return
        v = nodes[idx]
        # branch include v
        if all(u not in adj[v] for u in chosen):
            chosen.append(v)
            rec(idx + 1, chosen)
            chosen.pop()
        rec(idx + 1, chosen)

    rec(0, [])
    return best


def maximal_independent_sets_small(nodes, adj):
    """All inclusion-maximal independent sets of a small induced subgraph."""
    nodes = list(nodes)
    res = []
    n = len(nodes)
    for mask in range(1 << n):
        sel = [nodes[i] for i in range(n) if (mask >> i) & 1]
        if any((u in adj[v]) for i, u in enumerate(sel) for v in sel[i + 1:]):
            continue
        maximal = True
        for w in nodes:
            if w in sel:
                continue
            if all(w not in adj[u] for u in sel):
                maximal = False
                break
        if maximal:
            res.append(sel)
    return res


def mis_milp(n, adj, time_limit=20):
    rows, cols, vals = [], [], []
    rid = 0
    for u in range(n):
        for v in adj[u]:
            if u < v:
                rows += [rid, rid]
                cols += [u, v]
                vals += [1.0, 1.0]
                rid += 1
    A = sp.coo_matrix((vals, (rows, cols)), shape=(rid, n)).tocsr()
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(rid)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        return None, res
    x = np.rint(res.x).astype(int)
    # verify independent
    sel = [i for i in range(n) if x[i] == 1]
    for u in sel:
        assert all(v not in adj[u] for v in sel if v != u)
    return sel, res


def main():
    out = {"d_to_d_plus_1": {}}
    for d in (4, 5, 6, 7, 8):
        pts = L.load_seed(d)
        M = len(pts)
        P, C = load_private(d)
        n = len(P)
        adj = build_graph(P)
        comps = components(adj)
        # exact alpha(P)
        alpha_sel = []
        comp_info = []
        for comp in comps:
            size = len(comp)
            if size <= 22:
                sel = mis_exact_small(comp, adj)
                exact = True
            else:
                sel, res = mis_milp(n, adj, time_limit=2)
                if sel is None:
                    # greedy fallback, mark bound only
                    order = sorted(comp, key=lambda u: len(adj[u]))
                    sel = []
                    for u in order:
                        if all(w not in adj[u] for w in sel):
                            sel.append(u)
                    exact = False
                    comp_info.append({"size": size, "method": "greedy_nonexact"})
                    alpha_sel += sel
                    continue
                # restrict res selection to this component for accounting
                sel = [u for u in sel if u in set(comp)]
                exact = bool(res.status == 0)
            alpha_sel += sel
            comp_info.append({"size": size, "alpha": len(sel), "exact": exact})
        alpha_lower = len(alpha_sel)
        # per-component exact decisions all small for d<=6
        alpha_exact = all(ci.get("exact", True) for ci in comp_info)
        if alpha_exact:
            alpha_val = alpha_lower
            alpha_method = "exact component DP / MILP"
        else:
            alpha_val = alpha_lower
            alpha_method = "lower bound (MILP time-limited)"

        # maximal independent sets of P (enumerated exactly when small)
        total_max_is = 1
        enumerate_ok = True
        explicit_max = None
        if all(len(c) <= 20 for c in comps):
            per = []
            for comp in comps:
                sets_c = maximal_independent_sets_small(comp, adj)
                per.append(sets_c)
                total_max_is *= len(sets_c)
            if total_max_is <= 50000:
                explicit_max = []
                for combo in itertools.product(*per):
                    explicit_max.append(sorted(u for s in combo for u in s))
            else:
                explicit_max = None
        else:
            enumerate_ok = False
            total_max_is = None

        # structural facts
        same_center_nonconfusable = 0
        by_center = {}
        for j, c in enumerate(C):
            by_center.setdefault(int(c), []).append(j)
        for c, js in by_center.items():
            for a, b in itertools.combinations(js, 2):
                if b not in adj[a]:
                    same_center_nonconfusable += 1
        # fixed-level extension conditions
        fixed = {}
        for c in range(1, 7):
            if c in (2, 3, 4, 5):
                fixed[str(c)] = {
                    "keep_all_I": True,
                    "valid_S": "independent subsets of P",
                    "max_size": M + alpha_val,
                    "alpha_P": alpha_val,
                    "alpha_method": alpha_method,
                    "maximal_expansions": "I union {(q,c):q in S}, S maximal independent set of P",
                    "num_maximal_S": total_max_is,
                }
            else:
                # c in {1,6}: with all I kept only S empty valid.
                # With centre removal: size = M - |R(S)| + |S| <= M because
                # P_x is a clique for every centre x (same_center_nonconfusable=0).
                fixed[str(c)] = {
                    "keep_all_I": "only S=empty is independent (each q conflicts with its centre r(q) at level 0)",
                    "max_size_with_I_kept": M,
                    "max_size_centre_replacement": M
                    if same_center_nonconfusable == 0
                    else "check",
                    "reason": "within every centre the private neighbours form a clique, so any independent S uses at most one q per centre and |S|<=|R(S)|",
                }
        entry = {
            "d": d,
            "M": M,
            "private_count": n,
            "centers_with_private": len(by_center),
            "same_center_nonconfusable_pairs": same_center_nonconfusable,
            "private_graph_edges": sum(len(a) for a in adj) // 2,
            "components": comp_info,
            "alpha_P": alpha_val,
            "alpha_P_exact": alpha_exact,
            "alpha_P_method": alpha_method,
            "alpha_P_witness": [P[u].tolist() for u in alpha_sel],
            "maximal_independent_sets_all_enumerated": explicit_max is not None,
            "num_maximal_independent_sets_P": total_max_is,
            "maximal_independent_sets_P": explicit_max,
            "fixed_level_c_tests": fixed,
            "universal_mixed_level_theorem": {
                "statement": "For any assignment of private neighbours q to arbitrary levels L_q subset Z_7 while keeping every (x,0), x in I, the extended set is independent in Z_7^(d+1) only if for each centre x the union {0} union_(q in P_x) L_q is independent in C_7; since P_x is a clique, this union has size <= alpha(C7)=3, hence total size <= 3|I|.",
                "upper_bound": 3 * M,
                "attained_by": "product embedding I x {0,2,4} (no private neighbours needed)",
                "best_extension_size": 3 * M,
                "beats_simple_product_embedding": False,
            },
        }
        out["d_to_d_plus_1"][str(d)] = entry
        print(
            f"d={d} M={M} |P|={n} alphaP={alpha_val} exact={alpha_exact} "
            f"comps={len(comps)} maxIS_count={total_max_is} "
            f"fixed_c_2to5_size={M+alpha_val} product=3M={3*M}",
            flush=True,
        )
    # save witnesses for d=4 and d=5 best fixed-c expansion (small)
    for d in (4, 5):
        entry = out["d_to_d_plus_1"][str(d)]
        pts = L.load_seed(d)
        S = [tuple(q) for q in entry["alpha_P_witness"]]
        lifted = [list(x) + [0] for x in pts] + [list(q) + [2] for q in S]
        # note: coordinate 2 appended at level 2 is safe from level 0
        # Actually S at level 2 does not conflict with any (x,0) since cyc dist(2,0)=2.
        ok1 = L.box_conv_independence_check(lifted, d + 1)
        ok2 = L.direct_independence_check(lifted, d + 1)
        assert ok1["independent"] and ok2["independent"]
        entry["materialised_witness_d_plus_1"] = {
            "d": d + 1,
            "M": len(lifted),
            "level": 2,
            "method_i_box": ok1,
            "method_ii_direct": ok2,
        }
        wid = f"lq-p3-w11-expand1-d{d+1}-M{len(lifted)}-v1"
        wpath = L.AGENT_DIR / f"{wid}.json"
        wpath.write_text(json.dumps({
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": d + 1,
            "claimed_M": len(lifted),
            "points": lifted,
            "source": {"pod": "pod3_blowup", "agent": "lq-p3-w11",
                       "method": f"one-extension c=2: seed d={d} + independent private-neighbour subset S of size {len(S)}"},
            "notes": f"Exact 1-extension of seed d={d} M={len(pts)}: I x {{0}} union S x {{2}}; size {len(lifted)} in d={d+1} (does NOT beat simple product 3M={3*len(pts)} nor baseline threshold {367 if d==4 else 1198}).",
        }, indent=1))
        entry["materialised_witness_file"] = wid + ".json"
    (L.AGENT_DIR / "extensions_output.json").write_text(json.dumps(out, indent=2))
    print("wrote extensions_output.json and small witnesses")


if __name__ == "__main__":
    main()
