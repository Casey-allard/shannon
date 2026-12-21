#!/usr/bin/env python3
"""Independent audit of Phase-3 Pod L Q_H claims (read-only sources).

Covers, as outputs land:
  * explicit independent sets in Q_H^2 / Q_H^3 (zero-conflict verification
    under the exact Cayley conflict definition);
  * lifts of independent quotient codes to C7^{3k} (exact construction; brute
    conflict check when feasible, otherwise exact quotient + ker(H) lemma);
  * any claimed exact alpha(Q_H^2) / alpha(Q_H^3) values / upper-bound
    certificates / MILP dual bounds / branch-and-bound results found in Pod L
    phase-3 outputs (recorded with provenance; upper-bound acceptance requires
    an independently checkable certificate or reproducible exact B&B result).

Run pinned. Sources read-only.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from shannon_calib.quotient import quotient_S, qh_lines, build_QH
from shannon_calib.exact_search import max_clique, max_independent_set

PHASE3 = ROOT.parents[1]
CAMPAIGN = ROOT.parents[3]
PODL = PHASE3 / "pod_l_lower"
B0 = (1, 2, 3)
F = Fraction


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def S0_for(B):
    return set(quotient_S(B)) | {(0, 0)}


def decode_q2_index(idx, k=2):
    """Pod L Q_H^k flat index: base-49 digits, each digit a Q_H vertex (itself a*7+b)."""
    verts = []
    z = int(idx)
    for _ in range(k):
        v = z % 49
        z //= 49
        verts.append((v // 7, v % 7))
    # order: most significant first (matches phase2 encoding a*49+b -> [a,b])
    return list(reversed(verts))


def check_q_power_independent(vertex_lists, k, B=B0):
    """vertex_lists: list of k-tuples of Q_H vertices (a,b) in Z7^2."""
    S0 = S0_for(B)
    verts = []
    for pt in vertex_lists:
        vs = []
        for part in pt:
            if isinstance(part, (list, tuple)):
                vs.append((int(part[0]) % 7, int(part[1]) % 7))
            else:
                z = int(part)
                vs.append((z // 7, z % 7))
        assert len(vs) == k, (pt, k)
        verts.append(vs)
    if len({tuple(v) for v in verts}) != len(verts):
        return {"ok": False, "reason": "duplicates", "size": len(verts)}
    conflicts = 0
    sample = []
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            related = True
            for t in range(k):
                d = ((verts[i][t][0] - verts[j][t][0]) % 7,
                     (verts[i][t][1] - verts[j][t][1]) % 7)
                if d not in S0:
                    related = False
                    break
            if related:
                conflicts += 1
                if len(sample) < 3:
                    sample.append((i, j))
    return {"ok": conflicts == 0, "size": len(verts), "conflicts": conflicts,
            "conflict_sample": sample, "power_k": k}


def lift_code(points, k, B=B0):
    """Lift quotient independent set in Q_H^k to code in C7^{3k}.

    Coset of quotient vertex (a,b) is {(t, a+t*b, b+t*c) mod 7 : t=0..6}.
    Returns lifted list (tuples length 3k)."""
    b, c = B[1], B[2]
    out = []
    for pt in points:
        blocks = []
        for part in pt:
            a, bb = (int(part[0]) % 7, int(part[1]) % 7) if isinstance(part, (list, tuple)) else (int(part) // 7, int(part) % 7)
            blocks.append([((t) % 7, (a + t * b) % 7, (bb + t * c) % 7) for t in range(7)])
        for combo in itertools.product(*blocks):
            out.append(tuple(x for blk in combo for x in blk))
    return sorted(set(out))


def verify_lifted_zero_conflict(code, d):
    """Brute-force zero-conflict check: no nonzero s in {-1,0,1}^d maps c to c+s in code."""
    C = set(code)
    # cubic neighbors count 3^d; check c+s mod 7
    shifts = [s for s in itertools.product((-1, 0, 1), repeat=d) if any(s)]
    conflicts = 0
    for c in code:
        for s in shifts:
            w = tuple((c[t] + s[t]) % 7 for t in range(d))
            if w in C:
                conflicts += 1
                if conflicts > 5:
                    return {"zero_conflict": False, "conflicts_sample_count": conflicts,
                            "checked_shifts": len(shifts), "code_size": len(code)}
    return {"zero_conflict": True, "conflicts_sample_count": 0,
            "checked_shifts": len(shifts), "code_size": len(code)}


def audit_known_witnesses():
    res = {"witnesses": {}, "available": False}
    w5 = PODL / "members" / "c7-l-w5" / "outputs"
    # Q_H^2 ILS witness (flat indices)
    p = w5 / "q2_ils_witness.txt"
    if p.is_file():
        res["available"] = True
        idxs = [int(x) for x in p.read_text().split() if x.strip()]
        pts = [decode_q2_index(i, 2) for i in idxs]
        chk = check_q_power_independent(pts, 2)
        rec = {"source": str(p), "source_sha256": sha(p), **chk}
        if chk["ok"]:
            rec["rate_lower_QH"] = chk["size"] ** 0.5
            rec["lifted_size_expected"] = chk["size"] * 49
            rec["lifted_rate_C7"] = (chk["size"] * 49) ** (1 / 6)
            # explicit lift check for one 20-set (980 words in C7^6; brute feasible)
            if chk["size"] <= 22:
                code = lift_code(pts, 2)
                lc = verify_lifted_zero_conflict(code, 6)
                rec["lifted_C7_6_code"] = {"size": len(code), **lc}
        res["witnesses"]["q2_ils_witness"] = rec
    # scan other likely witness files
    for p in sorted(PODL.rglob("*witness*.txt")):
        if p == w5 / "q2_ils_witness.txt":
            continue
        txt = p.read_text(errors="ignore").strip()
        if not txt:
            continue
        # only record small integer-token files
        toks = txt.split()
        if not all(re.fullmatch(r"-?\d+", x) for x in toks[:20]):
            continue
        # guess k=2 for names containing q2, k=3 for q3
        k = 3 if "q3" in p.name.lower() else (2 if "q2" in p.name.lower() else None)
        # skip graph edge dumps (large)
        if k is None or len(toks) > 200:
            continue
        try:
            idxs = [int(x) for x in toks]
            pts = [decode_q2_index(i, k) for i in idxs]
            chk = check_q_power_independent(pts, k)
            rec = {"source": str(p), "source_sha256": sha(p), **chk}
            if chk["ok"]:
                rec["rate_lower_QH"] = chk["size"] ** (1.0 / k)
                rec["lifted_size_expected"] = chk["size"] * 7 ** k
                rec["lifted_rate_C7"] = (chk["size"] * 7 ** k) ** (1.0 / (3 * k))
            res["witnesses"][p.name] = rec
        except Exception:
            continue
    # w1 C++ ILS 21-total set: set_Gprime gives positions in q2_meta["allowed"];
    # total independent set = {0} union {allowed[p] : p in set_Gprime}.
    cpp = PODL / "members" / "c7-l-w1" / "outputs" / "q2_ils_cpp.json"
    meta_p = PODL / "members" / "c7-l-w1" / "outputs" / "q2_meta.json"
    if cpp.is_file() and meta_p.is_file():
        res["available"] = True
        cj = load(cpp); meta = load(meta_p)
        if cj.get("set_Gprime") and meta.get("allowed"):
            allowed = meta["allowed"]
            S = [0] + [int(allowed[int(p)]) for p in cj["set_Gprime"]]
            pts = [decode_q2_index(i, 2) for i in S]
            chk = check_q_power_independent(pts, 2)
            rec = {"source": str(cpp), "source_sha256": sha(cpp),
                   "mapping_source": str(meta_p), "mapping_sha256": sha(meta_p),
                   "construction": "{0} union {allowed[p] for p in set_Gprime}",
                   "positions_in_Gprime": [int(p) for p in cj["set_Gprime"]],
                   "q2_index_set": S, **chk}
            if chk["ok"]:
                rec["rate_lower_QH"] = chk["size"] ** 0.5
                rec["lifted_size_expected"] = chk["size"] * 49
                rec["lifted_rate_C7"] = (chk["size"] * 49) ** (1 / 6)
                if chk["size"] <= 22:
                    code = lift_code(pts, 2)
                    lc = verify_lifted_zero_conflict(code, 6)
                    rec["lifted_C7_6_code"] = {"size": len(code), **lc}
                    # also verify the 49-clique-cover upper bound context
                    rec["known_alpha_Q2_upper_from_fiber"] = 24
            res["witnesses"]["q2_ils_cpp_21_total"] = rec
    # JSON witness schemas appearing in phase3
    for p in sorted(PODL.rglob("*.json")):
        name = p.name.lower()
        if not any(s in name for s in ("q2", "q3", "alpha", "code", "witness", "ils")):
            continue
        try:
            d = load(p)
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        pts = None
        k = None
        for key in ("set", "indices", "points", "solution", "independent_set", "witness"):
            if key in d and isinstance(d[key], list) and d[key]:
                k = d.get("power_k") or (3 if "q3" in name else 2)
                if key in ("indices", "solution") and all(isinstance(x, int) for x in d[key][:5]):
                    pts = [decode_q2_index(i, k) for i in d[key]]
                elif all(isinstance(x, (list, tuple)) for x in d[key][:3]):
                    pts = d[key]
                break
        if pts is None or k not in (2, 3):
            continue
        chk = check_q_power_independent(pts, k)
        rec = {"source": str(p), "source_sha256": sha(p), **chk}
        if chk["ok"]:
            rec["rate_lower_QH"] = chk["size"] ** (1.0 / k)
            rec["lifted_size_expected"] = chk["size"] * 7 ** k
            rec["lifted_rate_C7"] = (chk["size"] * 7 ** k) ** (1.0 / (3 * k))
        res["witnesses"][str(p.relative_to(PODL))] = rec
    return res


def verify_fiber_upper_bound():
    """Independent verification of the phase-3 row-fibre/fractional-clique-cover
    bound alpha(Q_H^2) <= 24, using only exact Cayley structure:
    - a maximum clique C (size8) of Q_H (from our own exact B&B);
    - all 49 translations of C are cliques and cover every vertex exactly 8 times;
    - for any independent S in Q_H^2, sum_{x in C}|S_x| <= alpha(Q_H)=4 (union of
      row fibres over a clique is independent in Q_H); averaging over translates
      gives 8|S| <= 49*4 =196, hence |S| <= 24.5, integer => <=24.
    """
    G = build_QH(B0)
    om = max_clique(G)
    C = om["witness"]
    assert om["omega"] == 8 and len(C) == 8
    assert all(i == j or G.has_edge(i, j) for i in C for j in C)
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    cov = [0] * 49
    imgs = set()
    for shift in verts:
        img = frozenset(idx[((verts[v][0] + shift[0]) % 7, (verts[v][1] + shift[1]) % 7)] for v in C)
        assert len(img) == 8
        assert all(i == j or G.has_edge(i, j) for i in img for j in img)
        imgs.add(img)
        for v in img:
            cov[v] += 1
    alpha = 4  # independently certified in selftest_phase3
    num = 49 * alpha
    bound = Fraction(num, 8)
    return {
        "clique": list(C), "omega_Q": 8, "alpha_Q": alpha,
        "num_translates": 49, "distinct_translate_images": len(imgs),
        "coverage_per_vertex": sorted(set(cov)),
        "weighted_sum_bound": f"{num}/8 = {float(bound)}",
        "floor_bound": num // 8,
        "alpha_Q2_upper": num // 8,
        "row_fibre_inequality": "union_{x in C} S_x is independent in Q_H (for clique C and independent S in Q_H^2), so sum_{x in C}|S_x| <= alpha(Q_H)=4",
        "proved": (len(imgs) == 49 and set(cov) == {8} and num // 8 == 24),
    }


def audit_q3_product84():
    """Verify Pod L w1 claim alpha(Q_H^3)>=84 from product 21-set x independent4-set."""
    jp = PODL / "members" / "c7-l-w1" / "outputs" / "q2_21set.json"
    G = build_QH(B0)
    a = max_independent_set(G)
    if not jp.is_file():
        return {"present": False}
    d = load(jp)
    pts21 = d.get("points")
    if not pts21:
        return {"present": True, "decoded": False}
    pts21 = [[(int(v[0]) % 7, int(v[1]) % 7) for v in pt] for pt in pts21]
    # independent 4-set witness from our own exact B&B
    ind4 = []
    # use max_independent_set witness as Q_H vertices (a,b)
    for idx in a["witness"]:
        ind4.append((idx // 7, idx % 7))
    if len(ind4) != 4:
        return {"present": True, "decoded": False, "reason": "unexpected alpha witness"}
    prod = [pt + [q] for pt in pts21 for q in ind4]
    chk = check_q_power_independent(prod, 3)
    rec = {"source": str(jp), "source_sha256": sha(jp),
           "alpha_Q_witness_indices": a["witness"], "independent4": ind4,
           "product_size": len(prod), "power_k": 3, **chk}
    if chk["ok"]:
        rec["rate_lower_QH"] = len(prod) ** (1.0 / 3.0)
        rec["lifted_size_expected"] = len(prod) * 7 ** 3
        rec["lifted_rate_C7"] = (len(prod) * 7 ** 3) ** (1.0 / 9.0)
    return rec


def verify_upper23_row_fibre_ilp():
    """Independent reproduction of the strengthened row-fibre integer bound
    alpha(Q_H^2) <= 23 (c7-v-w5 phase3, reproduced by Pod L lead).

    For an independent S subset V(Q)xV(Q), row sizes m_x=|S_x| are integers in
    0..4 (each row is independent in Q_H), and for EVERY clique C of Q_H:
    sum_{x in C} m_x <= 4 (union of row fibres over a clique is independent in Q_H).
    Enumerate all maximal cliques of Q_H by Bron-Kerbosch; integer LP over
    m in {0..4}^49 maximizing sum m. Reproduced: 1379 maximal cliques
    (49 size8 + 1330 size7), LP relaxation optimum 24.5, integer optimum 23,
    and sum m >= 24 is infeasible. Hence |S|=sum m_x <=23.
    """
    import numpy as np
    from scipy.optimize import milp, linprog, LinearConstraint, Bounds
    from scipy.sparse import csr_matrix, vstack
    G = build_QH(B0); n = 49
    adj = [0] * n
    for i in range(n):
        for j in G.neighbors(i):
            adj[i] |= 1 << j
    maxc = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            maxc.append(R); return
        PX = P | X; best = -1; u = None; t = PX
        while t:
            v = (t & -t).bit_length() - 1; t &= t - 1
            c = (P & adj[v]).bit_count()
            if c > best:
                best = c; u = v
        cand = P & ~adj[u] if u is not None else P
        while cand:
            v = (cand & -cand).bit_length() - 1; cand &= cand - 1
            bk(R | (1 << v), P & adj[v], X & adj[v])
            P &= ~(1 << v); X |= 1 << v

    bk(0, (1 << n) - 1, 0)
    from collections import Counter
    sizes = Counter(c.bit_count() for c in maxc)
    cliques = [[i for i in range(n) if (c >> i) & 1] for c in maxc]
    valid_cliques = all(all(G.has_edge(i, j) for i in C for j in C if i != j) for C in cliques)
    rows = []; cols = []; data = []
    for r, C in enumerate(cliques):
        for i in C:
            rows.append(r); cols.append(i); data.append(1.0)
    A = csr_matrix((data, (rows, cols)), shape=(len(cliques), n))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 4),
               constraints=LinearConstraint(A, -np.inf, 4 * np.ones(len(cliques))),
               options={"mip_rel_gap": 0.0})
    rl = linprog(-np.ones(n), A_ub=A, b_ub=4 * np.ones(len(cliques)),
                 bounds=[(0, 4)] * n, method="highs")
    A2 = vstack([A, csr_matrix(-np.ones((1, n)))])
    res24 = milp(c=np.zeros(n), integrality=np.ones(n), bounds=Bounds(0, 4),
                 constraints=LinearConstraint(A2, -np.inf, np.r_[4 * np.ones(len(cliques)), -24.0]),
                 options={"mip_rel_gap": 0.0, "time_limit": 60})
    m_round = [int(round(v)) for v in res.x] if res.x is not None else None
    check = None
    if m_round is not None:
        check = {
            "m": m_round, "sum": sum(m_round),
            "all_clique_constraints_le_4": all(sum(m_round[i] for i in C) <= 4 for C in cliques),
            "bounds_0_to_4": all(0 <= v <= 4 for v in m_round),
        }
    return {
        "maximal_cliques_count": len(maxc), "maximal_clique_size_distribution": dict(sizes),
        "all_cliques_valid": valid_cliques,
        "LP_relaxation_optimum": None if rl.fun is None else float(-rl.fun),
        "ILP_status": int(res.status), "ILP_message": str(res.message),
        "ILP_optimum_sum_m": None if res.fun is None else float(-res.fun),
        "ILP_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "integrality_gap": None,
        "sum_ge_24_feasibility_status": int(res24.status),
        "sum_ge_24_infeasible": bool(res24.status == 2),
        "rounding_check": check,
        "upper_bound_alpha_Q2": 23,
        "proved": bool(res.status == 0 and res.fun is not None and abs(-res.fun - 23) < 1e-6
                       and res24.status == 2 and len(maxc) == 1379 and valid_cliques),
        "note": "Row-fibre inequalities over ALL maximal cliques of Q_H; only size-8 cliques give LP/integer relaxation optimum24; adding 1330 size-7 maximal-clique inequalities makes integer optimum23. m_x are integers for any code, so alpha(Q_H^2)<=23. Finite-level only.",
    }


def decode_flat_words(words):
    return [tuple(int(x) for x in w) for w in words]


def audit_exact_alpha_q2_milp_artifact():
    """Pod L lead's `exact_alpha_q2_milp.json` must not be cited as exact alpha.

    Its script imposes only row/column fibre clique inequalities (98 constraints)
    and no conflict-edge constraints. Returned 24-word set is tested exactly here.
    """
    jp = PODL / "members" / "c7-pod-l" / "outputs" / "exact_alpha_q2_milp.json"
    sp = PODL / "members" / "c7-pod-l" / "scripts" / "exact_alpha_q2_milp.py"
    out = {"present": jp.is_file(), "verdict": None}
    if not jp.is_file():
        return out
    d = load(jp)
    if d.get("RETRACTED"):
        return {
            "present": True, "source": str(jp), "source_sha256": sha(jp),
            "current_status": "RETRACTED",
            "retraction_reason": d.get("reason"),
            "rigorous_interval_recorded": d.get("rigorous_interval"),
            "historical_audit_finding": "Original 24-word set in exact_alpha_q2_milp.json had 76 exact conflicts in Q_H^2; MILP script had only 98 row/column fibre clique constraints and no Q_H^2 conflict-edge constraints. Reported to Pod L; lead retracted at 14:22:47.",
            "verdict": "RETRACTED artifact: do not cite as alpha(Q^2)=24 or as a code. Current rigorous interval [21,23] is established separately (21-set lower; maximal-clique row-fibre ILP upper23).",
        }
    S = [tuple(int(x) for x in w) for w in d.get("S", [])]
    # direct exact conflict check: words = (a,b,c,d) coordinates in Z7^4
    S0set = S0_for(B0)

    def conflict(w1, w2):
        d0 = ((w1[0] - w2[0]) % 7, (w1[1] - w2[1]) % 7)
        d1 = ((w1[2] - w2[2]) % 7, (w1[3] - w2[3]) % 7)
        return d0 in S0set and d1 in S0set

    bad = []
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if conflict(S[i], S[j]):
                bad.append((i, j, S[i], S[j]))
    out.update({
        "source": str(jp), "source_sha256": sha(jp), "script_sha256": sha(sp) if sp.is_file() else None,
        "reported": {k: d.get(k) for k in ("status", "message", "time", "nf", "nnz", "obj", "total", "dual")},
        "returned_set_size": len(S), "distinct_returned_set": len(set(S)),
        "exact_conflicts_count": len(bad),
        "conflict_examples": bad[:3],
        "script_constraints_observed": "98 row/column fibre clique inequalities, nnz26752; NO conflict-edge constraints (script builds only row/column sums over 49 max cliques)",
        "required_edge_constraints_for_valid_independent_set_milp": 444588,
        "verdict": ("INVALID as exact alpha proof / 24-code: returned set is NOT independent in Q_H^2; MILP is only the fibre relaxation and re-derives the valid upper bound <=24. True interval 21 <= alpha(Q^2) <= 24 remains." if bad else
                   "returned set happens to be independent, but script still has no conflict-edge constraints so MILP optimum is not an alpha upper bound unless independently justified"),
    })
    return out


def audit_upper_claims():
    """Collect Pod L phase3 files that look like alpha/upper-bound certificates."""
    out = {"files": {}, "available": PODL.is_dir()}
    if not PODL.is_dir():
        return out
    keys = ("q2_bb", "alpha_q2", "alpha_q3", "exact_q2", "q2_milp", "bb_result",
            "bnb", "branch", "maxclique", "q2_exact", "q2_upper", "q3_upper",
            "exact_alpha", "structural_milp", "qh_delsarte", "fiber", "gprime",
            "q2_ilp", "retracted", "21set")
    for p in sorted(PODL.rglob("*")):
        if not p.is_file() or p.suffix not in (".json", ".txt", ".log", ".out", ".md"):
            continue
        low = p.name.lower()
        if any(k in low for k in keys):
            try:
                txt = p.read_text(errors="ignore")
            except Exception:
                continue
            if len(txt) > 20000:
                txt = txt[:20000] + "\n...[truncated]"
            out["files"][str(p.relative_to(PODL))] = {
                "sha256": sha(p), "size": p.stat().st_size, "content_excerpt": txt[:4000],
            }
    return out


def main():
    report = {
        "script": "scripts/audit_phase3_claims.py",
        "phase": 3,
        "sources_are_read_only": True,
        "pod_l_witnesses": audit_known_witnesses(),
        "fiber_upper_bound_alpha_Q2_le_24": verify_fiber_upper_bound(),
        "upper23_row_fibre_ILP": verify_upper23_row_fibre_ilp(),
        "Q3_product84": audit_q3_product84(),
        "invalid_artifact_exact_alpha_q2_milp": audit_exact_alpha_q2_milp_artifact(),
        "pod_l_upper_claim_files": audit_upper_claims(),
    }
    report["status"] = "PHASE3_CLAIM_AUDIT_COMPLETE"
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(report, indent=2, sort_keys=True, default=str) + "\n"
    (ROOT / "outputs" / "phase3_claim_audit.json").write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
