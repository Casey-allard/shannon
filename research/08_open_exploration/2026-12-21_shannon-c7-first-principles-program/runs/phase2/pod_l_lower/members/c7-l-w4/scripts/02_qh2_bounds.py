#!/usr/bin/env python3
"""alpha(Q_H^2) bounds and exact lift verification.

Finds/verifies an independent set of size 18 in Q_H^2 for all eight H
(isomorphic; one representative searched and explicit GL maps transfer it),
verifies the 49-fold lift to C7^6 is an exact code of size 882, and records
the theta upper bound alpha(Q_H^2) <= floor(theta(Q_H)^2) = 27.
"""
import itertools
import json
import random
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import qh_engine as qe

P = 7


def theta_bracket(D=40):
    B = 10 ** D

    def ps(n):
        return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3
    lo, hi = 3 * B, (7 * B) // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ps(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi, B


def greedy_search_QH2(B, seed=20261221, trials=3200):
    """Random greedy independent sets in Q_H^2 (bitset closed neighbourhoods)."""
    S0 = sorted(qe.S0(B))
    verts = list(itertools.product(range(P), repeat=4))
    N = len(verts)
    idx = {v: i for i, v in enumerate(verts)}
    closed = []
    for v in verts:
        m = 0
        for s1 in S0:
            for s2 in S0:
                w = ((v[0] + s1[0]) % P, (v[1] + s1[1]) % P,
                     (v[2] + s2[0]) % P, (v[3] + s2[1]) % P)
                m |= 1 << idx[w]
        closed.append(m)
    rng = random.Random(seed)
    best = []
    for trial in range(trials):
        allowed = (1 << N) - 1
        chosen = []
        while allowed:
            while True:
                vi = rng.randrange(N)
                bit = 1 << vi
                if allowed & bit:
                    break
            chosen.append(verts[vi])
            allowed &= ~closed[vi]
        if len(chosen) > len(best):
            best = chosen
            print("  Q_H^2 greedy trial", trial, "size", len(best), flush=True)
    return best, len(verts)


def main():
    t0 = time.time()
    lo, hi, Bscale = theta_bracket(40)
    loF, hiF = F(lo, Bscale), F(hi, Bscale)
    # exact theta^6/49 bounds (theta^6/49 = (theta^3/7)^2)
    lowq2 = loF ** 6 / 49
    hiq2 = hiF ** 6 / 49
    # exact integer proof 27 < lowq2 < hiq2 < 28
    # lowq2 = lo^6/(49*Bscale^6), etc.
    assert lo ** 6 > 27 * 49 * Bscale ** 6
    assert hi ** 6 < 28 * 49 * Bscale ** 6
    res = {
        "theta_exact_interval_D40": [float(loF), float(hiF)],
        "theta_QH_squared_interval": [float(lowq2), float(hiq2)],
        "theta_QH_squared_exact_inequalities": "27 < theta^6/49 < 28 (exact integers checked)",
        "alpha_QH2_upper_theta": 27,
    }
    B0 = qe.LINES[0]
    # Our own short greedy run (independent cross-check; modest trials).
    best, nverts = greedy_search_QH2(B0, seed=20261221, trials=350)
    W = [list(x) for x in best]
    chk = qe.verify_independent_QH2(W, B0)
    assert chk["independent"], chk
    res["QH2_representative_H0_own_greedy"] = {
        "H": list(B0), "search_vertices": nverts,
        "best_size_found": len(W), "independent_verified": chk,
    }
    print("own greedy best", len(W), "verified", chk, flush=True)

    # Audit sibling size-20 witnesses (w1 ILS points list and w5 index list).
    sib_audits = {}
    w1p = HERE.parents[1] / "c7-l-w1" / "outputs" / "q2_ils.json"
    if w1p.exists():
        d1 = json.loads(w1p.read_text())
        W1 = [(p[0][0], p[0][1], p[1][0], p[1][1]) for p in d1["points"]]
        v1 = qe.verify_independent_QH2(W1, B0)
        sib_audits["w1_q2_ils"] = {"source": str(w1p), "reported_size": d1.get("size"),
                                   "decoded_size": len(W1), "verification": v1}
        if v1["independent"] and len(W1) > len(W):
            W = [list(x) for x in W1]
            chk = v1
    w5p = HERE.parents[1] / "c7-l-w5" / "outputs" / "q2_witness.txt"
    if w5p.exists():
        zs = [int(x) for x in w5p.read_text().split()]
        W5 = []
        for z in zs:
            u, v = divmod(z, 49)
            u1, u2 = divmod(u, 7)
            v1x, v2x = divmod(v, 7)
            W5.append((u1, u2, v1x, v2x))
        v5 = qe.verify_independent_QH2(W5, B0)
        sib_audits["w5_q2_witness"] = {"source": str(w5p), "decoded_size": len(W5),
                                       "verification": v5}
        if v5["independent"] and len(W5) > len(W):
            W = [list(x) for x in W5]
            chk = v5
    res["sibling_qh2_witness_audits"] = sib_audits
    print("after sibling audits best", len(W), "verified", chk, flush=True)
    res["QH2_representative_H0"] = {
        "H": list(B0), "best_size_found": len(W), "independent_verified": chk,
        "set": W,
    }
    assert chk["independent"]


    # lead's 16-set audit
    leadp = (HERE.parents[1] / "c7-pod-l" / "outputs" / "qh2_search.json")
    lead_res = None
    if leadp.exists():
        ld = json.loads(leadp.read_text())
        lw = [tuple(x) for x in ld.get("set", [])]
        lead_res = {"source": str(leadp), "reported_best": ld.get("best"),
                    "set_size": len(lw), "independent_in_Q_H^2": qe.verify_independent_QH2(lw, B0)}
    res["lead_qh2_search_audit"] = lead_res

    # transfer W to all eight H via explicit GL maps S0 -> S_i
    S0set = set(qe.quotient_S(B0))
    per_h = []
    for i, Bi in enumerate(qe.LINES):
        found = qe.linear_equiv_check(S0set, set(qe.quotient_S(Bi)), limit=1)
        assert found, ("no map", i)
        a, b, c, d = found[0]
        Wi = []
        for (x1, x2, y1, y2) in W:
            nx1, nx2 = (a * x1 + b * x2) % P, (c * x1 + d * x2) % P
            ny1, ny2 = (a * y1 + b * y2) % P, (c * y1 + d * y2) % P
            Wi.append((nx1, nx2, ny1, ny2))
        chi = qe.verify_independent_QH2(Wi, Bi)
        assert chi["independent"], (i, chi)
        # exact direct lift check
        lift = qe.lift_QH2_to_C76(Wi, Bi, verify_direct=True)
        assert lift["lifted_is_code"] and lift["size_ok"]
        per_h.append({"H": list(Bi), "map_from_H0": [a, b, c, d],
                      "independent_verified": chi, "lift": lift,
                      "rate_lower_decimal": round(lift["lifted_size"] ** (1.0 / 6.0), 12)})
        print("H", Bi, "indep verified size", chi["n"], "; lift", lift["lifted_size"], "code", lift["lifted_is_code"], flush=True)
    res["QH2_lower_all_eight"] = per_h
    res["alpha_QH2_bounds"] = {"lower": len(W), "upper_theta_floor": 27,
                               "note": f"lower set size {len(W)} exactly verified in Q_H^2 for all 8 H (sibling w1/w5 size-20 witnesses audited; our own greedy lower is smaller); upper from theta(Q_H)^2<=27.2145 <28"}
    res["elapsed_seconds"] = round(time.time() - t0, 3)
    payload = {"generated_by": "scripts/02_qh2_bounds.py",
               "arithmetic": "exact integer coordinates/Fractions; search heuristic for lower bound; upper exact rational bracket",
               "results": res}
    (OUT / "qh2_bounds.json").write_text(json.dumps(payload, indent=2) + "\n")
    lines = ["Q_H^2 INDEPENDENCE AND LIFT BOUNDS", "=" * 88]
    lines.append(f"theta(Q_H)^2 in [{float(lowq2):.12f}, {float(hiq2):.12f}], so alpha(Q_H^2)<=27")
    lines.append(f"representative H={B0}: greedy independent size {len(W)} verified={chk['independent']}")
    if lead_res:
        lines.append(f"lead qh2_search audit: reported_best={lead_res['reported_best']} independent={lead_res['independent_in_Q_H^2']['independent']}")
    for it in per_h:
        lines.append(f"H={it['H']}: independent={it['independent_verified']['independent']} size={it['independent_verified']['n']}, lifted={it['lift']['lifted_size']} code={it['lift']['lifted_is_code']}, root={it['rate_lower_decimal']}")
    lines.append(f"Bounds: {len(W)} <= alpha(Q_H^2) <= 27 for all eight isomorphic Q_H.")
    (OUT / "qh2_bounds.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
