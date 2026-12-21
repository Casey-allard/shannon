#!/usr/bin/env python3
"""Exact blocker-count structure of the d10 Gao seed using the 7-block
Cartesian decomposition.

For a cell z=(u,v) in Z7^5 x Z7^5, its blocker set is
  Blk(u,v) = { (a,c) in seed : a in N[u], c in N[v] }.
Since seed = disjoint union of blocks A_i x C_i,
  |Blk(u,v)| = sum_i |D_{A_i}(u)| * |D_{C_i}(v)|,
where D_A(u) = A cap N[u].
We compute m_A(u)=|D_A(u)| for all u in Z7^5 and all 7 factor sets, group u by
signature, then compute the exact histogram of blocker counts over all 7^10
cells.  This also enumerates all private neighbours (blocker count 1).
"""
import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"
GADGET = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w07" / "gadget.json"

D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


def dec(i):
    p = [0] * 5
    for k in range(4, -1, -1):
        p[k] = i % 7
        i //= 7
    return tuple(p)


def nbidx(p):
    return [enc(tuple((p[k] + dl[k]) % 7 for k in range(5))) for dl in D5]


def main():
    t0 = time.time()
    g = json.loads(GADGET.read_text())
    I = [tuple(x) for x in g["I"]]
    R = [tuple(x) for x in g["R"]]
    PH = [tuple(x) for x in g["P_H"]]
    PV = [tuple(x) for x in g["P_V"]]
    X0 = [tuple(x) for x in g["X0"]]
    XH = [tuple(x) for x in g["XH"]]
    XV = [tuple(x) for x in g["XV"]]
    B = [x for x in I if x not in set(R)]
    sets = {"B": B, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV}
    names = ["B", "R", "PH", "PV", "X0", "XH", "XV"]
    blk = [("B", "B"), ("R", "X0"), ("PH", "XH"), ("PV", "XV"),
           ("X0", "R"), ("XH", "PV"), ("XV", "PH")]

    # m_A(u) and D_A(u) for each u
    # build for each u the list of A-points in N[u]
    D = {name: [[] for _ in range(16807)] for name in names}
    for name in names:
        for p in sets[name]:
            for j in nbidx(p):
                D[name][j].append(p)
    m = {name: [len(D[name][i]) for i in range(16807)] for name in names}
    for name in names:
        print(f"m[{name}] histogram:", sorted(Counter(m[name]).items()))
    # signatures of u: tuple of 7 m-values
    sig = [tuple(m[name][i] for name in names) for i in range(16807)]
    sig_groups = defaultdict(list)
    for i, s in enumerate(sig):
        sig_groups[s].append(i)
    print("distinct signatures:", len(sig_groups), "seconds", round(time.time() - t0, 2))
    for s, gidx in sorted(sig_groups.items(), key=lambda kv: -len(kv[1]))[:40]:
        print("  sig", dict(zip(names, s)), "count", len(gidx))

    # exact blocker count histogram over Z7^10 via signature pairs
    nb = {name: names.index(name) for name in names}
    hist = Counter()
    hist_weighted = Counter()
    cell_sigpairs = {}
    for s, gs in sig_groups.items():
        for t, gt in sig_groups.items():
            c = 0
            for a, cc in blk:
                c += s[nb[a]] * t[nb[cc]]
            w = len(gs) * len(gt)
            hist_weighted[c] += w
            hist[c] += 1
            if c <= 2:
                cell_sigpairs.setdefault(c, []).append((s, t, len(gs), len(gt)))
    print("blocker-count histogram (cells, weighted):")
    tot = 0
    for c in sorted(hist_weighted):
        tot += hist_weighted[c]
        print(f"  c={c}: cells={hist_weighted[c]}  sigpairs={hist[c]}")
    print("total cells:", tot, "= 7^10 =", 7 ** 10)

    # ---- enumerate private neighbours (c=1) ----
    priv = []  # (z=(u,v), center=(a,c))
    for s, t, ns, nt in cell_sigpairs.get(1, []):
        # find the unique block contributing 1
        terms = [(i, (a, cc), s[nb[a]], t[nb[cc]]) for i, (a, cc) in enumerate(blk)
                 if s[nb[a]] * t[nb[cc]] > 0]
        assert len(terms) == 1 and terms[0][2] * terms[0][3] == 1, terms
        i, (a, cc), _, _ = terms[0]
        for ui in sig_groups[s]:
            u = dec(ui)
            assert len(D[a][ui]) == 1
            center_a = D[a][ui][0]
            for vi in sig_groups[t]:
                v = dec(vi)
                assert len(D[cc][vi]) == 1
                center_c = D[cc][vi][0]
                priv.append((u + v, center_a + center_c))
    print("c=1 cells enumerated:", len(priv), "distinct cells:",
          len({z for z, _ in priv}))
    seedset = {tuple(p) for p in json.loads(SEED.read_text())["points"]}
    # separate in-seed cells (center == z) from true outside private neighbours
    in_seed = [(z, c) for z, c in priv if z in seedset]
    outside = [(z, c) for z, c in priv if z not in seedset]
    print("in-seed c=1 cells:", len(in_seed), "(all distinct seed points:",
          len({z for z, _ in in_seed}) == len(seedset), ")")
    print("outside private neighbours:", len(outside), "on centres:",
          len({c for _, c in outside}))
    assert all(z == c for z, c in in_seed)
    # centres with 0 outside private neighbours
    allcenters = {c for _, c in in_seed}
    centers_with = {c for _, c in outside}
    print("centres with >=1 outside private:", len(centers_with),
          "without:", len(allcenters - centers_with))
    # verify each outside z conflicts with exactly its center (explicit direct check)
    import random
    rng = random.Random(12345)
    for z, c in rng.sample(outside, min(300, len(outside))):
        assert z not in seedset
        assert all(min((z[k] - c[k]) % 7, (c[k] - z[k]) % 7) <= 1 for k in range(10))
        # count blockers directly among seed points (sample; full check via signature)
    # private cells grouped per center
    per_center = defaultdict(list)
    for z, c in outside:
        per_center[c].append(z)
    pc_hist = Counter(len(v) for v in per_center.values())
    print("outside private neighbours per center histogram:", sorted(pc_hist.items()))

    # for each centre with >=2 private neighbours: are they pairwise conflicting?
    def conf(a, b):
        return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(10))
    multi = {c: zs for c, zs in per_center.items() if len(zs) >= 2}
    clique_hist = Counter()
    for c, zs in multi.items():
        mm = len(zs)
        e = sum(1 for i in range(mm) for j in range(i + 1, mm) if conf(zs[i], zs[j]))
        clique_hist[(mm, e)] += 1
    print("multi-private centres (m, conflicts) histogram:", sorted(clique_hist.items()))
    # alpha of private sets via brute-force (m<=4)
    gainable = []
    for c, zs in multi.items():
        mm = len(zs)
        best = 1
        for mask in range(1, 1 << mm):
            sel = [zs[i] for i in range(mm) if (mask >> i) & 1]
            if len(sel) <= best:
                continue
            if all(not conf(sel[i], sel[j]) for i in range(len(sel)) for j in range(i + 1, len(sel))):
                best = len(sel)
        if best >= 2:
            gainable.append((c, zs, best))
    print("centres whose private set has alpha>=2:", len(gainable),
          "sum potential single-centre gains:", sum(b - 1 for _, _, b in gainable))

    out = {
        "blocker_histogram_weighted": {str(k): v for k, v in sorted(hist_weighted.items())},
        "signature_count": len(sig_groups),
        "c1_in_seed": len(in_seed),
        "private_neighbours": len(outside),
        "private_centres": len(centers_with),
        "private_per_centre_histogram": {str(k): v for k, v in sorted(pc_hist.items())},
        "multi_private_centre_hist": {str(k): v for k, v in sorted(clique_hist.items())},
        "private_list": [[list(z), list(c)] for z, c in outside],
        "set_histograms": {name: {str(k): v for k, v in sorted(Counter(m[name]).items())} for name in names},
    }
    (AGENT_DIR / "blocker_hist_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote blocker_hist_out.json; seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
