#!/usr/bin/env python3
"""Independently recompute the four nontrivial finite certificates C1..C4 and
the warm-up certificate q15 of Tandon arXiv:2608.30273 from raw base-gadget
coordinates (base_data.json) and the paper's rules only.

Everything here is exact integer arithmetic on explicit sets / 16-bin
histograms.  No Lean, no floating point, no trust in the paper's numbers: the
paper's values are compared only at the end.

Output: certificate_recheck.json
"""
import json
import os
from collections import Counter, defaultdict
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
U = 16807  # 7^5
D5 = list(product((-1, 0, 1), repeat=5))
POW7 = [7 ** k for k in range(5)]
COORD5 = [tuple((p // POW7[k]) % 7 for k in range(5)) for p in range(U)]


def idx5(t):
    return sum(t[k] * POW7[k] for k in range(5))


TIDX = []
for p in range(U):
    w0, w1, w2, w3, w4 = COORD5[p]
    TIDX.append(idx5(((2 - w1) % 7, w3, w0, (2 - w2) % 7, w4)))

_nbr_list_cache = {}
_nbr_mask_cache = {}


def nbrs5(p):
    got = _nbr_list_cache.get(p)
    if got is not None:
        return got
    x = COORD5[p]
    out = []
    for d in D5:
        out.append(idx5(((x[0] + d[0]) % 7, (x[1] + d[1]) % 7, (x[2] + d[2]) % 7,
                         (x[3] + d[3]) % 7, (x[4] + d[4]) % 7)))
    got = tuple(out)
    _nbr_list_cache[p] = got
    return got


def nbr_mask(p):
    m = _nbr_mask_cache.get(p)
    if m is not None:
        return m
    m = 0
    for q in nbrs5(p):
        m |= (1 << q)
    _nbr_mask_cache[p] = m
    return m


def mark_neighbours(points):
    b = bytearray(U)
    for p in points:
        for q in nbrs5(p):
            b[q] = 1
    return b


def prod2(A, B):
    """Set of 10D words encoded a*U+b for a in A, b in B."""
    out = set()
    for a in A:
        base = a * U
        for b in B:
            out.add(base + b)
    return out


def T2(p):
    a, b = divmod(p, U)
    return TIDX[a] * U + TIDX[b]


def main():
    with open(os.path.join(HERE, "base_data.json"), encoding="utf-8") as fh:
        base = json.load(fh)
    with open(os.path.join(HERE, "paper_rules.json"), encoding="utf-8") as fh:
        rules = json.load(fh)

    def S(key):
        return {idx5(tuple(pt)) for pt in base[key]}

    B5, R5, PH5, PV5 = S("B5"), S("R5_centers"), S("PH5"), S("PV5")
    X05, XH5, XV5 = S("X05"), S("XH5"), S("XV5")
    I5 = S("canonical_PS_I5")
    X5 = X05 | XH5 | XV5
    X1 = XH5 | XV5
    assert len(B5) == 359 and len(R5) == 8 and len(PH5) == 8 and len(PV5) == 8
    assert len(X05) == 322 and len(XH5) == 26 and len(XV5) == 19 and len(X1) == 45
    assert len(X5) == 367 and len(I5) == 367
    assert I5 == B5 | R5
    out = {"construction_sizes": {}, "checks": {}}

    # ---------------- base neighbourhood predicates ----------------
    N0 = mark_neighbours(X05)
    NH = mark_neighbours(XH5)
    NV = mark_neighbours(XV5)
    N1 = bytearray(U)
    for p in range(U):
        N1[p] = 1 if (NH[p] or NV[p]) else 0
    # sanity: N1 must equal mark_neighbours(X1)
    assert bytes(N1) == bytes(mark_neighbours(X1))

    # ---------------- 5D base sets and 10D factor sets ----------------
    base5 = {"B5": B5, "R5": R5, "PH5": PH5, "PV5": PV5, "X05": X05, "XH5": XH5, "XV5": XV5}
    blocks10 = {
        "B10": [("B5", "B5"), ("PH5", "XH5"), ("PV5", "XV5"), ("XH5", "PV5"), ("XV5", "PH5")],
        "R10": [("R5", "X05"), ("X05", "R5")],
        "P10H": [("PH5", "X05"), ("X05", "PV5")],
        "P10V": [("PV5", "X05"), ("X05", "PH5")],
        "X10": [("X5", "X5")],
        "X10_0": [("X05", "X05"), ("X1", "X1")],
        "X10_1": [("X05", "X1"), ("X1", "X05")],
        "X10_H": [("XH5", "X05"), ("X05", "XV5")],
        "X10_V": [("XV5", "X05"), ("X05", "XH5")],
    }
    fset = {"X1": X1, "X5": X5, **base5}
    for name, bl in blocks10.items():
        s = set()
        for a, b in bl:
            s |= prod2(fset[a], fset[b])
        fset[name] = s
        out["construction_sizes"][name] = len(s)
    expected10 = {"B10": 129601, "R10": 5152, "P10H": 5152, "P10V": 5152, "X10": 134689,
                  "X10_0": 105709, "X10_1": 28980, "X10_H": 14490, "X10_V": 14490}
    for k, v in expected10.items():
        assert len(fset[k]) == v, (k, len(fset[k]), v)

    B10, R10, P10H, P10V = fset["B10"], fset["R10"], fset["P10H"], fset["P10V"]
    X10_0, X10_1, X10_H, X10_V = fset["X10_0"], fset["X10_1"], fset["X10_H"], fset["X10_V"]
    I10 = B10 | R10
    assert len(I10) == 134753
    # disjointness of X10 pieces
    assert not (X10_0 & X10_1) and not (X10_H & X10_V) and not (X10_H & X10_0) and not (X10_V & X10_0)
    assert len(X10_H | X10_V | X10_0) == 134689

    # ---------------- J = (T x T)(I10), exchanges, J+ ----------------
    J = {T2(p) for p in I10}
    assert len(J) == 134753
    exchanges = rules["exchanges_B1"]
    removed = [a * U + b for e in exchanges for a, b in [e["remove_encoded"]]]
    inserted = [a * U + b for e in exchanges for a, b in [e["insert_encoded"]]]
    assert len(set(removed)) == 8 and len(set(inserted)) == 8
    assert all(p in J for p in removed)
    assert all(p not in J for p in inserted)
    assert not (set(removed) & set(inserted))

    def neutral10(p):
        a, b = divmod(p, U)
        return bool((N0[a] and N0[b]) or (N1[a] and N1[b]))

    q10_before = sum(1 for p in J if not neutral10(p))
    # Exchange checks, factorised by first 5D coordinate.
    Jgroups = defaultdict(set)
    for p in J:
        a, b = divmod(p, U)
        Jgroups[a].add(b)
    ex_report = []
    for e, rem, ins in zip(exchanges, removed, inserted):
        a, b = divmod(ins, U)
        # confusable neighbours of inserted word in J:
        hits = []
        nb = set(nbrs5(b))
        for ap in nbrs5(a):
            gp = Jgroups.get(ap)
            if gp:
                for bp in gp & nb:
                    hits.append(ap * U + bp)
        ok = hits == [rem]
        ins_removed_class = (neutral10(rem), neutral10(ins))
        ex_report.append({"remove": e["remove_encoded"], "insert": e["insert_encoded"],
                          "inserted_confusable_neighbours_in_J": len(hits),
                          "is_removed_only": ok,
                          "removed_neutral": ins_removed_class[0],
                          "inserted_neutral": ins_removed_class[1]})
        assert ok, (e, hits, rem)
        assert ins_removed_class == (True, False)
    # inserted words pairwise nonconfusable
    for i in range(8):
        for j in range(i + 1, 8):
            a1, b1 = divmod(inserted[i], U)
            a2, b2 = divmod(inserted[j], U)
            conf = meaning = None
            conf = (a2 in set(nbrs5(a1))) and (b2 in set(nbrs5(b1)))
            assert not conf
    Jp = (J - set(removed)) | set(inserted)
    assert len(Jp) == 134753
    q10 = sum(1 for p in Jp if not neutral10(p))
    QHp = [p for p in Jp if not neutral10(p)]
    QHin = [p for p in Jp if neutral10(p)]
    assert len(QHp) == 27488 and len(QHin) == 107265
    fset["Jp"] = Jp
    fset["QHp"] = set(QHp)
    fset["QHin"] = set(QHin)
    out["construction_sizes"].update({"J": len(J), "Jp": len(Jp),
                                      "QHp": len(QHp), "QHin": len(QHin)})
    out["checks"]["exchanges"] = {
        "q10_before_exchanges": q10_before,
        "q10_after_exchanges": q10,
        "per_exchange": ex_report,
        "inserted_pairwise_nonconfusable": True,
    }
    assert q10_before == 27480 and q10 == 27488

    # ---------------- T^2 images of all 10D factors; x-code (4 bits) ----------------
    # x code bits: P0=N10(X10^0), P1=N10(X10^1), PQH=N10(QHp), PQHi=N10(QHin)
    t2_elems = {}
    query_a = set()
    for name in ["B10", "R10", "P10H", "P10V", "X10", "X10_0", "X10_H", "X10_V", "Jp", "QHp", "QHin"]:
        lst = [T2(p) for p in fset[name]]
        t2_elems[name] = lst
        for p in lst:
            query_a.add(p // U)
    query_a = sorted(query_a)

    def build_H(Slist):
        groups = defaultdict(list)
        for p in Slist:
            a, b = divmod(p, U)
            groups[a].append(b)
        W = {}
        for a, bs in groups.items():
            m = 0
            for b in bs:
                m |= nbr_mask(b)
            W[a] = m
        H = {}
        for a in query_a:
            m = 0
            for ap in nbrs5(a):
                w = W.get(ap)
                if w:
                    m |= w
            H[a] = m
        return H

    H_QH = build_H(QHp)
    H_QHi = build_H(QHin)

    def xcode(p):
        a, b = divmod(p, U)
        P0 = 1 if ((N0[a] and N0[b]) or (N1[a] and N1[b])) else 0
        P1 = 1 if ((N0[a] and N1[b]) or (N1[a] and N0[b])) else 0
        PQH = (H_QH[a] >> b) & 1
        PQHi = (H_QHi[a] >> b) & 1
        return P0 | (P1 << 1) | (PQH << 2) | (PQHi << 3)

    xhist = {}
    for name, lst in t2_elems.items():
        h = Counter(xcode(p) for p in lst)
        xhist[name] = h
        assert sum(h.values()) == len(fset[name])

    # ---------------- T images of 5D factors; w-code (4 bits) ----------------
    # w code bits: W0=N5(X05), WH=N5(XH5), WV=N5(XV5), W1=N5(X1)=WH|WV
    def wcode(w):
        W0 = int(N0[w])
        WH = int(NH[w])
        WV = int(NV[w])
        W1 = 1 if (WH or WV) else 0
        return W0 | (WH << 1) | (WV << 2) | (W1 << 3)

    whist = {}
    for name in ["B5", "R5", "PH5", "PV5", "X05", "XH5", "XV5"]:
        h = Counter(wcode(TIDX[p]) for p in base5[name])
        whist[name] = h
        assert sum(h.values()) == len(base5[name])

    def bits_of_code(cx, cw):
        P0 = (cx >> 0) & 1
        P1 = (cx >> 1) & 1
        PQH = (cx >> 2) & 1
        PQHi = (cx >> 3) & 1
        W0 = (cw >> 0) & 1
        WH = (cw >> 1) & 1
        WV = (cw >> 2) & 1
        W1 = (cw >> 3) & 1
        return P0, P1, PQH, PQHi, W0, WH, WV, W1

    def pred_U0(cx, cw):
        P0, P1, PQH, PQHi, W0, WH, WV, W1 = bits_of_code(cx, cw)
        return (P0 & W0) | (P1 & W1)

    def pred_W0set(cx, cw):  # neutral of G15^het: X10^0 x X05 | QHp x XH5 | QHp x XV5
        P0, P1, PQH, PQHi, W0, WH, WV, W1 = bits_of_code(cx, cw)
        return (P0 & W0) | (PQH & WH) | (PQH & WV)

    def pred_C4_bits(cx, cw):
        P0, P1, PQH, PQHi, W0, WH, WV, W1 = bits_of_code(cx, cw)
        U0 = (P0 & W0) | (P1 & W1)
        U1 = (P0 & W1) | (P1 & W0)
        V0 = (P0 & W0) | (PQH & WH) | (P1 & WV)
        V1 = (P1 & W0) | (PQHi & WH) | (P0 & WV)
        return U0 | (U1 << 1) | (V0 << 2) | (V1 << 3)

    def count_pred(blocks, pred):
        tot = 0
        for A, B in blocks:
            for cx, nx in xhist[A].items():
                for cw, nw in whist[B].items():
                    if pred(cx, cw):
                        tot += nx * nw
        return tot

    def hist_pred(blocks, bitsfun):
        h = Counter()
        for A, B in blocks:
            for cx, nx in xhist[A].items():
                for cw, nw in whist[B].items():
                    h[bitsfun(cx, cw)] += nx * nw
        return h

    def total_size(blocks):
        return sum(len(fset[A]) * len(base5[B]) for A, B in blocks)

    # ---------------- 15D factors of G15^het ----------------
    blocks15 = {
        "B15": [("B10", "B5"), ("P10H", "XH5"), ("P10V", "XV5"), ("X10_H", "PV5"), ("X10_V", "PH5")],
        "R15": [("R10", "X05"), ("X10_0", "R5")],
        "P15H": [("P10H", "X05"), ("X10_0", "PV5")],
        "P15V": [("P10V", "X05"), ("X10_0", "PH5")],
        "X15_0": [("X10_0", "X05"), ("QHp", "XH5"), ("QHp", "XV5")],
        "X15_H": [("X10_H", "X05"), ("QHin", "XV5")],
        "X15_V": [("X10_V", "X05"), ("QHin", "XH5")],
    }
    expected15 = {"B15": 46990439, "R15": 2504616, "P15H": 2504616, "P15V": 2504616,
                  "X15_0": 35275258, "X15_H": 6703815, "X15_V": 7454670}
    for name, bl in blocks15.items():
        sz = total_size(bl)
        out["construction_sizes"][name] = sz
        assert sz == expected15[name], (name, sz, expected15[name])

    I15_blocks = [("B10", "B5"), ("R10", "X05"), ("P10H", "XH5"), ("P10V", "XV5"),
                  ("X10_0", "R5"), ("X10_H", "PV5"), ("X10_V", "PH5")]
    assert total_size(I15_blocks) == 49495055
    out["construction_sizes"]["I15"] = total_size(I15_blocks)
    X15_blocks = [("X10", "X05"), ("Jp", "XH5"), ("Jp", "XV5")]
    assert total_size(X15_blocks) == 49433743
    out["construction_sizes"]["X15_physical"] = total_size(X15_blocks)

    # ---------------- Certificates C1, C2, C3, q15 ----------------
    C1 = q10
    C2 = count_pred(I15_blocks, lambda cx, cw: not pred_U0(cx, cw))
    # C3 = |X15 \ N(X15^{0,X})| uses X15 as defined in Eq (156), NOT T^3(X15).
    def x2_orig(p):
        a, b = divmod(p, U)
        P0 = 1 if ((N0[a] and N0[b]) or (N1[a] and N1[b])) else 0
        P1 = 1 if ((N0[a] and N1[b]) or (N1[a] and N0[b])) else 0
        return P0 | (P1 << 1)
    def w4_orig(w):
        W0 = int(N0[w]); WH = int(NH[w]); WV = int(NV[w])
        return W0 | (WH << 1) | (WV << 2) | ((1 if (WH or WV) else 0) << 3)
    xh_orig = {n: Counter(x2_orig(p) for p in fset[n]) for n in ["X10", "Jp"]}
    wh_orig = {n: Counter(w4_orig(p) for p in base5[n]) for n in ["X05", "XH5", "XV5"]}
    C3 = 0
    for A, B in X15_blocks:
        for cx, nx in xh_orig[A].items():
            for cw, nw in wh_orig[B].items():
                P0 = cx & 1; P1 = (cx >> 1) & 1
                W0 = cw & 1; W1 = (cw >> 3) & 1
                U0 = (P0 & W0) | (P1 & W1)
                if not U0:
                    C3 += nx * nw
    q15 = count_pred(I15_blocks, lambda cx, cw: not pred_W0set(cx, cw))

    # ---------------- Certificate C4: N(X30^{0,L}) on J30++ ----------------
    hist4 = {name: hist_pred(blocks15[name], pred_C4_bits) for name in blocks15}
    for name, h in hist4.items():
        assert sum(h.values()) == expected15[name]

    comps = [("B15", "B15"), ("R15", "X15_0"), ("P15H", "X15_H"), ("P15V", "X15_V"),
             ("X15_0", "R15"), ("X15_H", "P15V"), ("X15_V", "P15H")]

    def in_NX30_component(bu, bv):
        uU0 = bu & 1
        uU1 = (bu >> 1) & 1
        vV0 = (bv >> 2) & 1
        vV1 = (bv >> 3) & 1
        return bool((uU0 and vV0) or (uU1 and vV1))

    comp_report = []
    C4 = 0
    for A, B in comps:
        size_comp = expected15[A] * expected15[B]
        cnt = 0
        for bu, nu in hist4[A].items():
            for bv, nv in hist4[B].items():
                if not in_NX30_component(bu, bv):
                    cnt += nu * nv
        comp_report.append({"component": f"{A} x {B}", "size": size_comp, "contribution": cnt})
        C4 += cnt
    assert sum(x["size"] for x in comp_report) == 2455726444728097
    out["checks"]["table5_recomputed"] = comp_report

    # ---------------- compare with the paper's printed values ----------------
    paper = {"C1_q10": 27488, "C2_q15_on_X15zeroX": 12839823,
             "C3_X15_on_X15zeroX": 14045805,
             "C4_q30pp": 841760069965664, "q15_warmup": 12872271}
    got = {"C1_q10": C1, "C2_q15_on_X15zeroX": C2, "C3_X15_on_X15zeroX": C3,
           "C4_q30pp": C4, "q15_warmup": q15}
    out["certificates"] = {}
    for k in paper:
        ok = got[k] == paper[k]
        out["certificates"][k] = {"computed": got[k], "paper": paper[k], "match": ok}
        assert ok, (k, got[k], paper[k])
    out["checks"]["coefficient_patterns"] = {
        name: {str(k): v for k, v in sorted(xhist[name].items())} for name in xhist
    }
    out["checks"]["whist"] = {name: {str(k): v for k, v in sorted(h.items())} for name, h in whist.items()}
    out["all_assertions_passed"] = True
    with open(os.path.join(HERE, "certificate_recheck.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    print("C1 q10                  =", C1, "(paper 27488)")
    print("C2 |J15\\N(X15^0X)|     =", C2, "(paper 12839823)")
    print("C3 |X15\\N(X15^0X)|     =", C3, "(paper 14045805)")
    print("C4 q30++                =", C4, "(paper 841760069965664)")
    print("q15 warmup              =", q15, "(paper 12872271)")
    print("q10 before exchanges    =", q10_before, "(paper 27480)")
    print("Table5 size/contrib sums:", sum(x["size"] for x in comp_report), C4)
    print("wrote certificate_recheck.json")


if __name__ == "__main__":
    main()
