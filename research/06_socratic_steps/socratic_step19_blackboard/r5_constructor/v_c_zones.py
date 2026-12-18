"""Seat C INDEPENDENT VERIFIER (shares no code with any builder).
Checks a k-zone code on H6 (pentagon B-A-V-H-D-B plus pendant N~B; weights B359 A19 V8 H8 D26 N322)
given as lines 'S_1 || S_2 || ... || S_k', each S_z a marked skeleton 'g0|l1|g1|...|lt|gt'
(g in {B,N}: gap filler, repeated >= 0 times; l in {A,V,H,D}) realised on all words of length m_z.
Alternatively, a zone may be given as an explicit word set via a pattern from the P* alphabet (not used here).
1. expands every skeleton into explicit words of its zone length;
2. computes for each zone the relation K_z(p,q) = 'some word of p equals or is confusable with some word of q'
   and the self-defect D_z(p) = 'two DISTINCT words of p are confusable', by explicit bitset AND over coordinates;
3. a code is valid iff no D_z(p) holds for a used skeleton and no two distinct entries e,f have K_z for every z
   (two product words are confusable iff confusable in every zone; equal words count as confusable);
4. exact integer weight = sum over entries of prod_z (sum of word weights).
5. optional: --full  : also expands the complete word list of length m_1+...+m_k and checks it directly.
usage: v_c_zones.py codefile m_1,m_2,...,m_k [--full]"""
import sys, itertools
import numpy as np

ADJ = {("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B"), ("B", "N")}
ALPH = "BAVHDN"
WEIGHT = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}


def close(a, b):
    return a == b or (a, b) in ADJ or (b, a) in ADJ


def words_of(skel, m):
    tok = skel.split("|")
    gaps = tok[0::2]; lights = tok[1::2]
    assert all(g in ("B", "N") for g in gaps) and all(l in ("A", "V", "H", "D") for l in lights), skel
    t = len(lights)
    res = []
    if t > m:
        return res

    def rec(k, left, acc):
        if k == t:
            res.append(acc + gaps[t] * left)
            return
        for r in range(left + 1):
            rec(k + 1, left - r, acc + gaps[k] * r + lights[k])
    rec(0, m - t, "")
    return res


def wt(word):
    p = 1
    for ch in word:
        p *= WEIGHT[ch]
    return p


def zone_relation(skels, m):
    allw = []; own = []
    for k, s in enumerate(skels):
        ws = words_of(s, m)
        allw.extend(ws); own.extend([k] * len(ws))
    U = len(allw); own = np.array(own)
    nb = (U + 63) // 64
    arr = np.array([[ALPH.index(ch) for ch in w] for w in allw], dtype=np.int8) if U else np.zeros((0, m), np.int8)
    # bits[i][c] = words whose letter at i is equal/adjacent to letter c
    bits = np.zeros((m, 6, nb), dtype=np.uint64)
    for i in range(m):
        for c in range(6):
            ok = np.array([close(ALPH[c], ALPH[x]) for x in range(6)])[arr[:, i]]
            pad = np.zeros(nb * 64, bool); pad[:U] = ok
            bits[i, c] = _pack(pad)
    starts = np.searchsorted(own, np.arange(len(skels)))
    assert len(set(own.tolist())) == len(skels), "skeleton with no word at this zone length"
    K = np.zeros((len(skels), len(skels)), bool); D = np.zeros(len(skels), bool)
    for p in range(len(skels)):
        acc = np.zeros(nb, dtype=np.uint64)
        for u in np.nonzero(own == p)[0]:
            mask = bits[0, arr[u, 0]].copy()
            for i in range(1, m):
                mask &= bits[i, arr[u, i]]
            # self defect: confusable distinct word of the same skeleton
            bm = _unpack(mask, U)
            bm[u] = False
            if bm[own == p].any():
                D[p] = True
            acc |= mask
        hit = _unpack(acc, U)
        K[p] = np.logical_or.reduceat(hit, starts) if U else False
    return K, D, sum(map(wt, allw)), {s: sum(map(wt, words_of(s, m))) for s in skels}, U


def _pack(b):
    return np.packbits(b, bitorder="little").view(np.uint64)


def _unpack(x, U):
    return np.unpackbits(x.view(np.uint8), bitorder="little")[:U].astype(bool)


def main():
    fn = sys.argv[1]; ms = [int(x) for x in sys.argv[2].split(",")]; full = "--full" in sys.argv
    entries = []
    with open(fn) as fh:
        lines = fh.read().splitlines()
    for ln in lines:
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        parts = [p.strip() for p in ln.split("||")]
        assert len(parts) == len(ms), ln
        entries.append(tuple(parts))
    assert len(entries) == len(set(entries)), "duplicate entries"
    k = len(ms)
    zs = [sorted(set(e[z] for e in entries)) for z in range(k)]
    rel = []
    for z in range(k):
        K, D, _, wmap, U = zone_relation(zs[z], ms[z])
        rel.append((K, D, {s: i for i, s in enumerate(zs[z])}, wmap))
        print(f"zone {z}: m={ms[z]} skeletons={len(zs[z])} words={U} self-defective={int(D.sum())}", flush=True)
    idx = np.array([[rel[z][2][e[z]] for z in range(k)] for e in entries])
    bad_self = sum(1 for e in idx if any(rel[z][1][e[z]] for z in range(k)))
    bad = 0
    E = len(entries)
    for a in range(E):
        c = np.ones(E, bool)
        for z in range(k):
            c &= rel[z][0][idx[a, z], idx[:, z]]
        c[a] = False
        bad += int(c[a + 1:].sum())
    total = 0
    for e in entries:
        p = 1
        for z in range(k):
            p *= rel[z][3][e[z]]
        total += p
    m = sum(ms)
    nwords = sum(int(np.prod([len(words_of(e[z], ms[z])) for z in range(k)])) for e in entries)
    print(f"entries={E} words={nwords} self-defective entries={bad_self} conflicting entry pairs={bad}")
    print(f"exact weight W={total}")
    import math
    print(f"rate W^(1/{m}) = {math.exp(math.log(total) / m):.9f}")
    if full:
        allw = []
        for e in entries:
            for parts in itertools.product(*[words_of(e[z], ms[z]) for z in range(k)]):
                allw.append("".join(parts))
        assert len(allw) == len(set(allw)), "duplicate words"
        arr = np.array([[ALPH.index(ch) for ch in w] for w in allw], dtype=np.int8)
        U = len(allw); nb = (U + 63) // 64
        bits = np.zeros((m, 6, nb), dtype=np.uint64)
        for i in range(m):
            for c in range(6):
                ok = np.array([close(ALPH[c], ALPH[x]) for x in range(6)])[arr[:, i]]
                pad = np.zeros(nb * 64, bool); pad[:U] = ok
                bits[i, c] = _pack(pad)
        conf = 0
        for u in range(U):
            mask = bits[0, arr[u, 0]].copy()
            for i in range(1, m):
                mask &= bits[i, arr[u, i]]
            conf += int(_unpack(mask, U).sum()) - 1
        Wf = sum(map(wt, allw))
        print(f"FULL explicit check: words={U} confusable ordered pairs={conf} weight={Wf} match={Wf == total}")


if __name__ == "__main__":
    main()
