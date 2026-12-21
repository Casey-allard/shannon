#!/usr/bin/env python3
"""Fast hyperplane k=6 exploration: T size, then bitset clique search in A."""
import itertools, json, time, sys
import numpy as np
import qcore as Q

N4 = 7 ** 4; POW4 = (7 ** np.arange(4, dtype=np.int64))
CO4 = np.zeros((N4, 4), dtype=np.int64)
_t = np.arange(N4, dtype=np.int64)
for _j in range(4):
    CO4[:, _j] = _t % 7; _t //= 7
N5 = 7 ** 5; POW5 = (7 ** np.arange(5, dtype=np.int64))
B = Q.gen_B()

def build_dissociated_4(rng, ncols=10):
    S = np.zeros(N4, dtype=bool); S[0] = True
    vs = []
    for step in range(ncols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            return None, S
        Sidx = np.nonzero(S)[0]; Sco = CO4[Sidx]
        v = int(rng.choice(comp))
        vco = CO4[v]
        S[((Sco + vco) % 7) @ POW4] = True
        S[((Sco - vco) % 7) @ POW4] = True
        vs.append(v)
    return vs, S

def build_T_from_vs(vs):
    # reconstruct S_10 in F7^4 from vs
    S = np.zeros(N4, dtype=bool); S[0] = True
    for v in vs:
        Sidx = np.nonzero(S)[0]; Sco = CO4[Sidx]; vco = CO4[int(v)]
        S[((Sco + vco) % 7) @ POW4] = True
        S[((Sco - vco) % 7) @ POW4] = True
    return S

def F_from_T(T):
    Tidx = np.nonzero(T)[0].astype(np.int64)
    co = np.zeros((len(Tidx), 5), dtype=np.int64); tt = Tidx.copy()
    for j in range(5):
        co[:, j] = tt % 7; tt //= 7
    wco = np.array([0, 0, 0, 0, 1], dtype=np.int64)
    Tp = ((co + wco) % 7) @ POW5
    Tm = ((co - wco) % 7) @ POW5
    Fenc = np.unique(np.concatenate([Tidx, Tp, Tm]))
    inF = np.zeros(N5, dtype=bool); inF[Fenc] = True
    return Fenc, inF

def find_clique4(Aenc, inF):
    """Find (if any) a,b,c in Aenc with all pairwise diffs allowed (0 also in independent set).
    Returns list of up to few 4-sets (encoded)."""
    na = len(Aenc)
    Ac = np.zeros((na, 5), dtype=np.int64); t = Aenc.copy()
    for j in range(5):
        Ac[:, j] = t % 7; t //= 7
    POW5i = POW5.astype(np.int64)
    # adjacency bitmasks as Python ints
    masks = [0] * na
    # also store allowed matrix rows sparsely
    for i in range(na):
        enc = ((Ac[i] - Ac) % 7) @ POW5i
        allowed = ~inF[enc]
        # build integer bitmask
        bits = np.packbits(allowed.astype(np.uint8), bitorder='little')
        masks[i] = int.from_bytes(bits.tobytes(), 'little')
    found = []
    # iterate i<j adjacent
    for i in range(na):
        mi = masks[i]
        js = mi & ~((1 << (i + 1)) - 1)  # j>i bits
        j = 0
        while js:
            lb = js & -js
            j = lb.bit_length() - 1
            js ^= lb
            common = mi & masks[j] & ~((1 << (j + 1)) - 1)  # k>j adjacent to i,j
            if not common:
                continue
            # need c in common and d in common & masks[c], d>c
            cc = common
            while cc:
                lc = cc & -cc
                c = lc.bit_length() - 1
                cc ^= lc
                dd = common & masks[c] & ~((1 << (c + 1)) - 1)
                if dd:
                    d = (dd & -dd).bit_length() - 1
                    found.append([int(Aenc[i]), int(Aenc[j]), int(Aenc[c]), int(Aenc[d])])
                    if len(found) >= 10:
                        return found
                    break
    return found

if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 31415)
    ntries = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    best = None
    for attempt in range(ntries):
        vs, T = build_dissociated_4(rng, ncols=10)
        if vs is None:
            continue
        Tsize = int(T.sum())
        rec = {"attempt": attempt, "Tsize": Tsize, "A_upper": N5 - 3 * Tsize}
        print(json.dumps(rec), flush=True)
        if best is None or Tsize < best[0]:
            best = (Tsize, vs)
        if Tsize < 2401:
            # analyze clique immediately
            Fenc, inF = F_from_T(T)
            Aenc = np.nonzero(~inF)[0]
            t0 = time.time()
            q = find_clique4(Aenc, inF)
            print("  -> F=", len(Fenc), "A=", len(Aenc), "4cliques found:", len(q),
                  q[:3], "clique_time", round(time.time()-t0,2), flush=True)
            if q:
                with open("k6_hyper_quad.json", "w") as f:
                    json.dump({"vs4": vs, "Tsize": Tsize, "Fsize": int(len(Fenc)),
                               "A_size": int(len(Aenc)), "quad_examples": q}, f)
                break
    print("done. best Tsize", best[0] if best else None, flush=True)
