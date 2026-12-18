#!/usr/bin/env python3
"""X-search for opus-lb-architect (#187): fixed BPZ ports (B, H, V); find independent X avoiding
F = N[H] cap N[V], maximising BASE*|X| + N, N = |X \\ N[H u V]|.  Encoded for prod_sa as G1 = single vertex,
G2 = C_7^5 restricted to allowed vertices, weights BASE + [N-region].
  build_xprob.py build <mask.txt> <out.bin> [BASE]
  build_xprob.py score <mask.txt> <best.bin>      (decode + exact BPZ tower rate)
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")

D5 = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"))


def read_mask(path):
    lines = open(path).read().split("\n")
    code = np.array([int(c) for c in lines[0].strip()], dtype=np.int8)
    seed = [int(s) for s in lines[1].split()] if len(lines) > 1 and lines[1].strip() else []
    return code, seed


def region_weights(code, base, wad, ports=None, wA=None, wD=None):
    """per-vertex weight: N-region base+1; A/D region wad (or wA/wD split using ports); F = 0."""
    w = np.where(code == 2, base + 1, np.where(code == 1, wad, 0)).astype(np.int64)
    if ports and wA is not None:
        pj = json.load(open(ports)); S0, S1 = set(pj["I0"]), set(pj["I1"])
        H = sorted(S0 - S1); V = sorted(S1 - S0)
        nH = np.zeros(N5, bool); nH[closed_nbhd_ids(H).ravel()] = True
        nV = np.zeros(N5, bool); nV[closed_nbhd_ids(V).ravel()] = True
        w[(code == 1) & nH & ~nV] = wD; w[(code == 1) & nV & ~nH] = wA
    return w


def fft_seeds(code, base, wad, topk=8, wmap=None):
    """Best placements (all 3840 signed perms x 16807 translations) of every known 367-crystal by FFT correlation."""
    import glob, itertools
    R = (wmap if wmap is not None else np.where(code == 2, base + 1, np.where(code == 1, wad, 0))).astype(np.float64).reshape((7,) * 5)
    FR = np.fft.fftn(R)
    crys = {}
    for pth in sorted(glob.glob(str(STAGE5 / "track1c_b5_and_t2/crystals_367/*n367*.txt"))):
        rows = [l.split() for l in open(pth).read().splitlines() if l.strip() and not l.startswith("#")]
        if rows and len(rows[0]) == 5:
            crys[os.path.basename(pth)] = np.unique(enc(np.array([[int(t) for t in r] for r in rows])))
        else:
            crys[os.path.basename(pth)] = np.array(sorted(int(t) for r in rows for t in r))
    for k in ("ref367", "C367_B", "WIT_CAL5", "I0", "I1"):
        crys[k] = load_ids(k)
    crys["X_tandon"] = np.array(sorted(D5["X_tandon"])); crys["I_tandon"] = np.array(sorted(D5["I_tandon"]))
    perms = list(itertools.permutations(range(5))); signs = list(itertools.product((1, -1), repeat=5))
    best = []
    for name, C in crys.items():
        P = dec(C).astype(np.int64)
        for pm in perms:
            Q = P[:, pm]
            for sg in signs:
                G = np.zeros((7,) * 5); Qs = (Q * np.array(sg)) % 7
                G[tuple(Qs.T)] = 1.0
                corr = np.real(np.fft.ifftn(np.conj(np.fft.fftn(G)) * FR))
                t = int(np.argmax(corr)); v = corr.ravel()[t]
                best.append((v, name, pm, sg, t))
        best.sort(key=lambda r: -r[0]); best = best[:topk]
    out = []
    for v, name, pm, sg, t in best:
        P = (dec(crys[name]).astype(np.int64)[:, pm] * np.array(sg)) % 7
        X = enc(P + ALL5[t])
        out.append((v, name, X))
    print("fft seeds:", [(round(v), n) for v, n, _ in out])
    return out


def build(mask, out, base="20", wad=None, nfft="0", ports=None, wA=None, wD=None):
    base = int(base); wad = base if wad is None else int(wad)
    wA = None if wA is None else int(wA); wD = None if wD is None else int(wD)
    code, seed = read_mask(mask)
    wmap = region_weights(code, base, wad, ports, wA, wD)
    allowed = np.where(wmap > 0)[0]
    n2 = len(allowed); W = (n2 + 63) // 64
    pos = -np.ones(N5, dtype=np.int64); pos[allowed] = np.arange(n2)
    nb = closed_nbhd_ids(allowed)
    N2 = np.zeros((n2, W), dtype=np.uint64)
    for i in range(n2):
        js = pos[nb[i]]; js = js[js >= 0]
        for j in js:
            N2[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
    w2 = wmap[allowed].astype(np.int32)
    seedsets = [seed] if seed else []
    if int(nfft) > 0:
        seedsets += [list(X) for _, _, X in fft_seeds(code, base, wad, int(nfft), wmap)]
    zs = []
    for sd in seedsets:
        z = np.zeros((1, W), dtype=np.uint64)
        for x in sd:
            j = pos[int(x)]
            if j >= 0:
                z[0, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
        zs.append(z)
    with open(out, "wb") as f:
        np.array([1, n2, W, 1, len(zs)], dtype=np.int32).tofile(f)
        np.array([0, 1], dtype=np.int32).tofile(f); np.array([0], dtype=np.int32).tofile(f)
        N2.tofile(f); w2.tofile(f)
        for z in zs:
            z.tofile(f)
    print(f"xprob: allowed={n2} W={W} Nregion={(code == 2).sum()} seed={len(seed)} base={base}")


def score_X(X, B=None, H=None, V=None):
    from calibrate_and_verify import eval_bpz_tower_rate
    if B is None:
        B, H, V = D5["tB5"], D5["tPH5"], D5["tPV5"]
    nH = np.zeros(N5, bool); nH[closed_nbhd_ids(H).ravel()] = True
    nV = np.zeros(N5, bool); nV[closed_nbhd_ids(V).ravel()] = True
    X = np.asarray(sorted(X))
    assert is_indep(X)
    assert not (nH[X] & nV[X]).any()
    N = int((~nH[X] & ~nV[X]).sum()); A = int((nV[X] & ~nH[X]).sum()); Dd = int((nH[X] & ~nV[X]).sum())
    w5 = {"B": len(B), "N": N, "A": A, "D": Dd, "O": 0, "H": len(H), "V": len(V)}
    try:
        res = eval_bpz_tower_rate(w5)
    except Exception as e:
        res = repr(e)
    return dict(c=len(X), N=N, A=A, D=Dd, w5=w5, bpz=res)


def score(mask, best, ports=None, wad="1", base="20", wA=None, wD=None):
    code, _ = read_mask(mask)
    wmap = region_weights(code, int(base), int(wad), ports, None if wA is None else int(wA), None if wD is None else int(wD))
    allowed = np.where(wmap > 0)[0]; n2 = len(allowed); W = (n2 + 63) // 64
    z = np.fromfile(best, dtype=np.uint64).reshape(1, W)
    X = [int(allowed[j * 64 + b]) for j in range(W) for b in range(64) if (int(z[0, j]) >> b) & 1]
    if ports:
        pj = json.load(open(ports)); S0, S1 = set(pj["I0"]), set(pj["I1"])
        r = score_X(X, sorted(S0 & S1), sorted(S0 - S1), sorted(S1 - S0))
    else:
        r = score_X(X)
    print(json.dumps(r, default=str))
    return X


if __name__ == "__main__":
    if sys.argv[1] in ("build", "score"):
        {"build": build, "score": score}[sys.argv[1]](*sys.argv[2:])


def scoreall(mask, dump, R, ports, base="20", wad="20", wA=None, wD=None):
    """score every replica best-state in a PROD_DUMP_ALL file with the exact BPZ tower rate."""
    from calibrate_and_verify import eval_bpz_tower_rate
    code, _ = read_mask(mask)
    wmap = region_weights(code, int(base), int(wad), ports, None if wA is None else int(wA), None if wD is None else int(wD))
    allowed = np.where(wmap > 0)[0]; n2 = len(allowed); W = (n2 + 63) // 64
    Z = np.fromfile(dump, dtype=np.uint64).reshape(int(R), W)
    pj = json.load(open(ports)); S0, S1 = set(pj["I0"]), set(pj["I1"])
    B, H, V = sorted(S0 & S1), sorted(S0 - S1), sorted(S1 - S0)
    nH = np.zeros(N5, bool); nH[closed_nbhd_ids(H).ravel()] = True
    nV = np.zeros(N5, bool); nV[closed_nbhd_ids(V).ravel()] = True
    seen = {}
    for r in range(int(R)):
        bits = np.unpackbits(Z[r].view(np.uint8), bitorder="little")[:n2].astype(bool)
        X = allowed[bits]
        key = (len(X), int((~nH[X] & ~nV[X]).sum()), int((nV[X] & ~nH[X]).sum()), int((nH[X] & ~nV[X]).sum()))
        if key in seen: continue
        assert is_indep(X) and not (nH[X] & nV[X]).any()
        w5 = {"B": len(B), "N": key[1], "A": key[2], "D": key[3], "O": 0, "H": len(H), "V": len(V)}
        seen[key] = (eval_bpz_tower_rate(w5), r)
    top = sorted(seen.items(), key=lambda kv: -kv[1][0][0])[:6]
    for k, (rt, r) in top:
        print(json.dumps({"c": k[0], "N": k[1], "A": k[2], "D": k[3], "rate": rt[0], "info": rt[1], "rep": r,
                          "beats": rt[0] > 3.258839180620259}))
    return top


if __name__ == "__main__" and sys.argv[1] == "scoreall":
    scoreall(*sys.argv[2:])
