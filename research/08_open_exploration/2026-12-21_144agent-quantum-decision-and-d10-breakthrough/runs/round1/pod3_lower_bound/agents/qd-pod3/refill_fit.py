#!/usr/bin/env python3
r"""Lead seat (d10): does a full d5 code fit inside allowed(c) for a used coset?

Exact small-alpha for size-4/size-9 cosets; vectorized translate/sign-flip fit
of the 367-code I inside allowed(c) for the large cosets.
"""
import json, time, itertools
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
SEED = CAMP + "/seeds/d10_M134705.json"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)

def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

t0 = time.time()
with open(SEED, 'rb') as f:
    doc = json.loads(f.read())
pts = np.array(doc['points'], dtype=np.int64)
c_idx = (pts[:, :5] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))

gpath = (CAMP + "/../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/"
         "pod3_blowup/agents/lq-p3-w07/gadget.json")
with open(gpath) as f:
    gad = json.load(f)
Ipts = np.array(gad['I'], dtype=np.int64)
Idig = Ipts  # coordinates in Z7^5
print("I shape", Ipts.shape)

# rebuild B
offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5,-1).T.astype(np.int64)
B = np.zeros((N, W), dtype=np.uint64)
CH = 20000
for s in range(0, len(pts), CH):
    cc = c_idx[s:s+CH]
    yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
print("B rebuilt", round(time.time()-t0,1))

digits = dec(np.arange(N)).astype(np.int64)
mask_last = np.uint64((1 << (N - 64*(W-1))) - 1)

def allowed_bits(c):
    """bitset over second-layer indices allowed after removing coset c's fiber."""
    acc = np.zeros(W, dtype=np.uint64)
    for o in offs:
        if (o == 0).all():
            continue
        sd = (digits + o) % 7
        si = (sd * POW).sum(axis=1)
        acc |= B[si[c]]
    acc[W-1] &= mask_last
    inv = ~acc
    inv[W-1] &= mask_last
    return inv

def words_to_bool(words):
    return np.unpackbits(words.view(np.uint8), bitorder='little')[:N].astype(bool)

small = [c for c in used.tolist() if sc_map[c] <= 9]
big = [c for c in used.tolist() if sc_map[c] > 100]
print("small", len(small), "big", len(big))

# cache allowed words for requested cosets
cache = {}
for c in small + big:
    cache[c] = allowed_bits(c)
print("allowed bitsets cached", round(time.time()-t0,1))

# ---- small exact alpha ----
small_res = []
for c in small:
    ys = np.nonzero(words_to_bool(cache[c]))[0]
    k = int(sc_map[c]); m = len(ys)
    D = dec(ys)
    adj = []
    for i in range(m):
        df = np.abs(D - D[i]); df = np.minimum(df, 7-df)
        nb = np.all(df <= 1, axis=1); nb[i] = False
        mask = 0
        for j in np.nonzero(nb)[0].tolist():
            mask |= 1 << j
        adj.append(mask)
    best = 0; bestsel = 0
    for sub in range(1 << m):
        if sub.bit_count() <= best:
            continue
        ok = True; ss = sub
        while ss:
            lb = ss & -ss; i = lb.bit_length()-1
            if adj[i] & sub:
                ok = False; break
            ss ^= lb
        if ok:
            best = sub.bit_count(); bestsel = sub
    small_res.append({"c": int(c), "seed_size": k, "allowed": int(m), "alpha": int(best),
                      "gain": int(best-k)})
gains = [(r["c"], r["seed_size"], r["allowed"], r["alpha"]) for r in small_res if r["gain"]>0]
print("small: cosets with gain", len(gains), gains[:20])
print("small total gain", sum(r["gain"] for r in small_res))
with open(OUT + "/refill_small_alpha.json", "w") as f:
    json.dump(small_res, f, indent=1)
print("small done", round(time.time()-t0,1))

# ---- big: fit translates of I into allowed ----
# index arrays: for translation offset vector g (digits), I+g index:
def translate_idx(base_digits, gidx):
    g = digits[gidx]
    return (((base_digits[None, :, :] + g[:, None, :]) % 7) * POW).sum(axis=2)

# We test U[g] = AND over y in I of allowed(y + g) -> equivalently allowed covers I+g.
# use boolean allowed A; for each y: perm_y[g] = idx(y + g); U &= A[perm_y]
# perm_y[g] computed as ((digits[g] + y) %7)*POW
def fit_translations(A_bool, base_digits):
    U = np.ones(N, dtype=bool)
    for y in base_digits:
        perm = (((digits + y) % 7) * POW).sum(axis=1)
        U &= A_bool[perm]
        if not U.any():
            break
    return np.nonzero(U)[0]

fit_res = {}
fit_count = 0
for c in big:
    A = words_to_bool(cache[c])
    hits = fit_translations(A, Idig)
    fit_res[int(c)] = {"seed_size": int(sc_map[c]), "allowed": int(A.sum()),
                       "n_translate_hits": int(len(hits)),
                       "first_hits": [int(h) for h in hits[:5]]}
    if len(hits):
        fit_count += 1
        print("FIT translation c=", c, "seed_size", sc_map[c], "hits", len(hits), round(time.time()-t0,1))
print("big cosets with >=1 fitting translate of I:", fit_count, "/", len(big), "time", round(time.time()-t0,1))

# ---- sign-flipped translates for the 4 size-358 cosets and first 12 of size 363 ----
special = [c for c in big if sc_map[c] == 358] + [c for c in big if sc_map[c] == 363][:12]
signs = list(itertools.product([1,-1], repeat=5))
sgn_res = {}
for c in special:
    A = words_to_bool(cache[c])
    allhits = []
    for sgn in signs:
        base = (Idig * np.array(sgn)) % 7
        hits = fit_translations(A, base)
        if len(hits):
            allhits.append([list(int(s) for s in sgn), [int(h) for h in hits[:3]], int(len(hits))])
    sgn_res[int(c)] = allhits
    if allhits:
        print("SIGN-FLIP FIT c=", c, sc_map[c], allhits[:2], round(time.time()-t0,1))
with open(OUT + "/refill_big_fit.json", "w") as f:
    json.dump({"translations": fit_res, "signflip_special": sgn_res}, f, indent=1)
print("done", round(time.time()-t0,1))
