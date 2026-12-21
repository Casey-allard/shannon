#!/usr/bin/env python3
r"""Lead R2: FFT correlation test whether any translate / sign-flipped translate of
a known 367-code fits inside the large allowed masks of the 134753 witness.
Exact integer correlation via length-7 DFTs (values rounded; zeros exact).
"""
import json, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round2/pod3_d10_push/agents/qd-pod3"
SRC = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)
SHAPE = (7, 7, 7, 7, 7)

def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

t0 = time.time()
with open(SRC) as f:
    doc = json.load(f)
pts = np.array(doc['points'], dtype=np.int64)
c_idx = (pts[:, :5] * POW).sum(axis=1)
y_idx = (pts[:, 5:] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))

# rebuild B
offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5, -1).T.astype(np.int64)
B = np.zeros((N, W), dtype=np.uint64)
CH = 20000
for s in range(0, len(pts), CH):
    cc = c_idx[s:s+CH]; yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
digits = dec(np.arange(N)).astype(np.int64)
mask_last = np.uint64((1 << (N - 64*(W-1))) - 1)
SH = []
for o in offs:
    if (o == 0).all():
        continue
    sd = (digits + o) % 7
    SH.append((sd * POW).sum(axis=1))
print("B built", round(time.time()-t0, 1), flush=True)

# allowed masks for large-fibre cosets, dedupe
masks = {}
for c in used.tolist():
    if sc_map[c] < 300:
        continue
    acc = np.zeros(W, dtype=np.uint64)
    for si in SH:
        acc |= B[si[c]]
    acc[W-1] &= mask_last
    inv = ~acc
    inv[W-1] &= mask_last
    masks[int(c)] = inv
uniq = {}
for c, inv in masks.items():
    uniq.setdefault(inv.tobytes(), []).append(c)
print("large cosets", len(masks), "unique allowed masks", len(uniq), round(time.time()-t0,1), flush=True)

def mask_to_bool(inv):
    return np.unpackbits(inv.view(np.uint8), bitorder='little')[:N].astype(bool)

# candidate 367-codes
codes = {}
# fibre of a 367-coset
for c in used.tolist():
    if sc_map[c] == 367:
        codes["fibre367"] = y_idx[c_idx == c].astype(np.int64)
        break
# seed d5 code
with open(CAMP + "/seeds/d5_M367.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith('#')]
    Iseed = np.array([[int(x) for x in ln.split()] for ln in lines], dtype=np.int64)
codes["seedI"] = (Iseed * POW).sum(axis=1)
# dedupe by hash
seen = {}
for name, arr in list(codes.items()):
    h = hashlib.sha256(np.sort(arr).astype(np.int64).tobytes()).hexdigest()
    if h in seen:
        del codes[name]
    else:
        seen[h] = name
print("candidate codes", list(codes.keys()), {k: len(v) for k, v in codes.items()}, round(time.time()-t0,1), flush=True)

def fft_of_bool(arr_bool):
    # Pneg: P(-z). Build arr of P over index, then negate coordinates via roll? Instead compute Pneg directly.
    return np.fft.fftn(arr_bool.reshape(SHAPE))

signs = [s for s in np.array(np.meshgrid(*[[1,-1]]*5, indexing='ij')).reshape(5,-1).T]
hits = []
tested = 0
# precompute FFT(F) for each unique mask: F = ~allowed
mask_ffts = []
for key, cs in uniq.items():
    inv = np.frombuffer(key, dtype=np.uint64)
    A = mask_to_bool(inv)
    F = (~A).astype(np.float64).reshape(SHAPE)
    mask_ffts.append((cs, np.fft.fftn(F)))
print("mask FFTs done", round(time.time()-t0,1), len(mask_ffts), flush=True)

for name, yidx in codes.items():
    D = dec(yidx)  # (367,5)
    for sgn in signs:
        Ds = (D * sgn.reshape(5,)) % 7
        idxs = (Ds * POW).sum(axis=1)
        P = np.zeros(N, dtype=np.float64)
        P[idxs] = 1.0
        # Pneg(z) = P(-z)
        Dneg = ((-Ds) % 7)
        idxs_neg = (Dneg * POW).sum(axis=1)
        Pn = np.zeros(N, dtype=np.float64)
        Pn[idxs_neg] = 1.0
        Pf = np.fft.fftn(Pn.reshape(SHAPE))
        for cs, Ff in mask_ffts:
            C = np.fft.ifftn(Pf * Ff).real
            Ci = np.rint(C).astype(np.int64)
            zeros = np.nonzero(Ci.reshape(-1) == 0)[0]
            tested += 1
            if len(zeros):
                for g in zeros[:5].tolist():
                    hits.append({"code": name, "sign": [int(x) for x in sgn], "g": int(g),
                                 "cosets": cs[:5], "n_zero": int(len(zeros))})
                print("FIT!", name, sgn, "n_zero", len(zeros), "sample g", zeros[:3].tolist(), "cosets", cs[:3], flush=True)
print("tested", tested, "hits", len(hits), "time", round(time.time()-t0,1))
with open(OUT + "/fft_fit_summary.json", "w") as f:
    json.dump({"source_sha256": hashlib.sha256(open(SRC,'rb').read()).hexdigest(),
               "codes": list(codes.keys()), "unique_masks": len(mask_ffts),
               "tested": tested, "n_hits": len(hits), "hits": hits[:50]}, f, indent=1)
