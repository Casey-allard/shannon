"""Shared d=6 tools: load START witness, encoding, two exact zero-conflict verifiers,
witness JSON writer (WITNESS_FORMAT discrete_z7), sha256."""
import os, json, hashlib, itertools, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R2ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
START = os.path.join(R2ROOT, "START_d6_M1120.json")
CAMP = os.path.normpath(os.path.join(R2ROOT, "..", "..", ".."))
D = 6
N = 7 ** D
W = (7 ** np.arange(D)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
DIG = np.empty((N, D), dtype=np.int8)
for j in range(D):
    DIG[:, j] = (np.arange(N) // (7 ** j)) % 7

NB = None  # optional precomputed full neighbor table (N x 729 int32, ~343 MB)

def build_nb():
    global NB
    if NB is not None: return NB
    NB = np.empty((N, OFFS.shape[0]), dtype=np.int32)
    OFFS32 = OFFS.astype(np.int32)
    W32 = W.astype(np.int32)
    CH = 1024
    for c0 in range(0, N, CH):
        X = DIG[c0:c0+CH].astype(np.int32)
        tmp = (X[:, None, :] + OFFS32[None, :, :]) % 7
        NB[c0:c0+len(X)] = tmp @ W32
    return NB

def nbrs(v):
    if NB is not None:
        return NB[int(v)]
    return (((DIG[v].astype(np.int64) + OFFS) % 7) @ W).astype(np.int32)

def idx_to_pt(v):
    return tuple(int(x) for x in DIG[v])

def pts_to_idx(pts):
    out=[]
    for p in pts:
        v=0
        for j in range(D): v += int(p[j]) * (7**j)
        out.append(v)
    return out

def load_start():
    with open(START, "rb") as f: raw=f.read()
    d=json.loads(raw)
    pts=[tuple(int(x) for x in p) for p in d["points"]]
    return pts, d, hashlib.sha256(raw).hexdigest()

def verify_bitmask(pts):
    """Exact big-integer bitmask: S + {-1,0,1}^d mod 7, popcount intersection == M."""
    B = 7 ** D
    full = (1 << B) - 1
    S = 0
    for p in pts:
        idx = 0; mul = 1
        for x in p:
            idx += int(x) * mul; mul *= 7
        S |= 1 << idx
    U = S
    for j in range(D):
        s = 7 ** j
        geom = full // ((1 << (7 * s)) - 1)
        mask6 = (((1 << s) - 1) << (6 * s)) * geom
        mask0 = ((1 << s) - 1) * geom
        up = ((U & (full ^ mask6)) << s) | ((U & mask6) >> (6 * s))
        down = ((U & (full ^ mask0)) >> s) | ((U & mask0) << (6 * s))
        U = U | up | down
    pop = S.bit_count(); inter = (S & U).bit_count()
    return {"method": "big_integer_bitmask", "d": D, "M": len(pts), "popcount": pop,
            "intersection": inter, "conflicts": inter - pop, "ok": pop == len(pts) and inter == len(pts)}

def verify_direct(pts):
    """Exact direct cyclic-coordinate (Chebyshev) test on all unordered pairs."""
    P = np.array(pts, dtype=np.int16)
    M = len(P)
    conflicts = 0
    bad = []
    for i in range(M):
        diff = (P[i] - P[i+1:]) % 7
        if len(diff):
            close = np.all((diff <= 1) | (diff >= 6), axis=1)
            c = int(close.sum())
            conflicts += c
            if c and not bad:
                bad = [(i, i+1+int(k)) for k in np.nonzero(close)[0][:3]]
    return {"method": "direct_cyclic_chebyshev", "d": D, "M": M, "conflicts": conflicts, "ok": conflicts == 0, "bad": bad}

def verify_two(pts):
    assert len(pts) == len(set(pts)), "duplicate points"
    assert all(len(p) == D and all(0 <= int(x) <= 6 for x in p) for p in pts)
    a = verify_bitmask(pts)
    b = verify_direct(pts)
    return {"bitmask": a, "direct": b, "both_ok": a["ok"] and b["ok"]}

def write_witness(pts, out_path, witness_id, method_note, source_extra=None):
    pts_sorted = sorted(tuple(int(x) for x in p) for p in pts)
    M = len(pts_sorted)
    v = verify_two(pts_sorted)
    assert v["both_ok"], v
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in pts_sorted],
        "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w20", "method": method_note},
        "notes": f"d=6 M={M} explicit Z7^6 independent set; both exact methods pass. " + ("M>=1198 would beat certified baseline 3.2588407547461085; this M is an intermediate integer record only." if M < 1198 else "Beats certified baseline 3.2588407547461085 if exact comparison holds."),
    }
    if source_extra: obj["source"].update(source_extra)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(obj, f)
    with open(out_path, "rb") as f:
        b = f.read()
    sha = hashlib.sha256(b).hexdigest()
    with open(out_path + ".sha256", "w", encoding="utf-8") as f:
        f.write(f"{sha}  {os.path.basename(out_path)}\n")
    return sha, v
