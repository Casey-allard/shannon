#!/usr/bin/env python3
"""p4-w15: bounded stochastic local search / LNS for independent sets in C7^{boxtimes 8}.

Inputs (read-only, staged by pod lead):
  ../data/d8_stage21_12143.txt   (M=12143, materialized Stage21C1 catalyst lift)
  ../data/d8_venn_12119.txt      (M=12119, Venn extraction)

Everything is exact integer arithmetic (Python int bitmasks / numpy int64) plus a
deterministic bounded randomized search (numpy PCG64, fixed seeds).  Exact
zero-conflict verification is performed by an independent standalone bitmask
verifier inside this script.

Search phases per seed
  P0  exact verification of explicit coordinates
  P1  coverage multiplicities m(x) = #centers y with x in y+{-1,0,1}^8
  P2  exact k=1 cluster LNS: alpha(P(u)) vs 1 (1-for-2 moves)
  P3  exact k=2 cluster LNS: alpha(A({u,v})) vs 2 (2-for-3 moves), all pairs
  P4  exact k=3 cluster LNS over all distinct support triples of cov=3 points
  P5  stochastic neutral (1,1) swap walk with opportunistic exact (1,2) detection
  P6  stochastic neutral (2,2) pair-swap walk with opportunistic exact (1,2) detection
  P7  randomized ruin-and-recreate LNS (cluster sampling k=3..14) with greedy
      fill of free vertices + bounded exact independent-set decision
  P8  randomized wedge-triple LNS (triples containing two cov=2 pairs)

A witness improvement is accepted only if the explicit new coordinate set passes
the standalone exact zero-conflict verifier.  A negative outcome is a bounded
numerical negative, never an upper bound.

stdout = pure JSON; progress goes to stderr.
"""
from __future__ import annotations
import os, sys, json, time, hashlib, itertools, collections
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
if not DATA.is_dir():
    DATA = HERE.parent / "data"
D = 8
N = 7 ** D
POW = (7 ** np.arange(D - 1, -1, -1, dtype=np.int64)).astype(np.int64)
POWF = POW.tolist()

# deterministic budgets (defaults; env overrides are for smoke tests only)
WALK_ATTEMPTS = int(os.environ.get("P4W15_WALK", "20000"))
PAIRWALK_ATTEMPTS = int(os.environ.get("P4W15_PAIRWALK", "3000"))
LNS_TRIALS = int(os.environ.get("P4W15_LNS", "120"))
WEDGE_TRIALS = int(os.environ.get("P4W15_WEDGE", "1200"))
EXACT_NODE_LIMIT_LNS = int(os.environ.get("P4W15_NODE_LIMIT", "20000"))
TRIPLE_CAP = int(os.environ.get("P4W15_TRIPLE_CAP", "0"))  # 0 = all distinct support triples

OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)
T = np.empty((D, 7, len(OFFS)), dtype=np.int32)
for _j in range(D):
    for _a in range(7):
        T[_j, _a] = (POW[_j] * ((_a + OFFS[:, _j].astype(np.int64)) % 7)).astype(np.int32)
T = T.astype(np.int64)

def log(*a):
    print(*a, file=sys.stderr, flush=True)

def box_idx(c):
    out = T[0, int(c[0])]
    for j in range(1, D):
        out = out + T[j, int(c[j])]
    return out

def decode_one(fl):
    fl = int(fl)
    return np.array([(fl // POWF[j]) % 7 for j in range(D)], dtype=np.int64)

def decode_many(fl):
    fl = np.atleast_1d(np.asarray(fl, dtype=np.int64))
    return np.stack([(fl // POWF[j]) % 7 for j in range(D)], axis=-1)

def conflict_matrix(P):
    d = (P[:, None, :] - P[None, :, :]) % 7
    return np.all((d <= 1) | (d >= 6), axis=2)

def conflicts_pair(a, b):
    d = (a - b) % 7
    return bool(np.all((d <= 1) | (d >= 6)))

def parse_coords(path: Path):
    verts = []
    bad = 0
    comments = 0
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            comments += 1
            continue
        parts = line.split()
        if len(parts) != D:
            bad += 1
            continue
        try:
            verts.append([int(x) for x in parts])
        except ValueError:
            bad += 1
    return np.array(verts, dtype=np.int64), bad, comments

def bitmask_conflicts(V):
    """Exact count of conflicting unordered pairs (0 iff independent)."""
    M = len(V)
    Bm = [[0] * 7 for _ in range(D)]
    for i in range(M):
        bit = 1 << i
        row = V[i]
        for j in range(D):
            Bm[j][int(row[j])] |= bit
    full = (1 << M) - 1
    tot = 0
    for i in range(M):
        m = full
        row = V[i]
        for j in range(D):
            x = int(row[j])
            m &= Bm[j][(x - 1) % 7] | Bm[j][x] | Bm[j][(x + 1) % 7]
        m &= ~(1 << i)
        tot += m.bit_count()
    return tot // 2

def verify_record(V, bad, comments):
    oor = int(np.sum((V < 0) | (V >= 7)))
    vu = np.unique(V, axis=0) if len(V) else V.reshape(0, D)
    dup = len(V) - len(vu)
    conf = bitmask_conflicts(V)
    M = len(V)
    return {
        "parsed_lines": int(M), "comments": int(comments), "bad_arity_or_parse": int(bad),
        "out_of_range_count": oor, "duplicates_count": int(dup), "unique_vertices": int(len(vu)),
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs": int(conf),
        "M": M,
        "rate_per_coordinate": float(M ** (1.0 / D)) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(bad == 0 and oor == 0 and dup == 0 and conf == 0 and M > 0),
    }

def coverage_array(V):
    occ = np.zeros((7,) * D, dtype=np.int16)
    occ[tuple(V[:, j] for j in range(D))] = 1
    cov = occ
    for ax in range(D):
        cov = np.roll(cov, 1, axis=ax) + cov + np.roll(cov, -1, axis=ax)
    return cov

class State:
    def __init__(self, V):
        self.M = len(V)
        self.coords = V.copy().astype(np.int64)
        self.flats = (self.coords * POW).sum(axis=1).astype(np.int64)
        arr = np.zeros((7,) * D, dtype=np.int16)
        arr[tuple(V[:, j] for j in range(D))] = 1
        cov = arr
        for ax in range(D):
            cov = np.roll(cov, 1, axis=ax) + cov + np.roll(cov, -1, axis=ax)
        self.cov_flat = cov.ravel().copy()
        self.B = [[0] * 7 for _ in range(D)]
        for i in range(self.M):
            bit = 1 << i
            for j in range(D):
                self.B[j][int(self.coords[i, j])] |= bit
        self.steps = 0

    def idx(self, u):
        return box_idx(self.coords[u]).astype(np.int32)

    def mask_support(self, z):
        m = None
        for j in range(D):
            a = int(z[j])
            t = self.B[j][(a - 1) % 7] | self.B[j][a] | self.B[j][(a + 1) % 7]
            m = t if m is None else (m & t)
        out = []
        while m:
            lsb = m & -m
            out.append(lsb.bit_length() - 1)
            m ^= lsb
        return out

    def verify_bits(self):
        tot = 0
        full = (1 << self.M) - 1
        for i in range(self.M):
            m = full
            for j in range(D):
                a = int(self.coords[i, j])
                m &= self.B[j][(a - 1) % 7] | self.B[j][a] | self.B[j][(a + 1) % 7]
            m &= ~(1 << i)
            tot += m.bit_count()
        return tot // 2

    # ---------- P5: neutral (1,1) swap ----------
    def try_swap(self, u, rng):
        idx_u = self.idx(u).astype(np.int64)
        priv = idx_u[self.cov_flat[idx_u] == 1]
        if len(priv) <= 1:
            return None
        fu = self.flats[u]
        cand = priv[priv != fu]
        if len(cand) == 0:
            return None
        xflat = int(cand[rng.integers(len(cand))])
        xc = decode_one(xflat)
        old = self.coords[u].copy()
        oldbit = 1 << u
        self.cov_flat[idx_u] -= 1
        for j in range(D):
            self.B[j][int(old[j])] ^= oldbit
        self.coords[u] = xc
        self.flats[u] = xflat
        idx_x = self.idx(u).astype(np.int64)
        self.cov_flat[idx_x] += 1
        for j in range(D):
            self.B[j][int(xc[j])] |= oldbit
        self.steps += 1
        zs = idx_u[self.cov_flat[idx_u] == 1]
        gain = {}
        for zf in zs:
            zf = int(zf)
            zc = decode_one(zf)
            sup = self.mask_support(zc)
            if len(sup) != 1:
                return {"error": "bad_support"}
            gain.setdefault(sup[0], []).append(zf)
        for y, zlist in gain.items():
            idx_y = self.idx(y).astype(np.int64)
            P = idx_y[self.cov_flat[idx_y] == 1]
            P = P[P != int(self.flats[y])]
            if len(P) == 0:
                continue
            Pc = decode_many(P)
            for zf in zlist:
                if self.cov_flat[zf] != 1:
                    continue
                zc = decode_one(zf)
                d = (Pc - zc) % 7
                nonconf = ~np.all((d <= 1) | (d >= 6), axis=1)
                if nonconf.any():
                    ii = int(np.argmax(nonconf))
                    return {"improve": True, "type": "1-for-2", "remove": int(y),
                            "add": [Pc[ii].tolist(), zc.tolist()]}
        return {"improve": False}

    # ---------- P6: neutral (2,2) pair swap ----------
    def try_pair_swap(self, rng):
        u = None
        zs = None
        for _ in range(30):
            cu = int(rng.integers(self.M))
            idx_u = self.idx(cu).astype(np.int64)
            z = idx_u[self.cov_flat[idx_u] == 2]
            if len(z):
                u = cu
                zs = z
                break
        if u is None:
            return None
        zf = int(zs[rng.integers(len(zs))])
        sup = self.mask_support(decode_one(zf))
        if len(sup) != 2:
            return {"error": "bad_cov2_support"}
        uu, vv = sup
        idx_u = self.idx(uu).astype(np.int64)
        idx_v = self.idx(vv).astype(np.int64)
        U = np.unique(np.concatenate([idx_u, idx_v]))
        self.cov_flat[idx_u] -= 1
        self.cov_flat[idx_v] -= 1
        F = U[self.cov_flat[U] == 0]
        n = len(F)
        if n < 2:
            self.cov_flat[idx_u] += 1
            self.cov_flat[idx_v] += 1
            return {"fail": "small_F"}
        Fc = decode_many(F)
        cm = conflict_matrix(Fc)
        np.fill_diagonal(cm, True)
        pairs = np.argwhere(~cm)
        pairs = pairs[pairs[:, 0] < pairs[:, 1]]
        fu, fv = int(self.flats[uu]), int(self.flats[vv])
        keep = []
        for a, b in pairs:
            fa, fb = int(F[a]), int(F[b])
            if {fa, fb} == {fu, fv}:
                continue
            keep.append((int(a), int(b)))
        if not keep:
            self.cov_flat[idx_u] += 1
            self.cov_flat[idx_v] += 1
            return {"fail": "no_alt_pair"}
        a, b = keep[int(rng.integers(len(keep)))]
        xa, xb = Fc[a], Fc[b]
        if rng.integers(2) == 0:
            bits = (uu, vv)
        else:
            bits = (vv, uu)
        bu, bv = bits
        for bit, oldc in ((bu, self.coords[bu].copy()), (bv, self.coords[bv].copy())):
            m = 1 << bit
            for j in range(D):
                self.B[j][int(oldc[j])] ^= m
        for bit, newc, newf in ((bu, xa, int(F[a])), (bv, xb, int(F[b]))):
            m = 1 << bit
            self.coords[bit] = newc
            self.flats[bit] = newf
            for j in range(D):
                self.B[j][int(newc[j])] |= m
        idx_x = box_idx(xa).astype(np.int64)
        idx_y = box_idx(xb).astype(np.int64)
        self.cov_flat[idx_x] += 1
        self.cov_flat[idx_y] += 1
        self.steps += 1
        zs = U[self.cov_flat[U] == 1]
        gain = {}
        for zf2 in zs:
            sup2 = self.mask_support(decode_one(int(zf2)))
            if len(sup2) == 1:
                gain.setdefault(sup2[0], []).append(int(zf2))
        for y in gain:
            idx_yb = box_idx(self.coords[y]).astype(np.int64)
            P = idx_yb[self.cov_flat[idx_yb] == 1]
            P = P[P != int(self.flats[y])]
            if len(P) < 2:
                continue
            Pc = decode_many(P)
            dd = (Pc[:, None, :] - Pc[None, :, :]) % 7
            ccm = np.all((dd <= 1) | (dd >= 6), axis=2)
            np.fill_diagonal(ccm, True)
            if not ccm.all():
                ii = np.argwhere(~ccm)
                i0, i1 = int(ii[0, 0]), int(ii[0, 1])
                return {"improve": True, "type": "1-for-2", "remove": int(y),
                        "add": [Pc[i0].tolist(), Pc[i1].tolist()]}
        return {"improve": False}

# ---------------- generic exact independent-set decision ----------------
def find_independent(P, t, rng=None, node_limit=None):
    """Does P contain a non-conflicting (independent in C7^8) subset of size t?
    Returns index list or None.  Deterministic; bounded if node_limit given.
    Returns ("limit", None) if node_limit was exhausted without a decision."""
    n = len(P)
    if n < t:
        return []
    if t <= 0:
        return []
    cm = conflict_matrix(P)
    np.fill_diagonal(cm, True)
    if n > 24 and rng is not None:
        for r in range(4):
            cand = np.ones(n, dtype=bool)
            chosen = []
            order = np.arange(n) if r == 0 else rng.permutation(n)
            for i in order:
                if cand[i]:
                    chosen.append(int(i))
                    cand &= ~cm[i]
                    cand[i] = False
            if len(chosen) >= t:
                return chosen[:t]
    adj = []
    for i in range(n):
        m = 0
        for j in np.flatnonzero(cm[i]):
            m |= 1 << int(j)
        adj.append(m)
    state = {"nodes": 0, "limit": False}
    def rec(cand, need, chosen):
        state["nodes"] += 1
        if node_limit is not None and state["nodes"] > node_limit:
            state["limit"] = True
            return None
        if need == 0:
            return chosen
        if cand.bit_count() < need:
            return None
        while cand:
            lsb = cand & -cand
            i = lsb.bit_length() - 1
            cand ^= lsb
            if cand.bit_count() < need - 1:
                break
            res = rec(cand & ~adj[i], need - 1, chosen + [i])
            if res is not None:
                return res
            if state["limit"]:
                return None
        return None
    res = rec((1 << n) - 1, t, [])
    if res is None and state["limit"]:
        return "limit"
    return res

def greedy_fill(P, rng, restarts=6):
    n = len(P)
    if n == 0:
        return [], []
    cm = conflict_matrix(P)
    np.fill_diagonal(cm, True)
    best = []
    for r in range(restarts):
        cand = np.ones(n, dtype=bool)
        chosen = []
        order = np.arange(n) if r == 0 else rng.permutation(n)
        for i in order:
            if cand[i]:
                chosen.append(int(i))
                cand &= ~cm[i]
                cand[i] = False
        if len(chosen) > len(best):
            best = chosen
    return best, best

# ---------------- per-seed processing ----------------
_BOX_CACHE = {}

def box_cached(st, u):
    b = _BOX_CACHE.get(u)
    if b is None:
        b = box_idx(st.coords[u]).astype(np.int32)
        _BOX_CACHE[u] = b
    return b

def free_set_fast(st, S):
    cov = st.cov_flat
    boxes = [box_cached(st, u) for u in S]
    for b in boxes:
        cov[b] -= 1
    parts = [b[cov[b] == 0] for b in boxes]
    for b in boxes:
        cov[b] += 1
    if not parts:
        return np.zeros(0, dtype=np.int64)
    return np.unique(np.concatenate(parts)).astype(np.int64)

def make_candidate(V, remove_indices, add_coords):
    keep = np.ones(len(V), dtype=bool)
    for i in remove_indices:
        keep[int(i)] = False
    base = V[keep]
    add = np.array(add_coords, dtype=np.int64).reshape(-1, D)
    newV = np.vstack([base, add])
    conf = bitmask_conflicts(newV)
    vu = np.unique(newV, axis=0)
    ok = (conf == 0 and len(vu) == len(newV))
    return {"valid": bool(ok), "M": int(len(newV)), "conflicts": int(conf),
            "unique": int(len(vu)), "coords": newV}

def process_seed(fname: str, path: Path):
    _BOX_CACHE.clear()
    res = {"file": fname, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    t_seed = time.time()
    V, bad, comments = parse_coords(path)
    ver = verify_record(V, bad, comments)
    res["P0_exact_verification"] = ver
    log(f"[{fname}] P0 M={ver['M']} conf={ver['conflicting_pairs']} pass={ver['pass_zero_conflicts_unique_in_range']}")
    M = len(V)
    st = State(V)
    cov = res["P1_coverage"] = {}
    cov_flat = st.cov_flat
    hist = np.bincount(cov_flat.ravel().astype(np.int64))
    cov["min"] = int(cov_flat.min())
    cov["max"] = int(cov_flat.max())
    cov["mean"] = float(cov_flat.mean())
    cov["free_vertices_m0"] = int(hist[0])
    cov["count_m1"] = int(hist[1])
    cov["count_m2"] = int(hist[2])
    cov["count_m3"] = int(hist[3]) if len(hist) > 3 else 0
    cov["missing_centers_m0_means_nonmaximal"] = int(hist[0])
    log(f"[{fname}] P1 min={cov['min']} max={cov['max']} m0={cov['free_vertices_m0']} m1={cov['count_m1']} m2={cov['count_m2']} m3={cov['count_m3']}")

    # ---- supports of cov=1,2,3 points ----
    t0 = time.time()
    flats1 = np.flatnonzero(cov_flat == 1)
    Pdict = collections.defaultdict(list)
    for x in decode_many(flats1):
        s = st.mask_support(x)
        if len(s) != 1:
            raise AssertionError(("cov1 support", x, s))
        Pdict[s[0]].append(tuple(int(q) for q in x))
    flats2 = np.flatnonzero(cov_flat == 2)
    Cdict = collections.defaultdict(list)
    for x in decode_many(flats2):
        s = st.mask_support(x)
        if len(s) != 2:
            raise AssertionError(("cov2 support", x, s))
        u, v = sorted(s)
        Cdict[(u, v)].append(tuple(int(q) for q in x))
    flats3 = np.flatnonzero(cov_flat == 3)
    triples = collections.Counter()
    for x in decode_many(flats3):
        s = tuple(sorted(st.mask_support(x)))
        triples[s] += 1
    res["support_build_seconds"] = round(time.time() - t0, 3)
    log(f"[{fname}] supports: cov1={len(flats1)} centers_with_priv={len(Pdict)} cov2={len(flats2)} pairs={len(Cdict)} cov3={len(flats3)} triples={len(triples)} ({res['support_build_seconds']}s)")

    # ---- P2: exact k=1 (1-for-2) ----
    t0 = time.time()
    k1 = {"centers": M, "centers_with_extra_private": 0, "extra_private_vertices": 0,
          "nonconflicting_private_pairs": 0, "winners": 0}
    for u in range(M):
        Pu = Pdict.get(u, [])
        if len(Pu) > 1:
            k1["centers_with_extra_private"] += 1
            k1["extra_private_vertices"] += len(Pu) - 1
        if len(Pu) >= 2:
            arr = np.array(Pu, dtype=np.int64)
            d = (arr[:, None, :] - arr[None, :, :]) % 7
            cm = np.all((d <= 1) | (d >= 6), axis=2)
            np.fill_diagonal(cm, True)
            if not cm.all():
                k1["nonconflicting_private_pairs"] += int((~cm).sum()) // 2
                k1["winners"] += 1
                ch = find_independent(arr, 2)
                if ch != [] and ch is not None:
                    k1["witness"] = {"remove": u, "add": arr[ch].tolist()}
    k1["seconds"] = round(time.time() - t0, 3)
    res["P2_exact_k1"] = k1
    log(f"[{fname}] P2 k1 extra_private={k1['extra_private_vertices']} pairs={k1['nonconflicting_private_pairs']} winners={k1['winners']}")

    # ---- P3: exact k=2 (2-for-3) ----
    t0 = time.time()
    k2 = {"pairs_with_cov2_common": len(Cdict), "pairs_checked": 0, "best_alpha_ge": 2,
          "pairs_with_alt_neutral_2set": 0, "winners": 0}
    for (u, v), cpts in Cdict.items():
        pts = Pdict.get(u, []) + Pdict.get(v, []) + cpts
        arr = np.array(pts, dtype=np.int64)
        k2["pairs_checked"] += 1
        if len(arr) >= 3:
            ch = find_independent(arr, 3)
            if ch not in (None, []):
                k2["winners"] += 1
                k2["best_alpha_ge"] = 3
                if "witness" not in k2:
                    k2["witness"] = {"type": "2-for-3", "remove": [u, v],
                                     "add": arr[ch].tolist()}
            elif "alt" not in k2:
                ch2 = find_independent(arr, 2)
                # original {u,v} is always independent in A; only count if another 2-set exists
                arr2 = arr
                d = (arr2[:, None, :] - arr2[None, :, :]) % 7
                cm = np.all((d <= 1) | (d >= 6), axis=2)
                np.fill_diagonal(cm, True)
                npair = int((~cm).sum()) // 2
                if npair > 1:
                    k2["pairs_with_alt_neutral_2set"] += 1
    k2["seconds"] = round(time.time() - t0, 3)
    res["P3_exact_k2"] = k2
    log(f"[{fname}] P3 k2 checked={k2['pairs_checked']} winners={k2['winners']} alt_neutral_pairs={k2['pairs_with_alt_neutral_2set']}")

    # ---- P4: exact k=3 over all distinct cov=3 support triples ----
    t0 = time.time()
    k3 = {"distinct_cov3_support_triples": len(triples), "triples_checked": 0,
          "winners": 0, "max_F_size": 0}
    rng_tri = np.random.default_rng(0)
    for S, mult in triples.items():
        if TRIPLE_CAP and k3["triples_checked"] >= TRIPLE_CAP:
            break
        F = free_set_fast(st, S)
        if len(F) > k3["max_F_size"]:
            k3["max_F_size"] = len(F)
        k3["triples_checked"] += 1
        if len(F) >= 4:
            Fc = decode_many(F)
            ch = find_independent(Fc, 4, rng_tri)
            if ch not in (None, []) and ch != "limit":
                k3["winners"] += 1
                if "witness" not in k3:
                    k3["witness"] = {"type": "3-for-4", "remove": [int(u) for u in S],
                                     "add": Fc[ch].tolist(), "mult": int(mult),
                                     "F_size": int(len(F))}
        if k3["triples_checked"] % 20000 == 0:
            log(f"[{fname}] P4 k3 triples {k3['triples_checked']}/{len(triples)} time={round(time.time()-t0,1)}s")
    k3["seconds"] = round(time.time() - t0, 3)
    res["P4_exact_k3_support_triples"] = k3
    log(f"[{fname}] P4 k3 checked={k3['triples_checked']} winners={k3['winners']} maxF={k3['max_F_size']} ({k3['seconds']}s)")

    improvement = None
    for key in ("witness",):
        for ph in ("P2_exact_k1", "P3_exact_k2", "P4_exact_k3_support_triples"):
            w = res.get(ph, {}).get("witness")
            if w is not None:
                if isinstance(w.get("remove"), list):
                    rem = w["remove"]
                else:
                    rem = [w["remove"]]
                cand = make_candidate(V, rem, w["add"])
                if cand["valid"]:
                    improvement = {"phase": ph, "M": cand["M"], "coords": cand["coords"]}
    if improvement is not None:
        res["improvement"] = {"phase": improvement["phase"], "M": improvement["M"]}
        improvement["mine"] = fname
        return res, improvement

    # ---- P5: stochastic neutral (1,1) swap walk ----
    t0 = time.time()
    st5 = State(V)
    rng = np.random.default_rng(12345)
    swaps = 0; miss = 0; bad = 0; imp = None
    for it in range(WALK_ATTEMPTS):
        u = int(rng.integers(M))
        r = st5.try_swap(u, rng)
        if r is None:
            miss += 1
            continue
        if r.get("error"):
            bad += 1
            break
        swaps += 1
        if r.get("improve"):
            imp = r
            break
    p5 = {"seed": 12345, "attempts": WALK_ATTEMPTS, "swaps": swaps, "not_eligible": miss,
          "errors": bad, "improvements_detected": 0 if imp is None else 1,
          "final_state_conflicts": int(st5.verify_bits()),
          "seconds": round(time.time() - t0, 3)}
    res["P5_neutral_1for1_walk"] = p5
    log(f"[{fname}] P5 walk attempts={WALK_ATTEMPTS} swaps={swaps} miss={miss} imp={imp is not None} conf={p5['final_state_conflicts']} ({p5['seconds']}s)")
    if imp is not None:
        cand = make_candidate(st5.coords, [imp["remove"]], imp["add"])
        if cand["valid"]:
            improvement = {"phase": "P5_neutral_1for1_walk", "M": cand["M"], "coords": cand["coords"]}
            res["improvement"] = {"phase": improvement["phase"], "M": improvement["M"]}
            improvement["mine"] = fname
            return res, improvement

    # ---- P6: stochastic neutral (2,2) pair-swap walk ----
    t0 = time.time()
    st6 = State(V)
    rng = np.random.default_rng(20261220)
    pswaps = 0; pfails = 0; perr = 0; imp6 = None
    for it in range(PAIRWALK_ATTEMPTS):
        r = st6.try_pair_swap(rng)
        if r is None:
            pfails += 1
            continue
        if r.get("error"):
            perr += 1
            break
        if r.get("fail"):
            pfails += 1
            continue
        pswaps += 1
        if r.get("improve"):
            imp6 = r
            break
    p6 = {"seed": 20261220, "attempts": PAIRWALK_ATTEMPTS, "pair_swaps": pswaps,
          "unavailable": pfails, "errors": perr,
          "improvements_detected": 0 if imp6 is None else 1,
          "final_state_conflicts": int(st6.verify_bits()),
          "seconds": round(time.time() - t0, 3)}
    res["P6_neutral_2for2_walk"] = p6
    log(f"[{fname}] P6 pairwalk attempts={PAIRWALK_ATTEMPTS} swaps={pswaps} fails={pfails} imp={imp6 is not None} conf={p6['final_state_conflicts']} ({p6['seconds']}s)")
    if imp6 is not None:
        cand = make_candidate(st6.coords, [imp6["remove"]], imp6["add"])
        if cand["valid"]:
            improvement = {"phase": "P6_neutral_2for2_walk", "M": cand["M"], "coords": cand["coords"]}
            res["improvement"] = {"phase": improvement["phase"], "M": improvement["M"]}
            improvement["mine"] = fname
            return res, improvement

    # ---- P7: randomized cluster LNS with greedy fill + bounded exact decision ----
    t0 = time.time()
    rng = np.random.default_rng(777)
    points_by_m = {m: np.flatnonzero(cov_flat == m) for m in range(2, 10)}
    p7 = {"seed": 777, "trials": LNS_TRIALS, "families": collections.defaultdict(lambda: {
        "trials": 0, "winners": 0, "max_F_size": 0, "max_greedy_size_minus_k": -10 ** 9,
        "exact_undecided": 0}), "winners": 0}
    imp7 = None
    for trial in range(LNS_TRIALS):
        mode = trial % 4
        if mode == 0:
            m = int(rng.integers(4, 10))
            pts = points_by_m.get(m)
            x = decode_one(int(pts[rng.integers(len(pts))]))
            S = list(st.mask_support(x))
            tag = "minimal_support_cov4_9"
        elif mode == 1:
            m = int(rng.integers(2, 5))
            pts = points_by_m[m]
            x = decode_one(int(pts[rng.integers(len(pts))]))
            S = list(st.mask_support(x))
            target = int(rng.integers(6, 15))
            while len(S) < target:
                u = S[int(rng.integers(len(S)))]
                idx_u = box_cached(st, u).astype(np.int64)
                zs = idx_u[(cov_flat[idx_u] >= 2) & (cov_flat[idx_u] <= 5)]
                if len(zs) == 0:
                    S.append(int(rng.integers(M)))
                    continue
                z = decode_one(int(zs[rng.integers(len(zs))]))
                sup = st.mask_support(z)
                new = [w for w in sup if w not in S]
                if new:
                    S.append(int(new[int(rng.integers(len(new)))]))
                else:
                    S.append(int(rng.integers(M)))
            tag = "grown_cluster_k6_14"
        elif mode == 2:
            m = int(rng.integers(3, 7))
            pts = points_by_m[m]
            x = decode_one(int(pts[rng.integers(len(pts))]))
            S = list(st.mask_support(x))
            target = int(rng.integers(5, 13))
            while len(S) < target:
                S.append(int(rng.integers(M)))
            tag = "support_plus_random"
        else:
            k = int(rng.integers(4, 13))
            S = rng.choice(M, size=k, replace=False).tolist()
            tag = "uniform_random_k4_12"
        S = list(dict.fromkeys(int(u) for u in S))
        k = len(S)
        F = free_set_fast(st, S)
        fam = p7["families"][tag]
        fam["trials"] += 1
        fam["max_F_size"] = max(fam["max_F_size"], int(len(F)))
        if len(F) == 0:
            continue
        Fc = decode_many(F)
        chosen, _ = greedy_fill(Fc, rng, restarts=5)
        fam["max_greedy_size_minus_k"] = max(fam["max_greedy_size_minus_k"], len(chosen) - k)
        if len(chosen) > k:
            imp7 = {"type": "greedy_fill", "tag": tag, "S": S, "k": k,
                    "add": Fc[chosen].tolist(), "greedy_size": len(chosen)}
        else:
            ch = find_independent(Fc, k + 1, rng, node_limit=EXACT_NODE_LIMIT_LNS)
            if ch == "limit":
                fam["exact_undecided"] += 1
            elif ch not in (None, []) :
                imp7 = {"type": "exact_decision", "tag": tag, "S": S, "k": k,
                        "add": Fc[ch].tolist(), "greedy_size": len(chosen)}
        if imp7 is not None:
            fam["winners"] += 1
            p7["winners"] += 1
            p7["witness"] = imp7
            break
    p7["families"] = {k2_: v for k2_, v in p7["families"].items()}
    p7["seconds"] = round(time.time() - t0, 3)
    res["P7_randomized_cluster_LNS"] = p7
    log(f"[{fname}] P7 trials={LNS_TRIALS} winners={p7['winners']} fams={ {k2_: (v['trials'], v['max_F_size'], v['max_greedy_size_minus_k'], v['exact_undecided']) for k2_, v in p7['families'].items()} } ({p7['seconds']}s)")
    if imp7 is not None:
        cand = make_candidate(V, imp7["S"], imp7["add"])
        if cand["valid"]:
            improvement = {"phase": "P7_randomized_cluster_LNS", "M": cand["M"], "coords": cand["coords"]}
            res["improvement"] = {"phase": improvement["phase"], "M": improvement["M"]}
            improvement["mine"] = fname
            return res, improvement

    # ---- P8: randomized wedge-triple LNS ----
    t0 = time.time()
    rng = np.random.default_rng(4242)
    pairs_list = list(Cdict.keys())
    p8 = {"seed": 4242, "trials": WEDGE_TRIALS, "triples_checked": 0, "distinct_triples": 0,
          "winners": 0, "max_F_size": 0}
    seen_tri = set()
    imp8 = None
    for t in range(WEDGE_TRIALS):
        u, v = pairs_list[int(rng.integers(len(pairs_list)))]
        idx_u = box_cached(st, u).astype(np.int64)
        zs = idx_u[cov_flat[idx_u] == 2]
        z = decode_one(int(zs[rng.integers(len(zs))]))
        sup = st.mask_support(z)
        w = [q for q in sup if q not in (u, v)]
        S = tuple(sorted({u, v} | set(w)))
        if len(S) != 3:
            continue
        seen_tri.add(S)
        F = free_set_fast(st, S)
        p8["triples_checked"] += 1
        p8["max_F_size"] = max(p8["max_F_size"], int(len(F)))
        if len(F) >= 4:
            Fc = decode_many(F)
            ch = find_independent(Fc, 4, rng)
            if ch not in (None, []) and ch != "limit":
                p8["winners"] += 1
                imp8 = {"type": "wedge_3-for-4", "S": list(S), "add": Fc[ch].tolist(), "F_size": int(len(F))}
                p8["witness"] = imp8
                break
    p8["distinct_triples"] = len(seen_tri)
    p8["seconds"] = round(time.time() - t0, 3)
    res["P8_randomized_wedge_triples"] = p8
    log(f"[{fname}] P8 wedge trials={WEDGE_TRIALS} checked={p8['triples_checked']} distinct={p8['distinct_triples']} winners={p8['winners']} ({p8['seconds']}s)")
    if imp8 is not None:
        cand = make_candidate(V, imp8["S"], imp8["add"])
        if cand["valid"]:
            improvement = {"phase": "P8_randomized_wedge_triples", "M": cand["M"], "coords": cand["coords"]}
            res["improvement"] = {"phase": improvement["phase"], "M": improvement["M"]}
            improvement["mine"] = fname
            return res, improvement

    res["total_seconds"] = round(time.time() - t_seed, 3)
    return res, None

def main():
    t_all = time.time()
    seeds = ["d8_stage21_12143.txt", "d8_venn_12119.txt"]
    out = {
        "agent": "p4-w15",
        "pod": "pod4_witness",
        "subteam": "d8_local_search_lns",
        "d": D,
        "space_size_7_pow_d": N,
        "search_budgets": {
            "neutral_1for1_attempts_per_seed": WALK_ATTEMPTS,
            "neutral_2for2_attempts_per_seed": PAIRWALK_ATTEMPTS,
            "randomized_cluster_lns_trials_per_seed": LNS_TRIALS,
            "wedge_triple_trials_per_seed": WEDGE_TRIALS,
            "exact_node_limit_lns": EXACT_NODE_LIMIT_LNS,
            "rng_seeds": {"walk": 12345, "pairwalk": 20261220, "lns": 777, "wedge": 4242, "triple_greedy": 0},
        },
        "seeds": [],
    }
    improvements = []
    for fname in seeds:
        path = DATA / fname
        res, imp = process_seed(fname, path)
        out["seeds"].append(res)
        if imp is not None:
            improvements.append((fname, imp))
    # decide best verified witness
    base_best_M = max(r["P0_exact_verification"]["M"] for r in out["seeds"])
    best_M = base_best_M
    best_coords = None
    best_src = None
    if improvements:
        improvements.sort(key=lambda x: -x[1]["M"])
        fname, imp = improvements[0]
        best_M = imp["M"]
        best_coords = imp["coords"]
        best_src = "improved:" + fname + ":" + imp["phase"]
    else:
        # choose the seed with larger M
        st_best = max(out["seeds"], key=lambda r: r["P0_exact_verification"]["M"])
        fname = st_best["file"]
        V, _, _ = parse_coords(DATA / fname)
        best_coords = V
        best_src = "seed:" + fname
    # final standalone exact verification of the best witness, and write it
    Vb = best_coords
    vb = verify_record(Vb, 0, 0)
    wp = HERE / "witness_best_d8.txt"
    wp.write_text("\n".join(" ".join(str(int(x)) for x in row) for row in Vb) + "\n", encoding="utf-8")
    wsha = hashlib.sha256(wp.read_bytes()).hexdigest()
    out["best_verified_witness"] = {
        "source": best_src,
        "M": int(vb["M"]),
        "conflicting_pairs": int(vb["conflicting_pairs"]),
        "duplicates_count": int(vb["duplicates_count"]),
        "out_of_range_count": int(vb["out_of_range_count"]),
        "pass_zero_conflicts_unique_in_range": bool(vb["pass_zero_conflicts_unique_in_range"]),
        "rate_per_coordinate": float(vb["rate_per_coordinate"]),
        "pairs_checked_C_M_2": int(vb["pairs_checked_C_M_2"]),
        "witness_file": "witness_best_d8.txt",
        "witness_sha256": wsha,
    }
    out["improvement_found"] = bool(improvements)
    out["base_record_M"] = int(base_best_M)
    if improvements:
        out["status"] = "computer-assisted (exact arithmetic)"
        out["claim"] = ("Explicit d=8 independent sets of size %d (>= 12144) found by bounded stochastic "
                        "LNS from the verified records; exact zero-conflict verification." % best_M)
    else:
        out["status"] = "numerical"
        out["claim"] = ("Bounded stochastic local search / LNS found no independent set larger than the "
                        "verified M=12143 record in C7^{boxtimes 8}; all searched moves failed. "
                        "This is a numerical negative, NOT an upper bound.")
    out["seconds_total"] = round(time.time() - t_all, 3)
    out["note"] = ("No asymptotic bound is claimed. Finite witness results only. "
                   "The d=8 record M=12143 is re-verified exactly from explicit coordinates.")
    print(json.dumps(out, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
