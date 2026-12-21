"""Round-2 upgraded LNS engine for Z7^6 independent sets.

Starting from an M=1120 witness, searches for M>1120 using:
  * precomputed closed-neighbourhood table NB[v] (729 int32 each) for fast
    incremental blocker counts / free-set extraction / greedy reinsertion;
  * move families: ball(v) (remove blockers of a low-blocker vertex),
    multiball (union of blockers of q vertices), random-k removal,
    spatial cluster kick (S points within cyclic L_inf radius of v),
    1D/2D fibre kicks (coordinate layers / base-axis slice cells);
  * refill by randomised greedy (multiple restarts) and, for small free sets,
    exact bitset branch-and-bound MIS with the greedy result as incumbent;
  * acceptance: all improvements, sideways moves with probability side_prob,
    occasional worsening moves (SA/tabu-like) controlled by temp;
  * stagnation kicks and periodic cooperative sync: scan output/candidates/
    for a higher-M candidate saved by any sibling worker and restart from it;
  * every improvement is exact-verified and saved immediately as
    output/candidates/d6_M{M}_{tag}.txt + witness JSON + .sha256 + shared
    Pod-6 verifier log (via util_round2.save_candidate).
"""
import argparse, itertools, json, math, os, random, sys, time
import numpy as np
import common
import util_round2

D6 = 6
N = 7 ** 6
W = (7 ** np.arange(D6)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D6)), dtype=np.int64)
DIG = np.empty((N, D6), dtype=np.int16)
for j in range(D6):
    DIG[:, j] = (np.arange(N) // (7 ** j)) % 7

_NB = None
NB_PATH = "/tmp/lq_p1_w09_NB_v1.npy"
def get_NB():
    global _NB
    if _NB is None and os.path.exists(NB_PATH):
        t0 = time.time()
        _NB = np.load(NB_PATH)
        sys.stderr.write("[NB loaded from %s in %.2fs]\n" % (NB_PATH, time.time() - t0))
        sys.stderr.flush()
        return _NB
    if _NB is None:
        t0 = time.time()
        # NB[v] = base(v) + sum_j ((d_j + o_j) mod 7 - d_j) * 7^j over all 729 offsets
        # Precompute per-axis contribution tables C[j][digit] (7 x 729 int32).
        C = np.empty((D6, 7, 729), dtype=np.int32)
        for j in range(D6):
            oj = OFFS[:, j].astype(np.int64)
            for dj in range(7):
                C[j, dj] = (((dj + oj) % 7 - dj) * (7 ** j)).astype(np.int32)
        base = (DIG.astype(np.int32) @ W.astype(np.int32))
        NB = np.empty((N, 729), dtype=np.int32)
        tmp = np.empty((N, 729), dtype=np.int32)
        for start in range(0, N, 8192):
            end = min(N, start + 8192)
            blk = NB[start:end]
            np.copyto(blk, base[start:end, None])
            tb = tmp[start:end]
            for j in range(D6):
                np.take(C[j], DIG[start:end, j].astype(np.int64), axis=0, out=tb)
                blk += tb
        del tmp
        _NB = NB
        try:
            np.save(NB_PATH, NB)
        except Exception as e:
            sys.stderr.write("[NB save failed: %s]\n" % str(e))
        sys.stderr.write("[NB built in %.2fs]\n" % (time.time() - t0))
        sys.stderr.flush()
    return _NB

class State:
    def __init__(self, idxs, NB):
        self.NB = NB
        self.count = np.zeros(N, dtype=np.int16)
        self.cin = np.zeros(N, dtype=bool)
        self.Slist = []
        self.pos = {}
        for v in idxs:
            v = int(v)
            if v in self.pos: continue
            self.pos[v] = len(self.Slist)
            self.Slist.append(v)
            self.cin[v] = True
            self.count[NB[v]] += 1
    def size(self):
        return len(self.Slist)
    def remove(self, v):
        v = int(v)
        self.count[self.NB[v]] -= 1
        self.cin[v] = False
        i = self.pos.pop(v)
        last = self.Slist.pop()
        if i < len(self.Slist):
            self.Slist[i] = last
            self.pos[last] = i
    def add(self, v):
        v = int(v)
        self.count[self.NB[v]] += 1
        self.cin[v] = True
        self.pos[v] = len(self.Slist)
        self.Slist.append(v)
    def pts(self):
        return DIG[np.array(self.Slist, dtype=np.int64)].astype(np.int64).tolist()

def greedy_refill(st, C, rng, tries, mode="rand"):
    """Randomised greedy MIS on free candidate list C (global vertex ids)."""
    if len(C) == 0: return []
    NB = st.NB
    base = np.zeros(N, dtype=bool)
    base[C] = True
    best = []
    for t in range(tries):
        av = base.copy()
        if t == 0:
            order = C.copy(); rng.np.shuffle(order)
        else:
            order = rng.np.permutation(C)
        I = []
        for v in order:
            if av[v]:
                iv = int(v)
                I.append(iv)
                av[NB[iv]] = False
        if len(I) > len(best):
            best = I
            if len(best) == len(C):
                break
    return best

def mis_exact(C, incumbent, node_limit=200000):
    """Exact bitset branch&bound MIS on induced graph of C; returns best list
    (possibly incremented incumbent).  If node_limit is hit, returns best found."""
    n = len(C)
    if n == 0: return []
    V = np.asarray(C, dtype=np.int64)
    DV = DIG[V].astype(np.int32)
    adj = [0] * n
    for i in range(n):
        d = np.abs(DV[i] - DV)
        dc = np.minimum(d, 7 - d)
        conf = np.all(dc <= 1, axis=1)
        m = 0
        for j in np.nonzero(conf)[0]:
            m |= 1 << int(j)
        adj[i] = m & ~(1 << i)
    best = [list(incumbent)]
    nodes = [0]
    aborted = [False]
    def expand(cand_mask, cur):
        if aborted[0]:
            return
        nodes[0] += 1
        if nodes[0] > node_limit:
            aborted[0] = True
            return
        if cand_mask == 0:
            if len(cur) > len(best[0]):
                best[0] = cur[:]
            return
        if len(cur) + cand_mask.bit_count() <= len(best[0]):
            return
        m = cand_mask; bv = -1; bd = -1
        while m:
            lsb = m & -m; v = lsb.bit_length() - 1; m -= lsb
            d = (adj[v] & cand_mask).bit_count()
            if d > bd: bd = d; bv = v
        v = bv
        expand(cand_mask & ~(1 << v) & ~adj[v], cur + [int(C[v])])
        expand(cand_mask & ~(1 << v), cur)
    expand((1 << n) - 1, [])
    return best[0]

class RNG:
    def __init__(self, seed):
        self.r = random.Random(seed)
        self.np = np.random.default_rng(seed)

def load_points_from_file(path):
    if path.endswith(".json"):
        with open(path) as f:
            w = json.load(f)
        return np.array(w["points"], dtype=np.int64)
    return np.loadtxt(path, dtype=np.int64)

def scan_global_best():
    cdir = os.path.join(common.ROOT, "output", "candidates")
    best = (0, None)
    if os.path.isdir(cdir):
        for fn in os.listdir(cdir):
            if fn.startswith("d6_M") and fn.endswith(".txt") and fn.count("M") >= 1:
                try:
                    m = int(fn.split("_")[1][1:])
                except Exception:
                    continue
                if m > best[0]:
                    best = (m, os.path.join(cdir, fn))
    return best

PROFILES = {
    "mixed": dict(ball=.38, multi=.15, randk=.25, cluster=.08, layer=.07, slice=.07,
                  blo=2, bhi=12, kmin=4, kmax=50, tries=3, exact_limit=55, exact_prob=.40,
                  side_prob=1.0, worse_prob=0.0, temp=0.8, stag_kick=6000, kick_lo=60, kick_hi=160),
    "ball": dict(ball=.65, multi=.20, randk=.10, cluster=.05, layer=0.0, slice=0.0,
                 blo=2, bhi=20, kmin=4, kmax=40, tries=2, exact_limit=60, exact_prob=.85,
                 side_prob=1.0, worse_prob=0.0, temp=0.8, stag_kick=7000, kick_lo=50, kick_hi=130),
    "kick": dict(ball=.15, multi=.10, randk=.45, cluster=.15, layer=.08, slice=.07,
                 blo=2, bhi=14, kmin=25, kmax=180, tries=4, exact_limit=40, exact_prob=.10,
                 side_prob=1.0, worse_prob=.02, temp=.9, stag_kick=2500, kick_lo=100, kick_hi=260),
    "sa": dict(ball=.35, multi=.15, randk=.30, cluster=.10, layer=.05, slice=.05,
               blo=2, bhi=14, kmin=5, kmax=80, tries=3, exact_limit=55, exact_prob=.35,
               side_prob=1.0, worse_prob=.05, temp=1.0, stag_kick=4000, kick_lo=70, kick_hi=200),
    "multi": dict(ball=.25, multi=.50, randk=.15, cluster=.10, layer=0.0, slice=0.0,
                  blo=2, bhi=18, kmin=4, kmax=40, tries=2, exact_limit=70, exact_prob=.45,
                  side_prob=1.0, worse_prob=0.0, temp=.8, stag_kick=6000, kick_lo=60, kick_hi=180),
    "layer": dict(ball=.20, multi=.10, randk=.25, cluster=.10, layer=.20, slice=.15,
                  blo=2, bhi=14, kmin=5, kmax=70, tries=5, exact_limit=40, exact_prob=.10,
                  side_prob=1.0, worse_prob=.005, temp=.8, stag_kick=2500, kick_lo=80, kick_hi=220),
    "mega": dict(ball=.20, multi=.15, randk=.30, cluster=.20, layer=.08, slice=.07,
                 blo=2, bhi=16, kmin=10, kmax=400, tries=5, exact_limit=45, exact_prob=.20,
                 side_prob=1.0, worse_prob=.01, temp=.9, stag_kick=2000, kick_lo=150, kick_hi=450),
    "r1fast": dict(ball=.55, multi=.15, randk=.25, cluster=.05, layer=0.0, slice=0.0,
                   blo=2, bhi=10, kmin=4, kmax=40, tries=2, exact_limit=30, exact_prob=.30,
                   side_prob=1.0, worse_prob=0.0, temp=.8, stag_kick=10000, kick_lo=40, kick_hi=120),
    "lowball": dict(ball=.75, multi=.15, randk=.05, cluster=.05, layer=0.0, slice=0.0,
                    blo=2, bhi=10, kmin=4, kmax=30, tries=2, exact_limit=30, exact_prob=.90,
                    side_prob=1.0, worse_prob=0.0, temp=.8, stag_kick=0, kick_lo=40, kick_hi=120),
    "wideball": dict(ball=.70, multi=.20, randk=.05, cluster=.05, layer=0.0, slice=0.0,
                     blo=2, bhi=25, kmin=4, kmax=40, tries=2, exact_limit=30, exact_prob=.85,
                     side_prob=1.0, worse_prob=.005, temp=1.0, stag_kick=12000, kick_lo=50, kick_hi=140),
}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", type=str, default="lns2")
    ap.add_argument("--time", type=float, default=600.0)
    ap.add_argument("--iters", type=int, default=10**9)
    ap.add_argument("--start", type=str, default=os.path.join(common.ROOT, "output", "start_M1120.txt"))
    ap.add_argument("--profile", type=str, default="mixed")
    ap.add_argument("--sync_every", type=int, default=800)
    ap.add_argument("--no_sync", action="store_true")
    ap.add_argument("--blo", type=int, default=None)
    ap.add_argument("--bhi", type=int, default=None)
    ap.add_argument("--kmin", type=int, default=None)
    ap.add_argument("--kmax", type=int, default=None)
    ap.add_argument("--tries", type=int, default=None)
    ap.add_argument("--exact_limit", type=int, default=None)
    ap.add_argument("--exact_prob", type=float, default=None)
    ap.add_argument("--side_prob", type=float, default=None)
    ap.add_argument("--worse_prob", type=float, default=None)
    ap.add_argument("--temp", type=float, default=None)
    ap.add_argument("--stag_kick", type=int, default=None)
    ap.add_argument("--kick_lo", type=int, default=None)
    ap.add_argument("--kick_hi", type=int, default=None)
    ap.add_argument("--report_every", type=int, default=2000)
    args = ap.parse_args()

    cfg = dict(PROFILES[args.profile])
    for k in ["blo","bhi","kmin","kmax","tries","exact_limit","exact_prob","side_prob",
              "worse_prob","temp","stag_kick","kick_lo","kick_hi"]:
        v = getattr(args, k)
        if v is not None: cfg[k] = v
    rng = RNG(args.seed)
    NB = get_NB()
    pts0 = load_points_from_file(args.start)
    idx0 = [int(v) for v in common.point_index(pts0, 6)]
    st = State(idx0, NB)
    assert st.size() == len(idx0)
    best_M = st.size()
    t0 = time.time()
    print(f"lns2 START tag={args.tag} seed={args.seed} M={best_M} profile={args.profile} cfg={cfg}", flush=True)
    # bucket cache for low-blocker vertices
    bucket = np.flatnonzero((~st.cin) & (st.count >= cfg["blo"]) & (st.count <= cfg["bhi"]))
    last_refresh = 0
    it = 0
    gained = 0
    sideways = 0
    worse = 0
    kicks = 0
    last_gain_it = 0
    move_counts = {k: 0 for k in ["ball","multi","randk","cluster","layer","slice"]}
    w = np.array([cfg["ball"], cfg["multi"], cfg["randk"], cfg["cluster"], cfg["layer"], cfg["slice"]], dtype=float)
    names = ["ball","multi","randk","cluster","layer","slice"]
    w = w / w.sum()
    while it < args.iters and time.time() - t0 < args.time:
        it += 1
        if it - last_refresh >= 150:
            bucket = np.flatnonzero((~st.cin) & (st.count >= cfg["blo"]) & (st.count <= cfg["bhi"]))
            last_refresh = it
        mtype = names[int(rng.np.choice(6, p=w))]
        move_counts[mtype] += 1
        R = None
        if mtype == "ball":
            if len(bucket) == 0: continue
            for _ in range(4):
                v = int(bucket[rng.r.randrange(len(bucket))])
                c = st.count[v]
                if (not st.cin[v]) and cfg["blo"] <= c <= cfg["bhi"]:
                    nb = NB[v]
                    R = nb[st.cin[nb]]
                    break
            if R is None: continue
        elif mtype == "multi":
            if len(bucket) == 0: continue
            q = rng.r.randint(2, 4)
            Rs = []
            ok = True
            for _ in range(q):
                found = False
                for _ in range(4):
                    v = int(bucket[rng.r.randrange(len(bucket))])
                    c = st.count[v]
                    if (not st.cin[v]) and cfg["blo"] <= c <= cfg["bhi"]:
                        nb = NB[v]
                        Rs.append(nb[st.cin[nb]]); found = True; break
                if not found: ok = False; break
            if not ok: continue
            R = np.unique(np.concatenate(Rs))
        elif mtype == "randk":
            k = rng.r.randint(cfg["kmin"], cfg["kmax"])
            k = min(k, st.size() - 2)
            R = np.array(rng.r.sample(st.Slist, k), dtype=np.int64)
        elif mtype == "cluster":
            v = int(rng.r.randrange(N))
            Sarr = np.array(st.Slist, dtype=np.int64)
            pr = rng.r.random()
            radius = 1 if pr < 0.25 else (2 if pr < 0.9 else 3)
            d = np.abs(DIG[Sarr] - DIG[v])
            cyc = np.minimum(d, 7 - d)
            mask = np.max(cyc, axis=1) <= radius
            R = Sarr[mask]
            if len(R) == 0: continue
            if len(R) > 400:
                R = rng.np.choice(R, size=400, replace=False)
        elif mtype == "layer":
            Sarr = np.array(st.Slist, dtype=np.int64)
            j = rng.r.randint(0, 5)
            if rng.r.random() < 0.75:
                c = rng.r.randint(0, 6)
                R = Sarr[DIG[Sarr][:, j] == c]
            else:
                c = rng.r.randint(0, 6); c2 = (c + 1) % 7
                R = Sarr[(DIG[Sarr][:, j] == c) | (DIG[Sarr][:, j] == c2)]
            if len(R) == 0: continue
        else:  # slice
            Sarr = np.array(st.Slist, dtype=np.int64)
            a = rng.r.randint(0, 5); b = rng.r.randint(0, 4)
            if b >= a: b += 1
            va = rng.r.randint(0, 6); vb = rng.r.randint(0, 6)
            D = DIG[Sarr]
            R = Sarr[(D[:, a] == va) & (D[:, b] == vb)]
            if len(R) == 0: continue
        R = np.asarray(R, dtype=np.int64)
        if len(R) == 0: continue
        for v in R:
            st.remove(int(v))
        C = np.flatnonzero(st.count == 0)
        # refill
        use_exact = (len(C) > 0 and len(C) <= cfg["exact_limit"] and rng.r.random() < cfg["exact_prob"])
        if use_exact:
            inc = greedy_refill(st, C, rng, tries=1)
            I = mis_exact(C, inc, node_limit=120000)
        else:
            tries_eff = cfg["tries"]
            if len(C) > 800:
                tries_eff = max(1, min(tries_eff, 2)) if len(C) <= 2500 else 1
            I = greedy_refill(st, C, rng, tries=tries_eff)
        lr = len(R); li = len(I)
        if li >= lr:
            if li > lr:
                for v in I:
                    st.add(int(v))
                gained += 1
                curM = st.size()
                dt = time.time() - t0
                print(f"GAIN it={it} tag={args.tag} {mtype} {lr}->{li} M={curM} t={dt:.1f}s", flush=True)
                if curM > best_M:
                    best_M = curM
                    pts = st.pts()
                    meta = util_round2.save_candidate(
                        pts, args.tag,
                        f"Round-2 LNS2 ({args.profile}): {mtype} move {lr}->{li}",
                        f"Round-2 LNS2 tag={args.tag} seed={args.seed} profile={args.profile}; gain at iter {it} by move {mtype} ({lr}->{li}); start M=1120. Intermediate record only; M>=1198 needed to beat certified baseline.")
                    print(f"  SAVED M={curM} witness={meta.get('witness_json')} sha={meta.get('witness_json_sha256')} shared_ok={meta.get('shared_ok')}", flush=True)
            else:
                if rng.r.random() < cfg["side_prob"]:
                    for v in I: st.add(int(v))
                    sideways += 1
                else:
                    for v in R: st.add(int(v))
        else:
            deficit = lr - li
            accept_worse = False
            if cfg["worse_prob"] > 0 and deficit <= 4:
                # temperature acceptance; stagnation raises temperature mildly
                stag = it - last_gain_it
                T = cfg["temp"] * (1.0 + min(2.0, stag / 8000.0))
                p = cfg["worse_prob"] * math.exp(-deficit / max(1e-9, T))
                if rng.r.random() < p:
                    accept_worse = True
            if accept_worse:
                for v in I: st.add(int(v))
                worse += 1
            else:
                for v in R: st.add(int(v))
        # stagnation kick
        if cfg["stag_kick"] > 0 and (it - last_gain_it) >= cfg["stag_kick"] and (it % 1 == 0):
            # big kick: remove random k points, greedy refill with many tries, accept regardless
            k = rng.r.randint(cfg["kick_lo"], cfg["kick_hi"])
            k = min(k, st.size() - 5)
            if k > 0:
                Rk = rng.r.sample(st.Slist, k)
                for v in Rk: st.remove(v)
                Ck = np.flatnonzero(st.count == 0)
                Ik = greedy_refill(st, Ck, rng, tries=max(4, cfg["tries"]))
                for v in Ik: st.add(int(v))
                if len(Ik) > len(Rk):
                    # rare bonus improvement from kick
                    curM = st.size()
                    print(f"GAIN(kick) it={it} tag={args.tag} {len(Rk)}->{len(Ik)} M={curM}", flush=True)
                    if curM > best_M:
                        best_M = curM
                        meta = util_round2.save_candidate(st.pts(), args.tag, f"Round-2 LNS2 stagnation kick",
                            f"Round-2 LNS2 tag={args.tag} seed={args.seed} profile={args.profile}; gain at kick iter {it} {len(Rk)}->{len(Ik)}. Intermediate record only; M>=1198 needed for baseline.")
                        print(f"  SAVED M={curM} witness={meta.get('witness_json')}", flush=True)
                kicks += 1
                last_gain_it = it - cfg["stag_kick"] // 2
        # cooperative sync with sibling candidates
        if (not args.no_sync) and it % args.sync_every == 0:
            gm, gf = scan_global_best()
            if gm > st.size() and gf is not None:
                try:
                    pts2 = np.loadtxt(gf, dtype=np.int64)
                    if len(pts2) == gm:
                        idx2 = [int(v) for v in common.point_index(pts2, 6)]
                        st = State(idx2, NB)
                        if gm > best_M: best_M = gm
                        last_gain_it = it
                        print(f"SYNC it={it} tag={args.tag} restart from {os.path.basename(gf)} M={gm}", flush=True)
                except Exception as e:
                    print(f"SYNC read failed {e}", flush=True)
        if it % args.report_every == 0:
            print(f"STAT it={it} tag={args.tag} M={st.size()} best={best_M} gained={gained} sid={sideways} worse={worse} kicks={kicks} t={time.time()-t0:.1f}s moves={move_counts}", flush=True)
    dt = time.time() - t0
    print(f"DONE tag={args.tag} iters={it} best_M={best_M} gained={gained} sideways={sideways} worse={worse} kicks={kicks} time={dt:.1f}s moves={move_counts}", flush=True)

if __name__ == "__main__":
    main()
