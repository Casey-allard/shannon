#!/usr/bin/env python3
"""p90-w2: fresh-seed multi-strategy search on n9 rank3 hitting codes around K_ORDER (+ peer w1 starts).

Baseline K9 = K_ORDER (unchanged Phase88/89/90 record): rank3, pivots [0,2,4], bad 0/342,
D=47, R_phi .4189652872167109784...

State = 9-tuple of sign-quotiented canonical projective column codes in F7^3
(sign flip of a column is an exact symmetry: masks[v]==masks[-v], trie metrics
invariant).  Every accepted state is rank3 and hitting (bad 0/342).
Search starts from K9 and optionally any peer best JSON passed with
--start-file.  Strategies: sa, sa_wide, colsa, ils, evo, beam, order, struct.
All moves allow D to change freely:
  * feasible single-column replacements (all feasible reps of column j)
  * feasible multi-column replacements (2..5 random columns, last chosen
    exactly from covering reps of residual uncovered words)
  * column order swap / insertion / reversal
  * random-gauge GL(3,7) row perturb: single/two entry edits, sparse row lifts,
    sparse/dense row replacements (re-RREF; may change D)
  * column shears C_j <- C_j + a C_k
  * crossover (column-wise or row-wise between archive parents) + re-RREF
  * random GL-gauge restarts / kicks
Fresh seed block 900101.. (distinct from prior phases 87xxxx/88xxxx/89xxxx).
Exact validation of any near-band/new best with converged Decimal trie.
Phase90 adds strategy `polish`: exhaustive 1-column steepest descent sweeps
to a local optimum, then kick / multi-column / random-gauge perturbations.
"""
from __future__ import annotations
import argparse, json, math, random, sys, time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BASE = tuple(int(x) for x in L.canon_state(L.baseline_cols()))
RB_FULL = L.eval_cols(BASE)
RB = RB_FULL["R_phi"]
RK = RB_FULL["key"]
RBT = (RB, int(RB_FULL["D_size"]), RB_FULL["R2"], RB_FULL["R_J"], RB_FULL["R_full"])
REPS = L.REPS
M = L.MASKS
ALL = L.ALL
NVEC = L.NVEC
N = L.N
R = L.R
VECDIG = L.VECDIG
CANON = L.CANON
U_POW = L.U_POW

DEC_BASE_CACHE = {}


def decimal_base(prec=80):
    if prec not in DEC_BASE_CACHE:
        D, wt = L.D_from_rref(RK)
        DEC_BASE_CACHE[prec] = L.trie_decimal(D, wt, prec=prec)
    return DEC_BASE_CACHE[prec]


class Engine:
    def __init__(self):
        self.cache = {RK: (RB, int(RB_FULL["D_size"]), RB_FULL["R2"],
                           RB_FULL["R_J"], RB_FULL["R_full"])}
        self.n_unique_eval = 0
        self.n_hit = 0
        self.D_hist = Counter()
        self.D_hist[47] += 1

    def eval_state(self, state):
        u = 0
        for c in state:
            u |= M[int(c)]
        if u != ALL:
            return None, None
        key, piv = L.rref_key_from_cols(state)
        if key is None:
            return None, None
        v = self.cache.get(key)
        if v is None:
            D, wt = L.D_from_rref(key)
            r = L.trie_stats(D, wt)
            v = (r["R_phi"], int(r["D_size"]), r["R2"], r["R_J"], r["R_full"])
            self.cache[key] = v
            self.n_unique_eval += 1
            self.D_hist[int(r["D_size"])] += 1
        return key, v

    def eval_key(self, key):
        v = self.cache.get(key)
        if v is not None:
            return v
        D, wt = L.D_from_rref(key)
        r = L.trie_stats(D, wt)
        v = (r["R_phi"], int(r["D_size"]), r["R2"], r["R_J"], r["R_full"])
        self.cache[key] = v
        self.n_unique_eval += 1
        self.D_hist[int(r["D_size"])] += 1
        return v


# ---------------------------------------------------------------------------
# moves
# ---------------------------------------------------------------------------
def residual_uncovered(state, j):
    o = 0
    for k in range(N):
        if k != j:
            o |= M[state[k]]
    return ALL & ~o


def feasible_reps(state, j):
    U = residual_uncovered(state, j)
    if U == 0:
        return REPS
    return [v for v in REPS if (M[v] & U) == U]


def covering_reps(U):
    if U == 0:
        return REPS
    return [v for v in REPS if (M[v] & U) == U]


def m_single(state, rng):
    j = rng.randrange(N)
    f = feasible_reps(state, j)
    cur = state[j]
    f = [v for v in f if v != cur]
    if not f:
        return None
    s = list(state)
    s[j] = rng.choice(f)
    return tuple(s)


def m_multi(state, rng, k=2):
    if k > N:
        k = N
    js = rng.sample(range(N), k)
    last = js[-1]
    s = list(state)
    base = 0
    jset = set(js[:-1])
    for j in range(N):
        if j not in jset:
            base |= M[state[j]]
    for j in js[:-1]:
        v = REPS[rng.randrange(len(REPS))]
        s[j] = v
        base |= M[v]
    U = ALL & ~base
    cov = covering_reps(U)
    cov = [v for v in cov if v != state[last]]
    if not cov:
        return None
    s[last] = rng.choice(cov)
    return tuple(s)


def m_order(state, rng):
    s = list(state)
    typ = rng.randrange(4)
    i, j = rng.sample(range(N), 2)
    if i > j:
        i, j = j, i
    if typ == 0:
        s[i], s[j] = s[j], s[i]
    elif typ == 1:
        x = s.pop(j)
        s.insert(i, x)
    elif typ == 2:
        s[i:j + 1] = reversed(s[i:j + 1])
    else:
        # block move / rotation
        x = s.pop(i)
        s.insert(rng.randrange(N), x)
    return tuple(s)


def state_to_mat(state):
    Mx = [[0] * N for _ in range(R)]
    for j in range(N):
        d = VECDIG[state[j]]
        for i in range(R):
            Mx[i][j] = int(d[i])
    return Mx


def mat_to_state(Mx):
    out = []
    for j in range(N):
        code = 0
        p = 1
        for i in range(R):
            code += int(Mx[i][j]) % 7 * p
            p *= 7
        out.append(int(CANON[code]))
    return tuple(out)


def random_gl3(rng):
    while True:
        G = [[rng.randrange(7) for _ in range(R)] for _ in range(R)]
        det = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
               - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
               + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])) % 7
        if det:
            return G


def mat_mul3(G, Mx):
    return [[(G[i][0] * Mx[0][j] + G[i][1] * Mx[1][j]
              + G[i][2] * Mx[2][j]) % 7 for j in range(N)] for i in range(R)]


def m_rowperturb(state, rng):
    """Random GL(3,7) gauge then sparse matrix perturbation.
    0 single-entry edit, 1 two-entry edit, 2 sparse row lift, 3 row replace."""
    Mx = state_to_mat(state)
    G = random_gl3(rng)
    Mg = mat_mul3(G, Mx)
    typ = rng.randrange(4)
    if typ == 0:
        i = rng.randrange(R); j = rng.randrange(N)
        Mg[i][j] = (Mg[i][j] + rng.randrange(1, 7)) % 7
    elif typ == 1:
        for _ in range(2):
            i = rng.randrange(R); j = rng.randrange(N)
            Mg[i][j] = (Mg[i][j] + rng.randrange(1, 7)) % 7
    elif typ == 2:
        i = rng.randrange(R)
        w = rng.choice((1, 1, 2, 2, 3))
        for j in rng.sample(range(N), w):
            Mg[i][j] = (Mg[i][j] + rng.randrange(1, 7)) % 7
    else:
        i = rng.randrange(R)
        r = rng.random()
        if r < 0.6:
            w = rng.choice((1, 2, 2, 3, 3, 4, 5))
            row = [0] * N
            for j in rng.sample(range(N), w):
                row[j] = rng.randrange(1, 7)
            Mg[i] = row
        else:
            Mg[i] = [rng.randrange(7) for _ in range(N)]
    return mat_to_state(Mg)


def m_shear(state, rng):
    j, k = rng.sample(range(N), 2)
    a = rng.randrange(1, 7)
    d = (VECDIG[state[j]] + a * VECDIG[state[k]]) % 7
    code = int(d[0] + 7 * d[1] + 49 * d[2])
    s = list(state)
    s[j] = int(CANON[code])
    return tuple(s)


def m_scale(state, rng):
    """Column scaling C_j <- a C_j (a in 2..6) on canonical state."""
    j = rng.randrange(N)
    a = rng.randrange(2, 7)
    d = (a * VECDIG[state[j]]) % 7
    code = int(d[0] + 7 * d[1] + 49 * d[2])
    s = list(state)
    s[j] = int(CANON[code])
    return tuple(s)


def m_multi_feasible(state, rng, k=2):
    """Replace k columns by random individually feasible reps."""
    js = rng.sample(range(N), k)
    s = list(state)
    for j in js:
        f = feasible_reps(state, j)
        f = [v for v in f if v != state[j]]
        if not f:
            continue
        s[j] = rng.choice(f)
    return tuple(s)


def m_crossover(a, b, rng):
    return tuple(a[j] if rng.getrandbits(1) else b[j] for j in range(N))


def m_rowcross(a, b, rng):
    Ma = state_to_mat(a)
    Mb = state_to_mat(b)
    take = [rng.getrandbits(1) for _ in range(R)]
    if all(take) or not any(take):
        take[rng.randrange(R)] = 1 - take[0]
    Mx = [Ma[i][:] if take[i] else Mb[i][:] for i in range(R)]
    # random row linear mixing on half the time
    if rng.random() < 0.5:
        G = random_gl3(rng)
        # mix only within the selected rows is still GL
        Mx = mat_mul3(G, Mx)
    return mat_to_state(Mx)


def m_gauge_restart(state, rng):
    Mx = state_to_mat(state)
    G = random_gl3(rng)
    Mg = mat_mul3(G, Mx)
    return mat_to_state(Mg)


def propose(state, rng, mode, arch=None):
    if mode == "single":
        r = rng.random()
        if r < 0.90:
            return m_single(state, rng)
        return m_order(state, rng)
    if mode == "order":
        return m_order(state, rng)
    if mode == "struct":
        r = rng.random()
        if r < 0.52:
            return m_rowperturb(state, rng)
        if r < 0.62:
            return m_shear(state, rng)
        if r < 0.68 and arch is not None and arch.items:
            b = arch.items[rng.randrange(len(arch.items))][1]
            return m_crossover(state, b, rng) if rng.random() < 0.6 else m_rowcross(state, b, rng)
        if r < 0.80:
            return m_single(state, rng)
        if r < 0.89:
            return m_multi(state, rng, rng.choice((2, 2, 3)))
        if r < 0.94:
            return m_scale(state, rng)
        if r < 0.97:
            return m_multi_feasible(state, rng, rng.choice((2, 3)))
        return m_order(state, rng)
    if mode == "wide":
        r = rng.random()
        if r < 0.36:
            return m_single(state, rng)
        if r < 0.53:
            return m_multi(state, rng, 2)
        if r < 0.63:
            return m_multi(state, rng, rng.choice((3, 3, 4)))
        if r < 0.70:
            return m_multi(state, rng, rng.choice((5, 5, 6)))
        if r < 0.78:
            return m_order(state, rng)
        if r < 0.89:
            return m_rowperturb(state, rng)
        if r < 0.93:
            return m_shear(state, rng)
        if r < 0.96:
            return m_scale(state, rng)
        if r < 0.985:
            return m_multi_feasible(state, rng, rng.choice((2, 2, 3)))
        if arch is not None and arch.items:
            b = arch.items[rng.randrange(len(arch.items))][1]
            return m_crossover(state, b, rng) if rng.random() < 0.6 else m_rowcross(state, b, rng)
        return m_single(state, rng)
    return m_single(state, rng)


def m_kick(state, rng, k, mode="wide", arch=None):
    s = state
    for _ in range(k):
        t = propose(s, rng, mode, arch)
        if t is not None:
            # accept kick step only if it still hits; checking masks cheap-ish
            u = 0
            for c in t:
                u |= M[int(c)]
            if u == ALL:
                s = t
    return s


class Archive:
    def __init__(self, cap=80):
        self.cap = cap
        self.items = []  # (Rphi, state, key, v)
        self.keys = set()

    def add(self, state, key, v):
        if key in self.keys:
            return
        self.keys.add(key)
        self.items.append((v[0], tuple(state), key, v))
        self.items.sort(key=lambda x: x[0])
        if len(self.items) > self.cap:
            drop = self.items.pop()
            self.keys.discard(drop[2])

    def best(self):
        return self.items[0] if self.items else None

    def to_json(self, maxn=30):
        out = []
        for Rv, st, key, v in self.items[:maxn]:
            out.append({"R_phi": Rv, "D": v[1], "R2": v[2], "R_J": v[3],
                        "R_full": v[4], "state": [int(x) for x in st],
                        "key": [list(row) for row in key]})
        return out


# ---------------------------------------------------------------------------
# strategies
# ---------------------------------------------------------------------------
def run_sa(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    # seed archive with starts
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    for st in starts:
        k, v = eng.eval_state(st)
        if k is None:
            continue
        arch.add(st, k, v)
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
    start_state = arch.items[0][1] if arch.items else tuple(BASE)
    cur = start_state; curR = eng.eval_state(cur)[1][0]
    npr = nev = nacc = nfeas = 0
    t0 = time.time(); end = t0 + args.seconds
    ckpt = t0
    kick_every = args.restart if args.restart else 0
    while time.time() < end:
        frac = min(1.0, (time.time() - t0) / args.seconds)
        if args.temp_decay:
            T = args.T0 * (args.T1 / args.T0) ** frac
        else:
            T = args.T0
        pmode = "struct" if args.strategy == "struct" else ("wide" if args.wide else "single")
        prop = propose(cur, rng, pmode, arch)
        npr += 1
        if prop is None:
            continue
        key, v = eng.eval_state(prop)
        if key is None:
            continue
        nev += 1; nfeas += 1
        Rv = v[0]
        if Rv < best_R - 1e-12:
            best_R, best_state, best_key, best_v = Rv, prop, key, v
        if Rv < RB + 0.15 or Rv < best_R + 0.05:
            arch.add(prop, key, v)
        if Rv <= curR or rng.random() < math.exp(-(Rv - curR) / max(T, 1e-12)):
            cur = prop; curR = Rv; nacc += 1
        if kick_every and npr % kick_every == 0:
            # restart from random elite or kick
            if rng.random() < 0.6 and arch.items:
                k = min(len(arch.items) - 1, int(rng.expovariate(0.9) * 3))
                cur = arch.items[k][1]
                _, vv = eng.eval_state(cur)
                curR = vv[0] if vv is not None else RB
            else:
                cur = m_kick(best_state, rng, rng.choice((2, 3, 4)), "wide", arch)
                _, vv = eng.eval_state(cur)
                curR = vv[0] if vv is not None else RB
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    return summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                     best_state, best_key, best_v)


def run_colsa(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    for st in starts:
        k, v = eng.eval_state(st)
        if k is None:
            continue
        arch.add(st, k, v)
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
    cur = arch.items[0][1] if arch.items else tuple(BASE)
    curR = eng.eval_state(cur)[1][0]
    npr = nev = nacc = nfeas = 0
    t0 = time.time(); end = t0 + args.seconds
    ckpt = t0
    while time.time() < end:
        frac = min(1.0, (time.time() - t0) / args.seconds)
        T = args.T0 * (args.T1 / args.T0) ** frac
        # column-SA: pick random column, sample q feasible replacements, take best
        if rng.random() < 0.85:
            j = rng.randrange(N)
            f = feasible_reps(cur, j)
            c = cur[j]
            f = [v for v in f if v != c]
            if not f:
                continue
            q = min(args.q, len(f))
            cand = rng.sample(f, q) if q < len(f) else f
            bestc = None; bestRc = 1e9; bestvc = None
            for v in cand:
                s = list(cur); s[j] = v; s = tuple(s)
                npr += 1
                key, vv = eng.eval_state(s)
                if key is None:
                    continue
                nev += 1; nfeas += 1
                if vv[0] < bestRc:
                    bestc = (s, key, vv); bestRc = vv[0]
                if vv[0] < best_R - 1e-12:
                    best_R, best_state, best_key, best_v = vv[0], s, key, vv
                if vv[0] < RB + 0.15:
                    arch.add(s, key, vv)
            if bestc is not None:
                s, key, vv = bestc
                if vv[0] <= curR or rng.random() < math.exp(-(vv[0] - curR) / max(T, 1e-12)):
                    cur = s; curR = vv[0]; nacc += 1
        else:
            prop = propose(cur, rng, "wide", arch)
            npr += 1
            if prop is None:
                continue
            key, vv = eng.eval_state(prop)
            if key is None:
                continue
            nev += 1; nfeas += 1
            if vv[0] < best_R - 1e-12:
                best_R, best_state, best_key, best_v = vv[0], prop, key, vv
            if vv[0] < RB + 0.15:
                arch.add(prop, key, vv)
            if vv[0] <= curR or rng.random() < math.exp(-(vv[0] - curR) / max(T, 1e-12)):
                cur = prop; curR = vv[0]; nacc += 1
        if args.restart and npr % args.restart == 0:
            if rng.random() < 0.7 and arch.items:
                k = min(len(arch.items) - 1, int(rng.expovariate(1.0) * 3))
                cur = arch.items[k][1]
                _, vv = eng.eval_state(cur)
                curR = vv[0] if vv is not None else RB
            else:
                cur = m_kick(best_state, rng, rng.choice((2, 3, 4)), "wide", arch)
                _, vv = eng.eval_state(cur)
                curR = vv[0] if vv is not None else RB
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    return summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                     best_state, best_key, best_v)


def run_ils(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    for st in starts:
        k, v = eng.eval_state(st)
        if k is None:
            continue
        arch.add(st, k, v)
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
    cur = arch.items[0][1] if arch.items else tuple(BASE)
    curR = eng.eval_state(cur)[1][0]
    npr = nev = nacc = nfeas = 0
    t0 = time.time(); end = t0 + args.seconds
    ckpt = t0
    mode = "wide" if args.wide else "single"
    while time.time() < end:
        improved = False
        for _ in range(args.samples):
            if time.time() >= end:
                break
            r = rng.random()
            if mode == "wide":
                prop = propose(cur, rng, "wide" if r < 0.8 else "struct", arch)
            else:
                prop = m_single(cur, rng) if r < 0.8 else propose(cur, rng, "wide", arch)
            npr += 1
            if prop is None:
                continue
            key, v = eng.eval_state(prop)
            if key is None:
                continue
            nev += 1; nfeas += 1
            Rv = v[0]
            if Rv < best_R - 1e-12:
                best_R, best_state, best_key, best_v = Rv, prop, key, v
            if Rv < RB + 0.15:
                arch.add(prop, key, v)
            if Rv < curR - 1e-12:
                cur = prop; curR = Rv; improved = True; nacc += 1
                break
        if not improved:
            base = best_state if rng.random() < 0.6 else cur
            k = rng.choice((2, 2, 3, 3, 4, 5, 6))
            cur = m_kick(base, rng, k, mode if rng.random() < 0.6 else "wide", arch)
            key, v = eng.eval_state(cur)
            if key is not None:
                nev += 1; nfeas += 1
                curR = v[0]
                if v[0] < best_R - 1e-12:
                    best_R, best_state, best_key, best_v = v[0], cur, key, v
                if v[0] < RB + 0.15:
                    arch.add(cur, key, v)
            else:
                cur = tuple(BASE); curR = RB
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    return summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                     best_state, best_key, best_v)


def run_evo(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    pop = []
    def consider(st):
        nonlocal best_R, best_state, best_key, best_v
        k, v = eng.eval_state(st)
        if k is None:
            return None
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
        if v[0] < RB + 0.15:
            arch.add(st, k, v)
        return (v[0], tuple(st), k, v)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    npr = nev = nacc = nfeas = 0
    for st in starts:
        it = consider(st)
        if it:
            pop.append(it)
    pop.append((RB, tuple(BASE), RK, RBT))
    # seed population with random feasible walks / structural hits
    t0 = time.time(); end = t0 + args.seconds
    while len(pop) < args.popsize and time.time() < end:
        s = tuple(BASE)
        for _ in range(rng.randint(2, 7)):
            t = propose(s, rng, "wide", arch)
            npr += 1
            if t is None:
                continue
            prb = 0
            for c in t: prb |= M[int(c)]
            if prb != ALL:
                continue
            s = t
        it = consider(s)
        if it:
            pop.append(it)
    # dedupe
    seen = set(); pop2 = []
    for item in sorted(pop, key=lambda x: x[0]):
        if item[2] in seen: continue
        seen.add(item[2]); pop2.append(item)
    pop = pop2[:args.popsize]
    ckpt = t0
    while time.time() < end:
        # tournament selection
        cand = sorted(rng.sample(pop, min(3, len(pop))), key=lambda x: x[0])
        parent = cand[0]
        s = parent[1]
        steps = rng.choice((1, 1, 2, 2, 3, 4))
        for _ in range(steps):
            if rng.random() < 0.15 and len(pop) >= 2:
                other = pop[rng.randrange(len(pop))]
                t = m_crossover(s, other[1], rng) if rng.random() < 0.6 else m_rowcross(s, other[1], rng)
            else:
                t = propose(s, rng, "wide", arch)
            npr += 1
            if t is None:
                continue
            key, v = eng.eval_state(t)
            if key is None:
                continue
            nev += 1; nfeas += 1
            if v[0] < best_R - 1e-12:
                best_R, best_state, best_key, best_v = v[0], t, key, v
            if v[0] < RB + 0.15:
                arch.add(t, key, v)
            s = t
            child = (v[0], tuple(t), key, v)
        if s is parent[1]:
            continue
        # insert child
        if child[0] < pop[-1][0] or rng.random() < 0.12:
            pop.append(child)
            pop.sort(key=lambda x: x[0])
            seen = set(); npop = []
            for item in pop:
                if item[2] in seen: continue
                seen.add(item[2]); npop.append(item)
                if len(npop) >= args.popsize: break
            pop = npop
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    return summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                     best_state, best_key, best_v)


def run_beam(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    beam = []
    def add_item(st):
        nonlocal best_R, best_state, best_key, best_v
        k, v = eng.eval_state(st)
        if k is None:
            return None
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
        if v[0] < RB + 0.2:
            arch.add(st, k, v)
        return (v[0], tuple(st), k, v)
    for st in starts:
        it = add_item(st)
        if it: beam.append(it)
    it = add_item(tuple(BASE))
    if it: beam.append(it)
    # seeds: random walks
    t0 = time.time(); end = t0 + args.seconds
    npr = nev = nacc = nfeas = 0
    while len(beam) < args.beam and time.time() < end:
        s = tuple(BASE)
        for _ in range(rng.randint(2, 8)):
            t = propose(s, rng, "wide", arch)
            npr += 1
            if t is None: continue
            u = 0
            for c in t: u |= M[int(c)]
            if u == ALL: s = t
        it = add_item(s)
        if it: beam.append(it)
    seen = set(); b2 = []
    for item in sorted(beam, key=lambda x: x[0]):
        if item[2] in seen: continue
        seen.add(item[2]); b2.append(item)
    beam = b2[:args.beam]
    generations = 0
    ckpt = t0
    mode = args.beam_mode
    while time.time() < end:
        generations += 1
        cand_map = {}
        for (Rcur, st, key, v) in beam:
            for _ in range(args.beam_k):
                if time.time() >= end:
                    break
                t = propose(st, rng, mode, arch)
                npr += 1
                if t is None:
                    continue
                k2, v2 = eng.eval_state(t)
                if k2 is None:
                    continue
                nev += 1; nfeas += 1
                if v2[0] < best_R - 1e-12:
                    best_R, best_state, best_key, best_v = v2[0], t, k2, v2
                if v2[0] < RB + 0.2:
                    arch.add(t, k2, v2)
                old = cand_map.get(k2)
                if old is None or v2[0] < old[0]:
                    cand_map[k2] = (v2[0], tuple(t), k2, v2)
        if not cand_map:
            continue
        # inject a few random-walk / perturbed elites
        merged = {it[2]: it for it in beam}
        for k2, it in cand_map.items():
            if k2 not in merged or it[0] < merged[k2][0]:
                merged[k2] = it
        items = sorted(merged.values(), key=lambda x: x[0])[:args.beam]
        # diversity: occasionally replace worst with random structural jump from best/elite
        if len(items) >= args.beam and rng.random() < 0.3:
            base = items[rng.randrange(min(4, len(items)))][1]
            s = m_kick(base, rng, rng.choice((2, 3, 4)), "wide", arch)
            it2 = add_item(s)
            if it2 and it2[2] not in [x[2] for x in items[:-1]]:
                items[-1] = it2
                items.sort(key=lambda x: x[0])
        beam = items
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    out = summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                    best_state, best_key, best_v)
    out["beam_generations"] = generations
    return out


def run_order(args, eng, starts):
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    # pick best provided start, else baseline
    cur = tuple(BASE)
    for st in starts:
        k, v = eng.eval_state(st)
        if k is None: continue
        arch.add(st, k, v)
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
            cur = st
    curR = eng.eval_state(cur)[1][0]
    npr = nev = nacc = nfeas = 0
    t0 = time.time(); end = t0 + args.seconds
    ckpt = t0
    # order SA: pure order moves interleaved with wide structural/column moves
    # (fresh Phase90 hybrid: order moves on fixed multiset alone are degenerately
    # parked at the identity optimum, so 30% of steps use full wide proposals).
    while time.time() < end:
        frac = min(1.0, (time.time() - t0) / args.seconds)
        T = args.T0 * (args.T1 / args.T0) ** frac
        if rng.random() < 0.30:
            prop = propose(cur, rng, "wide", arch)
        else:
            prop = m_order(cur, rng)
        npr += 1
        if prop is None:
            continue
        key, v = eng.eval_state(prop)
        if key is None:
            continue
        nev += 1; nfeas += 1
        Rv = v[0]
        if Rv < best_R - 1e-12:
            best_R, best_state, best_key, best_v = Rv, prop, key, v
        if Rv < RB + 0.05:
            arch.add(prop, key, v)
        if Rv <= curR or rng.random() < math.exp(-(Rv - curR) / max(T, 1e-12)):
            cur = prop; curR = Rv; nacc += 1
        if args.restart and npr % args.restart == 0:
            if rng.random() < 0.5:
                cur = rng.choice(arch.items)[1] if arch.items else tuple(BASE)
            else:
                s = list(cur)
                rng.shuffle(s)
                cur = tuple(s)
            _, vv = eng.eval_state(cur)
            curR = vv[0] if vv is not None else RB
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                             npr, nev, nacc, t0)
            ckpt = time.time()
    return summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                     best_state, best_key, best_v)


def run_polish(args, eng, starts):
    """Exhaustive single-column steepest-descent (1-col local optimum), then
    iterated kicks / multi-column / random-gauge perturbations from elites."""
    rng = random.Random(args.seed)
    arch = Archive(args.archive_cap)
    best_R = RB; best_state = tuple(BASE); best_key = RK; best_v = RBT
    for st in starts:
        k, v = eng.eval_state(st)
        if k is None:
            continue
        arch.add(st, k, v)
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, k, v
    cur = arch.items[0][1] if arch.items else tuple(BASE)
    curR = eng.eval_state(cur)[1][0]
    npr = nev = nacc = nfeas = 0
    n_sweeps = n_local_opt = 0
    t0 = time.time(); end = t0 + args.seconds
    ckpt = t0
    def note(key, v, st):
        nonlocal best_R, best_state, best_key, best_v
        if v[0] < best_R - 1e-12:
            best_R, best_state, best_key, best_v = v[0], st, key, v
        if v[0] < RB + 0.15:
            arch.add(st, key, v)
    while time.time() < end:
        # one full steepest-descent pass over all feasible single-column reps
        improved_any = False
        n_sweeps += 1
        for j in range(N):
            if time.time() >= end:
                break
            f = feasible_reps(cur, j)
            c = cur[j]
            f = [v for v in f if v != c]
            if not f:
                continue
            bestc = None; bestRc = curR
            for v in f:
                s = list(cur); s[j] = v; s = tuple(s)
                npr += 1
                key, vv = eng.eval_state(s)
                if key is None:
                    continue
                nev += 1; nfeas += 1
                note(key, vv, s)
                if vv[0] < bestRc - 1e-12:
                    bestc = (s, key, vv); bestRc = vv[0]
            if bestc is not None:
                cur, _, _ = bestc
                curR = bestRc
                nacc += 1
                improved_any = True
            if time.time() - ckpt > args.checkpoint_secs:
                write_checkpoint(args, eng, arch, best_R, best_state,
                                 best_key, best_v, npr, nev, nacc, t0)
                ckpt = time.time()
        if improved_any:
            continue
        n_local_opt += 1
        # local optimum: perturb from global best or current, refresh archive
        base = best_state if rng.random() < 0.6 else cur
        r = rng.random()
        if r < 0.35:
            kk = rng.choice((2, 2, 3, 3, 4, 5))
            cand = m_kick(base, rng, kk, "wide", arch)
        elif r < 0.70:
            cand = best_state
            for _ in range(rng.choice((1, 1, 2, 3))):
                t = propose(cand, rng, "wide", arch)
                if t is None:
                    continue
                u = 0
                for cc in t:
                    u |= M[int(cc)]
                if u == ALL:
                    cand = t
        else:
            cand = m_gauge_restart(best_state if rng.random() < 0.5 else cur, rng)
        npr += 1
        key, vv = eng.eval_state(cand)
        if key is not None:
            nev += 1; nfeas += 1
            note(key, vv, cand)
            cur = cand; curR = vv[0]
            nacc += 1
        else:
            cur = tuple(BASE); curR = RB
        if time.time() - ckpt > args.checkpoint_secs:
            write_checkpoint(args, eng, arch, best_R, best_state,
                             best_key, best_v, npr, nev, nacc, t0)
            ckpt = time.time()
    out = summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
                    best_state, best_key, best_v)
    out["polish_sweeps"] = n_sweeps
    out["polish_local_optima"] = n_local_opt
    p = OUT / f"04_search_{args.tag}.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1))
    tmp.replace(p)
    return out


# ---------------------------------------------------------------------------
# summary / validation / io
# ---------------------------------------------------------------------------
def write_checkpoint(args, eng, arch, best_R, best_state, best_key, best_v,
                     npr, nev, nacc, t0):
    out = {
        "tag": args.tag, "strategy": args.strategy, "seed": args.seed,
        "elapsed": round(time.time() - t0, 1),
        "proposals": npr, "exact_evals": nev, "accepted": nacc,
        "unique_evals": eng.n_unique_eval,
        "baseline_R_phi": RB, "best_R_phi": best_R,
        "best_state": [int(x) for x in best_state],
        "best_key": [list(row) for row in best_key],
        "best_v": list(best_v),
        "archive_top": arch.to_json(10),
        "status": "running",
    }
    p = OUT / f"04_{args.tag}_state.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1))
    tmp.replace(p)


def summarize(args, eng, arch, t0, npr, nev, nacc, nfeas, best_R,
              best_state, best_key, best_v):
    elapsed = time.time() - t0
    out = {
        "tag": args.tag, "strategy": args.strategy, "seed": args.seed,
        "seconds": round(elapsed, 2), "wide": bool(args.wide),
        "T0": args.T0, "T1": args.T1, "temp_decay": bool(args.temp_decay),
        "proposals": npr, "exact_evals": nev, "feasible_evals": nfeas,
        "accepted": nacc, "unique_evals": eng.n_unique_eval,
        "cache_keys": len(eng.cache),
        "D_distinct_seen": len(eng.D_hist),
        "D_min": min(eng.D_hist) if eng.D_hist else None,
        "D_max": max(eng.D_hist) if eng.D_hist else None,
        "D_hist_top": eng.D_hist.most_common(20),
        "baseline_R_phi": RB,
        "best_R_phi": best_R,
        "best_delta_vs_baseline_float": best_R - RB,
        "best_is_baseline_key": bool(best_key == RK),
        "best_state": [int(x) for x in best_state],
        "best_key": [list(row) for row in best_key],
        "best_float_metrics": {"R_phi": best_v[0], "D": best_v[1],
                               "R2": best_v[2], "R_J": best_v[3],
                               "R_full": best_v[4]},
        "archive": arch.to_json(30),
        "new_best_found": bool(best_R < RB - 1e-11),
    }
    # Exact Decimal validation of all near-band archive entries (<= RB+1e-9)
    # and the best if below baseline.
    db = decimal_base(80)
    near = [it for it in arch.items if it[0] <= RB + 1e-9]
    near = near[:args.max_decimal_checks]
    dec_recs = []
    n_strict_lower = 0; n_exact_tie = 0; n_higher = 0
    for Rv, st, key, v in near:
        D, wt = L.D_from_rref(key)
        dd = L.trie_decimal(D, wt, prec=80)
        delta = dd["R_phi"] - db["R_phi"]
        if delta < 0:
            n_strict_lower += 1
        elif delta == 0:
            n_exact_tie += 1
        else:
            n_higher += 1
        dec_recs.append({"R_phi_float": Rv, "D": v[1],
                         "R_phi_decimal": L.dec_str(dd["R_phi"], 60),
                         "delta_vs_baseline_decimal": str(delta),
                         "strictly_below_baseline": bool(delta < 0),
                         "key": [list(row) for row in key]})
    out["decimal_near_band"] = {
        "checked": len(dec_recs),
        "strict_lower_count": n_strict_lower,
        "exact_tie_count": n_exact_tie,
        "near_higher_count": n_higher,
        "records": dec_recs,
    }
    # full exact validation of best candidate if float below baseline or not baseline key near/tied
    if best_R < RB - 1e-11 or (best_key != RK and best_R <= RB + 1e-12):
        D, wt = L.D_from_rref(best_key)
        d120 = L.trie_decimal(D, wt, prec=120)
        db120 = decimal_base(120)
        out["best_decimal_validation"] = {
            "prec": 120,
            "R_phi": L.dec_str(d120["R_phi"], 100),
            "R2": L.dec_str(d120["R2"], 100),
            "R_J": L.dec_str(d120["R_J"], 100),
            "R_full": L.dec_str(d120["R_full"], 100),
            "baseline_R_phi": L.dec_str(db120["R_phi"], 100),
            "delta_vs_baseline": str(d120["R_phi"] - db120["R_phi"]),
            "strictly_below_baseline": bool(d120["R_phi"] < db120["R_phi"]),
            "D": int(best_v[1]), "D_hist": L.np.bincount(wt, minlength=N + 1).tolist(),
            "RREF": [list(row) for row in best_key],
            "state": [int(x) for x in best_state],
        }
    p = OUT / f"04_search_{args.tag}.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1))
    tmp.replace(p)
    print(json.dumps({k: out[k] for k in
                      ("tag", "strategy", "seed", "seconds", "proposals",
                       "exact_evals", "feasible_evals", "accepted",
                       "unique_evals", "D_distinct_seen", "D_min", "D_max",
                       "baseline_R_phi", "best_R_phi",
                       "best_delta_vs_baseline_float", "new_best_found")},
                     indent=1))
    dn = out.get("decimal_near_band", {})
    print("decimal_near_band:", {k: dn.get(k) for k in
                                 ("checked", "strict_lower_count",
                                  "exact_tie_count", "near_higher_count")})
    if "best_decimal_validation" in out:
        print("best_decimal_validation:", out["best_decimal_validation"])
    sys.stdout.flush()
    return out


def load_starts(paths):
    starts = []
    cols = None
    for p in paths:
        try:
            d = json.loads(Path(p).read_text())
        except Exception as e:
            print("WARN could not read start", p, e)
            continue
        cands = []
        if isinstance(d, dict):
            if "best_state" in d and isinstance(d["best_state"], list) and len(d["best_state"]) == N:
                cands.append(d["best_state"])
            if "state" in d and isinstance(d["state"], list) and len(d["state"]) == N:
                cands.append(d["state"])
            if "canonical_state" in d and len(d["canonical_state"]) == N:
                cands.append(d["canonical_state"])
            if "best_key" in d and len(d["best_key"]) == R:
                cands.append([int(x) for x in L.mat_to_cols(d["best_key"])])
            if "key" in d and isinstance(d["key"], list) and len(d["key"]) == R:
                cands.append([int(x) for x in L.mat_to_cols(d["key"])])
            if "RREF" in d and isinstance(d["RREF"], list) and len(d["RREF"]) == R:
                cands.append([int(x) for x in L.mat_to_cols(d["RREF"])])
            if "best_RREF" in d and isinstance(d["best_RREF"], list) and len(d["best_RREF"]) == R:
                cands.append([int(x) for x in L.mat_to_cols(d["best_RREF"])])
            # scan nested archive if present
            if "archive" in d and isinstance(d["archive"], list):
                for it in d["archive"][:5]:
                    if isinstance(it, dict):
                        if "state" in it and len(it["state"]) == N:
                            cands.append(it["state"])
                        elif "key" in it and len(it["key"]) == R:
                            cands.append([int(x) for x in L.mat_to_cols(it["key"])])
        for c in cands:
            try:
                st = tuple(int(x) for x in c)
                # if given as column codes (may be >342? no) canonicalize
                if len(st) != N:
                    continue
                st = tuple(int(CANON[x]) for x in st)
                # keep only valid hitting rank3; eval later handles it
                starts.append(st)
            except Exception:
                pass
    return starts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strategy", default="sa",
                    choices=["sa", "colsa", "ils", "evo", "beam", "order",
                             "struct", "polish"])
    ap.add_argument("--seed", type=int, default=900101)
    ap.add_argument("--seconds", type=float, default=180.0)
    ap.add_argument("--tag", default="p90_w2")
    ap.add_argument("--T0", type=float, default=0.02)
    ap.add_argument("--T1", type=float, default=0.0002)
    ap.add_argument("--temp_decay", action="store_true", default=True)
    ap.add_argument("--no_temp_decay", dest="temp_decay", action="store_false")
    ap.add_argument("--samples", type=int, default=80)
    ap.add_argument("--popsize", type=int, default=16)
    ap.add_argument("--beam", type=int, default=20)
    ap.add_argument("--beam_k", type=int, default=6)
    ap.add_argument("--beam_mode", default="wide", choices=["single", "wide", "struct", "order"])
    ap.add_argument("--q", type=int, default=4)
    ap.add_argument("--restart", type=int, default=0)
    ap.add_argument("--start_kick", type=int, default=0)
    ap.add_argument("--wide", action="store_true")
    ap.add_argument("--start-file", action="append", default=[])
    ap.add_argument("--archive_cap", type=int, default=80)
    ap.add_argument("--checkpoint_secs", type=float, default=20.0)
    ap.add_argument("--max_decimal_checks", type=int, default=25)
    args = ap.parse_args()
    starts = load_starts(args.start_file)
    if args.start_kick:
        rng0 = random.Random(args.seed + 777)
        s = tuple(BASE)
        for _ in range(args.start_kick):
            s = m_kick(s, rng0, 1, "wide", None)
        starts.insert(0, s)
    eng = Engine()
    if args.strategy == "sa":
        run_sa(args, eng, starts)
    elif args.strategy == "colsa":
        run_colsa(args, eng, starts)
    elif args.strategy == "ils":
        run_ils(args, eng, starts)
    elif args.strategy == "evo":
        run_evo(args, eng, starts)
    elif args.strategy == "beam":
        run_beam(args, eng, starts)
    elif args.strategy == "order":
        run_order(args, eng, starts)
    elif args.strategy == "polish":
        run_polish(args, eng, starts)
    elif args.strategy == "struct":
        # struct uses SA loop with wide-like structural proposal; flag wide not used
        run_sa(args, eng, starts)


if __name__ == "__main__":
    main()
