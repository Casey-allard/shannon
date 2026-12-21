#!/usr/bin/env python3
"""Lead independent LNS for d=6 from M=1120 (exact incremental conflict counts).

Accept only non-worsening moves (delta >= 0) plus occasional delta=-1 kicks;
undo all rejected moves exactly. Run pinned:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lead_lns_d6.py --budget 180 --seed 20261221 --tag leadA
"""
from __future__ import annotations
import argparse, hashlib, json, random, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent
BASE = POD / "common" / "base" / "witness_d6_M1120.json"
N = 117649
POW = (7 ** np.arange(6, dtype=np.int64))
OFF = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int16)


def decode(c: int) -> tuple[int, ...]:
    x = []
    t = int(c)
    for _ in range(6):
        x.append(t % 7)
        t //= 7
    return tuple(x)


def encode(x) -> int:
    c = 0
    for j in range(5, -1, -1):
        c = c * 7 + int(x[j])
    return c


def neigh(c: int) -> np.ndarray:
    x = np.array(decode(c), dtype=np.int64)
    return ((OFF + x) % 7) @ POW


def verify_exact(coords, label: str = "") -> dict:
    A = np.asarray(coords, dtype=np.int64)
    M = len(A)
    assert len(set(map(tuple, A.tolist()))) == M
    mind = 7
    bad = 0
    for i in range(0, M, 256):
        B = A[i:i + 256]
        diff = np.abs(B[:, None, :] - A[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        dmax = diff.max(axis=2)
        rows = np.arange(i, i + len(B))
        dmax[np.arange(len(B)), rows] = 7
        conflict = dmax <= 1
        if conflict.any():
            bad += int(conflict.sum())
        mind = min(mind, int(dmax.min()))
    codes = A @ POW
    cnt = np.zeros(N, dtype=np.int16)
    for c in codes:
        cnt[neigh(int(c))] += 1
    centers_ok = bool(np.all(cnt[codes] == 1))
    return {"M": M, "d": 6, "distinct": True, "pairwise_conflicts": bad,
            "min_pairwise_cyclic_linf": int(mind), "center_neighborhood_ok": centers_ok,
            "zero_conflict": bool(bad == 0 and centers_ok), "label": label}


class State:
    def __init__(self, coords, rng):
        self.rng = rng
        self.codes = set(encode(x) for x in coords)
        self.coords = {encode(x): tuple(int(v) for v in x) for x in coords}
        self.cnt = np.zeros(N, dtype=np.int16)
        self.blockers = [None] * N
        self.nc = {}
        for c in list(self.codes):
            self._add_block(c, +1)
        self.M = len(self.codes)

    def _neigh(self, c):
        v = self.nc.get(c)
        if v is None:
            v = neigh(c)
            if len(self.nc) < 40000:
                self.nc[c] = v
        return v

    def _add_block(self, c, delta):
        idx = self._neigh(c)
        self.cnt[idx] += delta
        if delta > 0:
            for v in idx.tolist():
                b = self.blockers[v]
                if b is None:
                    self.blockers[v] = [c]
                else:
                    b.append(c)
        else:
            for v in idx.tolist():
                b = self.blockers[v]
                b.remove(c)
                if not b:
                    self.blockers[v] = None

    def remove(self, c):
        self._add_block(c, -1)
        self.codes.remove(c)
        self.M -= 1

    def add(self, c):
        assert c not in self.codes and self.cnt[c] == 0, (c, int(self.cnt[c]))
        self._add_block(c, +1)
        self.codes.add(c)
        self.coords.setdefault(c, decode(c))
        self.M += 1

    def undo(self, removed, added):
        for c in reversed(added):
            self.remove(c)
        for c in removed:
            self.add(c)

    def snapshot_points(self):
        return sorted(tuple(int(v) for v in self.coords[c]) for c in self.codes)

    def save(self, path: Path, wid: str, extra=None):
        pts = self.snapshot_points()
        doc = {"witness_id": wid, "kind": "discrete_z7", "d": 6, "claimed_M": len(pts),
               "points": [list(p) for p in pts],
               "source": {"pod": "pod3_d6_support", "agent": "lq-pod3", "method": "lead incremental LNS from M=1120"},
               "notes": "Exact LNS result from M=1120; verified by center-neighborhood and direct cyclic pairwise checks."}
        if extra:
            doc["notes"] += " " + str(extra)
        path.write_text(json.dumps(doc, separators=(",", ":")))
        return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "d": 6, "M": len(pts), "verification": verify_exact(pts, wid)}


def refill(st: State, pool_codes: list[int]) -> list[int]:
    st.rng.shuffle(pool_codes)
    added = []
    for c in pool_codes:
        if c not in st.codes and st.cnt[c] == 0:
            st.add(c)
            added.append(c)
    return added


def free_after_removal(st: State, removed) -> list[int]:
    pool = set()
    for c in removed:
        for y in neigh(c).tolist():
            if y not in st.codes and st.cnt[y] == 0:
                pool.add(y)
    # include any globally free vertex (normally none)
    extra = np.flatnonzero(st.cnt == 0)
    if len(extra):
        pool.update(int(x) for x in extra.tolist() if int(x) not in st.codes)
    return list(pool)


def apply_removal_refill(st: State, R: list[int]):
    oldM = st.M
    for c in R:
        st.remove(c)
    added = refill(st, free_after_removal(st, R))
    # if refill still leaves free vertices (rare, because pool only neighbors of R), fill
    extra = [int(x) for x in np.flatnonzero(st.cnt == 0).tolist() if int(x) not in st.codes]
    if extra:
        added += refill(st, extra)
    return st.M - oldM, R, added


def pick_ball(st: State, rng: random.Random, kmax: int):
    arr = st.cnt
    cand = np.flatnonzero((arr >= 1) & (arr <= kmax))
    if len(cand) == 0:
        return None
    v = int(cand[rng.randrange(len(cand))])
    b = st.blockers[v]
    return list(b) if b is not None else None


def move_ball(st: State, rng: random.Random, kmax: int):
    R = pick_ball(st, rng, kmax)
    if not R:
        return 0, [], []
    return apply_removal_refill(st, R)


def move_combo(st: State, rng: random.Random, kmax: int, news: int):
    R = set()
    for _ in range(news):
        b = pick_ball(st, rng, kmax)
        if b:
            R.update(b)
    if not R:
        return 0, [], []
    return apply_removal_refill(st, list(R))


def move_random(st: State, rng: random.Random, lo: int, hi: int):
    k = rng.randint(lo, min(hi, st.M))
    R = rng.sample(list(st.codes), k)
    return apply_removal_refill(st, R)


def move_slice(st: State, rng: random.Random, j: int, vals: tuple[int, ...]):
    R = [c for c in st.codes if st.coords[c][j] in vals]
    if not R:
        return 0, [], []
    return apply_removal_refill(st, R)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=120.0)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--tag", default="lead")
    ap.add_argument("--outdir", default=str(HERE / "lead_lns"))
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    coords = [tuple(p) for p in json.loads(BASE.read_text())["points"]]
    rng = random.Random(args.seed)
    st = State(coords, rng)
    best = st.M
    best_pts = st.snapshot_points()
    print("start M", st.M, flush=True)
    t0 = time.time()
    it = 0
    acc = rej = 0
    log = []
    lastprint = time.time()
    while time.time() - t0 < args.budget:
        it += 1
        r = rng.random()
        oldM = st.M
        if r < 0.45:
            _, R, A = move_ball(st, rng, kmax=rng.choice([1, 2, 3, 4, 5, 6, 8]))
        elif r < 0.70:
            _, R, A = move_combo(st, rng, kmax=rng.choice([1, 2, 3, 4]), news=rng.choice([2, 3, 4]))
        elif r < 0.88:
            _, R, A = move_random(st, rng, 2, rng.choice([8, 15, 30]))
        else:
            _, R, A = move_slice(st, rng, rng.randrange(6), (rng.randrange(7),))
        delta = st.M - oldM
        if not (delta >= 0 or (delta == -1 and rng.random() < 0.02)):
            st.undo(R, A)
            rej += 1
        else:
            acc += 1
        if st.M > best:
            best = st.M
            best_pts = st.snapshot_points()
            ver = verify_exact(best_pts, f"{args.tag}-it{it}")
            assert ver["zero_conflict"], ver
            best_path = outdir / f"witness_{args.tag}_M{best}.json"
            meta = st.save(best_path, f"pod3-lead-{args.tag}-d6-M{best}-v1",
                           extra=f"iteration {it}, seed {args.seed}")
            log.append({"it": it, "M": best, **meta})
            print("NEW BEST", best, meta["sha256"][:16], flush=True)
        # if drifting, restart from best snapshot exactly
        if st.M < best - 1 or (st.M == best - 1 and rng.random() < 0.2):
            st = State(best_pts, rng)
        if time.time() - lastprint > 20:
            print(f"t={time.time()-t0:.1f}s it={it} M={st.M} best={best} acc={acc} rej={rej}", flush=True)
            lastprint = time.time()
    summary = {"tag": args.tag, "seed": args.seed, "start_M": 1120, "best_M": best,
               "iterations": it, "accepted": acc, "rejected": rej,
               "elapsed_s": round(time.time() - t0, 2),
               "best_witness": str(outdir / f"witness_{args.tag}_M{best}.json") if best > 1120 else None,
               "new_bests": log}
    (outdir / f"lead_lns_{args.tag}_summary.json").write_text(json.dumps(summary, indent=1))
    print("DONE", json.dumps({k: summary[k] for k in ("tag", "best_M", "iterations", "elapsed_s")}), flush=True)


if __name__ == "__main__":
    main()
