"""Round-2 d=6 fixed-cardinality swap parallel tempering on Z_7^6.

Maintains an exact incremental forbidden-count field F[x] = #occupied points in
the 3^6 box x+{-1,0,1}^6 (so F[p] = 1 + #conflicts of an occupied p).
Energy E = number of conflicting pairs = (sum_{p in S} F[p] - M)/2.

Moves per replica (heat-bath local / Metropolis global):
  * local: pick occupied p, gather the free q in p+B, Gibbs-sample
    q ~ exp(-(F[q]-F[p])/T)  (exact DeltaE for q in p+B is F[q]-F[p]);
  * global: pick low-F free q from a periodically refreshed pool and p,
    Metropolis with DeltaE = -(F[p]-1) + F[q] - adj(p,q).
Parallel tempering: replicas at a geometric temperature ladder, adjacent
replica exchange with exp((beta_i-beta_j)(E_i-E_j)).

If any replica reaches E=0 the state is a 0-conflict code of size Mtarget and
is written immediately as a candidate witness JSON (exact verification is run
separately by verify_witness.py + the shared Pod-6 verifier).
"""
import argparse
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
D = 6
N = 7 ** D
POW7 = (7 ** np.arange(D, dtype=np.int64))
DEFAULT_START = CAMP / "runs" / "round2" / "pod1_d6_push" / "START_d6_M1120.json"


def digits_of(flat):
    flat = np.asarray(flat, dtype=np.int64)
    return ((flat[:, None] // POW7[None, :]) % 7).astype(np.int64)


def flat_of(digits):
    return (np.asarray(digits, dtype=np.int64) @ POW7)


def load_points(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    assert data.get("d") == D
    a = np.array(sorted([tuple(p) for p in data["points"]]), dtype=np.int64)
    return flat_of(a)


def ensure_nbr(tmpdir):
    p = Path(tmpdir) / "nbr_d6.npy"
    if p.exists():
        return np.load(p, mmap_mode="r")
    raise FileNotFoundError(f"neighbour table missing: {p} (run lns2_d6.py or bench once)") 


def box_sum(occ):
    F6 = occ.astype(np.int16).reshape((7,) * D)
    for ax in range(D):
        F6 = np.roll(F6, 1, axis=ax) + F6 + np.roll(F6, -1, axis=ax)
    return F6.reshape(-1)


def adjacent(p, q):
    a = int(p)
    b = int(q)
    for _ in range(D):
        t = abs(a % 7 - b % 7)
        if t > 1 and t < 6:
            return False
        a //= 7
        b //= 7
    return True


def save_candidate(pts, rng_seed, sweeps, outdir, tag, Mtarget, T, E):
    digs = digits_of(pts)
    pts_sorted = sorted(map(tuple, digs.tolist()))
    M = len(pts_sorted)
    obj = {
        "witness_id": f"pod1-d6-M{M}-r2pt-{tag}-seed{rng_seed}-sw{sweeps}",
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in pts_sorted],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w08",
            "method": "fixed-cardinality swap parallel tempering (heat-bath local + global, precomputed neighbour table)",
        },
        "notes": (f"Round-2 candidate from pt_swap_d6.py at energy E={E} (Mtarget={Mtarget}, T={T}); "
                  f"rng_seed={rng_seed}, sweeps={sweeps}, tag={tag}. Unverified until exact checks."),
    }
    (outdir / "candidates").mkdir(exist_ok=True)
    p = outdir / "candidates" / f"cand_d6_M{M}_pt_{tag}_seed{rng_seed}_sw{sweeps}.json"
    p.write_text(json.dumps(obj, separators=(",", ":")))
    return p


class Rep:
    __slots__ = ("occ", "F", "pts", "E", "pool", "pool_left", "bestE")

    def __init__(self, occ, F, pts, E):
        self.occ = occ
        self.F = F
        self.pts = pts
        self.E = int(E)
        self.pool = None
        self.pool_left = 0
        self.bestE = int(E)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Mtarget", type=int, default=1121)
    ap.add_argument("--start", type=str, default=str(DEFAULT_START))
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--rng-seed", type=int, default=1)
    ap.add_argument("--out", type=str, default=str(HERE))
    ap.add_argument("--temps", type=str, default="0.22,0.34,0.52,0.80,1.25,1.9,2.8")
    ap.add_argument("--global-prob", type=float, default=0.08)
    ap.add_argument("--pool-refresh", type=int, default=50)
    ap.add_argument("--pool-fmax", type=int, default=4)
    ap.add_argument("--p-conflict", type=float, default=0.8)
    ap.add_argument("--check-every", type=int, default=2000)
    ap.add_argument("--log-every", type=float, default=15.0)
    ap.add_argument("--tag", type=str, default="r2pt")
    args = ap.parse_args()
    outdir = Path(args.out)
    (outdir / "logs").mkdir(parents=True, exist_ok=True)
    (outdir / "candidates").mkdir(exist_ok=True)
    (outdir / "tmp").mkdir(exist_ok=True)
    nbr = ensure_nbr(outdir / "tmp")
    rng = np.random.default_rng(args.rng_seed)

    base = np.unique(load_points(args.start))
    M0 = len(base)
    assert M0 <= args.Mtarget, f"start M={M0} > Mtarget={args.Mtarget}"
    e_extra = args.Mtarget - M0
    temps = [float(x) for x in args.temps.split(",")]
    R = len(temps)
    betas = [1.0 / T for T in temps]

    base_occ = np.zeros(N, dtype=bool)
    base_occ[base] = True
    base_F = box_sum(base_occ)
    assert int(base_F[base].min()) == 1 and int(base_F[base].max()) == 1

    reps = []
    for r in range(R):
        occ = base_occ.copy()
        F = base_F.copy()
        pts = base.copy()
        E = 0
        for ex in range(e_extra):
            low = np.flatnonzero((F >= 1) & (~occ))
            if ex == 0:
                fv = F[low]
                fmin = int(fv.min())
                # mostly start from low-F but allow diversity
                sel = low[fv <= max(fmin, int(rng.integers(fmin, min(fmin + 2, 4))))]
                if len(sel) == 0:
                    sel = low[fv == fmin]
            else:
                sel = low[F[low] <= max(1, args.pool_fmax)]
                if len(sel) == 0:
                    sel = low
            q = int(sel[rng.integers(len(sel))])
            addE = int(F[q])
            occ[q] = True
            F[np.asarray(nbr[q])] += 1
            pts = np.append(pts, q)
            E += addE
        # E consistency
        Echeck = (int(F[pts].astype(np.int64).sum()) - len(pts)) // 2
        assert E == Echeck, (r, E, Echeck)
        reps.append(Rep(occ, F, pts, E))
        print(f"replica {r} T={temps[r]:.3f} init E={E} M={len(pts)}", flush=True)

    best_E = min(x.E for x in reps)
    best_pts = None
    for x in reps:
        if x.E == best_E:
            best_pts = x.pts.copy()
            break
    t_start = time.time()
    last_log = t_start
    sweeps = 0
    swaps_acc = 0
    swaps_att = 0
    local_moves = 0
    global_moves = 0
    global_acc = 0
    E_hist_trace = []
    logpath = outdir / "logs" / f"pt_{args.tag}_seed{args.rng_seed}.jsonl"
    logf = open(logpath, "a", encoding="utf-8")

    def log(rec):
        rec["t"] = round(time.time() - t_start, 3)
        logf.write(json.dumps(rec) + "\n")
        logf.flush()

    log({"event": "start", "rng_seed": args.rng_seed, "Mtarget": args.Mtarget,
         "M0": M0, "temps": temps, "args": vars(args),
         "init_E": [x.E for x in reps]})

    found = False
    while True:
        now = time.time()
        if now - t_start >= args.seconds:
            break
        # occasional time/log check every 16 sweeps
        if (sweeps & 15) == 0:
            if now - last_log >= args.log_every:
                log({"event": "status", "sweeps": sweeps,
                     "rate": round(sweeps / max(now - t_start, 1e-9), 2),
                     "E": [x.E for x in reps], "bestE_rep": [x.bestE for x in reps],
                     "global_bestE": best_E, "swaps_acc": swaps_acc,
                     "swaps_att": swaps_att, "local_moves": local_moves,
                     "global_moves": global_moves, "global_acc": global_acc})
                last_log = now
        sweeps += 1

        for r in range(R):
            rep = reps[r]
            T = temps[r]
            M = len(rep.pts)
            E = rep.E
            F = rep.F
            occ = rep.occ
            do_global = (rng.random() < args.global_prob)

            if not do_global:
                # ---- heat-bath local move within p+B ----
                if E > 0 and rng.random() < args.p_conflict:
                    fpts = F[rep.pts]
                    cidx = np.flatnonzero(fpts > 1)
                    if len(cidx):
                        ip = int(cidx[rng.integers(len(cidx))])
                    else:
                        ip = int(rng.integers(M))
                else:
                    ip = int(rng.integers(M))
                p = int(rep.pts[ip])
                fp = int(F[p])
                nb = np.asarray(nbr[p])
                free = ~occ[nb]
                qs = nb[free]
                if len(qs) == 0:
                    continue
                fq = F[qs]
                de = fq.astype(np.float64) - fp
                w = np.exp(-de / T)
                s = float(w.sum())
                if not (s > 0):
                    continue
                r = float(rng.random()) * s
                c = np.cumsum(w)
                j = int(np.searchsorted(c, r))
                if j >= len(qs):
                    j = len(qs) - 1
                q = int(qs[j])
                dE = int(fq[j]) - fp
                occ[p] = False
                occ[q] = True
                rep.pts[ip] = q
                F[nb] -= 1
                F[np.asarray(nbr[q])] += 1
                rep.E = E + dE
                local_moves += 1
            else:
                # ---- Metropolis global jump from low-F pool ----
                rep.pool_left -= 1
                if rep.pool is None or rep.pool_left <= 0:
                    low = np.flatnonzero((F >= 1) & (F <= args.pool_fmax) & (~occ))
                    if len(low) == 0:
                        low = np.flatnonzero(~occ)
                    rep.pool = low
                    rep.pool_left = args.pool_refresh
                pool = rep.pool
                if len(pool) == 0:
                    continue
                q = int(pool[int(rng.integers(len(pool)))])
                if occ[q]:
                    continue
                if E > 0 and rng.random() < args.p_conflict:
                    fpts = F[rep.pts]
                    cidx = np.flatnonzero(fpts > 1)
                    ip = int(cidx[rng.integers(len(cidx))]) if len(cidx) else int(rng.integers(M))
                else:
                    ip = int(rng.integers(M))
                p = int(rep.pts[ip])
                adj = 1 if adjacent(p, q) else 0
                dE = -(int(F[p]) - 1) + int(F[q]) - adj
                if dE <= 0 or rng.random() < math.exp(-dE / T):
                    occ[p] = False
                    occ[q] = True
                    rep.pts[ip] = q
                    F[np.asarray(nbr[p])] -= 1
                    F[np.asarray(nbr[q])] += 1
                    rep.E = E + dE
                global_moves += 1
                if rep.E < E:
                    global_acc += 1
            if rep.E < rep.bestE:
                rep.bestE = rep.E
            if rep.E < best_E:
                best_E = rep.E
                best_pts = rep.pts.copy()
                if best_E == 0:
                    cp = save_candidate(best_pts, args.rng_seed, sweeps, outdir, args.tag,
                                        args.Mtarget, T, 0)
                    np.save(outdir / "logs" / f"pt_best_{args.tag}_seed{args.rng_seed}.npy", best_pts)
                    log({"event": "FOUND_E0", "sweeps": sweeps, "M": len(best_pts),
                         "candidate": str(cp), "T": T})
                    found = True

        if found:
            break

        # ---- replica exchange ----
        for r in range(R - 1):
            swaps_att += 1
            E1 = reps[r].E
            E2 = reps[r + 1].E
            beta1 = betas[r]
            beta2 = betas[r + 1]
            # beta1 > beta2 (replica r colder)
            loga = (beta1 - beta2) * (E1 - E2)
            if loga >= 0 or rng.random() < math.exp(loga):
                a, b = reps[r], reps[r + 1]
                a.occ, b.occ = b.occ, a.occ
                a.F, b.F = b.F, a.F
                a.pts, b.pts = b.pts, a.pts
                a.E, b.E = b.E, a.E
                a.bestE, b.bestE = b.bestE, a.bestE
                a.pool, b.pool = None, None
                a.pool_left, b.pool_left = 0, 0
                swaps_acc += 1

        if args.check_every and (sweeps % args.check_every) == 0:
            for rep in reps:
                Echeck = (int(rep.F[rep.pts].astype(np.int64).sum()) - len(rep.pts)) // 2
                assert Echeck == rep.E, ("E mismatch", Echeck, rep.E)
            E_hist_trace.append({"sweeps": sweeps, "bestE": best_E,
                                 "E": [x.E for x in reps]})

    elapsed = time.time() - t_start
    summary = {
        "event": "done", "found_E0": found, "tag": args.tag, "rng_seed": args.rng_seed,
        "Mtarget": args.Mtarget, "M0": M0, "seconds": round(elapsed, 3),
        "sweeps": sweeps, "rate_sweeps_per_sec": round(sweeps / max(elapsed, 1e-9), 2),
        "global_bestE": best_E,
        "bestE_per_rep": [x.bestE for x in reps],
        "final_E_per_rep": [x.E for x in reps],
        "swap_accept": swaps_acc, "swap_attempts": swaps_att,
        "local_moves": local_moves, "global_moves": global_moves, "global_acc": global_acc,
        "trace": E_hist_trace, "args": vars(args),
    }
    log(summary)
    logf.close()
    if best_E == 0 and best_pts is not None:
        cp = save_candidate(best_pts, args.rng_seed, sweeps, outdir, args.tag,
                            args.Mtarget, temps[0], 0)
        np.save(outdir / "logs" / f"pt_best_{args.tag}_seed{args.rng_seed}.npy", best_pts)
        summary["candidate"] = str(cp)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
