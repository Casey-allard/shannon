"""Level-by-level greedy extension of a pattern code: given chosen patterns (levels <= L0),
for l = L0+1..Lext find a maximum set of level-l patterns compatible with everything chosen so
far (exact MIS by CP-SAT among filtered candidates), add it, continue.  Valid codes by
construction (all pairs checked over all interleavings)."""
import sys, pickle, math, itertools
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c1_patterns import CONF, patterns, arrangements, conflict_matrix
from c2_mip import solve

LET = "BAVHD"


def fmt(p, l):
    s = LET[p[l]]
    for i in range(l):
        s += "|" + LET[p[i]].lower() + "|" + LET[p[l + i + 1]]
    return s


def compatible_with(cand, l, p, lp):
    """bool vector: candidate realisations never confusable with realisations of p."""
    bad = np.zeros(len(cand), bool)
    for ev in arrangements(l, lp):
        M = np.ones(len(cand), bool)
        for a, b in ev:
            M &= CONF[cand[:, a], p[b]]
            if not M.any():
                break
        bad |= M
    return ~bad


def extend(chosen, Lext, mis_time=120, log=print):
    """chosen: list of (l, pattern-array)."""
    for l in range(max(c[0] for c in chosen) + 1, Lext + 1):
        cand = patterns(l)
        ok = np.ones(len(cand), bool)
        for lp, p in chosen:
            idx = np.nonzero(ok)[0]
            ok[idx] = compatible_with(cand[idx], l, p, lp)
        cand = cand[ok]
        # self feasibility (diagonal only, then pairwise among survivors)
        if len(cand):
            sf = np.ones(len(cand), bool)
            for ev in arrangements(l, l):
                if all(a < l and b < l for a, b in ev):
                    continue  # identical realisation
                M = np.ones(len(cand), bool)
                for a, b in ev:
                    M &= CONF[cand[:, a], cand[:, b]]
                sf &= ~M
            cand = cand[sf]
            log(f"level {l}: {len(cand)} self-feasible compatible candidates")
            C = conflict_matrix(cand, l, cand, l, same=True)
        n = len(cand)
        if n == 0:
            log(f"level {l}: 0 candidates")
            continue
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n)]
        for i, j in np.argwhere(np.triu(C | C.T, 1)):
            m.AddBoolOr([x[i].Not(), x[j].Not()])
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = mis_time
        s.parameters.num_workers = 8
        st = s.Solve(m)
        pick = [i for i in range(n) if s.Value(x[i])]
        log(f"level {l}: {n} candidates, MIS {len(pick)} ({s.StatusName(st)}, bound {s.BestObjectiveBound()})")
        for i in pick:
            chosen.append((l, cand[i]))
    return chosen


def Fval(chosen, T, Lext):
    cnt = {}
    for l, _ in chosen:
        cnt[l] = cnt.get(l, 0) + 1
    low = sum(n * T ** l / math.factorial(l) for l, n in cnt.items())
    tail = math.exp(T) - sum(T ** l / math.factorial(l) for l in range(Lext + 1))
    return low + tail, cnt


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        data = pickle.load(fh)
    T0 = float(sys.argv[2]); Lext = int(sys.argv[3])
    st, F, bd, ch = solve(data, T0, 300)
    chosen = [(l, data["Q"][l][i]) for l, i in ch]
    chosen = extend(chosen, Lext)
    for l, p in chosen:
        print("  ", l, fmt(p, l))
    for T in [1.5, 2, 2.5, 3, 3.5, 4, 5, 6]:
        F, cnt = Fval(chosen, T, Lext)
        print(f"T={T}: F={F:.5f} c={math.log(F)/T:.6f} n={dict(sorted(cnt.items()))}")
    with open(sys.argv[4], "wb") as fh:
        pickle.dump(chosen, fh)
