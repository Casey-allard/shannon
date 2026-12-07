#!/usr/bin/env python3
"""Wedge B / Track B3: exact CP-SAT attack on alpha(C_7^4) <= 111.

Case split (Stage-12 profile taxonomy, re-verified in wb_b3_profiles.py):
  any 112-independent set Q of C_7^4 either
  (I)  has, along some axis, two consecutive 3D slices forming a 33-set of C_7^3
       -> WLOG axis 0, slices 0,1, S_0 ⊔ S_1 = R_o for one of the 1,016 Aut(C_7^3)-orbit reps;
  (II) has profile [16]^7 along all 4 axes (Case III).

Usage:
  wb_b3_cpsat.py anchor <orbit_id> [timeout] [workers]
  wb_b3_cpsat.py case3 [timeout] [workers]
"""
import sys, time, json
from itertools import product
from ortools.sat.python import cp_model

N7 = 7
ORBIT_FILE = "/home/callard/shannon/search/upper/c7_cube_33_orbits.txt"


def vid(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def load_orbits():
    orbs = {}
    for line in open(ORBIT_FILE):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        oid = int(f[0])
        masks = [int(h, 16) for h in f[3:10]]
        pts = []
        for t, m in enumerate(masks):
            for bit in range(49):
                if (m >> bit) & 1:
                    pts.append((t, bit // 7, bit % 7))
        orbs[oid] = pts
    return orbs


def check_is3(pts):
    S = set(pts)
    for p in pts:
        for dz in (-1, 0, 1):
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    if (dz, dr, dc) == (0, 0, 0):
                        continue
                    q = ((p[0] + dz) % 7, (p[1] + dr) % 7, (p[2] + dc) % 7)
                    if q in S:
                        return False
    return True


def base_model(target, cuts=True):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(2401)]
    # maximal 16-cliques
    for a, b, c, d in product(range(7), repeat=4):
        cl = [vid((a + i) % 7, (b + j) % 7, (c + k) % 7, (d + l) % 7)
              for i in (0, 1) for j in (0, 1) for k in (0, 1) for l in (0, 1)]
        m.Add(sum(x[v] for v in cl) <= 1)
    m.Add(sum(x) >= target)

    def coord_sets(fixed):
        # fixed: dict axis -> set of values; returns vertex list
        out = []
        for p in product(range(7), repeat=4):
            if all(p[ax] in vals for ax, vals in fixed.items()):
                out.append(vid(*p))
        return out

    slices = {}
    for ax in range(4):
        for t in range(7):
            slices[(ax, t)] = coord_sets({ax: {t}})
    if cuts:
        # alpha(P_2 ⊠ C_7^3)=33
        for ax in range(4):
            for t in range(7):
                m.Add(sum(x[v] for v in slices[(ax, t)] + slices[(ax, (t + 1) % 7)]) <= 33)
        # alpha(K_2^2 ⊠ C_7^2) = 10
        for a1 in range(4):
            for a2 in range(a1 + 1, 4):
                for s in range(7):
                    for t in range(7):
                        vs = coord_sets({a1: {s, (s + 1) % 7}, a2: {t, (t + 1) % 7}})
                        m.Add(sum(x[v] for v in vs) <= 10)
        # alpha(K_2^3 ⊠ C_7) = 3
        for free in range(4):
            others = [ax for ax in range(4) if ax != free]
            for s, t, u in product(range(7), repeat=3):
                vs = coord_sets({others[0]: {s, (s + 1) % 7}, others[1]: {t, (t + 1) % 7},
                                 others[2]: {u, (u + 1) % 7}})
                m.Add(sum(x[v] for v in vs) <= 3)
    return m, x, slices


def solve(m, timeout, workers):
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = timeout
    s.parameters.num_workers = workers
    t0 = time.time()
    st = s.Solve(m)
    return s.StatusName(st), time.time() - t0, s


def run_anchor(oid, timeout, workers, target=112):
    orbs = load_orbits()
    R = orbs[oid]
    assert len(R) == 33 and check_is3(R)
    m, x, slices = base_model(target)
    Rset = set(R)
    for p in product(range(7), repeat=3):
        v0 = vid(0, *p)
        v1 = vid(1, *p)
        if p in Rset:
            m.Add(x[v0] + x[v1] == 1)
        else:
            m.Add(x[v0] == 0)
            m.Add(x[v1] == 0)
    st, dt, s = solve(m, timeout, workers)
    res = {"mode": "anchor", "orbit": oid, "target": target, "status": st, "secs": round(dt, 2)}
    if st in ("FEASIBLE", "OPTIMAL"):
        res["witness"] = [i for i in range(2401) if s.Value(x[i])]
    print(json.dumps(res), flush=True)
    return res


def run_case3(timeout, workers, target=112):
    m, x, slices = base_model(target)
    for (ax, t), vs in slices.items():
        m.Add(sum(x[v] for v in vs) == 16)
    st, dt, s = solve(m, timeout, workers)
    res = {"mode": "case3", "target": target, "status": st, "secs": round(dt, 2)}
    if st in ("FEASIBLE", "OPTIMAL"):
        res["witness"] = [i for i in range(2401) if s.Value(x[i])]
    print(json.dumps(res), flush=True)
    return res


def run_residue(timeout, workers, target=112):
    """Residue of the pair-anchoring split: every axis profile lies in R4 (<= one 33-band)."""
    R4 = [(16,) * 7, (15, 16, 16, 16, 17, 15, 17), (15, 16, 16, 16, 16, 16, 17), (15, 16, 17, 15, 17, 15, 17)]
    allowed = set()
    for p in R4:
        for s in range(7):
            for r in (1, -1):
                allowed.add(tuple(p[(s + r * i) % 7] for i in range(7)))
    allowed = sorted(allowed)
    m, x, slices = base_model(target)
    for ax in range(4):
        sz = [m.NewIntVar(13, 20, f"s{ax}_{t}") for t in range(7)]
        for t in range(7):
            m.Add(sz[t] == sum(x[v] for v in slices[(ax, t)]))
        m.AddAllowedAssignments(sz, allowed)
    st, dt, s = solve(m, timeout, workers)
    res = {"mode": "residue", "target": target, "n_allowed_profiles_per_axis": len(allowed), "status": st,
           "secs": round(dt, 2)}
    if st in ("FEASIBLE", "OPTIMAL"):
        res["witness"] = [i for i in range(2401) if s.Value(x[i])]
    print(json.dumps(res), flush=True)
    return res


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "residue":
        timeout = float(sys.argv[2]) if len(sys.argv) > 2 else 600
        workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
        run_residue(timeout, workers)
    elif mode == "anchor":
        oid = int(sys.argv[2])
        timeout = float(sys.argv[3]) if len(sys.argv) > 3 else 600
        workers = int(sys.argv[4]) if len(sys.argv) > 4 else 8
        run_anchor(oid, timeout, workers)
    elif mode == "case3":
        timeout = float(sys.argv[2]) if len(sys.argv) > 2 else 600
        workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
        run_case3(timeout, workers)
