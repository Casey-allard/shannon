#!/usr/bin/env python3
"""
opus-ub-prover: zero-shared-code independent audit of exp6a1 (all-fields support-pattern minrk bound).

Soundness argument (see opus_ub_report.md, Sec. 1):
  M = U V^T fits G (M_xx != 0, M_xy = 0 for distinct non-adjacent x,y), rank r.
  WLOG U[I,:] = V[I,:] = [I_k | 0] for a fixed independent set I (|I| = k).
  Then u_{z,t} = M[z, I_t] = 0 and v_{z,t} = M[I_t, z] = 0 unless z ~ I_t (t < k).
  Over ANY field (no zero divisors): a vanishing sum can never have exactly one nonzero term,
  and a nonzero sum has at least one nonzero term.  These are necessary conditions only, so
  UNSAT of the Boolean support system => no fitting matrix of rank <= r over any field.

This script re-derives everything from scratch (own adjacency, own encoding, own IS search),
runs several DIFFERENT maximum independent sets, checks the reported 102-clause core, and
extends the test to C_7^{box 3} (r = 33..37; minrk <= 36 would give Theta <= 36^{1/3} < vartheta).
"""
from __future__ import annotations
import itertools, json, os, sys, time
from pathlib import Path
os.environ["OMP_NUM_THREADS"] = "1"
from pysat.solvers import Cadical195
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk")
LOG = OUT / "opus_audit_minrk.log"


def log(s):
    line = f"[{time.strftime('%H:%M:%S')}] {s}"
    print(line, flush=True)
    with LOG.open("a") as f:
        f.write(line + "\n")


def verts(n, d):
    return list(itertools.product(range(n), repeat=d))


def adj(x, y, n):  # strong product of C_n, x != y
    if x == y:
        return False
    return all(min((a - b) % n, (b - a) % n) <= 1 for a, b in zip(x, y))


def max_is(n, d, size, seed=0, forbid=()):
    V = verts(n, d)
    m = cp_model.CpModel()
    xs = [m.NewBoolVar("") for _ in V]
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if adj(V[i], V[j], n):
                m.AddBoolOr([xs[i].Not(), xs[j].Not()])
    m.Add(sum(xs) == size)
    for F in forbid:  # force a different set
        m.Add(sum(xs[V.index(v)] for v in F) <= size - 1)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.random_seed = seed
    s.parameters.max_time_in_seconds = 600
    st = s.Solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), s.StatusName(st)
    I = [V[i] for i in range(len(V)) if s.Value(xs[i])]
    for a, b in itertools.combinations(I, 2):
        assert not adj(a, b, n)
    return I


class Enc:
    def __init__(self):
        self.nv = 0
        self.cl = []

    def new(self):
        self.nv += 1
        return self.nv

    def AND(self, x, y):
        w = self.new()
        self.cl += [[-w, x], [-w, y], [w, -x, -y]]
        return w


def support_system(n, d, I, r, tag_pairs=False):
    V = verts(n, d)
    Iset = set(I)
    k = len(I)
    Z = [z for z in V if z not in Iset]
    T = {z: [t for t in range(k) if adj(z, I[t], n)] + list(range(k, r)) for z in Z}
    E = Enc()
    a = {(z, t): E.new() for z in Z for t in T[z]}
    b = {(z, t): E.new() for z in Z for t in T[z]}
    groups = []  # (label, clauses)
    for z in Z:
        terms = [E.AND(a[z, t], b[z, t]) for t in T[z]]
        groups.append((("diag", z), [terms]))
    for z1 in Z:
        s1 = set(T[z1])
        for z2 in Z:
            if z1 == z2 or adj(z1, z2, n):
                continue
            com = [t for t in T[z2] if t in s1]
            if not com:
                continue
            terms = [E.AND(a[z1, t], b[z2, t]) for t in com]
            cls = [[-terms[i]] + [terms[j] for j in range(len(terms)) if j != i] for i in range(len(terms))]
            groups.append((("nonedge", z1, z2, tuple(com)), cls))
    return E, groups, Z, T


def solve_support(n, d, I, r, core=False, time_limit=None):
    E, groups, Z, T = support_system(n, d, I, r)
    s = Cadical195(bootstrap_with=E.cl)
    if not core:
        for _, cls in groups:
            for c in cls:
                s.add_clause(c)
        ok = s.solve()
        return ok, len(groups), None
    sel = {}
    for g, (lab, cls) in enumerate(groups):
        v = E.new()
        sel[v] = lab
        for c in cls:
            s.add_clause([-v] + c)
    ok = s.solve(assumptions=list(sel))
    if ok:
        return ok, len(groups), None
    cs = list(s.get_core())
    i = 0
    while i < len(cs):
        cand = cs[:i] + cs[i + 1:]
        if not s.solve(assumptions=cand):
            cs = cand
        else:
            i += 1
    # verify minimality: every single deletion SAT
    for i in range(len(cs)):
        assert s.solve(assumptions=cs[:i] + cs[i + 1:])
    return ok, len(groups), [sel[v] for v in cs]


def main():
    if LOG.exists():
        LOG.unlink()
    res = {}
    log("=== opus-ub-prover independent audit of exp6a1 (zero shared code) ===")
    # ---------- d = 2 ----------
    I10_reported = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    for a, b in itertools.combinations(I10_reported, 2):
        assert not adj(a, b, 7)
    sets = [I10_reported]
    for seed in range(1, 4):
        sets.append(max_is(7, 2, 10, seed=seed, forbid=sets))
    res["d2"] = []
    for si, I in enumerate(sets):
        row = {"I": I}
        for r in (10, 11, 12):
            t0 = time.time()
            ok, ng, core = solve_support(7, 2, I, r, core=(r == 11))
            row[f"r{r}"] = {"sat": ok, "groups": ng, "core": len(core) if core else None}
            log(f"[d=2 I#{si}] r={r}: {'SAT' if ok else 'UNSAT'} (constraint groups={ng}"
                + (f", verified-minimal core={len(core)}" if core else "") + f", {time.time()-t0:.2f}s)")
        res["d2"].append(row)
    # ---------- re-check the reported 102-core with my own encoding ----------
    rep = json.load(open(OUT / "exp6a1_results.json"))["all_fields_support"]["C7^2_r11"]["core_info"]
    E, groups, Z, T = support_system(7, 2, I10_reported, 11)
    lab2cls = {}
    for lab, cls in groups:
        lab2cls[lab] = cls
    idx = lambda v: (v // 7, v % 7)
    chosen = []
    for c in rep["core_constraints"]:
        if c[0] == "diag":
            chosen.append(("diag", idx(c[1])))
        else:
            z1, z2 = idx(c[1]), idx(c[2])
            key = [L for L in lab2cls if L[0] == "nonedge" and L[1] == z1 and L[2] == z2]
            assert len(key) == 1
            chosen.append(key[0])
    s = Cadical195(bootstrap_with=E.cl)
    sel = {}
    for lab in chosen:
        v = E.new()
        sel[v] = lab
        for c in lab2cls[lab]:
            s.add_clause([-v] + c)
    allv = list(sel)
    unsat = not s.solve(assumptions=allv)
    minimal = all(s.solve(assumptions=allv[:i] + allv[i + 1:]) for i in range(len(allv)))
    log(f"[d=2 reported core] {len(chosen)} constraints -> UNSAT={unsat}, minimal={minimal}")
    res["reported_core"] = {"size": len(chosen), "unsat": unsat, "minimal": minimal}
    # ---------- d = 3 extension ----------
    t0 = time.time()
    I33 = max_is(7, 3, 33, seed=7)
    log(f"[d=3] found independent set of size 33 ({time.time()-t0:.1f}s)")
    res["d3"] = {"I": I33}
    for r in (33, 34, 35, 36, 37, 38):
        t0 = time.time()
        ok, ng, _ = solve_support(7, 3, I33, r)
        res["d3"][f"r{r}"] = ok
        log(f"[d=3 all-fields support] r={r}: {'SAT' if ok else 'UNSAT'} (groups={ng}, {time.time()-t0:.1f}s)")
        if ok:
            break
    json.dump(res, open(OUT / "opus_audit_minrk.json", "w"), default=str, indent=1)
    log("=== done ===")


if __name__ == "__main__":
    main()
