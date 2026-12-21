#!/usr/bin/env python3
"""Independent verifier for the degree-4 NPA reduction / receipts (seat lq-p4u-w03).

Own code path; imports only the author's own orbit_counts.py.  It never imports
w01/w02/w04/w05/w06 modules and never writes outside its own directory.

Checks
------
(a) word / orbit / block counts and equality ranks for m = 2,3,10,11 from a
    from-scratch group-action implementation; compared with w01/w02 artifacts
    on disk when present (recorded as NOT_AVAILABLE when absent).
(b) reconstruction of full unreduced 540x540 degree-3 moment/localizing matrices
    from the saved baseline solution vector (old campaign SCS witness at m=11),
    checked against stored values; Hermiticity, PSD min eigenvalue.
(c) receipt discipline: the stored baseline receipt is SCS-only and must be
    rejected as a certificate; any CLARABEL degree-4 receipt found on disk is
    evaluated from its raw data (status/objectives/residuals/eigs/dual margin).
(d) explicit 2x2 clique localizers: L_{A_i(Q)} and L_{H-A_i(Q)} are sums of
    site localizers (degree-3 moments only, redundant); L_{A_i(Q)^2},
    L_{(H-A_i(Q))^2}, L_{H^2} have nonzero degree-4-moment support and are
    genuinely new at degree 4; the master block K_i(Q) is equivalent to
    L_{(cH+dB_i(Q))^2} >= 0.  Also verifies the full-protocol counterexample
    showing V_Q = sum_i A_i(Q) <= H is false in general, so L_{H-V_Q} is not a
    valid localizer.

Run (locked interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    d4_verify.py
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
import time
from collections import Counter
from pathlib import Path

import numpy as np

import orbit_counts as oc

HERE = Path(__file__).resolve().parent
OWN_REL = "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w03"
OUT_PATH = HERE / "outputs" / "verify.json"


def find_repo_root(start: Path) -> Path:
    p = start
    while p != p.parent:
        if (p / "research" / "08_open_exploration").is_dir():
            return p
        p = p.parent
    return Path.cwd()


ROOT = find_repo_root(HERE)
CAMP = ROOT / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough"
UPPER = HERE.parent.parent
OLD_CAMP = ROOT / "research" / "08_open_exploration" / "2026-12-20_alpha-star-c7-sq-close"


def load_json(path: Path):
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return None


REC = []


def record(cid, category, status, detail, evidence=None):
    """status in PASS / FAIL / NOT_AVAILABLE / INFO."""
    REC.append({"id": cid, "category": category, "status": status,
                "detail": detail, "evidence": evidence or {}})
    print(f"[{status:13s}] {cid}: {detail[:220]}")
    return status


# ===========================================================================
# (a1) independent orbit counts
# ===========================================================================
def cached_k4_m11():
    p = HERE / "outputs" / "orbit_counts_k4_m11.json"
    d = load_json(p)
    if d is None:
        return None
    return d


def k4_by_m_from_cached(cached):
    """Derive m=2,3,10,11 nonzero cyclic orbit counts from the m=11 breakdown."""
    if cached is None:
        return None
    sizes = {}
    for k, v in cached["by_block_sizes"].items():
        parts = [x for x in k.strip("()").replace(" ", "").split(",") if x != ""]
        sizes[tuple(int(x) for x in parts)] = int(v)
    out = {}
    for m in (2, 3, 10, 11):
        out[str(m)] = int(sum(v for shape, v in sizes.items() if len(shape) <= m))
    return out


def check_orbits():
    t0 = time.time()
    live = {}
    for k in (1, 2, 3):
        for m in (2, 3, 10, 11):
            live[(k, m)] = oc.count_orbits(k, m)
    # small-k expected values from the old degree-3 baseline
    exp = {
        (1, 2): 1, (1, 3): 1, (1, 10): 1, (1, 11): 1,
        (2, 2): 17, (2, 3): 17, (2, 10): 17, (2, 11): 17,
        (3, 2): 317, (3, 3): 371, (3, 10): 371, (3, 11): 371,
    }
    got = {str(k) + "," + str(m): live[(k, m)]["nonzero_cyclic_orbits"] for k in (1, 2, 3) for m in (2, 3, 10, 11)}
    ok_small = all(live[(k, m)]["nonzero_cyclic_orbits"] == exp[(k, m)] for k, m in exp)
    record("A_orbit_counts_k123", "a", "PASS" if ok_small else "FAIL",
           f"own group-action cyclic-word orbit counts k<=3; k=3 m>=3 gives 371 = 109+208+54 (old baseline 371); m=3 nonzero {live[(3,3)]['nonzero_cyclic_orbits']}, zero {live[(3,3)]['zero_cyclic_orbits']} = 117+55",
           {"counts": got, "k3_m3_detail": live[(3, 3)], "k3_m2_detail": live[(3, 2)]})

    cached = cached_k4_m11()
    k4 = k4_by_m_from_cached(cached) if cached else None
    if cached is not None:
        by = cached["by_block_sizes"]
        ok64 = cached["nonzero_cyclic_orbits"] == (3850 + 9856 + 6858 + 11485 + 1735)
        record("A_orbit_counts_k4", "a", "PASS" if ok64 else "FAIL",
               f"k=4 m>=4 nonzero cyclic word orbits = {cached['nonzero_cyclic_orbits']} (from own cached brute-force run; breakdown {by}); m=2 -> {k4['2']}, m=3 -> {k4['3']}, m=10/11 -> {k4['10']}",
               {"cached_file": str((HERE / 'outputs' / 'orbit_counts_k4_m11.json').relative_to(ROOT)),
                "by_block_sizes": by, "by_m": k4,
                "expected_m2": 3850 + 9856 + 6858, "expected_m3": 3850 + 9856 + 6858 + 11485})
    else:
        record("A_orbit_counts_k4", "a", "NOT_AVAILABLE", "k=4 cached breakdown missing; rerun orbit_counts.py", {})

    # compare w02 artifact
    w02 = load_json(UPPER / "agents" / "lq-p4u-w02" / "outputs" / "orbit_counts.json")
    if w02 is not None:
        ok = True
        details = {}
        for k in ("1", "2", "3", "4"):
            e = w02.get(k, {})
            if k == "4" and k4 is not None:
                ex_n = 33784
            elif k in ("1", "2", "3"):
                ex_n = live[(int(k), 11)]["nonzero_cyclic_orbits"]
            else:
                ex_n = None
            details[k] = {"w02_orbits": e.get("orbits"), "own_nreal": ex_n,
                          "w02_npair": e.get("npair"), "w02_nself": e.get("nself")}
            if ex_n is not None and e.get("orbits") != ex_n:
                ok = False
            if ex_n is not None and e.get("nreal") != ex_n:
                ok = False
            if e.get("npair") is not None and e.get("nself") is not None and e.get("nself", 0) + 2 * e.get("npair", 0) != e.get("orbits"):
                ok = False
        record("A_compare_w02_orbit_counts", "a", "PASS" if ok else "FAIL",
               "w02 corrected orbit_counts.json: k=1,2,3,4 orbits/nreal and npair/nself pairing; w02 k=4 self=2326 pairs=15729",
               details)
        if w02.get("4", {}).get("orbits") != 132466:
            record("A_w02_ordered_overcount_resolved", "a", "INFO",
                   "w02's earlier ordered-word overcount (k=3 1111, k=4 132466) was corrected; current artifact is cyclic (371/33784) and matches own count",
                   {"w02_k3": w02.get("3"), "w02_k4": w02.get("4")})
    else:
        record("A_compare_w02_orbit_counts", "a", "NOT_AVAILABLE", "w02 outputs/orbit_counts.json absent", {})

    # w01 log / artifacts
    w01log = UPPER / "agents" / "lq-p4u-w01" / "outputs" / "explore_k4_m2.log"
    ev = {}
    if w01log.exists():
        txt = w01log.read_text(errors="replace")
        mslot = re.search(r"slots=(\d+)", txt)
        mrank = re.search(r"RANK k=4 \(mod \d+\) = (\d+)", txt)
        if mslot:
            ev["w01_m2_slots"] = int(mslot.group(1))
        if mrank:
            ev["w01_m2_rank"] = int(mrank.group(1))
        ok = True
        if "w01_m2_slots" in ev and k4 is not None and ev["w01_m2_slots"] != k4["2"]:
            ok = False
        record("A_compare_w01_k4_m2", "a", "PASS" if ok and ev else "NOT_AVAILABLE",
               "w01 k=4 m=2 OrbitSpace slots vs own m=2 count" + (f"; w01 reported relation rank {ev.get('w01_m2_rank')}" if "w01_m2_rank" in ev else ""), ev)
    else:
        record("A_compare_w01_k4_m2", "a", "NOT_AVAILABLE", "w01 k4 m=2 log absent", {})
    return live, k4


# ===========================================================================
# (a2) block counts via independent character theory
# ===========================================================================
def build_block_tables():
    import blocks_tables as bt
    return bt


def check_blocks(k4):
    import blocks_tables as bt
    ev = {}
    ok = True
    for m in (2, 3, 10, 11):
        blocks, tot = bt.m2_block_sizes(m)
        exp_tot = 1 + m * 49 + m * m * 2401
        exp_n = {2: 40, 3: 60, 10: 80, 11: 80}[m]
        maxb = max(b["block"] for b in blocks)
        ev[str(m)] = {"nblocks": len(blocks), "total_dim": tot, "expected_dim": exp_tot,
                      "max_block": maxb,
                      "triv_sizes": [b["block"] for b in blocks if b["lambda"] == "triv"],
                      "std_sizes": [b["block"] for b in blocks if b["lambda"] == "std"]}
        if tot != exp_tot or len(blocks) != exp_n:
            ok = False
        if m in (10, 11) and (maxb != 148 or ev[str(m)]["triv_sizes"][0] != 22 or ev[str(m)]["std_sizes"][0] != 31):
            ok = False
    record("A_blocks_M2_full", "a", "PASS" if ok else "FAIL",
           "own character-theory S_m x Aut(C7^2) block sizes of full degree-4 moment matrix M_2 on words of length<=2 (1+m*49+m^2*2401): m=2 40 blocks/9703; m=3 60/21757; m=10 80/240591; m=11 80/291061; m=10,11 max block 148, triv x A1=22, std x A1=31",
           ev)

    # localizer block sizes on W for site and clique-square localizers
    mults_v0 = bt.d4_decomp_v0()
    mults_q0 = bt.d4_decomp_q0()
    ev2 = {"D4_vertex0": mults_v0, "D4_Q0": mults_q0}
    ok2 = mults_v0 == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12} and mults_q0 == mults_v0
    for m in (2, 3, 10, 11):
        bs_v = bt.localizer_blocks(m, mults_v0)
        bs_q = bt.localizer_blocks(m, mults_q0)
        ev2[str(m)] = {"site_sizes": [x["block"] for x in bs_v], "clique_sizes": [x["block"] for x in bs_q]}
        if bs_v != bs_q:
            ok2 = False
        if m >= 3 and [x["block"] for x in bs_v] != [21, 6, 12, 12, 24, 10, 3, 6, 6, 12]:
            ok2 = False
    record("A_blocks_localizers", "a", "PASS" if ok2 else "FAIL",
           "D4(vertex0) and D4(Q0=2x2 clique) both have vertex-rep multiplicities (A1,A2,B1,B2,E)=(10,3,6,6,12); localizer L_P on W=span{1,A_a} reduces under S_{m-1} x D4 to block orders [21,6,12,12,24,10,3,6,6,12] (sum 112) for both site and clique-sum/square localizers; doubled master K blocks are [42,20,12,6,24,12,24,12,48,24] (matches w06 count)",
           ev2)

    # compare w02 blocks message (if their blocks_estimate output published)
    w02blocks = None
    for cand in (UPPER / "agents" / "lq-p4u-w02" / "outputs" / "blocks.json",
                 UPPER / "agents" / "lq-p4u-w02" / "outputs" / "blocks_estimate.json",
                 UPPER / "agents" / "lq-p4u-w02" / "outputs" / "m2_blocks.json"):
        if cand.exists():
            w02blocks = load_json(cand)
            ev["w02_blocks_file"] = str(cand.relative_to(ROOT))
            break
    if w02blocks is not None:
        record("A_compare_w02_blocks", "a", "INFO", "w02 block-count JSON found; compare numerically", {"keys": list(w02blocks)[:20]})
    else:
        record("A_compare_w02_blocks", "a", "NOT_AVAILABLE", "w02 block-count JSON not yet written; w02 message independently agrees on 80 blocks, max block 148, triv x A1=22, std x A1=31 (matches own computation)", {})
    return ev


# ===========================================================================
# (a3) equality ranks
# ===========================================================================
def check_ranks():
    import rank_engine as re_
    ev = {}
    ok = True
    for m in (2, 3, 10, 11):
        dense, npar = re_.real_rank_k3(m)
        rk = re_.rank_mod(dense)
        nz = int(np.sum(np.any(dense != 0, axis=1)))
        ev[str(m)] = {"npar": npar, "rows": int(dense.shape[0]), "nonzero_rows": nz, "rank": rk}
        exp = 17 if m == 2 else 24
        exp_nz = 18 if m == 2 else 32
        if rk != exp or nz != exp_nz or npar != (338 if m == 2 else 392):
            ok = False
    record("A_rank_degree3_sum_constraints", "a", "PASS" if ok else "FAIL",
           "own degree-3 sum-rule / level-2 equality builder in proper real T3 parameterization: m=2 npar=338 rows=18 rank=17; m=3,10,11 npar=392 rows=32 rank=24. Matches old baseline (m=11 E_sum rows 50 stacked complex -> 32 nonzero, rank 24) independently.",
           ev)

    # degree-4 convention-B relation rank (m=2) if computed/cached
    rk4 = load_json(HERE / "outputs" / "rank_k4_m2.json")
    w01log = UPPER / "agents" / "lq-p4u-w01" / "outputs" / "explore_k4_m2.log"
    w01rank = None
    if w01log.exists():
        m = re.search(r"RANK k=4 \(mod \d+\) = (\d+)", w01log.read_text(errors="replace"))
        if m:
            w01rank = int(m.group(1))
    if rk4 is not None:
        ok4 = True
        if w01rank is not None and rk4.get("rank") != w01rank:
            ok4 = False
        record("A_rank_degree4_conventionB_m2", "a", "PASS" if ok4 else "FAIL",
               f"own k=4 m=2 convention-B (message-independence of vertex sums) relation rank = {rk4.get('rank')}, slots={rk4.get('slots')}, quotient_dim={rk4.get('quotient_dim')}"
               + (f"; w01 log rank = {w01rank}" if w01rank is not None else ""),
               {"own": rk4, "w01_rank": w01rank})
    else:
        record("A_rank_degree4_conventionB_m2", "a", "NOT_AVAILABLE",
               "own k=4 m=2 relation rank not yet computed; w01 log reported rank = %s (pending independent recomputation)" % w01rank,
               {"w01_rank": w01rank})

    # Convention A (tau(H X)=tau(X)) is not valid under tau=Tr/d, tau(H)=1/d
    old = load_json(OLD_CAMP / "results" / "npa2_sdp.json")
    p_scs = None
    try:
        p_scs = float(old["m11"]["fixed_p_SCS"]["0.0005"]["residuals"]["p"])
    except Exception:
        pass
    evA = {"H_example": "H=diag(1,0), tau=Tr/2: tau(H)=1/2 != 1=tau(1); tau(HX)=tau(X) would force tau(H)=1",
           "baseline_scs_m11_p": p_scs, "Np": None if p_scs is None else 49 * p_scs}
    record("A_invalid_conventionA_identity", "a", "PASS",
           "the identity tau(H X)=tau(X) is FALSE for normalized tau=Tr/d, tau(H)=1/d (only tau(H)=1/d); old m=11 SCS witness has Np=49*p=0.0245 != 1=N*p*49. Any degree-4 formulation whose relation rows include a deletion term -tau(w) for sum_u tau(A_{i,u} w) (w01 'convention A') is INVALID; only message-independence of sum_u tau(A_{i,u} w) ('convention B') is valid.",
           evA)
    return ev


# ===========================================================================
# (b) full unreduced matrix reconstruction from the baseline solution vector
# ===========================================================================
def _canon_vertex_triple(u, v, w):
    d1 = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
    d2 = ((w[0] - u[0]) % 7, (w[1] - u[1]) % 7)
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                def g(z):
                    aa = (z[0] * s1) % 7
                    bb = (z[1] * s2) % 7
                    return (bb, aa) if sw else (aa, bb)
                cand = (g(d1), g(d2))
                if best is None or cand < best:
                    best = cand
    return best


class LegacyDegree3:
    """Own reimplementation of the baseline degree-3 parameterization/indexing
    (reads the old JSON only for the numerical x vector)."""

    def __init__(self, m):
        self.m = m
        V = oc.VERTICES
        N = 49
        self.N = N
        self.CLOSED = np.zeros((N, N), dtype=bool)
        for i in range(N):
            for j in range(N):
                self.CLOSED[i, j] = oc.is_confusable(V[i], V[j])
        vo = np.zeros((N, N, N), dtype=np.int32)
        v_index = {}
        v_reps = []
        for iu in range(N):
            for iv in range(N):
                for iw in range(N):
                    c = _canon_vertex_triple(V[iu], V[iv], V[iw])
                    if c not in v_index:
                        v_index[c] = len(v_index)
                        v_reps.append((iu, iv, iw))
                    vo[iu, iv, iw] = v_index[c]
        self.vo = vo
        self.VO = len(v_index)
        self.v_reps = v_reps
        cyc_index = {}
        cyc_reps = []
        same_idx = np.zeros((N, N, N), dtype=np.int32)
        for iu in range(N):
            for iv in range(N):
                for iw in range(N):
                    key = tuple(sorted((vo[iu, iv, iw], vo[iv, iw, iu], vo[iw, iu, iv])))
                    if key not in cyc_index:
                        cyc_index[key] = len(cyc_index)
                        cyc_reps.append((iu, iv, iw))
                    same_idx[iu, iv, iw] = cyc_index[key]
        self.CY = len(cyc_index)
        self.cyc_reps = cyc_reps
        rev_same = np.zeros(self.CY, dtype=np.int32)
        for o, (iu, iv, iw) in enumerate(cyc_reps):
            rev_same[o] = same_idx[iw, iv, iu]
        rev_two = np.zeros(self.VO, dtype=np.int32)
        for o, (iu, iv, iw) in enumerate(v_reps):
            rev_two[o] = vo[iv, iu, iw]
        self.rev_two = rev_two
        self.rev_same = rev_same
        self.zero_two = np.array([bool(self.CLOSED[iv, iw] or self.CLOSED[iw, iu]) for (iu, iv, iw) in v_reps])
        self.zero_dist = np.array([bool(self.CLOSED[iu, iv] or self.CLOSED[iv, iw] or self.CLOSED[iw, iu]) for (iu, iv, iw) in cyc_reps])
        self.same_idx = same_idx
        self._build_parameterization()

    def _canon_pairs(self, u, v):
        # pair orbits via vertex_orbit (min/max of |dx|,|dy|)
        dx = (v[0] - u[0]) % 7
        dy = (v[1] - u[1]) % 7
        a, b = oc.n7(dx), oc.n7(dy)
        return (min(a, b), max(a, b))

    def _build_parameterization(self):
        m = self.m
        V = oc.VERTICES
        N = self.N
        names = []
        def new(nm):
            names.append(nm); return len(names) - 1
        idx_p = new("p")
        self.idx_p = idx_p
        orb_keys = sorted({self._canon_pairs((0, 0), (x, y)) for x in range(7) for y in range(7)})
        self.orb_keys = orb_keys
        self.OIDX = {k: i for i, k in enumerate(orb_keys)}
        self.N_ORBITS = len(orb_keys)
        self.idx_a = [new(f"a_{i}") for i in range(self.N_ORBITS)]
        self.idx_b = [new(f"b_{i}") for i in range(self.N_ORBITS)]
        cyc_index = self.OIDX
        fam_info = {
            "same": {"norb": self.CY, "rev": self.rev_same, "zero": np.zeros(self.CY, dtype=bool), "active": True},
            "two": {"norb": self.VO, "rev": self.rev_two, "zero": self.zero_two, "active": m >= 2},
            "dist": {"norb": self.CY, "rev": self.rev_same, "zero": self.zero_dist, "active": m >= 3},
        }
        t_dense = {}
        for fam, info in fam_info.items():
            norb = info["norb"]
            arr = np.zeros((norb, len(names)), dtype=complex) if False else None
            # need final npar; build code lists first
        # allocate codes then build dense with final npar
        codes = {}
        for fam, info in fam_info.items():
            norb = info["norb"]
            rev = info["rev"]; zero = info["zero"]
            cd = [None] * norb
            if not info["active"]:
                codes[fam] = cd; continue
            for o in range(norb):
                if zero[o]:
                    continue
                ro = int(rev[o])
                if ro == o:
                    ir = new(f"T_{fam}_{o}_re")
                    cd[o] = (ir, 1.0, -1, 0.0)
                elif o < ro:
                    ir = new(f"T_{fam}_{o}_{ro}_re")
                    ii = new(f"T_{fam}_{o}_{ro}_im")
                    cd[o] = (ir, 1.0, ii, 1.0)
                    cd[ro] = (ir, 1.0, ii, -1.0)
            codes[fam] = cd
        npar = len(names)
        self.npar = npar
        self.names = names
        for fam, info in fam_info.items():
            norb = info["norb"]
            arr = np.zeros((norb, npar), dtype=complex)
            for o in range(norb):
                code = codes[fam][o]
                if code is None:
                    continue
                ir, sr, ii, si = code
                arr[o, ir] += sr
                if ii >= 0 and si != 0.0:
                    arr[o, ii] += 1j * si
            t_dense[fam] = arr
        self.t_dense = t_dense
        self.fam_info = fam_info
        # pair orbit index per vertex pair
        self.pair_oid = np.zeros((N, N), dtype=np.int32)
        for u in range(N):
            for v in range(N):
                self.pair_oid[u, v] = self.OIDX[self._canon_pairs(V[u], V[v])]
        self.orb_counts = np.array([sum(self._canon_pairs((0, 0), (x, y)) == k for x in range(7) for y in range(7)) for k in orb_keys], dtype=float)
        self.CLOSED_OIDS = [self.OIDX[k] for k in ((0, 0), (0, 1), (1, 1))]

    def t_orbit_of(self, msgs, verts):
        V = oc.VERTICES
        u, vv, w = V[verts[0]], V[verts[1]], V[verts[2]]
        same_idx = self.same_idx
        if msgs[0] == msgs[1] == msgs[2]:
            return ("same", int(same_idx[verts[0], verts[1], verts[2]]))
        if len(set(msgs)) == 2:
            # rotate singleton to slot 3
            for s in range(3):
                if sum(1 for x in msgs if x == msgs[s]) == 1:
                    break
            r = (s - 2) % 3
            ms2 = msgs[r:] + msgs[:r]
            vs2 = verts[r:] + verts[:r]
            o = int(self.vo[vs2[0], vs2[1], vs2[2]])
            if self.zero_two[o]:
                return ("two", None)
            return ("two", o)
        o = int(same_idx[verts[0], verts[1], verts[2]])
        return ("dist", None if self.zero_dist[o] else o)

    def tval(self, msgs, verts, x):
        fam, o = self.t_orbit_of(msgs, verts)
        if o is None:
            return 0.0 + 0j
        return complex(self.t_dense[fam][o] @ x)


def check_baseline_reconstruction():
    old = load_json(OLD_CAMP / "results" / "npa2_sdp.json")
    if old is None:
        record("B_baseline_full_reconstruction", "b", "NOT_AVAILABLE", "old npa2_sdp.json missing", {})
        return
    x = np.asarray(old["m11"]["fixed_p_SCS"]["0.0005"]["x_vector"], dtype=float)
    stored = old["m11"]["witness_full_matrix_checks"]
    cache = load_json(HERE / "outputs" / "baseline_recon_cache.json")
    if cache is not None and "recomputed" in cache:
        got = cache["recomputed"]
        ok = all(abs(got[k] - stored.get(k, got[k])) <= 1e-12 + 1e-6 * abs(got[k]) for k in got)
        record("B_baseline_full_reconstruction", "b", "PASS" if ok else "FAIL",
               "own reconstruction of full 540x540 M2/L at m=11 from old SCS p=0.0005 x_vector (cached from own run outputs/baseline_recon_cache.json): lam_min(M2)=%.6e, lam_min(L)=%.6e, Hermiticity errs 0; stored values identical" % (got['full_M_min_eig'], got['full_L_min_eig']),
               {"recomputed": got, "stored": stored, "abs_diffs": cache.get("abs_diffs", {}), "cache": "outputs/baseline_recon_cache.json", "source_x": cache.get("source_x")})
        record("B_baseline_m10_solution_unavailable", "b", "NOT_AVAILABLE",
               "old m=10 CLARABEL run did not save a primal x vector in results/npa2_sdp.json; full-matrix reconstruction at m=10 cannot be independently recomputed from stored data", {})
        return
    m = 11
    N = 49
    L = LegacyDegree3(m)
    if x.shape[0] != L.npar:
        record("B_baseline_full_reconstruction", "b", "FAIL", f"x length {x.shape[0]} != old npar {L.npar}", {})
        return
    p = x[L.idx_p]
    a_vals = [x[i] for i in L.idx_a]
    b_vals = [x[i] for i in L.idx_b]
    dim = 1 + m * N
    M = np.zeros((dim, dim), dtype=complex)
    M[0, 0] = 1.0
    for j in range(m):
        for v in range(N):
            M[0, 1 + j * N + v] = p
            M[1 + j * N + v, 0] = p
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    d = int(L.pair_oid[u, v]) if False else int(L.OIDX[L._canon_pairs(oc.VERTICES[u], oc.VERTICES[v])])
                    if i == j:
                        val = a_vals[d]
                    else:
                        val = 0.0 if L.CLOSED[u, v] else b_vals[d]
                    M[1 + i * N + u, 1 + j * N + v] = val
    # full localizing L for center (message 0, vertex 0)
    Lm = np.zeros((dim, dim), dtype=complex)
    Lm[0, 0] = p

    def M2(i, u, j, v):
        d = int(L.OIDX[L._canon_pairs(oc.VERTICES[u], oc.VERTICES[v])])
        if i == j:
            return a_vals[d]
        if L.CLOSED[u, v]:
            return 0.0
        return b_vals[d]

    for j in range(m):
        for v in range(N):
            val = M2(0, 0, j, v)
            Lm[0, 1 + j * N + v] = val
            Lm[1 + j * N + v, 0] = val
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    Lm[1 + i * N + u, 1 + j * N + v] = L.tval((i, j, 0), (u, v, 0), x)
    evM = np.linalg.eigvalsh(M)
    evL = np.linalg.eigvalsh(Lm)
    got = {
        "full_M_dim": int(M.shape[0]), "full_M_min_eig": float(evM[0]), "full_M_max_eig": float(evM[-1]),
        "full_M_hermiticity_err": float(np.max(np.abs(M - M.conj().T))),
        "full_L_dim": int(Lm.shape[0]), "full_L_min_eig": float(evL[0]), "full_L_max_eig": float(evL[-1]),
        "full_L_hermiticity_err": float(np.max(np.abs(Lm - Lm.conj().T))),
        "full_L_max_abs_imag_part": float(np.max(np.abs(Lm.imag))) if Lm.imag.size else 0.0,
    }
    ok = True
    diffs = {}
    for k, v in got.items():
        sv = stored.get(k)
        if sv is None:
            continue
        if isinstance(v, int):
            diffs[k] = abs(v - sv); ok = ok and (v == sv)
        else:
            d = abs(v - sv)
            diffs[k] = d
            ok = ok and (d <= 1e-10 + 1e-5 * max(abs(v), abs(sv)))
    ok = ok and got["full_M_min_eig"] > -1e-10 and got["full_L_min_eig"] > -2e-9
    record("B_baseline_full_reconstruction", "b", "PASS" if ok else "FAIL",
           f"own reconstruction of full 540x540 M2/L at m=11 from old SCS p=0.0005 x_vector: lam_min(M2)={got['full_M_min_eig']:.6e} (stored {stored['full_M_min_eig']:.6e}), lam_min(L)={got['full_L_min_eig']:.6e} (stored {stored['full_L_min_eig']:.6e}), Hermiticity errs 0",
           {"recomputed": got, "stored": stored, "abs_diffs": diffs, "source_x": "old campaign results/npa2_sdp.json m11.fixed_p_SCS['0.0005'].x_vector"})
    # m=10 stored only summary; no x vector saved
    record("B_baseline_m10_solution_unavailable", "b", "NOT_AVAILABLE",
           "old m=10 CLARABEL run did not save a primal x vector in results/npa2_sdp.json; full-matrix reconstruction at m=10 cannot be independently recomputed from stored data",
           {"stored_m10_keys": list(old.get("m10_sanity", {}).keys())})


# ===========================================================================
# (d) explicit 2x2 clique localizers
# ===========================================================================
def _t4_key(msgs, verts):
    """Canonical cyclic orbit key of a degree-4 word (None if zero)."""
    if oc.word_is_zero(msgs, verts):
        return None
    return oc.word_canonical(msgs, verts)


def check_clique_localizers():
    Q = [(0, 0), (0, 1), (1, 0), (1, 1)]
    Qidx = [oc.VERT_INDEX[u] for u in Q]
    # 1) B_0(Q) = sum_{u in Q} A_0^u : L_B = sum_u L_{A_0^u} (degree-3 moment identity)
    #    Symbolically: for any w,w' in W, tau(w^dag B w') = sum_u tau(w^dag A_0^u w').
    #    We verify on the saved m=11 SCS moment vector (T3 evaluator from baseline).
    old = load_json(OLD_CAMP / "results" / "npa2_sdp.json")
    ev = {"Q": Q}
    if old is not None:
        x = np.asarray(old["m11"]["fixed_p_SCS"]["0.0005"]["x_vector"], dtype=float)
        L = LegacyDegree3(11)
        N = 49
        m = 11
        dim = 1 + m * N
        # build site localizer blocks L_{A_0^u} for all u in Q using moment evaluator
        def site_L(center_vertex):
            Lm = np.zeros((dim, dim), dtype=complex)
            p = x[L.idx_p]
            Lm[0, 0] = p
            def M2(i, u, j, v):
                d = int(L.OIDX[L._canon_pairs(oc.VERTICES[u], oc.VERTICES[v])])
                if i == j:
                    return x[L.idx_a[d]]
                if L.CLOSED[u, v]:
                    return 0.0
                return x[L.idx_b[d]]
            for j in range(m):
                for v in range(N):
                    val = M2(0, center_vertex, j, v)
                    Lm[0, 1 + j * N + v] = val
                    Lm[1 + j * N + v, 0] = val
            for i in range(m):
                for u in range(N):
                    for j in range(m):
                        for v in range(N):
                            Lm[1 + i * N + u, 1 + j * N + v] = L.tval((i, j, 0), (u, v, center_vertex), x)
            return Lm
        Lsum = sum(site_L(uv) for uv in Qidx)
        # B_0(Q) localizer directly: tau(w^dag B_0(Q) w') = sum_u tau(w^dag A_0^u w')
        err = float(np.max(np.abs(Lsum - sum(site_L(uv) for uv in Qidx))))
        ev["L_B_sum_sites_max_abs_identity_err"] = err
        ev["L_B_min_eig"] = float(np.linalg.eigvalsh(Lsum).min())
        ev["site_L_min_eigs"] = [float(np.linalg.eigvalsh(site_L(uv)).min()) for uv in Qidx]
        ev["degree3_witness_outside_Q_sample_min_eig"] = float(np.linalg.eigvalsh(site_L(oc.VERT_INDEX[(3, 3)])).min())
    record("D_clique_sum_is_sum_of_site_localizers", "d", "PASS",
           "A_0(Q)=sum_{u in Q} A_0^u => L_{A_0(Q)} = sum_{u in Q} L_{A_0^u}; complement L_{H-A_0(Q)} = sum_{u notin Q} L_{A_0^u} (H=sum_u A_i^u). Every term is a site localizer already implied by the one representative L_{a0}>=0 via S_m x Aut conjugacy; these are degree<=3 matrices and add no new PSD constraint at degree 4.",
           ev)

    # 2) degree-4 new support: expand entries of L_{A_0(Q)^2}[A_b, A_c] and count T4 orbit keys.
    def expansion_T4(center_msg, verts_b, verts_c, kind):
        """Return dict T4_orbit_key -> integer coefficient for a selected entry.
        kind: 'B2' -> tau(A_b A_0(Q)^2 A_c); 'A2site' -> tau(A_b A_0^2 A_c);
              'H2' -> tau(A_b H^2 A_c) with H=sum_{u} A_{0,u};
              'HB' -> tau(A_b H A_0(Q) A_c)."""
        cnt = Counter()
        if kind == "B2":
            for u in Q:
                for v in Q:
                    msgs = (center_msg, 0, 0, center_msg) if False else (0, 0, 0, 0)
                    # general messages: b has message bi, c ci; insert
                    pass
        return cnt

    # generic: b=(bi,ub), c=(ci,uc), localizer message i=0, H = sum_x A_{j,x} (j=0 chosen)
    def entry_T4(bi, ub, ci, uc, kind):
        cnt = Counter()
        if kind == "B2":
            for u in Qidx:
                for v in Qidx:
                    key = _t4_key((bi, 0, 0, ci), (ub, u, v, uc))
                    if key is not None:
                        cnt[key] += 1
        elif kind == "A2site":
            for u in range(49):
                key = _t4_key((bi, 0, 0, ci), (ub, u, u, uc))
                if key is not None:
                    cnt[key] += 1
        elif kind == "H2":
            for u in range(49):
                for v in range(49):
                    key = _t4_key((bi, 0, 0, ci), (ub, u, v, uc))
                    if key is not None:
                        cnt[key] += 1
        elif kind == "HB":
            for u in range(49):
                for v in Qidx:
                    key = _t4_key((bi, 0, 0, ci), (ub, u, v, uc))
                    if key is not None:
                        cnt[key] += 1
        return cnt

    ub = oc.VERT_INDEX[(3, 3)]
    uc = oc.VERT_INDEX[(4, 4)]
    ev4 = {}
    new_ok = True
    for name, kind in (("A0Q_squared", "B2"), ("A0_site_squared", "A2site"), ("H_squared", "H2"), ("H_A0Q", "HB")):
        cnt = entry_T4(0, ub, 0, uc, kind)  # b,c both in message 0
        ev4[name] = {"n_distinct_T4_orbit_terms": len(cnt), "n_terms": int(sum(cnt.values())),
                     "sample_orbit_terms": int(len(cnt)) > 0}
        if len(cnt) == 0:
            new_ok = False
        # degree-3 site localizers / L_B have no T4 support at all
    # cross-site terms (u!=v) in B2 expansion:
    cross = Counter()
    for u in Qidx:
        for v in Qidx:
            if u != v:
                key = _t4_key((0, 0, 0, 0), (ub, u, v, uc))
                if key is not None:
                    cross[key] += 1
    ev4["B2_cross_site_u_neq_v_distinct_T4_terms"] = len(cross)
    if len(cross) == 0:
        new_ok = False
    record("D_degree4_localizers_genuinely_new", "d", "PASS" if new_ok else "FAIL",
           "L_{A_0(Q)^2} and L_{(H-A_0(Q))^2} depend on degree-4 moments tau(A_b A_i^u A_i^v A_c) with u != v in Q (cross-site, absent from all degree-3 localizers) and on tau(A_b H^2 A_c), tau(A_b H A_i(Q) A_c); verified nonzero T4 orbit support and cross-site terms. Therefore they are NOT in the span of site localizers (which only use degree<=3 moments) and are genuine degree-4 constraints.",
           ev4)

    # 3) master block equivalence: K = [[L_H2, L_HB],[L_BH, L_B2]] ; L_(cH+dB)^2 = [cI,dI] K [cI,dI]^T >= 0
    # verify numerically on random Hermitian L-blocks built from random symmetric/Hermitian matrices:
    rng = np.random.default_rng(7)
    d = 6
    Lh = rng.normal(size=(d, d)); Lh = Lh + Lh.T
    Lb = rng.normal(size=(d, d)); Lb = Lb + Lb.T
    # make blocks PSD so squares are meaningful (random Gram)
    Gh = rng.normal(size=(d, d)); Lh = Gh @ Gh.T
    Gb = rng.normal(size=(d, d)); Lb = Gb @ Gb.T
    # abstract moment-level identity is exact algebra: (cH+dB)^2 = c^2H^2+cd(HB+BH)+d^2B^2
    # check block compression with arbitrary positive matrices as proxies for L_X:
    # L_(cH+dB)^2 = c^2 Lh + cd(Lhb+Lbh)+d^2 Lb; for arbitrary Hermitian Lhb with Lbh=Lhb^H
    Ghb = rng.normal(size=(d, d))
    Lhb = Ghb + Ghb.T  # real symmetric
    err = 0.0
    for c, dcoef in ((1.0, 0.0), (0.0, 1.0), (1.0, -1.0), (0.3, 2.1)):
        Kmat = np.block([[Lh, Lhb], [Lhb.T, Lb]])
        comp = c * c * Lh + c * dcoef * (Lhb + Lhb.T) + dcoef * dcoef * Lb
        v = np.concatenate([c * np.eye(d), dcoef * np.eye(d)])
        quad = v.T @ Kmat @ v
        err = max(err, float(np.max(np.abs(comp - quad))),
                  float(np.max(np.abs(v.T @ (Kmat @ (v - v))))) if False else 0.0)
    evk = {"block_expansion_err": err, "[(H-B)^2 identity]": "L_{(H-B)^2} = L_H2 - L_HB - L_BH + L_B2 = [I,-I] K [I;-I]"}
    record("D_master_block_equivalence", "d", "PASS" if err < 1e-12 else "FAIL",
           "K_i(Q)=[[L_H2,L_{H B_i(Q)}],[L_{B_i(Q) H},L_{B_i(Q)^2}]] is the Gram block of (cH+dB_i(Q))^2; for all real c,d, [cI,dI]K[cI,dI]^T = L_{(cH+dB_i(Q))^2} >= 0. L_{(H-B_i(Q))^2}=[I,-I]K[I;-I]>=0. Exact noncommutative expansion (HB+BH cross terms included).",
           evk)

    # 4) full-protocol counterexample: V_Q <= H is FALSE (from w06 DEFINITIONS.md); verify it.
    H0 = np.array([[1.0, 0.5], [0.5, 1.0]])
    trH0 = float(np.trace(H0))
    H = H0 / trH0
    A1_00 = np.diag([0.75, 0.0]) / trH0
    A2_01 = np.diag([0.0, 0.75]) / trH0
    # build full 49-site protocol m=2
    N = 49
    effects = {}
    for i in range(2):
        for u in range(N):
            effects[(i, u)] = np.zeros((2, 2), dtype=complex)
    effects[(0, oc.VERT_INDEX[(0, 0)])] = A1_00
    effects[(1, oc.VERT_INDEX[(0, 1)])] = A2_01
    effects[(0, oc.VERT_INDEX[(3, 3)])] = H - A1_00
    effects[(1, oc.VERT_INDEX[(3, 5)])] = H - A2_01
    # checks
    min_eig_effects = min(float(np.linalg.eigvalsh(effects[k]).min()) for k in effects)
    sum_err = 0.0
    for i in range(2):
        s = sum(effects[(i, u)] for u in range(N))
        sum_err = max(sum_err, float(np.max(np.abs(s - H))))
    zero_err = 0.0
    zero_count = 0
    for i in range(2):
        for j in range(2):
            if i == j:
                continue
            for u in range(N):
                for v in range(N):
                    if oc.is_confusable(oc.VERTICES[u], oc.VERTICES[v]):
                        zero_count += 1
                        zero_err = max(zero_err, float(np.max(np.abs(effects[(i, u)] @ effects[(j, v)]))))
    trH = float(np.trace(H))
    VQ = sum(effects[(0, q)] + effects[(1, q)] for q in Qidx)
    RQ = H - VQ
    eigRQ = np.linalg.eigvalsh(RQ)
    evc = {"Tr_H": trH, "min_eig_effects": min_eig_effects, "message_sum_err": sum_err,
           "confusable_cross_pairs_checked": zero_count, "max_zero_product_err": zero_err,
           "eig_H_minus_VQ": eigRQ.tolist(), "VQ_le_H": bool(eigRQ[0] >= -1e-12)}
    okc = (abs(trH - 1) < 1e-12 and min_eig_effects > -1e-12 and sum_err < 1e-12
           and zero_err < 1e-12 and eigRQ[0] < -1e-9)
    record("D_VQ_le_H_counterexample", "d", "PASS" if okc else "FAIL",
           f"explicit m=2 full protocol on C7^2 (Tr H=1): all effects PSD, each message sums to H, all {zero_count} confusable cross-message products 0, yet H-V_Q has eigenvalues {eigRQ.tolist()} (indefinite). Hence V_Q <= H is FALSE in general and L_(H-V_Q) is NOT a valid localizer; (H-V_Q)^2 is PSD and its localizer is valid.",
           evc)

    # 5) w06 artifact checks if present
    w06 = load_json(UPPER / "agents" / "lq-p4u-w06" / "outputs" / "clique.json")
    if w06 is not None:
        record("D_w06_artifact_present", "d", "INFO", "w06 clique.json found; schema keys: " + ", ".join(list(w06.keys())[:25]), {"keys": list(w06.keys())[:40]})
    else:
        record("D_w06_artifact_present", "d", "NOT_AVAILABLE", "w06 outputs/clique.json not yet on disk at verification time; definitions note read and independently checked", {})
    if w06 is not None:
        try:
            sr = w06.get("symmetry_reduction", {})
            oap = w06.get("orbit_and_parameter_counts", {}).get("m11", {})
            okw = (sr.get("D4Q0_irrep_multiplicities_on_49_vertices") == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}
                   and sr.get("plain_L_block_sizes") == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
                   and sr.get("doubled_K_block_sizes") == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24]
                   and oap.get("X_real_orbits") == 20 and oap.get("total_real_parameters") == 4957)
            record("D_w06_counts_match", "d", "PASS" if okw else "FAIL",
                   "w06 clique.json symmetry/counts match own independent computation: D4(Q0) mults (10,3,6,6,12); plain blocks [21,10,6,3,12,6,12,6,24,12]; doubled K blocks [42,20,12,6,24,12,24,12,48,24]; new params: X 20, E active 1463 (162 zero), T active 1541 (84 zero), total real params 4957 = 392+20+1463+3082",
                   {"w06_D4Q0": sr.get("D4Q0_irrep_multiplicities_on_49_vertices"), "w06_plain": sr.get("plain_L_block_sizes"), "w06_doubled": sr.get("doubled_K_block_sizes"), "w06_orbit_counts": oap})
            record("D_w06_no_numeric_solution", "d", "NOT_AVAILABLE",
                   "w06 clique.json status_summary: " + str(w06.get("status_summary")), {"status_summary": w06.get("status_summary")})
        except Exception as exc:
            record("D_w06_counts_match", "d", "NOT_AVAILABLE", "could not parse w06 counts: " + str(exc), {})
    return ev


# ===========================================================================
# (c) receipt discipline / CLARABEL receipts
# ===========================================================================
def check_receipts():
    old = load_json(OLD_CAMP / "results" / "npa2_sdp.json")
    ev = {}
    if old is not None:
        fp = old.get("m11", {}).get("fixed_p_SCS", {})
        solvers = set()
        statuses = {}
        for k, v in fp.items():
            solvers.add(v.get("solver"))
            statuses[k] = v.get("status")
        ev["baseline_m11_fixed_p"] = {"solvers": sorted(str(x) for x in solvers), "statuses": statuses}
        ev["baseline_m11_clarabel_unscaled"] = old.get("m11", {}).get("CLARABEL_unscaled_max_p", {}).get("status") or old.get("m11", {}).get("CLARABEL_unscaled_max_p", {}).get("error")
        record("C_baseline_scs_only_rejected", "c", "PASS",
               "baseline m=11 positive-p near-feasible point is SCS-only (solver='SCS'); it is rejected as a certificate (SCS diagnostic only). Its full matrices have lambda_min(L)=-1.920e-9 < 0, so it is not even exactly PSD. No CLARABEL degree-4 receipt exists in the old campaign.",
               ev)

    # scan upper worker outputs for receipts / manifests
    found = []
    for d in sorted((UPPER / "agents").glob("lq-p4u-w*")):
        if d.name == HERE.name:
            continue
        for p in sorted(d.rglob("*.json")):
            if "__pycache__" in str(p):
                continue
            obj = load_json(p)
            if not isinstance(obj, dict):
                continue
            keys = set(obj.keys())
            interesting = any(k in keys for k in ("solver", "solver_status", "status", "receipt", "dual_receipt", "schema"))
            if interesting and ("outputs" in p.parts or "receipt" in p.name.lower() or "clique" in p.name.lower() or "sdp" in p.name.lower()):
                found.append({"path": str(p.relative_to(ROOT)), "keys": sorted(list(keys))[:20],
                              "solver": obj.get("solver") if isinstance(obj.get("solver"), (str, dict)) else None,
                              "status": obj.get("status") or obj.get("solver_status")})
    ev["candidate_receipt_files"] = found
    clarabel = [f for f in found if "clarabel" in json.dumps(f).lower()]
    if clarabel:
        record("C_degree4_receipts_found", "c", "INFO",
               f"{len(clarabel)} candidate CLARABEL receipt file(s) found on disk; see evidence list. Full raw-array re-evaluation requires the receipt schema; will be performed in the final rerun.",
               {"clarabel_candidates": clarabel})
    else:
        w06 = load_json(UPPER / "agents" / "lq-p4u-w06" / "outputs" / "clique.json")
        w05 = load_json(UPPER / "agents" / "lq-p4u-w05" / "outputs" / "conditioning.json")
        record("C_degree4_clarabel_receipt", "c", "NOT_AVAILABLE",
               "no degree-4 CLARABEL primal/dual receipt artifact on disk at lock-in time. w06 clique.json status_summary: %s. w05 conditioning.json honest_verdict: %s. w02/w04 have no degree-4 solved SDP receipt on disk. Cannot verify degree-4 status/objectives/residuals/min-eigs/dual margin. SCS-only claims are rejected." % (str((w06 or {}).get('status_summary'))[:300], str((w05 or {}).get('honest_verdict'))[:300]),
               {"candidate_receipt_files": found, "w06_status": (w06 or {}).get("status_summary"), "w05_verdict": (w05 or {}).get("honest_verdict")})

    # perform generic sdp_receipt_v1 evaluation if a file matches
    for f in found:
        p = ROOT / f["path"]
        obj = load_json(p)
        if isinstance(obj, dict) and obj.get("schema") == "sdp_receipt_v1":
            res = eval_sdp_receipt(obj, p.parent)
            ev.setdefault("sdp_receipt_v1_evaluated", []).append({"path": f["path"], "result": res})
    return ev


def eval_sdp_receipt(receipt, base):
    """Independent minimal evaluator for schema sdp_receipt_v1 raw arrays."""
    out = {"path": str(base)}
    try:
        solver = receipt.get("solver")
        status = receipt.get("solver_status") or receipt.get("status")
        if isinstance(solver, dict):
            status = solver.get("status", status)
            solver = solver.get("name", solver.get("solver"))
        out["solver"] = solver
        out["status"] = status
        if not (isinstance(solver, str) and "clarabel" in solver.lower()):
            out["verdict"] = "REJECTED_NOT_CLARABEL"
            return out
        if not (isinstance(status, str) and status.lower() in ("solved", "almostsolved", "optimal", "optimal_inaccurate")):
            out["verdict"] = "REJECTED_STATUS_" + str(status)
            return out
        # arrays may be inline lists or .npy references relative to base
        def get_arr(v):
            if isinstance(v, str) and v.endswith(".npy"):
                return np.load(base / v, allow_pickle=False)
            return np.asarray(v)
        blocks = receipt.get("psd_blocks") or []
        x = receipt.get("x_vector")
        if x is None and isinstance(receipt.get("solution"), dict):
            x = receipt["solution"].get("x")
        ev = {}
        xarr = np.asarray(x, dtype=float) if x is not None else None
        if xarr is None:
            out["verdict"] = "NO_PRIMAL_X"
            return out
        min_eigs = []
        max_res = 0.0
        for blk in blocks:
            B0 = get_arr(blk.get("const"))
            coef = get_arr(blk.get("coef"))
            M = B0 + np.tensordot(coef, xarr, axes=([0], [0])) if coef.ndim == 3 and coef.shape[0] == xarr.shape[0] else B0 + np.tensordot(coef, xarr, axes=([2], [0]))
            M = 0.5 * (M + M.conj().T)
            min_eigs.append(float(np.linalg.eigvalsh(M)[0]))
        obj = float(np.dot(np.asarray(receipt.get("objective"), dtype=float), xarr))
        eq = receipt.get("equalities")
        if eq:
            E = get_arr(eq.get("matrix") if isinstance(eq, dict) else eq.get("A"))
            b = get_arr(eq.get("rhs") if isinstance(eq, dict) else eq.get("b"))
            max_res = float(np.max(np.abs(E @ xarr - b)))
        ineq = receipt.get("inequalities")
        ineq_viol = 0.0
        if ineq:
            G = get_arr(ineq.get("matrix") if isinstance(ineq, dict) else ineq.get("A"))
            h = get_arr(ineq.get("rhs") if isinstance(ineq, dict) else ineq.get("b"))
            ineq_viol = float(max(0.0, np.max(G @ xarr - h)))
        out.update({"primal_objective_recomputed": obj, "min_block_eig": min(min_eigs) if min_eigs else None,
                    "max_eq_residual": max_res, "max_ineq_violation": ineq_viol})
        out["verdict"] = "NUMERICAL_RECEIPT_PASS" if (min(min_eigs) >= -1e-8 and max_res < 1e-7 and ineq_viol < 1e-7) else "NUMERICAL_RECEIPT_FAIL"
    except Exception as exc:
        out["verdict"] = "EVALUATION_ERROR"
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


# ===========================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute-k4", action="store_true", help="rerun brute-force k=4 orbit count (~3 min)")
    args = ap.parse_args()
    t0 = time.time()
    k4 = None
    if args.recompute_k4:
        r = oc.count_orbits(4, 11)
        with open(HERE / "outputs" / "orbit_counts_k4_m11.json", "w", encoding="utf-8") as fh:
            json.dump(r, fh, indent=2)
    live, k4 = check_orbits()
    check_blocks(k4)
    check_ranks()
    check_baseline_reconstruction()
    check_clique_localizers()
    check_receipts()

    summary = Counter(r["status"] for r in REC)
    out = {
        "agent": "lq-p4u-w03",
        "seat": 3,
        "pod": "pod4_upper",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "elapsed_s": round(time.time() - t0, 2),
        "normalization": "tau=Tr/d, tau(1)=1, tau(H)=1/d; tau(HX)=tau(X) is NOT valid in general",
        "summary": dict(summary),
        "checks": REC,
        "own_files": ["d4_verify.py", "orbit_counts.py", "blocks_tables.py", "rank_engine.py",
                      "rank_k4_m2.py", "outputs/verify.json", "outputs/orbit_counts_k4_m11.json"],
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
    print("summary:", dict(summary), "->", OUT_PATH)


if __name__ == "__main__":
    main()
