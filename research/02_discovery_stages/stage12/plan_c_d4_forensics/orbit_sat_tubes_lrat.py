#!/usr/bin/env python3
"""
Orbit-anchored CaDiCaL SAT + LRAT verifier with:
1. Exact compact binary-tree totalizers (clamped two-sided).
2. Exact 364-entry Aut(C_7^2) 21-window dictionary `ac49_valid_loc` on B_0.
3. Exact 8-cube indicator + totalizer encoding of ALL 1,372 tubes (<= 3).
4. Exact 4-square indicator + totalizer encoding of ALL 294 slabs (<= 10).
5. Verification of UNSAT proofs via `verify_lrat.py` logic.
"""

import os
import subprocess
import sys
import time
from itertools import combinations, product

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def idx3(z, r, c):
    return (z * 7 + r) * 7 + c


def build_aut2_luts():
    luts = []
    for sr in (1, 6):
        for tr in range(7):
            for sc in (1, 6):
                for tc in range(7):
                    for sw in (0, 1):
                        mp = [0] * 49
                        for v in range(49):
                            r, c = v // 7, v % 7
                            r1, c1 = (sr * r + tr) % 7, (sc * c + tc) % 7
                            if sw:
                                r1, c1 = c1, r1
                            mp[v] = r1 * 7 + c1
                        luts.append(mp)
    return luts


AUT2_LUTS = build_aut2_luts()


def apply2(gi, m):
    lut = AUT2_LUTS[gi]
    out = 0
    tmp = m
    while tmp:
        lsb = tmp & -tmp
        v = lsb.bit_length() - 1
        out |= 1 << lut[v]
        tmp ^= lsb
    return out


def load_33_orbits_and_dict():
    orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid, stab, sz = int(parts[0]), int(parts[1]), int(parts[2])
            s = [int(parts[3 + z], 16) for z in range(7)]
            pts = []
            for z in range(7):
                for v in range(49):
                    if (s[z] >> v) & 1:
                        pts.append(z * 49 + v)
            assert len(pts) == 33
            orbs.append((oid, stab, sz, s, pts))
    assert len(orbs) == 1016

    dict_canon = {}
    for oid, stab, sz, s, pts in orbs:
        for ax in range(3):
            sl = [0] * 7
            for v in pts:
                c = (v // 49, (v % 49) // 7, v % 7)
                sl[c[ax]] |= 1 << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3])
            for t in range(7):
                A, B = sl[t], sl[(t + 1) % 7]
                U = A | B
                U_best = min(apply2(gi, U) for gi in range(392))
                vec = dict_canon.setdefault(U_best, set())
                for gi in range(392):
                    if apply2(gi, U) == U_best:
                        vec.add(apply2(gi, A))
                        vec.add(apply2(gi, B))

    canon_u_list = sorted(dict_canon.keys())
    assert len(canon_u_list) == 364
    canon_u_id = {u: i for i, u in enumerate(canon_u_list)}
    ac49_valid_loc = []
    canon_u_bits = []
    for u in canon_u_list:
        bits = [b for b in range(49) if (u >> b) & 1]
        canon_u_bits.append(bits)
        locs = set()
        for m in dict_canon[u]:
            loc = 0
            for i, b in enumerate(bits):
                if (m >> b) & 1:
                    loc |= 1 << i
            locs.add(loc)
        ac49_valid_loc.append(sorted(locs))

    # Window info per orbit
    win_info = []
    for oid, stab, sz, s, pts in orbs:
        pt_to_idx = {v: i for i, v in enumerate(pts)}
        winfo = []
        for ax in range(3):
            sl = [0] * 7
            idx_map = [[-1] * 49 for _ in range(7)]
            for i, v in enumerate(pts):
                c = (v // 49, (v % 49) // 7, v % 7)
                rc = c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]
                sl[c[ax]] |= 1 << rc
                idx_map[c[ax]][rc] = i
            for t in range(7):
                U = sl[t] | sl[(t + 1) % 7]
                best_U = None
                best_gi = -1
                for gi in range(392):
                    im = apply2(gi, U)
                    if best_U is None or im < best_U:
                        best_U = im
                        best_gi = gi
                uid = canon_u_id[best_U]
                rc_to_oidx = [-1] * 49
                for rc in range(49):
                    if (U >> rc) & 1:
                        oi = idx_map[t][rc] if idx_map[t][rc] >= 0 else idx_map[(t + 1) % 7][rc]
                        rc_to_oidx[AUT2_LUTS[best_gi][rc]] = oi
                pmap = [rc_to_oidx[b] for b in canon_u_bits[uid]]
                winfo.append((uid, pmap))
        win_info.append(winfo)
    return orbs, ac49_valid_loc, win_info


class VarGen:
    def __init__(self, start=1):
        self.top = start

    def new_var(self):
        v = self.top
        self.top += 1
        return v


def add_totalizer(clauses, vgen, lits, max_u, need_lower=False):
    nodes = [[x] for x in lits]
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), 2):
            if i + 1 == len(nodes):
                nxt.append(nodes[i])
                continue
            A, B = nodes[i], nodes[i + 1]
            p, q = len(A), len(B)
            m = min(p + q, max_u)
            C = [vgen.new_var() for _ in range(m)]
            for a in range(min(p, m)):
                clauses.append([-A[a], C[a]])
            for b in range(min(q, m)):
                clauses.append([-B[b], C[b]])
            for a in range(p):
                for b in range(q):
                    s = a + b + 2
                    if s <= m:
                        clauses.append([-A[a], -B[b], C[s - 1]])
            if need_lower:
                for k in range(1, m + 1):
                    ck = C[k - 1]
                    for a in range(max(0, k - 1 - q), min(p, k - 1) + 1):
                        b = (k - 1) - a
                        cl = [-ck]
                        if a < p:
                            cl.append(A[a])
                        if b < q:
                            cl.append(B[b])
                        clauses.append(cl)
            nxt.append(C)
        nodes = nxt
    return nodes[0]


def build_anchored_cnf(oid, profile, N, orbs, ac49_valid_loc, win_info, add_tubes=True, add_slabs=False):
    """
    profile: 7-tuple (s0, s1, ..., s6) summing to N with s0 + s1 == 33!
    Anchors B_0 = S_0 U S_1 = R_oid.
    Variables:
      1..2401: x_{v} for v in 0..2400 (note: slices 0 and 1 outside R_oid are fixed to False;
               for v in R_oid, x_{0,v} = -y_i and x_{1,v} = y_i!)
    """
    D_max = 7 * 33 - 2 * N
    _, _, _, _, pts = orbs[oid]
    pt_set = set(pts)
    assert profile[0] + profile[1] == 33

    # Map x_var(v): 1..2401
    vgen = VarGen(2402)
    clauses = []

    # 1. Anchor B_0 = R_oid:
    # For v3 in 0..342:
    #   if v3 not in pt_set: x_{0,v3} = False, x_{1,v3} = False
    #   if v3 in pt_set: x_{0,v3} != x_{1,v3} (ExactlyOne: x_{0,v3} v x_{1,v3}, ~x_{0,v3} v ~x_{1,v3})
    for v3 in range(343):
        v0 = v3 + 1
        v1 = 343 + v3 + 1
        if v3 not in pt_set:
            clauses.append([-v0])
            clauses.append([-v1])
        else:
            clauses.append([v0, v1])
            clauses.append([-v0, -v1])

    # 2. All 4D pairwise edges (only needed for active vertices, i.e., skip fixed-False ones to keep CNF tiny!)
    active = set()
    for v3 in pts:
        active.add(v3)
        active.add(343 + v3)
    for w0 in range(2, 7):
        for v3 in range(343):
            active.add(w0 * 343 + v3)

    for v in sorted(active):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if v < u and u in active:
                clauses.append([-(v + 1), -(u + 1)])

    # 3. Slice sums along axis 0:
    # S_1 = sum_{v3 in pts} x_{1, v3} == profile[1] (which also forces S_0 == profile[0]!)
    s1_lits = [343 + v3 + 1 for v3 in pts]
    out_s1 = add_totalizer(clauses, vgen, s1_lits, profile[1] + 1, need_lower=True)
    clauses.append([out_s1[profile[1] - 1]])
    clauses.append([-out_s1[profile[1]]])

    for w0 in range(2, 7):
        s_t = profile[w0]
        lits = [w0 * 343 + v3 + 1 for v3 in range(343)]
        out = add_totalizer(clauses, vgen, lits, s_t + 1, need_lower=True)
        clauses.append([out[s_t - 1]])
        clauses.append([-out[s_t]])

    # 4. 21-window dictionary ac49_valid_loc on B_0 (y_i = x_{1, pts[i]})
    winfo = win_info[oid]
    for ax in range(3):
        bad_vars = []
        for t in range(7):
            w = ax * 7 + t
            uid, pmap = winfo[w]
            k = len(pmap)
            valid_set = set(ac49_valid_loc[uid])
            bad_w = vgen.new_var()
            bad_vars.append(bad_w)
            # For every invalid mask in 0..2^k - 1: (if !bad_w, forbid mask)
            # Equivalently: bad_w OR (some bit differs from invalid_mask)
            # Wait: k <= 10, 2^10 = 1024. Even tighter: compute prime implicants (Quine-McCluskey) or just valid DNF!
            # Wait: |valid_set| is <= 32! Using valid selector variables c_0..c_{m-1} is WAY smaller than 1024 clauses!
            # Let's check: if |valid_set| <= 32, bad_w OR c_0 OR ... OR c_{m-1}, and c_j -> exact assignment (k clauses)!
            # Actually, bad_w + m selector vars -> 1 + m*k <= ~150 clauses per window (3,000 clauses total!),
            # OR prime-implicant forbidden clauses (often <= 20 clauses, 0 aux vars)! Let's use prime-implicant minimization OR selector vars!
            # Selector vars are tiny AND give unit propagation:
            vs = [343 + pts[pmap[i]] + 1 for i in range(k)]
            c_vars = [vgen.new_var() for _ in ac49_valid_loc[uid]]
            clauses.append([bad_w] + c_vars)
            for cv, loc in zip(c_vars, ac49_valid_loc[uid]):
                for i in range(k):
                    lit = vs[i] if ((loc >> i) & 1) else -vs[i]
                    clauses.append([-cv, lit])
        # Sum of bad_vars along axis ax <= D_max
        out_b = add_totalizer(clauses, vgen, bad_vars, D_max + 1, need_lower=False)
        clauses.append([-out_b[D_max]])

    # 5. Tubes (<= 3): 1,372 tubes via 8-cube indicators!
    if add_tubes:
        # Axis-0 tubes: for each (c1,c2,c3) in {0..6}^3, 7 layers w0=0..6 of 2x2x2 cubes in (1,2,3)
        for free_ax in range(4):
            fixed = [a for a in range(4) if a != free_ax]
            # Build 8-cube indicator z[fixed_pos, free_val] for active cubes
            z_vars = {}
            for a, b, c, fv in product(range(7), repeat=4):
                vs = []
                for da, db, dc in product((0, 1), repeat=3):
                    pt = [0, 0, 0, 0]
                    pt[fixed[0]] = (a + da) % 7
                    pt[fixed[1]] = (b + db) % 7
                    pt[fixed[2]] = (c + dc) % 7
                    pt[free_ax] = fv
                    v = idx4(*pt)
                    if v in active:
                        vs.append(v + 1)
                if vs:
                    zv = vgen.new_var()
                    z_vars[(a, b, c, fv)] = zv
                    for x in vs:
                        clauses.append([-x, zv])
                    clauses.append([-zv] + vs)
            for a, b, c in product(range(7), repeat=3):
                lits = [z_vars[(a, b, c, fv)] for fv in range(7) if (a, b, c, fv) in z_vars]
                if len(lits) > 3:
                    out_t = add_totalizer(clauses, vgen, lits, 4, need_lower=False)
                    clauses.append([-out_t[3]])

    # 6. Slabs (<= 10) optional
    if add_slabs:
        for a1 in range(4):
            for a2 in range(a1 + 1, 4):
                b1, b2 = [x for x in range(4) if x not in (a1, a2)]
                for i in range(7):
                    for j in range(7):
                        lits = []
                        for u in range(7):
                            for w in range(7):
                                vs = []
                                for di, dj in product((0, 1), repeat=2):
                                    pt = [0, 0, 0, 0]
                                    pt[a1] = (i + di) % 7
                                    pt[a2] = (j + dj) % 7
                                    pt[b1] = u
                                    pt[b2] = w
                                    v = idx4(*pt)
                                    if v in active:
                                        vs.append(v + 1)
                                if vs:
                                    qv = vgen.new_var()
                                    for x in vs:
                                        clauses.append([-x, qv])
                                    clauses.append([-qv] + vs)
                                    lits.append(qv)
                        if len(lits) > 10:
                            out_s = add_totalizer(clauses, vgen, lits, 11, need_lower=False)
                            clauses.append([-out_s[10]])

    return vgen.top - 1, clauses


def run_case(name, oid, prof, N, orbs, ac49_valid_loc, win_info, add_tubes, add_slabs, timeout_s=15, check_lrat=False):
    t0 = time.perf_counter()
    nvars, cls = build_anchored_cnf(oid, prof, N, orbs, ac49_valid_loc, win_info, add_tubes, add_slabs)
    cnf_path = os.path.join(CNF_DIR, f"{name}.cnf")
    lrat_path = os.path.join(CNF_DIR, f"{name}.lrat")
    with open(cnf_path, "w") as f:
        f.write(f"p cnf {nvars} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")
    tb = time.perf_counter() - t0
    cmd = ["/usr/bin/cadical", "-q", "-t", str(timeout_s)]
    if check_lrat:
        cmd.extend(["--lrat=true", "--binary=false", cnf_path, lrat_path])
    else:
        cmd.append(cnf_path)
    ts = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.perf_counter() - ts
    st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")

    lrat_msg = ""
    if check_lrat and st == "UNSAT":
        sys.path.insert(0, "/home/callard/shannon/search/upper")
        import verify_lrat
        vres = verify_lrat.verify_lrat(cnf_path, lrat_path)
        lrat_msg = f" | LRAT VERIFIED ({vres['add_steps']} adds, {vres['verifier_elapsed_sec']}s)"

    print(f"[{name:30s}] N={N} orb={oid:3d} tubes={int(add_tubes)} slabs={int(add_slabs)}: "
          f"{st:7s} | vars={nvars:6d} cls={len(cls):6d} | wr={tb:.2f}s solve={dt:.2f}s{lrat_msg}")
    return st


def main():
    t0 = time.perf_counter()
    orbs, ac49_valid_loc, win_info = load_33_orbits_and_dict()
    print(f"Loaded 1,016 orbits & 364-entry ac49_valid_loc in {time.perf_counter()-t0:.2f}s")

    # 1. N=115 LRAT calibration
    p115 = (16, 17, 16, 17, 16, 17, 16)
    for oid in (467, 206, 781, 0):
        run_case(f"n115_o{oid}_lrat", oid, p115, 115, orbs, ac49_valid_loc, win_info, add_tubes=False, add_slabs=False, timeout_s=10, check_lrat=True)

    # 2. N=114 Orbit #467 & #0 WITHOUT vs WITH tubes & slabs!
    p114_0 = (15, 18, 15, 18, 15, 18, 15)
    p114_1 = (16, 17, 16, 17, 16, 16, 16)
    for prof_name, prof in [("p0", p114_0), ("p1", p114_1)]:
        run_case(f"n114_o467_{prof_name}_base", 467, prof, 114, orbs, ac49_valid_loc, win_info, add_tubes=False, add_slabs=False, timeout_s=10)
        run_case(f"n114_o467_{prof_name}_tubes", 467, prof, 114, orbs, ac49_valid_loc, win_info, add_tubes=True, add_slabs=False, timeout_s=15)
        run_case(f"n114_o467_{prof_name}_tubes_slabs", 467, prof, 114, orbs, ac49_valid_loc, win_info, add_tubes=True, add_slabs=True, timeout_s=15)


if __name__ == "__main__":
    main()
