#!/usr/bin/env python3
"""
Prepare 12 instances for Cycle 8 Pivot C 10D Fiber-Bundle Forge (c8_p1_p2_10d_fiber_forge.cpp):
  w0..w2: Q_5(P1_base_tr21)  [M=362, ord=5, OPT_LP=139,734, target >= 27,019 orbits] (cold, LP-bias, baseR5-5way seed)
  w3:     Q_5(P1_381_tr41)   [M=351, ord=5, OPT_LP=137,966, non-baseR5 continent!]
  w4..w5: Q_5(P1_base_tr68)  [M=329, ord=5, avg_deg=18.5, OPT_LP=136,893] (cold, LP-bias)
  w6..w8: Q_7(P2_base_w5)    [M=357, ord=7, OPT_LP=151,017, target >= 19,299 orbits] (3 long shifts t!)
  w9:     Q_7(P2_381_w5)     [M=359, ord=7, OPT_LP=150,486, non-baseR5 continent!]
  w10:    UNQUOTIENTED P1_base_tr68 [M=1,637, ord=1] warm-started at (I_0+s) x baseR5 = 134,689!
  w11:    UNQUOTIENTED (H_7 u P1_base_tr68) [M~1,950, ord=1] warm-started directly at S2a(baseR5) = 134,753!
"""
import itertools, json, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int64)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = _rem // POW7[_c]
    _rem %= POW7[_c]

def to_ids(coords): return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)

def c7_5_adj(u, v):
    d = (ALL_C[u] - ALL_C[v]) % 7
    return bool(np.all((d == 0) | (d == 1) | (d == 6)))

def build_orbit_instance(tag, vids, base_perm_tab, fib_perm_tab, order, use_lp_bias=0, seed_list=None, lp_y=None):
    """
    Build exact diagonal quotient Q_g(H) where g acts by base_perm_tab on H and fib_perm_tab on C_7^5.
    Requires EVERY orbit in H to have exact size `order` (drops any fixed points if present).
    """
    v_set = set(map(int, vids))
    orbits = []
    seen = set()
    for v in sorted(v_set):
        if v in seen: continue
        orb = []
        cur = v
        for _ in range(order):
            if cur not in seen and cur in v_set:
                seen.add(cur); orb.append(cur)
            cur = int(base_perm_tab[cur])
        if len(orb) == order:
            orbits.append(orb)
    M = len(orbits)
    # Build fib_pow[k][u] = fib_perm^k(u)
    g_pow = [np.arange(N5, dtype=np.int32)]
    for k in range(1, order):
        g_pow.append(fib_perm_tab[g_pow[-1]])
    # Build exact cross-orbit + self-orbit (k != 0) edges:
    # For each o1, check every o2 and every k in 0..order-1: if o1==o2 and k==0 skip!
    # Check if orbits[o1][0] ~ orbits[o2][k] in C_7^5! (note orbits[o2][k] == base_perm^k(orbits[o2][0]))
    reps = np.array([o[0] for o in orbits], dtype=np.int32)
    rep_c = ALL_C[reps]  # (M, 5)
    edges = []
    for k in range(order):
        o2_k = np.array([o[k] for o in orbits], dtype=np.int32)
        c2 = ALL_C[o2_k]
        diff = (rep_c[:, None, :] - c2[None, :, :]) % 7
        adj_k = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
        if k == 0:
            np.fill_diagonal(adj_k, False)
        inv_k = (order - k) % order
        pairs = np.argwhere(adj_k)
        for o1, o2 in pairs:
            edges.append((int(o1), int(o2), int(inv_k)))
    if lp_y is None:
        lp_y = [100.0] * M
    if seed_list is None:
        seed_list = []
    return {
        "tag": tag, "order": order, "M": M, "use_lp_bias": use_lp_bias,
        "target_10d": 135093, "g_pow": g_pow, "edges": edges, "lp_y": lp_y,
        "seed": seed_list, "orbits": orbits,
    }

def main():
    t0 = time.time()
    res_b = parse_tandon_baseR5()
    I_base = to_ids(np.vstack([res_b["B"], res_b["H"]]))
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)

    pi_tab = ((((ALL_C[:, 1]*7 + ALL_C[:, 2])*7 + ALL_C[:, 3])*7 + ALL_C[:, 4])*7 + ALL_C[:, 0]).astype(np.int32)
    id_tab = np.arange(N5, dtype=np.int32)

    rng = np.random.default_rng(202608)
    shifts_p1 = [np.zeros(5, dtype=np.int64)] + [rng.integers(0, 7, size=5, dtype=np.int64) for _ in range(79)]

    def make_p1(crys, tr):
        sh = to_ids((ALL_C[crys] + shifts_p1[tr]) % 7)
        u = set(sh.tolist()); cur = sh
        for _ in range(4): cur = pi_tab[cur]; u.update(cur.tolist())
        return sorted(u), sh

    def make_p2(crys, sh_vec):
        sh_a = np.array(sh_vec, dtype=np.int64)
        u = set()
        for k in range(7): u.update(to_ids((ALL_C[crys] + k * sh_a) % 7).tolist())
        return sorted(u), to_ids((ALL_C + sh_a) % 7)

    p1_tr21, p1_tr21_I0 = make_p1(I_base, 21)
    p1_tr68, p1_tr68_I0 = make_p1(I_base, 68)
    p1_381_41, _ = make_p1(I_381, 41)
    p2_base_w5, sh_w5_tab = make_p2(I_base, [1, 1, 1, 1, 1])
    p2_381_w5, _ = make_p2(I_381, [1, 1, 1, 1, 1])

    # Build 5-way balanced partition seed of baseR5 for w2 (assigns ~73 baseR5 vertices per orbit rep of P1_tr21?
    # Better: assign empty seed for cold, and for w2 assign I_base_part0 (73 verts) to every orbit rep -> C++ greedy peels!)
    # Actually let C++ load valid seed: for w2 pick ONE slice (73 verts of baseR5) and check validity in C++ (C++ skips conflicts automatically)!
    seed_w2_raw = []
    # Build P1_tr21 orbits first to map seeds cleanly
    inst0 = build_orbit_instance("P1_tr21_Q5_cold", p1_tr21, pi_tab, pi_tab, 5, use_lp_bias=0)
    inst1 = build_orbit_instance("P1_tr21_Q5_cold2", p1_tr21, pi_tab, pi_tab, 5, use_lp_bias=0)
    # Seed w2: place baseR5 (367v) onto orbit reps belonging to I0! (Wait: since I0 is an IS of size 367,
    # if we put a 73-vertex subset of baseR5 on EVERY orbit rep, C++ loads greedily and fills!)
    sub_b5 = I_base[::5].tolist()  # 74 verts of baseR5
    for o in range(inst0["M"]):
        for u in sub_b5:
            seed_w2_raw.append(o * N5 + int(u))
    inst2 = build_orbit_instance("P1_tr21_Q5_b5seed", p1_tr21, pi_tab, pi_tab, 5, use_lp_bias=0, seed_list=seed_w2_raw)
    inst3 = build_orbit_instance("P1_381_tr41_Q5", p1_381_41, pi_tab, pi_tab, 5, use_lp_bias=0)
    inst4 = build_orbit_instance("P1_tr68_Q5_cold", p1_tr68, pi_tab, pi_tab, 5, use_lp_bias=0)
    inst5 = build_orbit_instance("P1_tr68_Q5_cold2", p1_tr68, pi_tab, pi_tab, 5, use_lp_bias=0)

    # Q_7(P2) with 3 distinct long shifts t in Z_7^5 \ {-1,0,1}^5!
    t1_tab = to_ids((ALL_C + np.array([2, 2, 2, 2, 2], dtype=np.int64)) % 7)
    t2_tab = to_ids((ALL_C + np.array([2, 3, 2, 3, 2], dtype=np.int64)) % 7)
    t3_tab = to_ids((ALL_C + np.array([2, 0, 3, 1, 2], dtype=np.int64)) % 7)
    inst6 = build_orbit_instance("P2_base_w5_Q7_t22222", p2_base_w5, sh_w5_tab, t1_tab, 7, use_lp_bias=0)
    inst7 = build_orbit_instance("P2_base_w5_Q7_t23232", p2_base_w5, sh_w5_tab, t2_tab, 7, use_lp_bias=0)
    inst8 = build_orbit_instance("P2_base_w5_Q7_t20312", p2_base_w5, sh_w5_tab, t3_tab, 7, use_lp_bias=0)
    inst9 = build_orbit_instance("P2_381_w5_Q7_t23232", p2_381_w5, sh_w5_tab, t2_tab, 7, use_lp_bias=0)

    # w10: UNQUOTIENTED P1_base_tr68 (M=1,637, ord=1) warm-started at (I_0+s) x baseR5 = 134,689!
    v2o_10 = {v: i for i, v in enumerate(p1_tr68)}
    seed_10 = [v2o_10[int(x)] * N5 + int(u) for x in p1_tr68_I0 for u in I_base]
    inst10 = build_orbit_instance("P1_tr68_UNQUOT_134689", p1_tr68, id_tab, id_tab, 1, use_lp_bias=0, seed_list=seed_10)

    # w11: UNQUOTIENTED (H_7 u P1_base_tr68) warm-started directly at S2a(baseR5) = 134,753!!
    B_ids = set(to_ids(res_b["B"]).tolist())
    N_ids = set(to_ids(res_b["N"]).tolist())
    A_ids = set(to_ids(res_b["A"]).tolist())
    D_ids = set(to_ids(res_b["D"]).tolist())
    H_ids = set(to_ids(res_b["H"]).tolist())
    V_ids = set(to_ids(res_b["V"]).tolist())
    H7_v = sorted(B_ids | N_ids | A_ids | D_ids | H_ids | V_ids)
    union_11 = sorted(set(H7_v) | set(p1_tr68))
    v2o_11 = {v: i for i, v in enumerate(union_11)}
    # Exact S2a(baseR5) = B10 u H10 (134,753 vertices!):
    #   B -> B (359), N -> V (8), D -> V (8), A -> H (8), H -> N u D (348), V -> A (19)
    ND_ids = sorted(N_ids | D_ids)
    seed_11_set = set()
    for x in B_ids:
        ox = v2o_11[x] * N5
        for u in B_ids: seed_11_set.add(ox + u)
    for x in (N_ids | D_ids):
        ox = v2o_11[x] * N5
        for u in V_ids: seed_11_set.add(ox + u)
    for x in A_ids:
        ox = v2o_11[x] * N5
        for u in H_ids: seed_11_set.add(ox + u)
    for x in H_ids:
        ox = v2o_11[x] * N5
        for u in ND_ids: seed_11_set.add(ox + u)
    for x in V_ids:
        ox = v2o_11[x] * N5
        for u in A_ids: seed_11_set.add(ox + u)
    seed_11 = sorted(seed_11_set)
    assert len(seed_11) == 134753, f"Expected 134753, got {len(seed_11)}"
    inst11 = build_orbit_instance("H7uP1_UNQUOT_S2a134753", union_11, id_tab, id_tab, 1, use_lp_bias=0, seed_list=seed_11)

    insts = [inst0, inst1, inst2, inst3, inst4, inst5, inst6, inst7, inst8, inst9, inst10, inst11]
    out_txt = f"{SCRATCH_DIR}/c8_p1_p2_instances.txt"
    with open(out_txt, "w") as f:
        f.write(f"{len(insts)}\n")
        for ins in insts:
            print(f"  Inst {ins['tag']:24s}: ord={ins['order']}, M={ins['M']:4d}, NTOT={ins['M']*N5:10,d}, edges={len(ins['edges']):6d}, seed={len(ins['seed']):6d}", flush=True)
            f.write(f"{ins['tag']} {ins['order']} {ins['M']} {ins['use_lp_bias']} {ins['target_10d']} {len(ins['edges'])} {len(ins['seed'])}\n")
            for k in range(ins["order"]):
                f.write(" ".join(map(str, ins["g_pow"][k].tolist())) + "\n")
            for o1, o2, ik in ins["edges"]:
                f.write(f"{o1} {o2} {ik}\n")
            f.write(" ".join(f"{y:.1f}" for y in ins["lp_y"]) + "\n")
            if ins["seed"]:
                f.write(" ".join(map(str, ins["seed"])) + "\n")
    # Save orbit metadata for independent 10D witness decoding & verification!
    meta = {}
    for w, ins in enumerate(insts):
        meta[f"w{w}_{ins['tag']}"] = {
            "order": ins["order"], "M": ins["M"],
            "orbit_reps": [o[0] for o in ins["orbits"]],
            "orbits": ins["orbits"] if ins["order"] > 1 else None,
        }
    with open(f"{PRIMAL_DIR}/c8_p1_p2_orbit_meta.json", "w") as f:
        json.dump(meta, f)
    print(f"Wrote 12 instances to {out_txt} in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
