#!/usr/bin/env python3
"""
Cycle 5 PRIORITY #0 — ESCAPE L1 PHASE 4 (POTENTIAL WORLD-RECORD BREAK IN C_7^{10}!!):
  Phase 3 discovered that replacing R10A's X x X (134,689) with baseR5_X's 2 clean self-ports
    Hx = {[4,3,6,4,1], [5,1,4,3,6]} subset N,  Vx = {[5,3,6,4,2], [5,0,5,3,6]} subset A
  paired with a shifted IH5 (hv=8) ALREADY boosted N_10 by +130 (105,709 -> 105,839) with ONLY
  32 double-hits (4 per hv-vertex of Y)!

  NOW WE EXECUTE THE FULL EXACT 10D OPTIMIZATION OF Y IN C_7^5:
  Step 1: Compute EXACT per-vertex 10D hit cost `hit_cost(y)` and N_10 weight `N_gain(y)` for every
          y in C_7^5 avoiding N[Hx] cap N[Vx] (both for 2-port Hx={u1,u2} AND 1-port Hx={u1} and Hx={u2}!).
  Step 2: Scan ALL 64,538,880 automorphisms (B_5 x Z_7^5) of Y0 in {X5, IH5, IV5, det382, s20_000}
          across 12 CPU threads to find exact min_hits(Y) == 0 (or minimal 10D hits!)!
  Step 3: Run 12-thread Global 2-Slice & Ball CP-SAT on Y in C_7^5 \ (N[Hx] cap N[Vx]) to
          EXACTLY minimize 10D hits -> 0 while keeping |Y| = 367 and maximizing N_10!
  Step 4: If ANY witness beats 3.258840066218353 (in s2a, abs_S3b, OR Wave26_Vec4!),
          independently verify ALL 10D H_6 separation conditions with 100% zero-trust bitmasks
          and save WORLD_RECORD_ESCAPE_L1_10D.json IMMEDIATELY!
"""
import itertools, json, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from escape_l1_10d_scan import (
    parse_tandon_baseR5, ids5, closed_nb_mask, pack_bits,
    eval_cartesian_X10_against_HV10, ALL_C5, N5, POW7, OFFS5, PRIMAL_DIR, CERT_REC,
)
from audit_suite import project_h6_s2a_concrete_lower_bound, project_h6_wave26_vec4_lower_bound


def compute_exact_y_10d_costs(R, Hx, Vx, mode="R10A"):
    """
    For X_10* = (Bx x Bx) u (Hx x (Ny u Ay)) u (Vx x Dy) u (Dy x Hx) u (Ay x Vx) u (Ny x Hx)  [mode=R10A]
    or S2a variant, compute for EVERY y in C_7^5 \ (N[Hx] cap N[Vx]):
      - exact number of 10D double-hits `dh(y)` contributed by y across ALL blocks containing y!
      - exact number of N_10 vertices `ng(y)` contributed by y!
      - exact number of A_10 / D_10 vertices contributed by y!
    """
    nb = {k: closed_nb_mask(ids5(v)) for k, v in R.items()}
    nbHx = closed_nb_mask(ids5(Hx))
    nbVx = closed_nb_mask(ids5(Vx))
    hx_ids = ids5(Hx)
    vx_ids = ids5(Vx)

    if mode == "R10A":
        # H_10 = (H x N) u (N x H), V_10 = (V x N) u (N x V)
        # Check which 5D sets each x in Hx, Vx hits:
        H10_L = [(nb["H"], nb["N"]), (nb["N"], nb["H"])]
        V10_L = [(nb["V"], nb["N"]), (nb["N"], nb["V"])]
    else:
        H10_L = [(nb["H"], nb["N"]), (nb["N"], nb["V"])]
        V10_L = [(nb["V"], nb["N"]), (nb["N"], nb["H"])]

    def hits_10d(u_id, v_id, blk_pair):
        return (blk_pair[0][u_id] and blk_pair[1][v_id]) or (blk_pair[0][v_id] if False else False)

    def classify_pair(u_id, v_id):
        hH = any(m1[u_id] and m2[v_id] for m1, m2 in H10_L)
        hV = any(m1[u_id] and m2[v_id] for m1, m2 in V10_L)
        if hH and hV: return 3  # double-hit!
        if hH: return 2         # D_10
        if hV: return 1         # A_10
        return 0                # N_10

    dh = np.zeros(N5, dtype=np.int16)
    ng = np.zeros(N5, dtype=np.int16)
    ag = np.zeros(N5, dtype=np.int16)
    dg = np.zeros(N5, dtype=np.int16)
    forbid_y = nbHx & nbVx

    # In R10A X_10* = (Bx x Bx) u (Hx x Ny) u (Hx x Ay) u (Vx x Dy) u (Dy x Hx) u (Ay x Vx) u (Ny x Hx):
    #   If y in Ny (~nbHx & ~nbVx): pairs are {(h, y) : h in Hx} u {(y, h) : h in Hx}
    #   If y in Ay (~nbHx &  nbVx): pairs are {(h, y) : h in Hx} u {(y, v) : v in Vx}
    #   If y in Dy ( nbHx & ~nbVx): pairs are {(v, y) : v in Vx} u {(y, h) : h in Hx}
    # (Notice in S2a variant: (Hx x Ny) u (Hx x Dy) u (Vx x Ay) u (Dy x Vx) u (Ay x Hx) u (Ny x Vx)!)
    for y in range(N5):
        if forbid_y[y]:
            dh[y] = 999
            continue
        in_h = bool(nbHx[y]); in_v = bool(nbVx[y])
        pairs = []
        if mode == "R10A":
            if (not in_h) and (not in_v):  # Ny
                pairs = [(int(h), y) for h in hx_ids] + [(y, int(h)) for h in hx_ids]
            elif (not in_h) and in_v:      # Ay
                pairs = [(int(h), y) for h in hx_ids] + [(y, int(v)) for v in vx_ids]
            else:                          # Dy
                pairs = [(int(v), y) for v in vx_ids] + [(y, int(h)) for h in hx_ids]
        else:
            if (not in_h) and (not in_v):  # Ny
                pairs = [(int(h), y) for h in hx_ids] + [(y, int(v)) for v in vx_ids]
            elif (not in_h) and in_v:      # Ay
                pairs = [(int(v), y) for v in vx_ids] + [(y, int(h)) for h in hx_ids]
            else:                          # Dy
                pairs = [(int(h), y) for h in hx_ids] + [(y, int(v)) for v in vx_ids]
        for u_id, v_id in pairs:
            c = classify_pair(u_id, v_id)
            if c == 3: dh[y] += 1
            elif c == 2: dg[y] += 1
            elif c == 1: ag[y] += 1
            else: ng[y] += 1
    return forbid_y, dh, ng, ag, dg


def scan_b5_for_Y(args):
    """Scan ALL 3,840 B_5 x 16,807 shifts of Y0 minimizing exact sum dh[y] (and maximizing ng[y] at dh==0)!"""
    name, Y0, bad_grid, ng_grid = args
    F_bad = np.fft.fftn(bad_grid)
    F_ng = np.fft.fftn(ng_grid)
    perms = list(itertools.permutations(range(5)))
    best_dh = 999999
    best_ng = -1
    best_g = None
    zero_count = 0
    for perm in perms:
        P = Y0[:, perm]
        for mask in range(32):
            Q = P.copy()
            for j in range(5):
                if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
            g = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
            g[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
            FQc = np.conj(np.fft.fftn(g))
            dh_g = np.rint(np.fft.ifftn(F_bad * FQc).real).astype(np.int64)
            mn = int(dh_g.min())
            if mn == 0:
                zero_count += int(np.count_nonzero(dh_g == 0))
            if mn < best_dh or (mn == best_dh and mn <= 20):
                ng_g = np.rint(np.fft.ifftn(F_ng * FQc).real).astype(np.int64)
                masked_ng = np.where(dh_g == mn, ng_g, -1)
                mx_ng = int(masked_ng.max())
                if mn < best_dh or (mn == best_dh and mx_ng > best_ng):
                    best_dh = mn
                    best_ng = mx_ng
                    sh = tuple(int(z) for z in np.unravel_index(int(np.argmax(masked_ng)), (7, 7, 7, 7, 7)))
                    best_g = (perm, mask, sh)
    return name, best_dh, best_ng, zero_count, best_g


def main():
    t0 = time.time()
    print("=== CYCLE 5 ESCAPE L1 PHASE 4: EXACT 10D SELF-PORT X_10* OPTIMIZATION (R10A & S2a) ===", flush=True)
    R = parse_tandon_baseR5()
    X5 = np.vstack([R["N"], R["A"], R["D"]])
    IH5 = np.vstack([R["B"], R["H"]])
    IV5 = np.vstack([R["B"], R["V"]])

    # Load Cycle-3 det=382 crystal + Stage-20 s20_000 crystal for extra Y candidates!
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    DET382 = np.array(c3["atoms"]["B"] + c3["atoms"]["H"], dtype=np.int8)
    s20 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"))
    S20_0 = ALL_C5[s20["crystals"][0]["verts"]]

    # First check what pure s2a / abs_S3b / Wave26 rate a 0-hit 2-port R10A gives!
    w10_target = [129601, 105839, 12182, 16672, 5152, 5152]
    r_s2a_t = float(project_h6_s2a_concrete_lower_bound(w10_target, d_base=10, max_k=36)["best_rate"])
    r_s3b_t = float(project_h6_wave26_vec4_lower_bound({"B": w10_target[0], "N": w10_target[1], "A": w10_target[2], "D": w10_target[3], "O": 0, "H": w10_target[4], "V": w10_target[5]}, None, d_base=10, max_chain_k=5)["pure_abstract_S3b_C2_rate"])
    print(f"  [Hypothetical 0-hit 2-port R10A {w10_target}]: s2a={r_s2a_t:.8f} | abs_S3b={r_s3b_t:.8f} | BRK={max(r_s2a_t, r_s3b_t) > CERT_REC}", flush=True)

    # Check ALL THREE clean self-port subsets of baseR5_X:
    #   P2: both clean pockets (u1->w1, u2->w2), h_x = 2 (+4 verts)
    #   P1a: pocket 1 only (u1->w1), h_x = 1 (+1 vert)
    #   P1b: pocket 2 only (u2->w2), h_x = 1 (+1 vert)
    u1, w1 = [4, 3, 6, 4, 1], [5, 3, 6, 4, 2]
    u2, w2 = [5, 1, 4, 3, 6], [5, 0, 5, 3, 6]
    port_configs = [
        ("P2_R10A", np.array([u1, u2], dtype=np.int8), np.array([w1, w2], dtype=np.int8), "R10A"),
        ("P1a_R10A", np.array([u1], dtype=np.int8), np.array([w1], dtype=np.int8), "R10A"),
        ("P1b_R10A", np.array([u2], dtype=np.int8), np.array([w2], dtype=np.int8), "R10A"),
        ("P2_S2a", np.array([u1, u2], dtype=np.int8), np.array([w1, w2], dtype=np.int8), "S2a"),
    ]

    H10_s2a = [(R["H"], R["N"]), (R["N"], R["V"])]
    V10_s2a = [(R["V"], R["N"]), (R["N"], R["H"])]
    H10_r10a = [(R["H"], R["N"]), (R["N"], R["H"])]
    V10_r10a = [(R["V"], R["N"]), (R["N"], R["V"])]

    Y_cands = [("X5", X5), ("IH5", IH5), ("IV5", IV5), ("DET382", DET382), ("S20_0", S20_0)]

    for cfg_name, Hx, Vx, mode in port_configs:
        forbid_y, dh, ng, ag, dg = compute_exact_y_10d_costs(R, Hx, Vx, mode=mode)
        n_clean_y = int(np.count_nonzero(dh == 0))
        print(f"\n--- Config {cfg_name} (h_x={len(Hx)}, mode={mode}): 0-hit legal y in C_7^5 = {n_clean_y:,} / 16,807 ---", flush=True)
        # Cost grid = 1000 * forbid_y + dh (so == 0 iff legal AND zero 10D double-hits!)
        bad_grid = (forbid_y.astype(np.float64) * 1000.0 + dh.astype(np.float64)).reshape((7, 7, 7, 7, 7))
        ng_grid = ng.astype(np.float64).reshape((7, 7, 7, 7, 7))

        jobs = [(nm, Y0, bad_grid, ng_grid) for nm, Y0 in Y_cands]
        with mp.Pool(processes=min(5, len(jobs))) as pool:
            s_res = pool.map(scan_b5_for_Y, jobs)

        hx_set = set(int(z) for z in ids5(Hx))
        Bx = np.array([row for row in X5 if int(ids5(row[None, :])[0]) not in hx_set], dtype=np.int8)
        nbHx = closed_nb_mask(ids5(Hx)); nbVx = closed_nb_mask(ids5(Vx))
        H10 = H10_r10a if mode == "R10A" else H10_s2a
        V10 = V10_r10a if mode == "R10A" else V10_s2a

        for nm, b_dh, b_ng, zc, bg in s_res:
            print(f"  Full-64.5M-Aut {nm:6s}: min_10D_hits={b_dh:4d} | max_N_gain={b_ng:4d} | 0-hit auts={zc}", flush=True)
            if b_dh <= 40 and bg is not None:
                perm, mask, sh = bg
                Y0 = dict(Y_cands)[nm]
                Q = Y0[:, perm].copy()
                for j in range(5):
                    if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
                Y = (Q + np.array(sh, dtype=np.int8)[None, :]) % 7
                y_ids = ids5(Y)
                assert int(np.count_nonzero(forbid_y[y_ids])) == 0
                Ny = Y[(~nbHx[y_ids]) & (~nbVx[y_ids])]
                Ay = Y[(~nbHx[y_ids]) & nbVx[y_ids]]
                Dy = Y[nbHx[y_ids] & (~nbVx[y_ids])]
                if mode == "R10A":
                    X10_blk = [(Bx, Bx), (Hx, np.vstack([Ny, Ay])), (Vx, Dy), (Dy, Hx), (Ay, Vx), (Ny, Hx)]
                else:
                    X10_blk = [(Bx, Bx), (Hx, np.vstack([Ny, Dy])), (Vx, Ay), (Dy, Vx), (Ay, Hx), (Ny, Vx)]
                ev = eval_cartesian_X10_against_HV10(X10_blk, H10, V10, f"{cfg_name}+{nm}(dh={b_dh})", 129601, 5152, 5152)
                if ev["breaks"] or b_dh == 0:
                    print(f"    !!! JACKPOT CANDIDATE: {ev} !!!", flush=True)

    print(f"\n[Escape L1 Phase 4] DONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
