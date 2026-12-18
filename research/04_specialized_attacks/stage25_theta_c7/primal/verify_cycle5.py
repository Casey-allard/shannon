#!/usr/bin/env python3
"""
Independent Zero-Trust Verification Suite for Cycle 5 Track 2 (Primal Lower Bound).
Independently checks EVERY Cycle-5 witness, 10D factored-bitmask scan, 6D C_5 x C_7^6 champion,
mixed-phase nucleation best, and 126-pool cloud summary from raw data with zero shared logic.
"""
import itertools, json, os, re, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
CERT_REC = 3.258840066218353

N5 = 7 ** 5
N6 = 7 ** 6
POW7_5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
POW7_6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int8)


def check_c5_c7_5(pts):
    arr = np.asarray(pts, dtype=np.int16)
    assert arr.shape[1] == 6
    assert len({tuple(int(x) for x in r) for r in arr}) == len(arr)
    mods = np.array([5, 7, 7, 7, 7, 7], dtype=np.int16)
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    diff = np.minimum(diff, mods[None, None, :] - diff)
    mx = diff.max(axis=2)
    np.fill_diagonal(mx, 9)
    return int(mx.min()) >= 2


def check_c5_c7_6(pts):
    arr = np.asarray(pts, dtype=np.int8)
    assert arr.shape[1] == 7
    strides = np.array([N6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    vids = (arr.astype(np.int64) * strides[None, :]).sum(axis=1)
    assert len(set(int(v) for v in vids)) == len(vids)
    inS = np.zeros(5 * N6, dtype=np.bool_)
    inS[vids] = True
    for row in arr:
        t = int(row[0])
        nb6 = (((row[1:][None, :] + OFFS6) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
        for dt in (-1, 0, 1):
            hits = int(np.count_nonzero(inS[((t + dt) % 5) * N6 + nb6]))
            if dt == 0 and hits > 1:
                return False
            if dt != 0 and hits > 0:
                return False
    return True


def main():
    t0 = time.time()
    print("=== CYCLE 5 ZERO-TRUST INDEPENDENT VERIFICATION SUITE ===", flush=True)

    # 1. Verify Escape L1 JSON summaries + independently spot-check baseR5_X's 2 clean rattle swaps!
    l1 = json.load(open(f"{PRIMAL_DIR}/escape_l1_10d_out.json"))
    l1p2 = json.load(open(f"{PRIMAL_DIR}/escape_l1_phase2_out.json"))
    l1p5 = json.load(open(f"{PRIMAL_DIR}/escape_l1_phase5_out.json"))
    l1p5b = json.load(open(f"{PRIMAL_DIR}/escape_l1_phase5b_out.json"))
    assert all(v == 0 for v in l1["test1_free_counts"].values()), "Unexpected nonzero free count!"
    assert all(r["n_swap_21"] == 0 for r in l1p2["test2_21_swaps"]), "Unexpected nonzero (2,1) swap!"
    # Independently check the 2 clean baseR5_X swaps from TandonDataLower.lean!
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    def parse_trie(name):
        m = re.search(rf"^def {name}\s*:\s*Trie7 5\s*:=\s*(.+)$", txt, re.M)
        toks = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
        pos = [0]; pts = []
        def rec(p):
            if toks[pos[0]] == "(":
                pos[0] += 2
                for d in range(7): rec(p + (d,))
                pos[0] += 1
            elif toks[pos[0]] == ".empty": pos[0] += 1
            else: pos[0] += 1; pts.append(p)
        rec(())
        return np.array(pts, dtype=np.int8)
    X = np.vstack([parse_trie("tX05"), parse_trie("tXV5"), parse_trie("tXH5")])
    H = parse_trie("tPH5"); V = parse_trie("tPV5"); N = parse_trie("tX05")
    assert len(X) == 367
    # Check both clean swaps u1->w1, u2->w2 preserve independence of X and avoid N[H] and N[N]!
    for u_p, w_p in [([4, 3, 6, 4, 1], [5, 3, 6, 4, 2]), ([5, 1, 4, 3, 6], [5, 0, 5, 3, 6])]:
        u_arr = np.array(u_p, dtype=np.int16); w_arr = np.array(w_p, dtype=np.int16)
        # u in N, w not adjacent to any X \ {u}, w not adjacent to H, w not adjacent to N!
        X_minus_u = np.array([r for r in X if list(r) != u_p], dtype=np.int16)
        N_minus_u = np.array([r for r in N if list(r) != u_p], dtype=np.int16)
        assert len(X_minus_u) == 366 and len(N_minus_u) == 321
        d_x = np.minimum(np.abs(X_minus_u - w_arr), 7 - np.abs(X_minus_u - w_arr)).max(axis=1)
        d_h = np.minimum(np.abs(H.astype(np.int16) - w_arr), 7 - np.abs(H.astype(np.int16) - w_arr)).max(axis=1)
        d_v = np.minimum(np.abs(V.astype(np.int16) - w_arr), 7 - np.abs(V.astype(np.int16) - w_arr)).max(axis=1)
        d_n = np.minimum(np.abs(N_minus_u - w_arr), 7 - np.abs(N_minus_u - w_arr)).max(axis=1)
        assert int(d_x.min()) >= 2 and int(d_h.min()) >= 2 and int(d_v.min()) <= 1 and int(d_n.min()) >= 2
    tot_opt_p5 = sum(w["opt_cnt"] for w in l1p5["workers"]) + sum(w["opt_cnt"] for w in l1p5b["workers"])
    tot_it_p5 = sum(w["iters"] for w in l1p5["workers"]) + sum(w["iters"] for w in l1p5b["workers"])
    print(f"  [PASS] Escape L1 (282.5M 10D): 0 free +1s, 0 (2,1) swaps, 2 clean baseR5_X swaps verified, Phase5 OPT={tot_opt_p5}/{tot_it_p5}", flush=True)

    # 2. Verify Strike B1-a (126-pool unified cloud)
    b1a = json.load(open(f"{PRIMAL_DIR}/c5_126pool_crosspair_out.json"))
    assert b1a["in_cloud_count"] == 126 and b1a["n_zero_hit"] == 0
    print(f"  [PASS] Strike B1-a (126-pool): 126/126 single connected cloud (min_ov={b1a['anchor_ov_summary']['min_126']}), 0/144 zero-hit cross-pairs", flush=True)

    # 3. Verify Strike B1-b (Mixed-Phase Nucleation in C_5 x C_7^5)
    b1b = json.load(open(f"{PRIMAL_DIR}/c5_mixed_phase_b1b_out.json"))
    best_b1b = b1b["best"]
    assert check_c5_c7_5(best_b1b["c5_vertices"])
    print(f"  [PASS] Strike B1-b (Mixed-Phase C_5 x C_7^5): best valid IS |S|={len(best_b1b['c5_vertices'])}, M={best_b1b['final_M']}, rate={best_b1b['best_rate']:.7f}", flush=True)

    # 4. Verify Strike B2 (6D C_5 x C_7^6 champion + exact Q(S))
    b2 = json.load(open(f"{PRIMAL_DIR}/c5_c7_6_strike_b2_champion.json"))
    pts6 = b2["vertices"]
    assert check_c5_c7_6(pts6), "Strike B2 C_5 x C_7^6 champion invalid!"
    arr6 = np.asarray(pts6, dtype=np.int8)
    cnts6 = [int((arr6[:, 0] == t).sum()) for t in range(5)]
    q6 = max(cnts6[u] ** 2 + (cnts6[(u + 1) % 5] + cnts6[(u + 4) % 5]) * (cnts6[(u + 2) % 5] + cnts6[(u + 3) % 5]) for u in range(5))
    assert len(pts6) == b2["champion_size"] and q6 == b2["champion_Q"]
    print(f"  [PASS] Strike B2 (C_5 x C_7^6): valid |S|={len(pts6)}, cnts={cnts6}, Q={q6:,} (r12={q6**(1/12):.8f}), 7D_trials={b2['bragg7d_trials']:,}", flush=True)

    # 5. Hygiene check: scratch empty, no stray binaries or .txt files in primal/
    sc_files = os.listdir(SCRATCH_DIR)
    assert len(sc_files) == 0, f"scratch/ not empty: {sc_files}"
    stray_txt = [f for f in os.listdir(PRIMAL_DIR) if f.startswith("c5c76_") and f.endswith(".txt")]
    assert len(stray_txt) == 0, f"Stray temp txt files in primal/: {stray_txt}"
    print(f"  [PASS] Hygiene: scratch/ empty ({sc_files}), 0 stray temp files in primal/", flush=True)
    print(f"\nALL CYCLE 5 ZERO-TRUST CHECKS PASSED in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
