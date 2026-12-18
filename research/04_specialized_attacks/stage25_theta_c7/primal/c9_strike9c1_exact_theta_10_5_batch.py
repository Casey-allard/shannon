#!/usr/bin/env python3
"""
Exact 12-digit Lovasz theta(Q(H)) via Primal Delsarte LP (HiGHS-IPM) on 12 random + 5 algebraic
strictly-irreducible [10, 5]_7 codes (comparing directly against Product theta=9.6125 and Gate=8.0379!).
"""
import json, time
import numpy as np
from scipy.optimize import linprog

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"

def unpack_vec(val, r):
    v = np.zeros(r, dtype=np.int64)
    for k in range(r): v[k] = val % 7; val //= 7
    return v

def pack_vec(v):
    p, s = 1, 0
    for x in v: s += int(x % 7) * p; p *= 7
    return s

def mult_tensor(cols, r=5):
    H = np.column_stack([unpack_vec(c, r) for c in cols]) % 7
    f = np.zeros((7,) * r, dtype=np.int32)
    f[(0,) * r] = 1
    for j in range(len(cols)):
        h = H[:, j]
        fp, fm = f, f
        for ax in range(r):
            sh = int(h[ax])
            if sh: fp = np.roll(fp, sh, axis=ax); fm = np.roll(fm, -sh, axis=ax)
        f = f + fp + fm
    return f

P = 7 ** 5
COORDS = np.array(np.unravel_index(np.arange(P), (7,)*5, order='F')).T
NEG_IDS = ((-COORDS) % 7) @ (7 ** np.arange(5))
CHI_REPS = np.array([0] + [c for c in range(1, P) if c < NEG_IDS[c]], dtype=np.int64)
CHI_C = COORDS[CHI_REPS]
COS7 = np.cos(2.0 * np.pi * np.arange(7) / 7.0)

def exact_theta_r5(f_tensor):
    f_flat = np.transpose(f_tensor, (4, 3, 2, 1, 0)).reshape(-1)
    U0_pairs = [s for s in range(1, P) if f_flat[s] == 0 and s < NEG_IDS[s]]
    if not U0_pairs:
        return 1.0, 0
    u_c = COORDS[U0_pairs]
    dots = (CHI_C @ u_c.T) % 7
    M = 2.0 * COS7[dots]
    c_obj = -2.0 * np.ones(len(U0_pairs), dtype=np.float64)
    res = linprog(c_obj, A_ub=-M, b_ub=np.ones(len(CHI_REPS)), bounds=(None, None), method="highs-ipm")
    assert res.success, f"LP failed: {res.message}"
    return 1.0 + (-float(res.fun)), 2 * len(U0_pairs)

def main():
    t0 = time.time()
    rng = np.random.default_rng(2026995)
    recs = []
    # 1. Include our verified alpha_Q=7 subgroup [10,5]_7 code (N0=2,018)
    with open(f"{PRIMAL_DIR}/c9_strike9c1_highrate_codes_out.json") as fp:
        d_hi = json.load(fp)
    c_sub = [fam for fam in d_hi["families"] if fam["d"] == 10 and fam["k"] == 5][0]["cols"]
    th_sub, n0_sub = exact_theta_r5(mult_tensor(c_sub))
    print(f"  [10,5]_7 (aQ=7 subgroup, N0={n0_sub:4d}): EXACT theta(Q) = {th_sub:.6f} (Product=9.6125, Gate=8.0379)", flush=True)
    recs.append({"kind": "aQ7_subgroup", "N0": n0_sub, "exact_theta": round(th_sub, 6), "cols": c_sub})

    # 2. Sample 12 random strictly-irreducible [10,5]_7 codes with N0 <= 1,400!
    cnt = 0
    while cnt < 12:
        cols = [1, 7, 49, 343, 2401]
        f = np.zeros((7,)*5, dtype=np.int32); f[(0,)*5] = 1
        for ax in range(5): f = f + np.roll(f, 1, axis=ax) + np.roll(f, -1, axis=ax)
        for _ in range(5):
            zs = np.argwhere(f == 0); p = zs[rng.integers(len(zs))]; cols.append(pack_vec(p))
            fp, fm = f, f
            for ax in range(5):
                sh = int(p[ax])
                if sh: fp = np.roll(fp, sh, axis=ax); fm = np.roll(fm, -sh, axis=ax)
            f = f + fp + fm
        n0 = int((f == 0).sum())
        if n0 > 1200: continue
        t1 = time.time()
        th, n0_chk = exact_theta_r5(f)
        cnt += 1
        print(f"  [10,5]_7 rand #{cnt:2d} (N0={n0_chk:4d}): EXACT theta(Q) = {th:.6f} ({time.time()-t1:.2f}s)", flush=True)
        recs.append({"kind": f"random_{cnt}", "N0": n0_chk, "exact_theta": round(th, 6), "cols": [int(x) for x in cols]})

    # 3. Also test 5 cyclic/geometric algebraic [10,5]_7 codes in F_{7^5}!
    # Find primitive poly x^5 = a2*x^2 + a1*x + a0 over F_7
    pow_x = None
    for a2 in range(7):
        for a1 in range(7):
            for a0 in range(1, 7):
                cur = [1, 0, 0, 0, 0]
                seq = [1]
                ok = True
                for step in range(1, 16806):
                    top = cur[4]
                    cur = [(top*a0)%7, (cur[0]+top*a1)%7, (cur[1]+top*a2)%7, cur[2], cur[3]]
                    vid = pack_vec(cur)
                    if vid == 1: ok = False; break
                    seq.append(vid)
                if ok and len(seq) == 16806:
                    pow_x = seq; break
            if pow_x: break
        if pow_x: break

    alg_cnt = 0
    for k in range(1, 2000):
        if alg_cnt >= 5: break
        cols = [pow_x[(j * k) % 16806] for j in range(10)]
        f = mult_tensor(cols)
        if f[(0,)*5] != 1: continue
        n0 = int((f == 0).sum())
        if n0 > 1200: continue
        t1 = time.time()
        th, n0_chk = exact_theta_r5(f)
        alg_cnt += 1
        print(f"  [10,5]_7 cyclic k={k:3d} (N0={n0_chk:4d}): EXACT theta(Q) = {th:.6f} ({time.time()-t1:.2f}s)", flush=True)
        recs.append({"kind": f"cyclic_k{k}", "N0": n0_chk, "exact_theta": round(th, 6), "cols": cols})

    ths = [r["exact_theta"] for r in recs]
    print(f"\n==> EXACT LOVASZ THETA(Q(H)) SUMMARY ({len(recs)} [10,5]_7 codes): "
          f"min={min(ths):.4f}, med={np.median(ths):.4f}, max={max(ths):.4f} vs Gate=8.0379 (Prod=9.6125)!", flush=True)
    out = {"elapsed_sec": round(time.time() - t0, 2), "records": recs,
           "min_theta": min(ths), "med_theta": round(float(np.median(ths)), 6), "max_theta": max(ths)}
    with open(f"{PRIMAL_DIR}/c9_strike9c1_exact_theta_10_5_batch_out.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved c9_strike9c1_exact_theta_10_5_batch_out.json in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
