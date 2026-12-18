#!/usr/bin/env python3
"""
Stage 26 Cycle 7 Endgame — Forge 1 Peeling / Shortening & Monomial-Rank Audit.

Mandatory Asymptotic Litmus Test:
"If this succeeds, it stress-tests every candidate Option 1 proof mechanism inside the
sole remaining Conj C6-A2 distance gap 0 < delta < 0.235 (low-weight codeword peeling,
sparse+low-rank decomposition, and universal F(M) <= rho^{r_mono(M)}) against our
exact forged d = 6..20 adversarial matrices without stalling on finite d."
"""
import json
import math
import os
import sys
import numpy as np

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
S_HAT = np.array([sum(S_WT[x] * math.cos(2 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) for u in range(7)])
S_DUAL = S_HAT / math.sqrt(7.0)


def rref_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape
    r = 0
    pivs = []
    for c in range(n):
        if r >= m:
            break
        sel = -1
        for i in range(r, m):
            if M[i, c] != 0:
                sel = i
                break
        if sel < 0:
            continue
        M[[r, sel]] = M[[sel, r]]
        iv = INV7[int(M[r, c])]
        M[r] = (M[r] * iv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M[:r], pivs


def rank_mod7(A):
    R, _ = rref_mod7(A)
    return int(R.shape[0])


def nullspace_mod7(A):
    """Return basis rows of ker(A) mod 7."""
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape
    R, pivs = rref_mod7(M)
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for row_i, pc in enumerate(pivs):
            v[pc] = (-R[row_i, fc]) % 7
        basis.append(v)
    return np.array(basis, dtype=np.int64) if basis else np.zeros((0, n), dtype=np.int64)


def exact_low_weight_subspace(M_list, thresh_frac=0.235):
    r"""
    For d <= 8, enumerate ALL codewords of C_M = {(z, Mz)} and C_M^perp = {(-M^T w, w)}
    having Hamming weight < thresh_frac * (2d) (i.e. inside the gap delta < 0.235!).
    Return:
      - d_min, d_dual, delta
      - n_low_primal, dim_low_primal (dimension of span of low-weight primal codewords)
      - n_low_dual, dim_low_dual
      - shortest_after_peel: min weight of a codeword OUTSIDE the low-weight subspace
        (Wait: if dim_low < d, check residual min weight in C_M \ W_low and on a
         punctured/shortened quotient!)
    """
    M = np.array(M_list, dtype=np.int64) % 7
    d = M.shape[0]
    cutoff = int(math.floor(thresh_frac * 2 * d - 1e-9))  # weight <= cutoff violates delta >= 0.235
    if d > 8:
        return None

    # Vectorized chunked enumeration over F_7^d (7^8 = 5.76M, takes ~0.35s in numpy!)
    def scan_code(A, wt_vec):
        # Codewords (z, A z) for z in F_7^d (with primal s for C_M, dual s_dual = s_hat/sqrt(7) for C_M^perp!)
        N = 7 ** d
        chunk = 7 ** min(d, 5)
        low_zs = []
        low_wts = []
        min_w = 2 * d
        # Build base grid of last k coords
        k_inner = min(d, 5)
        k_outer = d - k_inner
        inner = np.zeros((7 ** k_inner, k_inner), dtype=np.int64)
        idx = np.arange(7 ** k_inner, dtype=np.int64)
        for j in range(k_inner - 1, -1, -1):
            inner[:, j] = idx % 7
            idx //= 7
        A_T = A.T % 7
        A_inner = A_T[k_outer:, :]  # (k_inner, d)
        y_inner = (inner @ A_inner) % 7
        wt_z_inner = np.count_nonzero(inner, axis=1)

        n_outer = 7 ** k_outer
        for o_id in range(n_outer):
            z_out = np.zeros(k_outer, dtype=np.int64)
            t = o_id
            for j in range(k_outer - 1, -1, -1):
                z_out[j] = t % 7
                t //= 7
            wt_z_out = int(np.count_nonzero(z_out))
            y_out = (z_out @ A_T[:k_outer, :]) % 7 if k_outer > 0 else np.zeros(d, dtype=np.int64)
            y = (y_inner + y_out) % 7
            wts = wt_z_out + wt_z_inner + np.count_nonzero(y, axis=1)
            if o_id == 0:
                wts[0] = 2 * d + 1  # ignore 0 codeword
            cur_min = int(wts.min())
            if cur_min < min_w:
                min_w = cur_min
            mask = wts <= cutoff
            if np.any(mask):
                hits = np.nonzero(mask)[0]
                for hi in hits:
                    z_full = np.concatenate([z_out, inner[hi]])
                    low_zs.append(z_full)
                    low_wts.append(int(wts[hi]))
        dim_low = rank_mod7(np.array(low_zs, dtype=np.int64)) if low_zs else 0
        # Also find minimum weight OUTSIDE span(low_zs) (i.e. the NEXT weight threshold after peeling W_low!)
        next_min_outside = 2 * d
        if 0 < dim_low < d:
            # Find basis of W_low^perp so membership in W_low is H_low @ z == 0
            H_low = nullspace_mod7(np.array(low_zs, dtype=np.int64))  # (d - dim_low, d)
            H_T = H_low.T % 7
            H_inner = (inner @ H_T[k_outer:, :]) % 7
            for o_id in range(n_outer):
                z_out = np.zeros(k_outer, dtype=np.int64)
                t = o_id
                for j in range(k_outer - 1, -1, -1):
                    z_out[j] = t % 7
                    t //= 7
                wt_z_out = int(np.count_nonzero(z_out))
                y_out = (z_out @ A_T[:k_outer, :]) % 7 if k_outer > 0 else np.zeros(d, dtype=np.int64)
                syn_out = (z_out @ H_T[:k_outer, :]) % 7 if k_outer > 0 else np.zeros(H_low.shape[0], dtype=np.int64)
                syn = (H_inner + syn_out) % 7
                in_W = np.all(syn == 0, axis=1)
                if np.all(in_W):
                    continue
                y = (y_inner + y_out) % 7
                wts = wt_z_out + wt_z_inner + np.count_nonzero(y, axis=1)
                wts[in_W] = 2 * d + 1
                cm = int(wts.min())
                if cm < next_min_outside:
                    next_min_outside = cm
        elif dim_low == 0:
            next_min_outside = min_w
        else:
            next_min_outside = -1  # low-weight codewords span ALL of C_M!

        # Compute exact F contribution INSIDE W_low vs OUTSIDE W_low!
        F_low = 0.0
        if low_zs:
            # Exact sum over ALL of W_low (not just low-weight vectors, full linear subspace W_low!)
            B_low, _ = rref_mod7(np.array(low_zs, dtype=np.int64))
            k_w = B_low.shape[0]
            if k_w <= 6:
                coeffs = np.zeros((7 ** k_w, k_w), dtype=np.int64)
                idx_w = np.arange(7 ** k_w, dtype=np.int64)
                for j in range(k_w - 1, -1, -1):
                    coeffs[:, j] = idx_w % 7
                    idx_w //= 7
                Z_w = (coeffs @ B_low) % 7
                Y_w = (Z_w @ A_T) % 7
                F_low = float(np.sum(np.prod(wt_vec[Z_w], axis=1) * np.prod(wt_vec[Y_w], axis=1)))

        return {
            "d_min": min_w,
            "cutoff": cutoff,
            "n_low_proj": len(low_zs) // 6,
            "dim_low": dim_low,
            "next_min_outside_Wlow": next_min_outside,
            "delta_outside_Wlow": (next_min_outside / (2.0 * d)) if next_min_outside > 0 else 0.0,
            "F_inside_Wlow": F_low,
        }

    primal = scan_code(M, S_WT)
    dual = scan_code(M.T % 7, S_DUAL)
    return {"primal": primal, "dual": dual}


def main():
    path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_opt1_adversaries.json"
    with open(path) as f:
        recs = json.load(f)

    print("=== Stage 26 Cycle 7 Endgame — Forge 1 Peeling & Low-Weight Subspace Audit (cutoff delta < 0.235) ===", flush=True)
    out = []
    for r in recs:
        d = r["d"]
        if d > 8:
            # For d = 12..20 bridge matrices, verify invertibility and dense degrees
            M = np.array(r["M"], dtype=np.int64) % 7
            rk = rank_mod7(M)
            assert rk == d, f"{r['name']} not invertible!"
            out.append({
                "name": r["name"], "d": d, "F": r["F"], "F_root": r["F_root"],
                "delta_ub": r["delta"], "r_mono_ub": r["r_mono_ub"],
                "min_wt": r["min_wt"], "max_wt": r["max_wt"],
                "note": "Exact Fourier-Bridge high-d adversary (macroscopic low-weight subspace dim >= k-s)"
            })
            continue

        if r["delta"] >= 0.235 and "Kron_B2_tensor3" not in r["name"] and "Walsh" not in r["name"]:
            continue

        info = exact_low_weight_subspace(r["M"], thresh_frac=0.235)
        p = info["primal"]
        du = info["dual"]
        f_frac_p = p["F_inside_Wlow"] / r["F"] if r["F"] > 0 else 0.0
        print(
            f"  {r['name']:26s} | d={d} | F^(1/d)={r['F_root']:.6f} | delta={r['delta']:.4f} (cut<={p['cutoff']}) | "
            f"PRIMAL low: #{p['n_low_proj']:3d} dim={p['dim_low']}/{d} next_del={p['delta_outside_Wlow']:.4f} F_W/F={f_frac_p:.3f} | "
            f"DUAL low: #{du['n_low_proj']:3d} dim={du['dim_low']}/{d} next_del={du['delta_outside_Wlow']:.4f}",
            flush=True,
        )
        out.append({
            "name": r["name"], "d": d, "F": r["F"], "F_root": r["F_root"],
            "d_min": r["d_min"], "d_dual": r["d_dual"], "delta": r["delta"],
            "r_mono_ub": r["r_mono_ub"], "min_wt": r["min_wt"], "max_wt": r["max_wt"],
            "peeling_primal": p, "peeling_dual": du, "F_Wlow_primal_frac": f_frac_p,
        })

    # Also test Kronecker decay sequence B2^{\otimes k} & H2^{\otimes k} for k = 1, 2, 3 (d = 2, 4, 8)
    print("\n--- Exact Kronecker Tensor Decay Sequence (B2^k and Walsh H2^k, k=1,2,3 -> d=2,4,8) ---", flush=True)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    H2 = np.array([[1, 1], [1, 6]], dtype=np.int64)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int64)
    for lbl, base in [("B2", B2), ("H2_Walsh", H2), ("S2_Shear", S2)]:
        M = base.copy()
        for k in [1, 2, 3]:
            if k > 1:
                M = np.kron(M, base) % 7
            d = M.shape[0]
            if d <= 4:
                # Exact F
                idx = np.arange(7 ** d, dtype=np.int64)
                Z = np.zeros((7 ** d, d), dtype=np.int64)
                for j in range(d - 1, -1, -1):
                    Z[:, j] = idx % 7
                    idx //= 7
                Y = (Z @ M.T) % 7
                F_val = float(np.sum(np.prod(S_WT[Z], axis=1) * np.prod(S_WT[Y], axis=1)))
                wts = np.count_nonzero(Z, axis=1) + np.count_nonzero(Y, axis=1)
                wts[0] = 2 * d + 1
                dm = int(wts.min())
                print(f"  {lbl:8s}^otimes {k} (d={d:2d}): F^(1/d)={F_val**(1.0/d):.6f}, d_min={dm}, delta={dm/(2*d):.4f}", flush=True)
            else:
                # Look up d=8 from forge1_opt1_adversaries.json or compute S2^3 exact via 7^8 scan
                match = [r for r in recs if (lbl == "B2" and "Kron_B2_tensor3" in r["name"]) or (lbl == "H2_Walsh" and "Walsh_H2_tensor3" in r["name"])]
                if match:
                    r = match[0]
                    print(f"  {lbl:8s}^otimes {k} (d={d:2d}): F^(1/d)={r['F_root']:.6f}, d_min={r['d_min']}, delta={r['delta']:.4f}", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_peeling_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved peeling audit to {out_path}", flush=True)


if __name__ == "__main__":
    main()
