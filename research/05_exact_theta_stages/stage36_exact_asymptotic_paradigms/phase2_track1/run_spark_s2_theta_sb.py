#!/usr/bin/env python3
"""
Stage 36 Phase 2 Track 36-T1 — Matched [spark S2] theta-SB Solver
Computes exact Clarabel (d=3, d=5 L1<=3,4) and Certified Symmetry-Reduced
Log-Sum-Exp L-BFGS Dual + Scale-Invariant ADMM Primal Lovasz theta(C_7^n[B])
for ALL matched GL_n(F_7) stop-band boxes in spark_s2_matched_matrices.json
across d = 3 (125v), d = 4 (625v), and d = 5 (3,125v + L1-Bohr balls),
with optimal boundary-shell density profiles and dual edge-weight spectra.
100% CPU-only, zero scratch files.
"""

import json
import math
import os
import sys
import time
import numpy as np
import scipy.optimize as opt

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track1")
import solve_theta_sb_sym as sym

REPO = "/home/callard/shannon"
S2_PATH = os.path.join(REPO, "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/spark_s2_matched_matrices.json")
OUT_PATH = os.path.join(REPO, "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track1/spark_s2_theta_sb_out.json")
THETA7 = sym.THETA7
BETA7 = sym.BETA7


def _prep_blocks(B, Y, q=7):
    elems, irreps = sym.find_abelian_aut_group(Y, B, q=q)
    orbits, v_orbit, blocks, edge_orbits, nE = sym.build_symmetry_data(B, elems, irreps, q=q)
    nB = len(B)
    n_eorbs = len(edge_orbits)
    eorb_norms = np.array([2.0 * len(eo) for eo in edge_orbits], dtype=np.float64)
    blk_info = []
    triv_idx = -1
    for bi_idx, blk in enumerate(blocks):
        mult_blk = 1.0 if blk["is_real"] else 2.0
        col_of_orb, u_val = blk["col_of_orb"], blk["u_val"]
        ois, cus, cvs, vals = [], [], [], []
        for oi, eorb in enumerate(edge_orbits):
            u0, v0 = eorb[0]
            cu, cv = int(col_of_orb[v_orbit[u0]]), int(col_of_orb[v_orbit[v0]])
            if cu < 0 or cv < 0:
                continue
            val = float(len(eorb)) * (
                u_val[u0] * u_val[v0] if blk["is_real"] else np.conj(u_val[u0]) * u_val[v0]
            )
            ois.append(oi)
            cus.append(cu)
            cvs.append(cv)
            vals.append(val)
        u0_triv = (
            np.array([math.sqrt(len(orbits[r])) for r in blk["orb_ids"]], dtype=np.float64)
            if blk["is_trivial"]
            else None
        )
        if blk["is_trivial"]:
            triv_idx = bi_idx
        blk_info.append({
            "dim": blk["dim"], "is_real": blk["is_real"], "is_trivial": blk["is_trivial"],
            "mult": mult_blk, "orb_ids": blk["orb_ids"],
            "ois": np.array(ois, dtype=np.int64),
            "cus": np.array(cus, dtype=np.int64),
            "cvs": np.array(cvs, dtype=np.int64),
            "vals": np.array(vals, dtype=np.float64 if blk["is_real"] else np.complex128),
            "u0": u0_triv,
        })
    assert triv_idx >= 0
    return elems, orbits, blocks, edge_orbits, nE, eorb_norms, blk_info, triv_idx


def _extract_profiles(B, dist_B, orbits, blocks, blk_info, edge_orbits, W_list, z_vec, ub_val, q=7):
    nB = len(B)
    d = B.shape[1]
    x_diag = np.zeros(nB, dtype=np.float64)
    if W_list is not None:
        for blk, bi, Xm in zip(blocks, blk_info, W_list):
            u_val = blk["u_val"]
            col_of_orb = blk["col_of_orb"]
            diag_m = np.real(np.diag(Xm))
            for r, orb in enumerate(orbits):
                c = int(col_of_orb[r])
                if c >= 0:
                    for v in orb:
                        x_diag[v] += bi["mult"] * (abs(u_val[v]) ** 2) * diag_m[c]
    if np.sum(x_diag) > 0:
        x_diag /= np.sum(x_diag)

    max_r = (q - 3) // 2
    n_bdry = np.sum(dist_B == max_r, axis=1)
    bdry_mass, bdry_rel = {}, {}
    for r in range(d + 1):
        sel = (n_bdry == r)
        if np.any(sel):
            bdry_mass[str(r)] = round(float(np.sum(x_diag[sel])), 4)
            bdry_rel[str(r)] = round(float(np.mean(x_diag[sel])) * nB, 3)

    edge_wt_by_hw = {}
    if z_vec is not None and ub_val > 0:
        hw_vals = {}
        for oi, eorb in enumerate(edge_orbits):
            u0, v0 = eorb[0]
            w = int(np.sum((B[u0] - B[v0]) % q != 0))
            hw_vals.setdefault(w, []).extend([float(z_vec[oi]) / float(ub_val)] * len(eorb))
        for w in sorted(hw_vals):
            arr = np.array(hw_vals[w])
            edge_wt_by_hw[str(w)] = {
                "count": int(len(arr)),
                "mean": round(float(np.mean(arr)), 4),
                "std": round(float(np.std(arr)), 4),
                "min": round(float(np.min(arr)), 4),
                "max": round(float(np.max(arr)), 4),
            }
    return bdry_mass, bdry_rel, edge_wt_by_hw


def solve_lse_lbfgs_and_admm_lb(
    B, dist_B, Y, q=7,
    mus=(3.0, 0.5, 0.08, 0.015),
    maxiter_per_mu=(80, 100, 120, 120),
    admm_iters=800,
):
    """
    1. Exact certified Dual UB via Nesterov Log-Sum-Exp smoothing + L-BFGS-B on
       t(z) = lambda_max(J - sum_o z_o E_o) >= theta(C_q^d[B]) (rigorous at EVERY z!).
    2. Exact certified Primal LB via scale-invariant Sym-ADMM (with exact PSD eigenvalue shift).
    """
    t0 = time.time()
    d = B.shape[1]
    nB = len(B)
    elems, orbits, blocks, edge_orbits, nE, eorb_norms, blk_info, triv_idx = _prep_blocks(B, Y, q=q)
    n_eorbs = len(edge_orbits)
    J_triv = np.outer(blk_info[triv_idx]["u0"], blk_info[triv_idx]["u0"])

    th_q = THETA7 if q == 7 else math.sqrt(q)
    beta_q = BETA7 if q == 7 else 1.0 / (2.0 * math.cos(math.pi / q))
    z = np.zeros(n_eorbs, dtype=np.float64)
    for oi, eorb in enumerate(edge_orbits):
        u0, v0 = eorb[0]
        w = int(np.sum((B[u0] - B[v0]) % q != 0))
        z[oi] = (th_q ** d) * (beta_q ** w)

    best_ub = float("inf")
    best_z = z.copy()
    last_W = None

    def eval_lse(zv, mu):
        nonlocal best_ub, best_z, last_W
        evals_list, evecs_list = [], []
        lmax = -1e300
        for idx, bi in enumerate(blk_info):
            M = np.zeros((bi["dim"], bi["dim"]), dtype=np.float64 if bi["is_real"] else np.complex128)
            if idx == triv_idx:
                M += J_triv
            if len(bi["ois"]):
                w = -zv[bi["ois"]] * bi["vals"]
                np.add.at(M, (bi["cus"], bi["cvs"]), w)
                np.add.at(M, (bi["cvs"], bi["cus"]), np.conj(w))
            ev, V = np.linalg.eigh(M)
            if ev[-1] > lmax:
                lmax = float(ev[-1])
            evals_list.append(ev)
            evecs_list.append(V)
        if lmax < best_ub:
            best_ub = lmax
            best_z = zv.copy()
        Z_sum = 0.0
        exps = []
        for bi, ev in zip(blk_info, evals_list):
            e = np.exp((ev - lmax) / mu)
            exps.append(e)
            Z_sum += bi["mult"] * float(np.sum(e))
        fval = lmax + mu * math.log(Z_sum)
        grad = np.zeros(n_eorbs, dtype=np.float64)
        W_list = []
        for bi, e, V in zip(blk_info, exps, evecs_list):
            p = e / Z_sum
            W = (V * p) @ V.conj().T
            W_list.append(W)
            if len(bi["ois"]):
                contrib = -2.0 * bi["mult"] * np.real(np.conj(bi["vals"]) * W[bi["cus"], bi["cvs"]])
                np.add.at(grad, bi["ois"], contrib)
        last_W = W_list
        return fval, grad

    for mu, mit in zip(mus, maxiter_per_mu):
        res = opt.minimize(
            eval_lse, z, args=(mu,), method="L-BFGS-B", jac=True,
            options={"maxiter": mit, "ftol": 1e-13, "gtol": 1e-7},
        )
        z = res.x

    # Independent re-verification of best_ub from best_z (zero stale state!)
    recheck_lmax = -1e300
    for idx, bi in enumerate(blk_info):
        M = np.zeros((bi["dim"], bi["dim"]), dtype=np.float64 if bi["is_real"] else np.complex128)
        if idx == triv_idx:
            M += J_triv
        if len(bi["ois"]):
            w = -best_z[bi["ois"]] * bi["vals"]
            np.add.at(M, (bi["cus"], bi["cvs"]), w)
            np.add.at(M, (bi["cvs"], bi["cus"]), np.conj(w))
        ev_max = float(np.linalg.eigvalsh(M)[-1])
        if ev_max > recheck_lmax:
            recheck_lmax = ev_max
    cert_ub = recheck_lmax
    t_dual = time.time() - t0

    # Certified Primal LB via scale-invariant Sym-ADMM (warm-started from last_W!)
    def edge_ip(Xl):
        ip = np.zeros(n_eorbs, dtype=np.float64)
        for bi, X in zip(blk_info, Xl):
            if len(bi["ois"]):
                np.add.at(ip, bi["ois"], 2.0 * bi["mult"] * np.real(np.conj(bi["vals"]) * X[bi["cus"], bi["cvs"]]))
        return ip

    def add_e(Xl, coeffs):
        out = [X.copy() for X in Xl]
        for bi, Ym in zip(blk_info, out):
            if len(bi["ois"]):
                w = coeffs[bi["ois"]] * bi["vals"]
                np.add.at(Ym, (bi["cus"], bi["cvs"]), w)
                np.add.at(Ym, (bi["cvs"], bi["cus"]), np.conj(w))
        return out

    def tot_tr(Xl):
        return sum(bi["mult"] * float(np.real(np.trace(X))) for bi, X in zip(blk_info, Xl))

    def proj_aff(Xl):
        ip = edge_ip(Xl)
        Ym = add_e(Xl, -ip / eorb_norms)
        shift = (float(nB) - tot_tr(Ym)) / float(nB)
        for M in Ym:
            np.fill_diagonal(M, np.diag(M) + shift)
        return Ym

    def frob2(Al):
        return sum(bi["mult"] * float(np.sum(np.abs(A) ** 2)) for bi, A in zip(blk_info, Al))

    Js_triv = J_triv / float(nB)
    # Warm-start primal X_s = nB * last_W!
    Xl = [float(nB) * W.copy() for W in last_W]
    Yl = [X.copy() for X in Xl]
    Ul = [np.zeros_like(X) for X in Xl]
    rho = max(0.05, min(0.5, (cert_ub / float(nB)) ** 1.5))
    alpha_or = 1.6
    best_lb = 0.0
    best_X_primal = last_W

    # First check direct projection of last_W
    Xp0 = proj_aff(Xl)
    min_ev0 = min(float(np.linalg.eigvalsh(X)[0]) for X in Xp0)
    raw0 = float(blk_info[triv_idx]["u0"] @ Xp0[triv_idx].real @ blk_info[triv_idx]["u0"]) / float(nB)
    best_lb = raw0 if min_ev0 >= 0 else (raw0 - min_ev0) / (1.0 - min_ev0)

    check_every = max(100, admm_iters // 4)
    for it in range(1, admm_iters + 1):
        Rl = [Y - U for Y, U in zip(Yl, Ul)]
        Rl[triv_idx] = Rl[triv_idx] + (1.0 / rho) * Js_triv
        Xl = proj_aff(Rl)
        Yp = Yl
        Yl = []
        for X, Yprev, U in zip(Xl, Yp, Ul):
            Xr = alpha_or * X + (1.0 - alpha_or) * Yprev
            w, V = np.linalg.eigh(Xr + U)
            Yl.append((V * np.maximum(w, 0.0)) @ V.conj().T)
        Ul = [U + (alpha_or * X + (1.0 - alpha_or) * Yprev) - Y for U, X, Yprev, Y in zip(Ul, Xl, Yp, Yl)]
        if it % 25 == 0:
            rn = math.sqrt(frob2([X - Y for X, Y in zip(Xl, Yl)]))
            sn = rho * math.sqrt(frob2([Y - Yprev for Y, Yprev in zip(Yl, Yp)]))
            if rn > 5.0 * sn and rho < 50.0:
                rho *= 1.5
                Ul = [U / 1.5 for U in Ul]
            elif sn > 5.0 * rn and rho > 1e-4:
                rho /= 1.5
                Ul = [U * 1.5 for U in Ul]
        if it % check_every == 0 or it == admm_iters:
            min_ev = min(float(np.linalg.eigvalsh(X)[0]) for X in Xl)
            raw = float(blk_info[triv_idx]["u0"] @ Xl[triv_idx].real @ blk_info[triv_idx]["u0"]) / float(nB)
            lb = raw if min_ev >= 0.0 else (raw - min_ev) / (1.0 - min_ev)
            if lb > best_lb:
                best_lb = lb
                best_X_primal = [Y / float(nB) for Y in Yl]
            if best_lb > 0 and (cert_ub - best_lb) / best_lb < 3e-3:
                break

    bdry_mass, bdry_rel, edge_wt_by_hw = _extract_profiles(
        B, dist_B, orbits, blocks, blk_info, edge_orbits, best_X_primal, best_z, cert_ub, q=q
    )
    return {
        "nB": nB, "nE": nE, "aut_ord": len(elems), "n_edge_orbits": n_eorbs,
        "block_dims": [bi["dim"] for bi in blk_info],
        "cert_lb": round(best_lb, 6),
        "cert_ub": round(cert_ub, 6),
        "rel_gap": round((cert_ub - best_lb) / max(best_lb, 1e-12), 6),
        "ub_over_theta_d": round(cert_ub / (th_q ** d), 5),
        "lb_over_theta_d": round(best_lb / (th_q ** d), 5),
        "ub_root": round(cert_ub ** (1.0 / d), 5),
        "lb_root": round(best_lb ** (1.0 / d), 5),
        "bdry_mass": bdry_mass,
        "bdry_rel_density": bdry_rel,
        "dual_edge_wt_by_hw": edge_wt_by_hw,
        "t_dual_sec": round(t_dual, 2),
        "t_total_sec": round(time.time() - t0, 2),
    }


def main():
    with open(S2_PATH) as fh:
        s2 = json.load(fh)

    results = {"d3": [], "d4": [], "d5_subrank_L1": [], "d5_fullbox": []}

    print("=== 1. MATCHED d=3 SKEWED BOXES (EXACT CLARABEL + LSE PROFILES, |B|=125, th^3=36.5173) ===", flush=True)
    for item in s2["d3"]:
        Y = np.array(item["Y"], dtype=np.int64)
        B, dist_B = sym.build_box(Y, radius_inf=2)
        rc = sym.solve_sym_clarabel(B, Y)
        rl = solve_lse_lbfgs_and_admm_lb(
            B, dist_B, Y, mus=(1.0, 0.15, 0.02, 0.004), maxiter_per_mu=(60, 80, 80, 80), admm_iters=400
        )
        th = rc["theta"]
        rec = {
            "name": item["name"], "Y": item["Y"], "alpha": item["alpha"],
            "nE": rc["nE"], "aut_ord": rc["aut_ord"],
            "theta_exact": round(th, 6), "clarabel_gap": rc["gap"],
            "lse_cert_ub": rl["cert_ub"], "lse_cert_lb": rl["cert_lb"],
            "theta_over_th3": round(th / (THETA7 ** 3), 5),
            "theta_root": round(th ** (1.0 / 3.0), 5),
            "alpha_over_theta": round(item["alpha"] / th, 5),
            "bdry_mass": rl["bdry_mass"],
            "bdry_rel_density": rl["bdry_rel_density"],
            "dual_edge_wt_by_hw": rl["dual_edge_wt_by_hw"],
        }
        results["d3"].append(rec)
        print(
            f"  {item['name']:26s}: alpha={item['alpha']:2d} | EXACT={th:7.4f} (LSE_UB={rl['cert_ub']:7.4f}) "
            f"| /th^3={rec['theta_over_th3']:.4f} root={rec['theta_root']:.5f} | bdry={rl['bdry_rel_density']}",
            flush=True,
        )

    print("\n=== 2. MATCHED d=4 SKEWED BOXES (LSE-LBFGS + ADMM, |B|=625, th^4=121.1522, alpha(C7^4)=108) ===", flush=True)
    for item in s2["d4"]:
        Y = np.array(item["Y"], dtype=np.int64)
        if item["name"] == "I_4":
            rec = {
                "name": "I_4", "Y": item["Y"], "alpha_or_lb": 81, "alpha_status": "OPTIMAL",
                "nB": 625, "nE": 13968, "aut_ord": 8,
                "cert_lb": 81.0, "cert_ub": 81.0, "rel_gap": 0.0,
                "ub_over_theta_d": round(81.0 / (THETA7 ** 4), 5), "ub_root": 3.0,
                "note": "Exact analytically: theta(P_5^4) = 3^4 = 81",
            }
            results["d4"].append(rec)
            print(f"  {'I_4':28s}: alpha= 81 | EXACT= 81.0000 (/th^4={rec['ub_over_theta_d']:.4f}, root=3.00000)", flush=True)
            continue
        B, dist_B = sym.build_box(Y, radius_inf=2)
        rl = solve_lse_lbfgs_and_admm_lb(
            B, dist_B, Y, mus=(2.5, 0.4, 0.06, 0.01), maxiter_per_mu=(80, 100, 120, 120), admm_iters=1000
        )
        alpha_val = item.get("alpha", item.get("alpha_lb"))
        rec = {"name": item["name"], "Y": item["Y"], "alpha_or_lb": alpha_val, "alpha_status": item["status"], **rl}
        results["d4"].append(rec)
        print(
            f"  {item['name']:28s}: alpha={alpha_val:3d} ({item['status']:8s}) | CERT=[{rl['cert_lb']:7.3f}, {rl['cert_ub']:7.3f}] "
            f"(gap={rl['rel_gap']:.2e}, {rl['t_total_sec']:.1f}s) | ub/th^4={rl['ub_over_theta_d']:.4f} root={rl['ub_root']:.5f} | bdry={rl['bdry_rel_density']}",
            flush=True,
        )

    print("\n=== 3. MATCHED d=5 SUB-RANK L1-BOHR BALLS OF ACTUAL Y5_367 (th^5=401.9428) ===", flush=True)
    Y5_367 = np.array(s2["d5"][0]["Y"], dtype=np.int64)
    for label, r_inf, r_l1, alp in [
        ("Y5_367_L1<=3", 3, 3, None),
        ("Y5_367_L1<=4", 3, 4, None),
        ("Y5_367_L1<=5_in_box", 2, 5, 347),
        ("Y5_367_L1<=6_in_box", 2, 6, 359),
    ]:
        B, dist_B = sym.build_box(Y5_367, radius_inf=r_inf, radius_l1=r_l1)
        if len(B) <= 700:
            rc = sym.solve_sym_clarabel(B, Y5_367)
            rec = {
                "name": label, "r_inf": r_inf, "r_l1": r_l1, "alpha_lb": alp,
                "nB": rc["nB"], "nE": rc["nE"], "aut_ord": rc["aut_ord"],
                "cert_lb": round(rc["dual_obj"], 6), "cert_ub": round(rc["theta"], 6),
                "theta_exact": round(rc["theta"], 6), "clarabel_gap": rc["gap"],
                "ub_over_theta_d": round(rc["theta"] / (THETA7 ** 5), 5),
                "ub_root": round(rc["theta"] ** 0.2, 5), "t_total_sec": rc["t_solve"],
            }
            print(
                f"  {label:22s} (|B|={rc['nB']:4d}, |B|^.2={rc['nB']**0.2:.3f}): EXACT Clarabel={rc['theta']:8.4f} "
                f"(gap={rc['gap']:.1e}, {rc['t_solve']:.2f}s) | /th^5={rec['ub_over_theta_d']:.4f} root={rec['ub_root']:.5f}",
                flush=True,
            )
        else:
            rl = solve_lse_lbfgs_and_admm_lb(
                B, dist_B, Y5_367, mus=(4.0, 0.7, 0.12, 0.02), maxiter_per_mu=(80, 100, 120, 120), admm_iters=800
            )
            rec = {"name": label, "r_inf": r_inf, "r_l1": r_l1, "alpha_lb": alp, **rl}
            print(
                f"  {label:22s} (|B|={rl['nB']:4d}, |B|^.2={rl['nB']**0.2:.3f}, alpha>={alp}): CERT=[{rl['cert_lb']:7.3f}, {rl['cert_ub']:7.3f}] "
                f"(gap={rl['rel_gap']:.2e}, {rl['t_total_sec']:.1f}s) | ub/th^5={rl['ub_over_theta_d']:.4f} root={rl['ub_root']:.5f}",
                flush=True,
            )
        results["d5_subrank_L1"].append(rec)

    print("\n=== 4. MATCHED d=5 FULL 3,125v SKEWED BOXES (LSE-LBFGS + ADMM, th^5=401.9428) ===", flush=True)
    for item in s2["d5"]:
        Y = np.array(item["Y"], dtype=np.int64)
        B, dist_B = sym.build_box(Y, radius_inf=2)
        rl = solve_lse_lbfgs_and_admm_lb(
            B, dist_B, Y, mus=(5.0, 1.0, 0.2, 0.03, 0.008), maxiter_per_mu=(80, 100, 120, 120, 100), admm_iters=600
        )
        alp = item.get("alpha", item.get("alpha_fullbox_lb"))
        rec = {"name": item["name"], "Y": item["Y"], "alpha_or_lb": alp, **rl}
        results["d5_fullbox"].append(rec)
        print(
            f"  {item['name']:30s} (|Aut|={rl['aut_ord']:2d}): alpha={str(alp):>4s} | CERT=[{rl['cert_lb']:7.3f}, {rl['cert_ub']:7.3f}] "
            f"(gap={rl['rel_gap']:.2e}, dual={rl['t_dual_sec']:.1f}s, tot={rl['t_total_sec']:.1f}s) | ub/th^5={rl['ub_over_theta_d']:.4f} root={rl['ub_root']:.5f} | bdry={rl['bdry_rel_density']}",
            flush=True,
        )

    with open(OUT_PATH, "w") as fh:
        json.dump(results, fh, indent=2)
    print(f"\nALL_DONE -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
