#!/usr/bin/env python3
"""Reproduce and diagnose prior d=6 (and d=5,d=4) polished leads."""
from __future__ import annotations

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q


def analyze(tag, path, run_verify=True):
    rho, betas = Q.load_npz(path)
    m, nv, r, _ = betas.shape
    t0 = time.time()
    out = {"tag": tag, "path": path, "sha256": Q.sha256_file(path),
           "shape": [m, nv, r], "r": int(r)}
    if run_verify:
        ver = Q.verify_common(rho, betas)
        out["verify_common"] = ver
    B = Q.herm(betas)
    rhoH = 0.5 * (rho + rho.conj().T)
    evr = np.linalg.eigvalsh(rhoH)
    out["rho_eigs"] = {"min": float(evr.min()), "max": float(evr.max()),
                       "trace": float(np.trace(rhoH).real),
                       "cond": float(evr.max() / evr.min()),
                       "top8": [float(x) for x in evr[-8:][::-1]]}
    evb = np.linalg.eigvalsh(Q.herm(B))
    out["beta_eigs"] = {
        "global_min": float(evb.min()), "global_max": float(evb.max()),
        "count_neg_lt_-1e-12": int((evb < -1e-12).sum()),
        "count_abs_lt_1e-12": int((np.abs(evb) < 1e-12).sum()),
        "count_gt_1e-12": int((evb > 1e-12).sum()),
        "count_gt_1e-8": int((evb > 1e-8).sum()),
        "quantiles": [float(x) for x in np.quantile(evb, [0, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0])],
    }
    # per-site/message eigenvalue stats
    ev_site = np.array([[np.linalg.eigvalsh(Q.herm(B[i, u])) for u in range(nv)] for i in range(m)])
    # ev_site: (m,nv,r)
    out["site_stats"] = {
        "min_eig_site": float(ev_site.min()),
        "max_eig_site": float(ev_site.max()),
        "rank_gt_1e-12_mean": float((ev_site > 1e-12).sum(axis=-1).mean()),
        "rank_gt_1e-8_mean": float((ev_site > 1e-8).sum(axis=-1).mean()),
        "rank_gt_1e-4_mean": float((ev_site > 1e-4).sum(axis=-1).mean()),
        "trace_site_min": float(np.trace(Q.herm(B), axis1=-2, axis2=-1).real.min()),
        "trace_site_max": float(np.trace(Q.herm(B), axis1=-2, axis2=-1).real.max()),
    }
    # residual breakdown
    pr = Q.pair_residuals(B)
    T = pr["T"]
    ii, jj, uu, vv = pr["i"], pr["j"], pr["u"], pr["v"]
    order = np.argsort(T)[::-1]
    top = []
    for k in order[:20]:
        top.append({"i": int(ii[k]), "j": int(jj[k]), "u": int(uu[k]), "v": int(vv[k]),
                    "T": float(T[k]), "fro": float(np.sqrt(T[k])),
                    "u_vertex": Q.VERT[int(uu[k])], "v_vertex": Q.VERT[int(vv[k])],
                    "same_site": bool(uu[k] == vv[k])})
    out["pair_residual"] = {
        "F": pr["F"], "Tmax": pr["Tmax"], "mc": pr["mc"],
        "sum_note": "sum over i<j, M[u,v]=1 of ||beta_i^u beta_j^v||_F^2",
        "count_T_gt_1e-12": int((T > 1e-12).sum()),
        "count_T_gt_1e-14": int((T > 1e-14).sum()),
        "count_T_gt_1e-16": int((T > 1e-16).sum()),
        "count_T_gt_1e-18": int((T > 1e-18).sum()),
        "quantiles_T": [float(x) for x in np.quantile(T, [0, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999, 1.0])],
        "sum_T_over_mc2": float(pr["F"] / pr["Tmax"]) if pr["Tmax"] > 0 else None,
        "top20": top,
    }
    # message-aggregated and site-aggregated sums
    msg_sums = np.zeros(m)
    np.add.at(msg_sums, ii, T)
    np.add.at(msg_sums, jj, T)
    out["pair_residual"]["message_sum_T"] = [float(x) for x in msg_sums]
    site_sums = np.zeros(nv)
    np.add.at(site_sums, uu, T)
    np.add.at(site_sums, vv, T)
    out["pair_residual"]["site_sum_T"] = [float(x) for x in site_sums]
    ord_sites = np.argsort(site_sums)[::-1]
    out["pair_residual"]["top5_sites"] = [
        {"u": int(u), "vertex": Q.VERT[int(u)], "sum_T": float(site_sums[u])}
        for u in ord_sites[:5]]
    # each (i,j) pair max
    pair_max = {}
    for i in range(m):
        for j in range(i + 1, m):
            sel = (ii == i) & (jj == j)
            pair_max[f"{i}-{j}"] = float(np.sqrt(T[sel].max()))
    out["pair_residual"]["pair_max_fro"] = pair_max
    # trace / product eigenvalue info for worst pair
    k = order[0]
    A = Q.herm(B[ii[k], uu[k]])
    Bv = Q.herm(B[jj[k], vv[k]])
    P = A @ Bv
    sv = np.linalg.svd(P, compute_uv=False)
    out["worst_pair_product"] = {
        "i": int(ii[k]), "j": int(jj[k]), "u": int(uu[k]), "v": int(vv[k]),
        "fro": float(np.linalg.norm(P)),
        "singular_values_top10": [float(x) for x in sv[:10]],
        "eigs_of_A": [float(x) for x in np.linalg.eigvalsh(A)[::-1][:10]],
        "eigs_of_B": [float(x) for x in np.linalg.eigvalsh(Bv)[::-1][:10]],
    }
    # count how many distinct worst products near max
    out["top_pair_count"] = len(order)
    out["seconds"] = round(time.time() - t0, 2)
    return out


def main():
    base = os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays")
    allout = {"agent": "qd-p2-w05", "task": "reproduce + diagnose prior polished leads"}
    for d in (4, 5, 6):
        tag = f"prior_polished_d{d}"
        path = os.path.join(base, f"polished_d{d}.npz")
        rec = analyze(tag, path)
        allout[tag] = rec
        pr = rec["pair_residual"]
        print(f"d={d} r={rec['r']} verify_metric={rec['verify_common']['residual_metric']:.6e} "
              f"sum={rec['verify_common']['sum_residual']:.3e} "
              f"mc={pr['mc']:.6e} F={pr['F']:.6e} "
              f"eig_min_beta={rec['beta_eigs']['global_min']:.3e} "
              f"eig_min_rho={rec['rho_eigs']['min']:.3e}", flush=True)
        print(f"   worst: i={pr['top20'][0]['i']} j={pr['top20'][0]['j']} "
              f"u={pr['top20'][0]['u']} v={pr['top20'][0]['v']} "
              f"(same_site={pr['top20'][0]['same_site']}) fro={pr['top20'][0]['fro']:.6e}", flush=True)
        print(f"   rank profile site mean: >1e-12 {rec['site_stats']['rank_gt_1e-12_mean']:.2f} "
              f">1e-8 {rec['site_stats']['rank_gt_1e-8_mean']:.2f} "
              f">1e-4 {rec['site_stats']['rank_gt_1e-4_mean']:.2f}", flush=True)
        print(f"   seconds={rec['seconds']}", flush=True)
    Q.write_json("diag_prior_leads.json", allout)
    print("wrote", os.path.join(Q.OUTPUTS, "diag_prior_leads.json"))


if __name__ == "__main__":
    main()
