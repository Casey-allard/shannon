#!/usr/bin/env python3
"""
Round 4B Surgical Discovery Check (25s total, 8-thread AVX-512 Live-Perron CPU engine):
Our SCC anatomy audit of the 7 non-VT k=2 runs revealed a SHOCKING structural discovery:
  - And3_minus_rim's rho = 10.19010 lived 100% on an induced VT C_5 (5v)!
  - C7c_plus_deg3_mix's rho = 10.16441 lived 100% on the induced VT C_7^c (7v)!
  - C7sq_S14_asym's rho = 10.04327 lived 100% on an induced VT C_7 (7v)!
Test PURE VT imperfect graphs C_5 (1,225v), C_7 (2,401v), C_7^c (2,401v), And(3) (3,136v),
and Paley(13) (8,281v) with NON-EQUIVARIANT Live-Perron spectral ascent at k=2!
"""
import itertools, json, math, struct, subprocess, time
from pathlib import Path
import numpy as np

from r4b_nonvt_k2_driver import (
    OUT, BIN_CPU, THETA_C7, W26, complement, graph_c5, graph_c7, graph_c7sq,
    graph_andrasfai, graph_paley, all_maximal_cliques, weighted_cover_lp,
    weighted_max_set, build_prod3_csr, read_pack, decode_M, verify_0edge_prod3,
    spec_rad, exact_perron_lr,
)

A_M = graph_c7sq()
targets = [
    ("VT_C5",      graph_c5(),          5.0, 5101),
    ("VT_C7",      graph_c7(),          5.0, 5111),
    ("VT_C7c",     complement(graph_c7()), 5.0, 5121),
    ("VT_And3",    graph_andrasfai(3),  5.0, 5131),
    ("VT_Paley13", graph_paley(13),     6.0, 5141),
]

summary = []
for name, A_H, secs, seed in targets:
    t0 = time.time()
    n = A_H.shape[0]; nM = 49
    A_Hc = complement(A_H)
    clq = all_maximal_cliques(A_H)
    ind = all_maximal_cliques(A_Hc)
    gpath = OUT / f"r4b_vt_csr_{name}.bin"
    opath = OUT / f"r4b_vt_out_{name}.bin"
    wpath = OUT / f"r4b_vt_w_{name}.bin"
    nv, _ = build_prod3_csr(A_Hc, A_M, A_H, gpath)

    best_rho = 0.0; best_E = 0; best_edges = []; best_M = None
    best_card = 0; best_card_rho = 0.0; best_card_edges = []

    def harvest(sols):
        global best_rho, best_E, best_edges, best_M, best_card, best_card_rho, best_card_edges
        for s in sols:
            M, ed = decode_M(s, n, nM, n)
            rho = spec_rad(M)
            if rho > best_rho + 1e-9 or (abs(rho - best_rho) <= 1e-9 and len(s) > best_E):
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name}!"
                best_rho, best_E, best_edges, best_M = rho, len(s), ed, M
            if len(s) > best_card or (len(s) == best_card and rho > best_card_rho):
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name}!"
                best_card, best_card_rho, best_card_edges = len(s), rho, ed

    rng = np.random.default_rng(seed)
    # 3 diverse symmetry-breaking initializations for Live-Perron ascent + 1 uniform card pass
    inits = [
        ("Card", None, 0, secs * 0.25),
        # Focus on an independent set I* of H as hot columns (mimicking And3_minus_rim's C_5 discovery!)
        ("IndCol", np.outer(np.ones(n), np.array([3.0 if i in ind[0] else 0.4 for i in range(n)])), 1, secs * 0.25),
        # Random asymmetric exponential init
        ("AsymRnd", np.outer(np.exp(rng.normal(0, 0.8, n)), np.exp(rng.normal(0, 0.8, n))), 1, secs * 0.25),
        # Warm live Perron from best so far!
        ("Warm", "WARM", 1, secs * 0.25),
    ]
    for k_i, (tag, W, mode, s_run) in enumerate(inits):
        if isinstance(W, str) and W == "WARM":
            l, r = exact_perron_lr(best_M)
            W = np.outer(l + 0.03, r + 0.03)
        if W is None:
            w_arg = "unif"
        else:
            W_norm = W / (np.max(W) + 1e-12)
            wpath.write_bytes(np.asarray(W_norm, dtype=np.float64).reshape(n * n).tobytes())
            w_arg = str(wpath)
        subprocess.run([str(BIN_CPU), str(gpath), w_arg, str(opath), str(n), str(nM), str(mode), "8", f"{s_run:.2f}", str(seed + k_i * 71)],
                       check=True, stderr=subprocess.DEVNULL)
        harvest(read_pack(opath))

    for p in (gpath, opath, wpath): p.unlink(missing_ok=True)
    y_l, x_r = exact_perron_lr(best_M)
    ry = weighted_cover_lp(ind, y_l) / weighted_max_set(clq, y_l)
    rx = weighted_cover_lp(clq, x_r) / weighted_max_set(ind, x_r)
    ub = 10.0 * min(ry, rx)
    rate = math.sqrt(best_rho)
    print(f"{name:12s} (n={n:2d}, NV={nv:4d}): max|E|={best_card:3d} ({best_card/n:.3f}/v, rho={best_card_rho:.4f}) | BEST rho={best_rho:8.5f} (rate={rate:.6f}, |E|={best_E:3d}) | 4B1_UB={math.sqrt(ub):.4f} [{time.time()-t0:.1f}s]", flush=True)
    print(f"  M_best (diag_sum={int(np.trace(best_M))}, offdiag={int(best_M.sum()-np.trace(best_M))}):\n{best_M}", flush=True)
    out = {
        "name": name, "k_step": 2, "n_H": n, "nv": nv, "adj_H": A_H.tolist(),
        "best_rho_raw": float(best_rho), "best_rho_rate": float(rate), "best_rho_E": int(best_E),
        "max_card_E": int(best_card), "max_card_raw": float(best_card_rho),
        "thm4b1_ratio_left": float(ry), "thm4b1_ratio_right": float(rx),
        "thm4b1_rho_ub": float(ub), "thm4b1_rate_ub": float(math.sqrt(ub)),
        "best_rho_edges": best_edges, "max_card_edges": best_card_edges,
    }
    (OUT / f"r4b_k2_{name}.json").write_text(json.dumps(out))
    summary.append({k: v for k, v in out.items() if k not in ("best_rho_edges", "max_card_edges", "adj_H")})

(OUT / "r4b_vt_nonequiv_k2_summary.json").write_text(json.dumps(summary, indent=2))
