#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C1/C2 Iterated SDP-Gradient (Frank-Wolfe) Realisation Driver:
Co-evolves multi-letter Realisations U in H ⊠ G^d (G = C_7 or C_7^c) by alternating:
  1. RTX 4090 weighted MIS search (c7_realisation_gpu / c7c_gpu_forge) with integer weights lambda_t
  2. Exact weighted Lovasz theta(G_conf, w_t) & Danskin gradient grad_t = d(theta)/d(w)
  3. Instant Kill-Switch Screen: ONLY escalate candidates with theta(G_conf, w_t)^{1/d} > threshold
     to exact Tarjan-SCC Collatz-Wielandt realisationCatLift!
"""
import json
import math
import os
import subprocess
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import (
    weighted_lovasz_theta, build_graph_adj, search_catalytic_automaton
)

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353
C7C_LB = 2.036699207167477

H_TO_GCONF = {
    "C5": "C5",
    "H6c": "H6",
    "T52c": "T52",
    "H8c": "H8",
    "G3portc": "G3port",
    "C7c": "C7",
}

def run_iterated_sdp_c7(hname, d=5, init_weights=None, n_iters=4, sec_per_iter=8.0,
                        replicas=128, max_s=1400, seed_file="", tag=""):
    gconf_name = H_TO_GCONF[hname]
    G_conf = build_graph_adj(gconf_name)
    nH = G_conf.shape[0]
    if init_weights is None:
        lam = [100] * nH
    else:
        lam = list(init_weights)

    best_theta_root = 0.0
    best_record = None
    print(f"\n[ITER-SDP C7] G_conf={gconf_name} (H={hname}) d={d} tag={tag} init_lam={lam}", flush=True)
    for it in range(n_iters):
        w_csv = ",".join(map(str, lam))
        tmp_json = os.path.join(OUT, f"_iter_{hname}_d{d}_{tag}_it{it}.json")
        cmd = [
            os.path.join(OUT, "c7_realisation_gpu"),
            "--d", str(d), "--H", hname, "--replicas", str(replicas),
            "--seconds", str(sec_per_iter), "--max-s", str(max_s),
            "--weights", w_csv, "--rng", str(20260500 + it * 97 + hash(hname + tag) % 10000),
            "--out", tmp_json
        ]
        if seed_file and it == 0:
            cmd += ["--seed-file", seed_file]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"  GPU ERROR: {res.stderr[-300:]}", flush=True)
            break
        data = json.load(open(tmp_json))
        hc = data["h_counts"]
        th, grad, st = weighted_lovasz_theta(G_conf, hc)
        root = th ** (1.0 / d) if th > 0 else 0.0
        # Also compute exact alpha_w(G_conf) (best single IS of G_conf)
        # Small n <= 8: brute force all 2^n subsets
        alpha_w = 0
        for mask in range(1, 1 << nH):
            ok = True
            s = 0
            for i in range(nH):
                if (mask >> i) & 1:
                    s += hc[i]
                    for j in range(i + 1, nH):
                        if ((mask >> j) & 1) and G_conf[i, j]:
                            ok = False; break
                    if not ok: break
            if ok and s > alpha_w:
                alpha_w = s
        print(f"  it={it} lam={lam} -> hc={hc} alpha_w={alpha_w} theta={th:.6f} "
              f"(root_{d}={root:.9f}) grad={np.round(grad, 3).tolist()}", flush=True)
        if root > best_theta_root:
            best_theta_root = root
            best_record = (hc, th, root, tmp_json)
        # Check kill-switch escalation: theta^{1/d} > 3.2589!
        if root > 3.2589:
            print(f"  >>> KILL-SWITCH CLEARED! theta^{1/d} = {root:.9f} > 3.2589! Escalating to realisationCatLift...", flush=True)
            for cat_h in ["C5", "H6", "T52", "H8"]:
                H_cat = build_graph_adj(cat_h)
                rho, cw, E, M, vint = search_catalytic_automaton(G_conf, hc, H_cat, n_restarts=100, steps=1500)
                r_root = rho ** (1.0 / d)
                cw_root = cw ** (1.0 / d)
                print(f"      cat H={cat_h}: |E|={len(E)} rho={rho:.6f} (root={r_root:.9f}) cw_root={cw_root:.9f}", flush=True)
                if r_root > W26_LB:
                    win_path = os.path.join(OUT, f"BREAKTHROUGH_c2_{gconf_name}_d{d}_{tag}_cat_{cat_h}.json")
                    json.dump({
                        "G_conf": gconf_name, "d": d, "h_counts": hc, "theta": th, "theta_root": root,
                        "cat_H": cat_h, "rho": rho, "rho_root": r_root, "cw_lb": cw, "cw_root": cw_root,
                        "v_int": vint, "E": [list(t) for t in E], "M": M.tolist(),
                        "realisation_file": tmp_json
                    }, open(win_path, "w"), indent=2)
                    print(f"      !!! BEAT WAVE 26! Saved {win_path}", flush=True)
        # Update Frank-Wolfe / SDP-gradient weights (blend 0.7 grad + 0.3 uniform jitter to avoid collapse to single IS)
        gmax = max(float(np.max(grad)), 1e-6)
        # Boost slightly any 0-weight letter so ports don't permanently die
        new_lam = []
        for i in range(nH):
            g_norm = grad[i] / gmax
            val = int(round(100.0 * (0.85 * g_norm + 0.15))) if hc[i] > 0 else 45
            new_lam.append(max(10, val))
        lam = new_lam
        # Clean up non-best intermediate json if below threshold
        if root <= 3.2589 and (best_record is None or tmp_json != best_record[3]):
            try: os.remove(tmp_json)
            except OSError: pass

    if best_record is not None:
        hc, th, root, jp = best_record
        final_p = os.path.join(OUT, f"witness_c2_sdp_{gconf_name}_d{d}_{tag}.json")
        if os.path.exists(jp):
            os.replace(jp, final_p)
        print(f"  [SUMMARY {gconf_name} d={d} {tag}] best theta={th:.6f} (root={root:.9f}) hc={hc} saved={final_p}", flush=True)
    return best_record

def run_iterated_sdp_c7c(hname, d=5, init_weights=None, n_iters=3, sec_per_iter=12.0,
                         replicas=128, W=2, tag=""):
    gconf_name = H_TO_GCONF[hname]
    G_conf = build_graph_adj(gconf_name)
    nH = G_conf.shape[0]
    lam = list(init_weights) if init_weights else [100] * nH
    best_root = 0.0
    best_cat_root = 0.0
    print(f"\n[ITER-SDP C7^c] G_conf={gconf_name} (H={hname}) d={d} tag={tag} init_lam={lam}", flush=True)
    for it in range(n_iters):
        w_csv = ",".join(map(str, lam))
        tmp_json = os.path.join(OUT, f"_iter_c7c_{hname}_d{d}_{tag}_it{it}.json")
        cmd = [
            os.path.join(OUT, "c7c_gpu_forge"),
            "--d", str(d), "--H", hname, "--W", str(W), "--replicas", str(replicas),
            "--seconds", str(sec_per_iter), "--weights", w_csv,
            "--rng", str(30360500 + it * 131 + hash(hname + tag) % 10000),
            "--out", tmp_json
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"  GPU ERROR: {res.stderr[-300:]}", flush=True)
            break
        data = json.load(open(tmp_json))
        hc = data["h_counts"]
        th, grad, st = weighted_lovasz_theta(G_conf, hc)
        root = th ** (1.0 / d) if th > 0 else 0.0
        print(f"  it={it} lam={lam} -> hc={hc} theta={th:.6f} (root_{d}={root:.9f}) grad={np.round(grad,3).tolist()}", flush=True)
        if root > C7C_LB:
            for cat_h in ["C5", "H6", "T52"]:
                H_cat = build_graph_adj(cat_h)
                rho, cw, E, M, vint = search_catalytic_automaton(G_conf, hc, H_cat, n_restarts=80, steps=1200)
                r_root = rho ** (1.0 / d)
                cw_root = cw ** (1.0 / d)
                print(f"      cat H={cat_h}: |E|={len(E)} rho={rho:.6f} (root={r_root:.9f}) cw_root={cw_root:.9f}", flush=True)
                if r_root > best_cat_root:
                    best_cat_root = r_root
                if r_root > 2.044343219:
                    win_path = os.path.join(OUT, f"witness_c1_realisation_{gconf_name}_d{d}_{tag}_cat_{cat_h}.json")
                    json.dump({
                        "graph": f"(C_7^c)^{d}", "G_conf": gconf_name, "d": d, "h_counts": hc,
                        "theta": th, "theta_root": root, "cat_H": cat_h, "rho": rho, "rho_root": r_root,
                        "cw_lb": cw, "cw_root": cw_root, "v_int": vint, "E": [list(t) for t in E],
                        "M": M.tolist(), "realisation_vertices": data["vertices"]
                    }, open(win_path, "w"), indent=2)
                    print(f"      >>> NEW C7^c REALISATION RECORD ({r_root:.9f})! Saved {win_path}", flush=True)
        gmax = max(float(np.max(grad)), 1e-6)
        lam = [max(10, int(round(100.0 * (0.85 * grad[i] / gmax + 0.15)))) if hc[i] > 0 else 45 for i in range(nH)]
        if root > best_root:
            best_root = root
            os.replace(tmp_json, os.path.join(OUT, f"witness_c1_sdp_{gconf_name}_d{d}_{tag}.json"))
        else:
            try: os.remove(tmp_json)
            except OSError: pass
    return best_root, best_cat_root

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "c7"
    if mode == "c7c":
        run_iterated_sdp_c7c("H6c", d=4, init_weights=[100,90,40,40,35,35], n_iters=3, sec_per_iter=10.0, W=1, tag="asym")
        run_iterated_sdp_c7c("T52c", d=4, init_weights=[100,60,60,60,60,80,70], n_iters=3, sec_per_iter=10.0, W=1, tag="bal")
        run_iterated_sdp_c7c("H6c", d=5, init_weights=[100,85,40,40,35,35], n_iters=3, sec_per_iter=15.0, W=2, tag="asym")
        run_iterated_sdp_c7c("T52c", d=5, init_weights=[100,70,70,70,70,80,75], n_iters=3, sec_per_iter=15.0, W=2, tag="bal")
    elif mode == "c7":
        # Non-baseR5 multi-port Realisations in d=5 (T52, H8, G3port, C7, cold H6)
        run_iterated_sdp_c7("T52c", d=5, init_weights=[100,70,70,70,70,85,75], n_iters=4, sec_per_iter=10.0, tag="bal")
        run_iterated_sdp_c7("T52c", d=5, init_weights=[100,45,35,35,45,85,60], n_iters=4, sec_per_iter=10.0, tag="lopsided")
        run_iterated_sdp_c7("H8c", d=5, init_weights=[100,70,70,70,70,80,75,70], n_iters=4, sec_per_iter=10.0, tag="bal")
        run_iterated_sdp_c7("G3portc", d=5, init_weights=[100,85,35,35,35,45,45,45], n_iters=4, sec_per_iter=10.0, tag="crown")
        run_iterated_sdp_c7("G3portc", d=5, init_weights=[100,80,60,60,60,60,60,60], n_iters=4, sec_per_iter=10.0, tag="bal")
        run_iterated_sdp_c7("C7c", d=5, init_weights=[100]*7, n_iters=3, sec_per_iter=10.0, tag="bal")
        run_iterated_sdp_c7("H6c", d=5, init_weights=[100,80,55,55,55,55], n_iters=4, sec_per_iter=10.0, tag="nonbaseR5")
