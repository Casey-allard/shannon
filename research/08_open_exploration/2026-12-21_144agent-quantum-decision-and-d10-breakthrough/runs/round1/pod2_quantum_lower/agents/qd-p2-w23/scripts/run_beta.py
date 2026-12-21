#!/usr/bin/env python3
"""Second-order Hessian spectra + negative-curvature escape in direct
general-PSD beta coordinates for the prior best near-candidates (W08 polished
r=9..12 rank-2 seeds, GNS r=16, Gc d4/d5/d6, W06 polished d4/d5/d6, W05 r5,
W02 r3).  Objective: F2 = sum_{i<j,u~v} || beta_i^u beta_j^v ||_F^2.

All outputs are numerical only.  No candidate is claimed below 1e-12 unless
common/c7sq.verify_ensemble says so.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hesslib as hl  # noqa: E402
import betalib as bl  # noqa: E402

AGENT = hl.AGENT
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
os.makedirs(ARRAYS, exist_ok=True)
R2 = hl.OLD + "/runs/round2/pod4_lower_round2/agents"
W08 = R2 + "/lq-p4l-w08/outputs/improved"
W06 = R2 + "/lq-p4l-w06/outputs/arrays"
SAME_POD = hl.AGENT.rsplit("/agents/", 1)[0] + "/agents"
GC = SAME_POD + "/qd-p2-w04/outputs/seeds"


def metric_short(b):
    res = bl.metric_beta(b)
    return {k: res[k] for k in ("residual_metric", "cross_product_fro_max",
                                "sum_residual", "min_eig_beta", "min_eig_rho",
                                "feasible_numeric_1e-12")}


# name, path, lanczos_steps, k, pgd_steps, max_escapes
SEEDS = [
    ("w08_w02_r3", W08 + "/w02_r3_uniform.npz", 60, 5, 4, 2),
    ("w08_w05_r5", W08 + "/w05_r5_cplx.npz", 60, 5, 4, 2),
    ("w08_w07_r9_s2", W08 + "/w07_r9_s2.npz", 80, 5, 4, 2),
    ("w08_w07_r10_s2", W08 + "/w07_r10_s2.npz", 80, 5, 4, 2),
    ("w08_w07_r11_s2", W08 + "/w07_r11_s2.npz", 80, 5, 4, 2),
    ("w08_w07_r12_s2", W08 + "/w07_r12_s2.npz", 80, 5, 4, 2),
    ("w08_gns_r16", W08 + "/gns_r16.npz", 60, 4, 3, 2),
    ("gc_r16_d4", GC + "/gc_r16_d4.npz", 60, 4, 3, 2),
    ("w06_polished_d4", W06 + "/polished_d4.npz", 60, 4, 3, 2),
    ("gc_r25_d5", GC + "/gc_r25_d5.npz", 42, 4, 2, 1),
    ("w06_polished_d5", W06 + "/polished_d5.npz", 42, 4, 2, 1),
    ("gc_r36_d6", GC + "/gc_r36_d6.npz", 22, 3, 1, 1),
    ("w06_polished_d6", W06 + "/polished_d6.npz", 22, 3, 1, 1),
]


def main():
    t_all = time.time()
    out = {"agent": "qd-p2-w23", "pod": "pod2_quantum_lower",
           "objective": "F2(beta)=sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2 ; constraint beta_i^u>=0, sum_u beta_i^u=rho common, Tr rho=1",
           "method": "direct Hermitian beta coordinates; tangent space {sum_u h_i^u common, trace 0}; HVP by central differences of analytic gradient; full-reorth Lanczos; negative-curvature line search",
           "seeds": {}}
    only = os.environ.get("BETA_ONLY", "")
    for name, path, steps, k, pgd_steps, max_esc in SEEDS:
        if only and name not in only.split(","):
            continue
        t0 = time.time()
        z = np.load(path)
        b = bl.herm(z["betas"])
        rec = {"path": path, "r": int(b.shape[2]), "lanczos_steps": steps,
               "k": k}
        # PSD guard: project only if seed has negative eigenvalues
        mine = float(np.min(np.linalg.eigvalsh(b)))
        rec["seed_min_eig_raw"] = mine
        rec["psd_projected_seed"] = False
        if mine < -1e-14:
            b = bl.project_psd_equal(b, iters=8)
            rec["psd_projected_seed"] = True
        F0, G0 = bl.f2_grad(b)
        Gt0 = bl.tangent_project(G0)
        rec["F2_seed"] = float(F0)
        rec["grad_norm_seed"] = float(np.sqrt(max(bl.ip(Gt0, Gt0), 0.0)))
        rec["residual_seed"] = metric_short(b)
        print(f"=== {name} r={rec['r']} F2={F0:.6e} gnorm={rec['grad_norm_seed']:.3e} "
              f"res={rec['residual_seed']['residual_metric']:.4e} "
              f"mineig={rec['residual_seed']['min_eig_beta']:.2e} ===", flush=True)
        escapes = []
        cur = b
        spec = None
        for rnd in range(max_esc + 1):
            e = bl.beta_lanczos(cur, k=k, steps=steps, eta=1e-5,
                                seed=100 + rnd)
            spec = e
            ev = e["eigenvalues"]
            print(f"  rnd {rnd} eigs {[f'{x:.4e}' for x in ev]} "
                  f"ritz_res {[f'{x:.1e}' for x in e['residuals']]}", flush=True)
            if rnd >= max_esc or ev[0] >= -1e-8:
                break
            vdir = e["vectors"][0]
            Fb, _ = bl.f2_grad(cur)
            esc = bl.beta_escape_line_search(cur, vdir, Fb, psd_guard=True)
            if esc["t"] == 0.0 or esc["F"] >= Fb:
                print("   no F2 descent along negative eigenvector", flush=True)
                break
            cur = esc["b"]
            Fo_tr, g_en, info_tr = Fb, Fb, {"lr": 0.0}
            if pgd_steps > 0:
                cur, Fo_tr, info_tr = bl.beta_pgd_refine(cur, steps=pgd_steps,
                                                         F0=esc["F"])
            er = {"round": rnd, "eig_min": float(ev[0]),
                  "ritz_residual": float(e["residuals"][0]),
                  "t": float(esc["t"]), "psd_used": bool(esc["psd_used"]),
                  "F2_before": float(Fb), "F2_after_ls": float(esc["F"]),
                  "F2_after_pgd": float(Fo_tr), "pgd_info": info_tr}
            escapes.append(er)
            print(f"   ESC t={er['t']:.2g} psd={er['psd_used']} F2 "
                  f"{er['F2_before']:.4e}->{er['F2_after_ls']:.4e}"
                  f"->{er['F2_after_pgd']:.4e}", flush=True)
        rec["escapes"] = escapes
        rec["spectrum_final"] = {"eigenvalues": spec["eigenvalues"],
                                  "residuals": spec["residuals"],
                                  "steps": spec["steps"],
                                  "matvecs": spec["matvecs"]}
        rec["F2_final"] = float(bl.f2_grad(cur, need_grad=False)[0])
        rec["residual_final"] = metric_short(cur)
        # also compare trace-normalised quick cross residual
        rec["cross_fast_final"] = bl.beta_residual_fast(cur)
        npz = os.path.join(ARRAYS, f"beta_{name}_final.npz")
        s = cur.sum(axis=1)
        rho = s.mean(axis=0)
        rho = 0.5 * (rho + rho.conj().T)
        tr = float(np.trace(rho).real)
        if tr > 0:
            rho = rho / tr
            cur_save = cur / tr
        else:
            cur_save = cur
        np.savez(npz, rho=rho.astype(np.complex128),
                 betas=cur_save.astype(np.complex128))
        rec["saved_npz"] = npz
        rec["saved_hashes"] = {
            "rho": hl.c7sq.hash_array(rho.astype(np.complex128)),
            "betas": hl.c7sq.hash_array(cur_save.astype(np.complex128))}
        rec["sec"] = round(time.time() - t0, 1)
        out["seeds"][name] = rec
        print(f" FINAL {name} F2={rec['F2_final']:.6e} "
              f"res={rec['residual_final']['residual_metric']:.4e} "
              f"eigmin={spec['eigenvalues'][0]:.4e} sec={rec['sec']}", flush=True)
        with open(os.path.join(OUT, "beta_results.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    out["runtime_sec"] = round(time.time() - t_all, 1)
    with open(os.path.join(OUT, "beta_results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("DONE beta runtime", out["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
