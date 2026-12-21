#!/usr/bin/env python3
"""Lead qd-pod2 independent audit: prior candidates + concrete Gc formula check.

Read-only inputs: prior round2 pod4_lower_round2 arrays and round1 upper W08
SCS pseudo-moment JSON.  Writes only under agents/qd-pod2/outputs/.
"""
from __future__ import annotations
import importlib.util, json, os, sys, time
from pathlib import Path
import numpy as np

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
assert (CAMPAIGN / "COMMON_BRIEF.md").exists(), CAMPAIGN
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
PRIOR_R1 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha"
OLD_CHECKS = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
BASE_JSON = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
C7SQ = PRIOR / "common/c7sq.py"


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


c7 = load_mod("c7sq_prior", C7SQ)


def audit_rho_betas(rho, betas):
    r = c7.verify_ensemble(rho, betas)
    return {k: r[k] for k in ("m", "r", "residual_metric", "sum_residual",
                              "sum_residual_rel", "cross_product_fro_max",
                              "cross_product_fro_rel", "min_eig_rho",
                              "min_eig_beta", "hermiticity_rho",
                              "hermiticity_beta_max", "feasible_numeric_1e-12")}


def main():
    t0 = time.time()
    out = {"prior_candidates": {}, "gns_formula": {}}
    # --- 1. prior best candidates (independent recomputation) ---
    for name, rel in [
        ("polished_d6", "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz"),
        ("polished_d5", "agents/lq-p4l-w06/outputs/arrays/polished_d5.npz"),
        ("polished_d4", "agents/lq-p4l-w06/outputs/arrays/polished_d4.npz"),
    ]:
        z = np.load(PRIOR / rel)
        out["prior_candidates"][name] = audit_rho_betas(z["rho"], z["betas"])
        print(name, out["prior_candidates"][name]["residual_metric"], flush=True)
    # prior W07 Gc r16 is stored as raw G (unnormalised); normalise H0=sum_u G[0,u]
    z = np.load(PRIOR / "agents/lq-p4l-w07/outputs/gns_r16.npz")
    G = z["G_direct"]
    Hs = G.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    tr = float(np.real(np.trace(H0)))
    rho = H0 / tr
    betas = G / tr
    out["prior_candidates"]["gns_r16_Gc_priorW07"] = audit_rho_betas(rho, betas)
    out["prior_candidates"]["gns_r16_Gc_priorW07"]["max_i_diff_Hi_H0"] = float(
        np.max([np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)]))
    print("Gc priorW07", out["prior_candidates"]["gns_r16_Gc_priorW07"]["residual_metric"], flush=True)
    # prior W08 Gu base (constant) from saved G_w08_base: reconstruct constant Gs
    base = z["G_w08_base"]
    lam_scale = float(np.real(np.trace(base)))
    # G_w08_base was scaled by inv_sqrt on both sides; its sum*... check by deriving
    # beta_i^u = base/tr_const for all i,u with same normalisation as rho=sum_u base
    Hs0 = 49 * base
    trb = float(np.real(np.trace(Hs0)))
    out["prior_candidates"]["gns_r16_Gu_constant_from_base"] = audit_rho_betas(
        Hs0 / trb, np.broadcast_to(base / trb, (11, 49, 16, 16)).copy())
    print("Gu constant base", out["prior_candidates"]["gns_r16_Gu_constant_from_base"]["residual_metric"], flush=True)

    # --- 2. Gc formula reconstruction from the SCS pseudo-moment ---
    old = load_mod("old_npa2_sdp", OLD_CHECKS)
    with open(BASE_JSON, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = old.build_parameterization(11)
    M = old.build_full_M2(11, par, X)
    L0 = old.build_full_L(11, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]
    N = 49
    VERT = c7.VERT
    VIDX = {v: i for i, v in enumerate(VERT)}

    def build_newidx(itarget, utarget):
        newidx = np.zeros(1 + 11 * N, dtype=int)
        newidx[0] = 0
        pi = list(range(11))
        if itarget != 0:
            pi[0], pi[itarget] = itarget, 0
        ux, uy = VERT[utarget]
        for i2 in range(11):
            for u2, (a, b) in enumerate(VERT):
                vv = ((a + ux) % 7, (b + uy) % 7)
                newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
        return newidx

    # check identity literal reading: E^T L0 E == diag(lam) ?
    EtL0E = Efull[:, :16].conj().T @ L0 @ Efull[:, :16]
    diag_lam = ev_desc[:16]
    out["gns_formula"] = {
        "literal_check": {
            "max_abs_EtL0E_minus_diag_lam": float(np.max(np.abs(EtL0E - np.diag(diag_lam)))),
            "diag_lam_first6": [float(x) for x in diag_lam[:6]],
            "note": "If E^T L0 E were diag(lam), literal invsqrt(E^T L0 E)(E^T L0 E)invsqrt would be I; prior concrete formula uses D=diag(lam).",
        }
    }
    # concrete Gc at a few sites r=16 and the literal formula
    r = 16
    lam = np.clip(ev_desc[:r], 1e-300, None)
    Dinv = 1.0 / np.sqrt(lam)
    E = Efull[:, :r]
    Bmat = L0 @ E
    ni = build_newidx(0, 0)
    Gdiag_formula = (E[ni].T @ Bmat[ni]) * Dinv[:, None] * Dinv[None, :]
    G_EtL0E = EtL0E  # r x r
    try:
        w, V = np.linalg.eigh(0.5 * (G_EtL0E + G_EtL0E.conj().T))
        S = (V * np.sqrt(np.maximum(w, 0.0))) @ V.conj().T
        Sinv = (V * (1.0 / np.sqrt(np.maximum(w, 1e-300)))) @ V.conj().T
        G_literal = Sinv @ G_EtL0E @ Sinv
        lit_dev = float(np.max(np.abs(G_literal - np.eye(r))))
    except Exception as e:  # noqa
        lit_dev = str(e)
    out["gns_formula"].update({
        "D_is_diag_lam_top_r": True,
        "max_abs_Gdiag_minus_EtL0E_scaled": float(np.max(np.abs(Gdiag_formula - Dinv[:, None] * EtL0E * Dinv[None, :]))),
        "literal_invsqrt_formula_dev_from_identity": lit_dev,
    })
    # full Gc r=16 ensemble from formula (all 11*49 sites) -> verify residual
    Gs = np.zeros((11, N, r, r), dtype=np.complex128)
    for it in range(11):
        for ut in range(N):
            idx = build_newidx(it, ut)
            Gs[it, ut] = (E[idx].T @ L0 @ E[idx]) * Dinv[:, None] * Dinv[None, :]
    Hs = Gs.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    tr = float(np.real(np.trace(H0)))
    rho16 = H0 / tr
    b16 = Gs / tr
    out["prior_candidates"]["gns_r16_Gc_reconstructed"] = audit_rho_betas(rho16, b16)
    out["prior_candidates"]["gns_r16_Gc_reconstructed"]["max_i_diff_Hi_H0"] = float(
        np.max([np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)]))
    out["prior_candidates"]["gns_r16_Gc_reconstructed"]["min_eig_all_G_raw"] = float(
        np.min(np.linalg.eigvalsh(0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2)))))))
    print("Gc reconstructed r16", out["prior_candidates"]["gns_r16_Gc_reconstructed"]["residual_metric"], flush=True)
    out["runtime_sec"] = float(time.time() - t0)
    with open(OUT / "lead_audit.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({"d6": out["prior_candidates"]["polished_d6"]["residual_metric"],
                      "Gc_recon": out["prior_candidates"]["gns_r16_Gc_reconstructed"]["residual_metric"],
                      "Gc_priorW07": out["prior_candidates"]["gns_r16_Gc_priorW07"]["residual_metric"],
                      "runtime_sec": out["runtime_sec"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
