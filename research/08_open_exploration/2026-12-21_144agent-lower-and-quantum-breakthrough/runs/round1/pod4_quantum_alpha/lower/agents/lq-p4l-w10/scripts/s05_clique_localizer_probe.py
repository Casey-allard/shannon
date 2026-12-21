#!/usr/bin/env python3
"""W10 / s05 -- operator-valid clique/vertex localizer diagnostic on the prior
degree-3 m=11 near-feasible pseudo-moment.

Key operator inequality (proved in README): for any clique Q of G and any
protocol,  R_Q := rho - sum_{i} sum_{u in Q} beta_i^u  >= 0.
Localizing by R_Q at degree 1 gives the PSD matrix
   L_{R_Q}[b,c] = tau(A_b R_Q A_c)
which uses only degree-3 moments already present in the degree-3 NPA SDP.
We evaluate L_{R_Q} on the saved SCS p=0.0005 m=11 pseudo-moment (prior
campaign 2026-12-20_alpha-star-c7-sq-close, read-only) and report its
smallest eigenvalue.  This is a diagnostic only: negative eigenvalues show
that adding these valid localizers would cut off the pseudo-moment.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w10_lib as WL  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, *([".."] * 10)))
OLD_C = os.path.join(REPO, "research", "08_open_exploration", "2026-12-20_alpha-star-c7-sq-close")
sys.path.insert(0, os.path.join(OLD_C, "checks"))
import npa2_sdp as NPA  # noqa: E402


def idx(msg, vert):
    return 1 + msg * NPA.N + vert


def main():
    t0 = time.time()
    m = 11
    with open(os.path.join(OLD_C, "results", "npa2_sdp.json")) as fh:
        res = json.load(fh)
    xv = np.array(res["m11"]["fixed_p_SCS"]["0.0005"]["x_vector"], dtype=float)
    par = NPA.build_parameterization(m)
    assert len(xv) == par["npar"] == 392
    out = {"script": "s05_clique_localizer_probe.py", "agent": "lq-p4l-w10",
           "input": "prior SCS fixed_p=0.0005 m=11 pseudo-moment (x_vector, len 392)",
           "p": float(xv[par["idx_p"]])}
    # full site-localizing matrix at center (0,0)
    L0 = NPA.build_full_L(m, par, xv, 0, 0)
    out["L0_hermiticity_err"] = float(np.max(np.abs(L0 - L0.conj().T)))
    out["L0_min_eig"] = float(np.min(np.linalg.eigvalsh((L0 + L0.conj().T) / 2)))
    print("L0 built, min eig", out["L0_min_eig"], flush=True)

    # vertex coordinates from common convention
    verts = [(a, b) for a in range(7) for b in range(7)]
    vindex = {v: k for k, v in enumerate(verts)}
    dim = 1 + m * NPA.N

    def translated_conj(L, i, du):
        """L for center (i, u) from L0 via symmetry (msg swap 0<->i, vert +u)."""
        perm = np.empty(dim, dtype=int)
        perm[0] = 0
        for msg in range(m):
            for v, (a, b) in enumerate(verts):
                nmsg = i if msg == 0 else (0 if msg == i else msg)
                nv = ((a + du[0]) % 7, (b + du[1]) % 7)
                perm[idx(msg, v)] = idx(nmsg, vindex[nv])
        inv = np.empty(dim, dtype=int)
        inv[perm] = np.arange(dim)
        return L[perm][:, perm]  # L_conj[p(a),p(b)] = L[a,b]

    # check L for center (0,u) equals translated conj (sanity vs direct build for one u)
    L_rho = np.zeros((dim, dim), dtype=complex)
    for u_vert in range(NPA.N):
        a, b = verts[u_vert]
        Lc = translated_conj(L0, 0, (a, b))
        L_rho += Lc
    print("L_rho built", time.time() - t0, flush=True)
    out["L_rho_min_eig"] = float(np.min(np.linalg.eigvalsh((L_rho + L_rho.conj().T) / 2)))
    out["L_rho_hermiticity_err"] = float(np.max(np.abs(L_rho - L_rho.conj().T)))

    Q0 = [vindex[(a, b)] for a in (0, 1) for b in (0, 1)]
    L_RQ = L_rho.copy()
    for i in range(m):
        for u_vert in Q0:
            a, b = verts[u_vert]
            L_RQ -= translated_conj(L0, i, (a, b))
    H = (L_RQ + L_RQ.conj().T) / 2
    ev = np.linalg.eigvalsh(H)
    out["R_Q_min_eig"] = float(ev[0])
    out["R_Q_max_eig"] = float(ev[-1])
    out["R_Q_hermiticity_err"] = float(np.max(np.abs(L_RQ - L_RQ.conj().T)))
    out["R_Q_trace"] = float(np.trace(H).real)
    out["R_Q_diag_min"] = float(np.min(np.real(np.diag(L_RQ))))
    out["R_Q_most_negative_eigenvector_entries"] = int(ev[0] < 0)
    # Also evaluate the vertex localizer R_u = rho - sum_i beta_i^u for u=(0,0)
    L_Ru = L_rho.copy()
    for i in range(m):
        L_Ru -= translated_conj(L0, i, (0, 0))
    Hu = (L_Ru + L_Ru.conj().T) / 2
    out["R_vertex_min_eig"] = float(np.min(np.linalg.eigvalsh(Hu)))
    out["R_vertex_trace"] = float(np.trace(Hu).real)

    # Naive trace scalars for reference (normalisation): tau(R_Q)= (49-4m) p = 5 p
    out["tau_R_Q_expected_5p"] = float(5.0 * xv[par["idx_p"]])
    out["tau_R_Q_from_matrix_diag00"] = float(np.real(L_RQ[0, 0]))
    out["tau_R_vertex_expected_38p"] = float(38.0 * xv[par["idx_p"]])
    out["tau_R_vertex_from_diag00"] = float(np.real(L_Ru[0, 0]))
    out["runtime_sec"] = round(time.time() - t0, 2)
    WL.dump_json(WL.relpath("outputs", "s05_clique_localizer_probe.json"), out)
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
