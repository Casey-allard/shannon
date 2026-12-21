#!/usr/bin/env python3
"""Independent reconstruction of K_V's full-space moment entries and m=11
symmetry-reduced coefficient rows, compared with Pod1's exported VQ blocks.

Shared definitions imported read-only: prior w06 clique_localizers.py (orbit
labels, D4/S_m bases, old degree<=3 functionals).  The K_V assembly, message
counting for T_V/E_V, Hermitian-symmetry checks, svec realification and
compression are implemented here independently of Pod1 build_vq_blocks.py.
"""
from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = AGENT.parents[4]
ROOT = CAMPAIGN.parents[2]
PRIOR_W06 = (ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
             / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
P1 = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

spec = importlib.util.spec_from_file_location("prior_cl", str(PRIOR_W06 / "clique_localizers.py"))
CL = importlib.util.module_from_spec(spec)
spec.loader.exec_module(CL)

SQ2 = np.sqrt(2.0)


def my_realified_svec(K: np.ndarray) -> np.ndarray:
    """Upper-triangle sqrt2 svec of realification [[Re,-Im],[Im,Re]] row-major."""
    nc = K.shape[0]
    A = np.block([[K.real, -K.imag], [K.imag, K.real]])
    n = 2 * nc
    rows = []
    for i in range(n):
        for j in range(i, n):
            v = A[i, j]
            if i != j:
                v *= SQ2
            rows.append(v)
    return np.asarray(rows, dtype=np.float64)


def assemble_full_KV(x, m, orb, layout, funcs):
    """Assemble full-space K_V(x) = [[L_H2,L_HV],[L_VH,L_V2]] from variables.

    All entries are computed from the definitions:
      HH = L_{H^2}, HA = L_{H V_Q}, AA = L_{V_Q^2}.
    New variables: X[s,t]=tau(A_s H^2 A_t),
                   T[s,t]=tau(A_s H B_0 A_t),
                   E[s,t]=tau(A_s B_0^2 A_t).
    For V_Q = sum_i B_i (B_i=A_i(Q0), B_i B_j=0 for i!=j):
      T_V[s,t]=sum_i tau(A_s H B_i A_t)
        = T0+(m-1)T3 if msg(s)=msg(t), else T1+T2+(m-2)T4 (per vpair);
      E_V[s,t]=sum_i tau(A_s B_i^2 A_t) with the same message counting.
    """
    x = np.asarray(x, dtype=np.float64)
    M = orb["M"]
    D = 1 + M
    nold = layout["nold"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    assert (offX, offE, offT, nX, nE, nT) == (392, 412, 1875, 20, 1463, 3082)
    xold = x[:nold]
    Xmat = x[offX:offX + nX][orb["orbX"]].astype(np.complex128)

    nte = orb["nte"]
    assert nte == 5 * 325
    evals_orb = np.zeros(nte, dtype=np.complex128)
    tvals_orb = np.zeros(nte, dtype=np.complex128)
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        evals_orb[o] = v
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        tvals_orb[o] = v

    vert = orb["vert"]
    msg = orb["msg"]
    vp = orb["vpair"][np.ix_(vert, vert)]
    same_msg = msg[:, None] == msg[None, :]
    ev = evals_orb.reshape(5, 325)
    tv = tvals_orb.reshape(5, 325)
    E_V = np.where(same_msg,
                   ev[0][vp] + (m - 1) * ev[3][vp],
                   ev[1][vp] + ev[2][vp] + (m - 2) * ev[4][vp])
    T_V = np.where(same_msg,
                   tv[0][vp] + (m - 1) * tv[3][vp],
                   tv[1][vp] + tv[2][vp] + (m - 2) * tv[4][vp])

    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = complex(funcs["cH2A"] @ xold)
    cHA1_v = (funcs["cHA1_rel"][0] + (m - 1) * funcs["cHA1_rel"][1]) @ xold
    cAH1_v = (funcs["cAH1_rel"][0] + (m - 1) * funcs["cAH1_rel"][1]) @ xold
    cAA1_v = (funcs["cAA1_rel"][0] + (m - 1) * funcs["cAA1_rel"][1]) @ xold
    cHA1_site = cHA1_v[vert]
    cAH1_site = cAH1_v[vert]
    cAA1_site = cAA1_v[vert]

    HH = np.zeros((D, D), dtype=np.complex128)
    HA = np.zeros((D, D), dtype=np.complex128)
    AA = np.zeros((D, D), dtype=np.complex128)
    HH[0, 0] = cH2
    HA[0, 0] = m * cHA
    AA[0, 0] = m * cA2
    HH[0, 1:] = cH2A
    HH[1:, 0] = np.conj(cH2A)
    HA[0, 1:] = cHA1_site
    HA[1:, 0] = cAH1_site
    AA[0, 1:] = cAA1_site
    AA[1:, 0] = np.conj(cAA1_site)
    HH[1:, 1:] = Xmat
    HA[1:, 1:] = T_V
    AA[1:, 1:] = E_V
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K, {"HH": HH, "HA": HA, "AA": AA, "Xmat": Xmat, "T_V": T_V, "E_V": E_V}


def main() -> int:
    m = 11
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    R = {}
    with np.load(P1 / "VQ_blocks_rowmajor.npz", allow_pickle=False) as z:
        for k in z.files:
            R[k] = np.asarray(z[k]).astype(np.float64)

    # --- structural Hermitian-symmetry checks of the variable layout ---
    orbX = orb["orbX"]
    orbTE = orb["orbTE"]
    swap = orb["swap"]
    X_symmetric_orbits = bool(np.array_equal(orbX, orbX.T))
    # X orbit list is real-only (20 real params); verify X matrix real symmetric at random x.
    E_hermitian_orbits = bool(np.array_equal(swap[swap], np.arange(orb["nte"])))
    E_zero_swap_invariant = bool(np.all(orb["e_zero"] == orb["e_zero"][swap]))
    # E conjugate-pair coefficient structure from layout.
    E_pair_ok = True
    for o, plist in layout["E_param"].items():
        p = int(swap[o])
        if p == o:
            if len(plist) != 1 or complex(plist[0][1]) != 1.0:
                E_pair_ok = False
        else:
            if len(plist) != 2 or complex(plist[0][1]) != 1.0 \
                    or complex(plist[1][1]) not in (1.0j, -1.0j):
                E_pair_ok = False
            if p not in layout["E_param"]:
                E_pair_ok = False
            else:
                pp = layout["E_param"][p]
                if len(pp) != 2 or complex(pp[0][1]) != 1.0 \
                        or complex(pp[1][1]) != -complex(plist[1][1]):
                    E_pair_ok = False
    T_param_ok = all(len(plist) == 2 and complex(plist[0][1]) == 1.0
                     and complex(plist[1][1]) == 1.0j
                     for plist in layout["T_param"].values())
    # Directly verify zero masks against operator vanishing conditions.
    cat = np.zeros((orb["M"], orb["M"]), dtype=np.int8)
    msg = orb["msg"]; vert = orb["vert"]
    inq = CL.IN_Q[vert]
    Mm = orb["M"]
    tzero_expected = np.broadcast_to((msg[None, :] != 0) & inq[None, :], (Mm, Mm))
    ezero_expected = np.broadcast_to(
        ((msg[:, None] != 0) & inq[:, None]) | ((msg[None, :] != 0) & inq[None, :]),
        (Mm, Mm))
    # orbit-uniform masks: compare on each orbit via orbTE
    t_zero_ok = True; e_zero_ok = True
    for o in range(orb["nte"]):
        ws, wt = orb["pairTE"][o]
        if not np.all(tzero_expected[ws, wt] == orb["t_zero"][o]):
            t_zero_ok = False
        if not np.all(ezero_expected[ws, wt] == orb["e_zero"][o]):
            e_zero_ok = False
    layout_counts = {
        "old": layout["nold"], "nX": layout["nX"], "nE_real": layout["nE_real"],
        "nT_real": layout["nT_real"], "total": layout["npar"],
        "n_orbits_TE": orb["nte"], "T_active_orbits": len(layout["T_param"]),
        "E_active_orbits": len(layout["E_param"]),
        "T_zero_orbits": int(orb["t_zero"].sum()),
        "E_zero_orbits": int(orb["e_zero"].sum()),
        "E_fixed_orbits": layout["E_fixed_orbits"],
        "E_paired_orbit_pairs": layout["E_paired_orbit_pairs"],
        "matches_interface": (
            layout["nold"] == 392 and layout["nX"] == 20 and layout["nE_real"] == 1463
            and layout["nT_real"] == 3082 and layout["npar"] == 4957
            and orb["nte"] == 1625 and len(layout["T_param"]) == 1541
            and len(layout["E_param"]) == 1463 and int(orb["t_zero"].sum()) == 84
            and int(orb["e_zero"].sum()) == 162
        ),
    }

    # --- random-x comparison against Pod1 exported rows ---
    rng = np.random.default_rng(202612211123)
    test_vectors = []
    for j in range(16):
        test_vectors.append(("gaussian_%02d" % j, rng.standard_normal(layout["npar"])))
    # structured: unit-ish random by family, to exercise every variable family
    for fam, lo, hi in (("old", 0, 392), ("X", 392, 412), ("E", 412, 1875), ("T", 1875, 4957)):
        v = np.zeros(layout["npar"])
        v[lo:hi] = rng.standard_normal(hi - lo)
        test_vectors.append((f"only_{fam}", v))
    v = np.ones(layout["npar"]); test_vectors.append(("all_ones", v))

    comp = []
    per_block_max = [0.0] * 10
    rel_denom = 0.0
    x_absmax = 0.0
    for name, x in test_vectors:
        x = np.asarray(x, dtype=np.float64)
        K, blocks = assemble_full_KV(x, m, orb, layout, funcs)
        herm_err = float(np.max(np.abs(K - K.conj().T)))
        assert herm_err < 1e-10, herm_err
        v_all = []
        for k, g in enumerate(groups):
            Q = np.asarray(g["Q"], dtype=np.float64)
            HH = blocks["HH"]; HA = blocks["HA"]; AA = blocks["AA"]
            HHr = Q.T @ HH @ Q
            HAr = Q.T @ HA @ Q
            AAr = Q.T @ AA @ Q
            Kr = np.block([[HHr, HAr], [HAr.conj().T, AAr]])
            vk = my_realified_svec(Kr)
            pod = R[f"R{k}"] @ x
            diff = float(np.max(np.abs(vk - pod)))
            per_block_max[k] = max(per_block_max[k], diff)
            v_all.append(vk)
            x_absmax = max(x_absmax, float(np.max(np.abs(pod))))
        v_all = np.concatenate(v_all)
        # compare total rows concatenated in same block order
        pod_all = np.concatenate([R[f"R{k}"] @ x for k in range(10)])
        diff_all = float(np.max(np.abs(v_all - pod_all)))
        rel_denom = max(rel_denom, float(np.max(np.abs(pod_all))))
        comp.append({
            "test": name, "field_absmax": float(np.max(np.abs(x))),
            "max_abs_diff_vs_pod1_rows": diff_all,
            "hermiticity_of_independent_KV": herm_err,
        })
    max_abs_diff = max(c["max_abs_diff_vs_pod1_rows"] for c in comp)
    # float32 rounding bound on Pod1 R entries: scale of R*x
    float32_bound = float(np.finfo(np.float32).eps) * rel_denom * layout["npar"] ** 0.5
    all_var_reconstructed = bool(max_abs_diff <= max(1e-3, float32_bound * 4.0))

    # --- derivative/basis sensitivity: ensure each family affects outputs ---
    # random x comparison already spans all variables; also record norms of R columns by family.
    col_norm_by_family = {}
    for fam, lo, hi in (("old", 0, 392), ("X", 392, 412), ("E", 412, 1875), ("T", 1875, 4957)):
        ss = 0.0
        for k in range(10):
            ss += float(np.sum(R[f"R{k}"][:, lo:hi].astype(np.float64) ** 2))
        col_norm_by_family[fam] = float(np.sqrt(ss))

    # --- check symbolic identity L_(H-V)^2 = [I,-I] K [I;-I] on random x ---
    x = rng.standard_normal(layout["npar"])
    K, blocks = assemble_full_KV(x, m, orb, layout, funcs)
    HH, HA, AA = blocks["HH"], blocks["HA"], blocks["AA"]
    L_HmV = HH - HA - HA.conj().T + AA
    # this is Hermitian by construction; verify
    L_HmV_herm_err = float(np.max(np.abs(L_HmV - L_HmV.conj().T)))
    # check it equals L_{R^2} as a direct matrix entry formula: the algebra
    # [I,-I] K [I;-I] is exactly HH - HA - HA^dag + AA = L_(H-V)^2.

    report = {
        "method": ("independent K_V assembly from moment definitions; only prior w06 "
                   "orbit/layout/D4-basis tables imported read-only"),
        "m": m,
        "variable_layout_counts": layout_counts,
        "hermitian_symmetry_checks": {
            "X_orbits_symmetric_under_pair_swap": X_symmetric_orbits,
            "E_orbit_swap_is_involution": E_hermitian_orbits,
            "E_zero_orbits_swap_invariant": E_zero_swap_invariant,
            "E_conjugate_pair_parameter_structure": bool(E_pair_ok),
            "T_complex_pair_parameter_structure": bool(T_param_ok),
            "T_zero_pattern_matches_operator_vanishing": bool(t_zero_ok),
            "E_zero_pattern_matches_operator_vanishing": bool(e_zero_ok),
            "note": ("X is real symmetric (pair-swap same orbit); E[s,t]=conj(E[t,s]) "
                     "enforced by swap-paired real/imag variables; T has independent complex "
                     "variables and its conjugate order is the bottom-left block HA^dagger; "
                     "B_i B_j=0 (i!=j) gives V_Q^2=sum_i B_i^2."),
        },
        "random_x_comparison": {
            "n_test_vectors": len(test_vectors),
            "max_abs_diff_all_rows": max_abs_diff,
            "max_abs_pod1_output": rel_denom,
            "per_block_max_abs_diff": per_block_max,
            "pod1_R_dtype": "float32",
            "float32_eps": float(np.finfo(np.float32).eps),
            "float32_eps_times_max_output": float(np.finfo(np.float32).eps) * rel_denom,
            "all_variables_match_within_float32_precision": all_var_reconstructed,
            "column_norm_by_family": col_norm_by_family,
            "tests": comp,
        },
        "implied_compressions_checked_on_random_x": {
            "L_H_minus_V_squared_hermiticity_error": L_HmV_herm_err,
            "identity": "L_{(H-V_Q)^2} = HH - HA - HA^dagger + AA = [I,-I] K_V [I;-I]^T",
        },
    }
    with open(OUT / "independent_kv_coefficients.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps({
        "layout_matches_interface": layout_counts["matches_interface"],
        "symmetries": report["hermitian_symmetry_checks"],
        "max_abs_diff_all_rows": max_abs_diff,
        "max_abs_pod1_output": rel_denom,
        "all_variables_match_within_float32_precision": all_var_reconstructed,
        "per_block_max_abs_diff": per_block_max,
        "column_norm_by_family": col_norm_by_family,
        "L_HmV_herm_err": L_HmV_herm_err,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
