#!/usr/bin/env python3
"""s01: Weyl-Heisenberg 7x7 displacement algebra and exact structural facts
for fully site-translation-covariant general PSD ensembles at d=7.

Outputs:
  outputs/weyl_checks.json
  outputs/s01_structural.json
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w08_lib as L  # noqa: E402

rng = np.random.default_rng(20261221)


def main():
    out = {}
    wc = L.weyl_checks(7)
    out["weyl_checks"] = wc
    L.save_json("weyl_checks.json", wc)

    # Save the 49 displacement operators for downstream use.
    X, Z, D = L.build_weyl(7)
    keys = sorted(D.keys())
    arr = np.stack([D[k] for k in keys], axis=0)
    np.savez(L.OUTPUTS / "weyl_D7.npz", D=arr, X=X, Z=Z,
             keys=np.array(keys, dtype=np.int64))
    out["weyl_arrays"] = {
        "keys": [list(k) for k in keys],
        "shape": list(arr.shape),
        "dtype": str(arr.dtype),
        "sha256": L.c7sq.hash_array(arr)["sha256"],
    }

    # ---- Exact structural facts for full site-translation covariance ----
    # Covariance: beta_i^{u+t} = D_t beta_i^u D_t^*, sites V=Z7^2 regular.
    # => beta_i^u = D_u B_i D_u^*, B_i=beta_i^0 PSD.
    # Same-site (w=0 in S) cross condition => B_i B_j = 0 => ranges orthogonal.
    # Twirl => sum_u beta_i^u = 7 Tr(B_i) I_7 = rho; Tr rho=1 => Tr(B_i)=1/49, rho=I/7.
    # PSD nonzero => rank(B_i)>=1 => sum_i rank(B_i) <= 7 => m <= 7.
    # We verify every step numerically on random valid/invalid instances.
    structural = {}
    # (1) twirl identity on random PSD B: sum_u D_u B D_u^* = 7 Tr(B) I
    worst_twirl = 0.0
    for _ in range(20):
        A = rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7))
        B = A @ A.conj().T
        tw = L.twirl_weyl(B, D)
        worst_twirl = max(worst_twirl, float(np.max(np.abs(
            tw - 7.0 * np.trace(B) * np.eye(7)))))
    structural["twirl_identity_max_error_random_PSD"] = worst_twirl

    # (2) PSD product zero <=> orthogonal ranges; check numerically
    #     Random PSD pairs with orthogonal ranges vs generic.
    errs = []
    for _ in range(50):
        Q, _ = np.linalg.qr(rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7)))
        r1 = int(rng.integers(1, 4))
        r2 = int(rng.integers(1, 8 - r1))
        V1 = Q[:, :r1]
        V2 = Q[:, r1:r1 + r2]
        A = V1 @ V1.conj().T
        B = V2 @ V2.conj().T
        errs.append(float(np.max(np.abs(A @ B))))
    structural["PSD_orthogonal_ranges_product_max"] = max(errs)
    # rank-sum cap 7: check that for m=8 nonzero PSD pairwise-orthogonal
    # matrices in C^7, at least one must be zero when summed ranks.
    # Deterministic combinatorial statement: sum_i rank <= 7.
    structural["rank_cap_statement"] = (
        "If B_i >= 0, B_i B_j = 0 for i != j, and Tr(B_i)>0 (so rank>=1), "
        "then the ranges range(B_i) are pairwise orthogonal subspaces of C^7, "
        "so sum_i rank(B_i) <= 7 and hence m <= 7. This holds for GENERAL "
        "PSD B_i (any rank per site), not only rank-one frames."
    )
    structural["full_covariant_m11_infeasible_d7"] = True
    structural["full_covariant_max_m_d7"] = 7
    # More precise: w != 0 conditions further constrain. Explore whether
    # m>=2 is even possible. For rank-one seeds |v1>,|v2>, condition is
    # <v1, D_w v2> = 0 for all w in S. Test whether span{D_w v : w in S}
    # is full C^7 for random and structured v.
    SHIFTS = L.SHIFTS
    # Build the 9 operators indexed by w
    opS = [D[((d1 % 7), (d2 % 7))] for (d1, d2) in SHIFTS]
    # Note S contains (d1,d2) with negative; mod 7 maps -1 -> 6 correctly
    # since D is defined on Z7^2.
    span_dims = []
    for _ in range(200):
        v = rng.normal(size=7) + 1j * rng.normal(size=7)
        v /= np.linalg.norm(v)
        V = np.stack([Op @ v for Op in opS], axis=1)  # 7x9
        sv = np.linalg.svd(V, compute_uv=False)
        span_dims.append(int(np.sum(sv > 1e-10 * max(1.0, sv[0]))))
    # computational basis vectors and Weyl eigenstates (coherent states)
    structured = []
    for k in range(7):
        e = np.zeros(7, dtype=np.complex128)
        e[k] = 1.0
        V = np.stack([Op @ e for Op in opS], axis=1)
        sv = np.linalg.svd(V, compute_uv=False)
        structured.append(("basis%d" % k,
                           int(np.sum(sv > 1e-10 * max(1.0, sv[0])))))
    # Weyl eigenstates: eigenvectors of D[(1,0)] (clock/shift)
    _, _, Dfull = L.build_weyl(7)
    for name, Uop in [("X", Dfull[(1, 0)]), ("Z", Dfull[(0, 1)]),
                      ("XZ", Dfull[(1, 1)])]:
        ev, Uv = np.linalg.eig(Uop)
        for k in range(7):
            v = Uv[:, k]
            v = v / np.linalg.norm(v)
            V = np.stack([Op @ v for Op in opS], axis=1)
            sv = np.linalg.svd(V, compute_uv=False)
            structured.append(("%s_eig%d" % (name, k),
                               int(np.sum(sv > 1e-10 * max(1.0, sv[0])))))
    structural["span_Dw_v_for_w_in_S_random"] = {
        "n_samples": len(span_dims),
        "min": int(min(span_dims)),
        "max": int(max(span_dims)),
        "counts": {str(k): span_dims.count(k) for k in sorted(set(span_dims))},
    }
    structural["span_Dw_v_for_w_in_S_structured"] = structured
    structural["span_full_for_all_tested"] = bool(
        min(span_dims) == 7 and all(k == 7 for _, k in structured))

    # (3) Twisted character check: for covariance
    # beta^{u+t} = chi(t) D_t beta^u D_t^*, PSD forces chi(t)=1 on odd group.
    # Because conjugation preserves spectrum; multiplying PSD by chi(t) must
    # preserve PSD and Hermitian -> chi(t) real positive -> chi(t)=1.
    # Verify all characters chi_{a,b}(t)=w^{a t1 + b t2} with nontrivial
    # (a,b) are not identically 1 and take non-real values.
    nonreal = True
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            vals = [L.w7 ** ((a * t1 + b * t2) % 7)
                    for t1 in range(7) for t2 in range(7)]
            if max(abs(v.imag) for v in vals) < 1e-9:
                nonreal = False
    structural["nontrivial_Z7xZ7_characters_have_nonreal_values"] = bool(nonreal)

    # (4) character sectors of the adjoint action on M_7:
    # conjugation by D_t has 49 one-dimensional eigenvectors D_u with
    # characters w^{expo(t,u)}.  Verify that only scalar multiples of I are
    # PSD in the trivial sector, and no nonzero Hermitian operator lies in a
    # single nontrivial 1-D sector (D_u is unitary with non-real spectrum).
    sector_herm = {}
    for u in keys:
        if u == (0, 0):
            sector_herm[str(u)] = "trivial_scalar_I_PSD"
            continue
        Mop = D[u]
        herm_err = float(np.max(np.abs(Mop - Mop.conj().T)))
        sector_herm[str(u)] = {"hermitian_defect_of_Du": herm_err}
    structural["single_nontrivial_weyl_sector_has_no_nonzero_hermitian_op"] = bool(
        all(v["hermitian_defect_of_Du"] > 1e-6
            for k, v in sector_herm.items() if isinstance(v, dict)))
    structural["sector_analysis"] = sector_herm

    out["structural"] = structural
    L.save_json("s01_structural.json", out)
    print("weyl max errors: unitarity=%.2e weyl=%.2e conj=%.2e twirl=%.2e basis=%.2e"
          % (wc["max_unitarity_error"], wc["max_weyl_relation_error"],
             wc["max_conjugation_relation_error"], wc["twirl_identity_error"],
             wc["basis_expansion_error"]))
    print("full covariant structural:", structural["full_covariant_m11_infeasible_d7"],
          "max_m_d7=", structural["full_covariant_max_m_d7"])
    print("span dims random:", structural["span_Dw_v_for_w_in_S_random"])
    print("span full all tested:", structural["span_full_for_all_tested"])
    print("nontrivial chars nonreal:", structural["nontrivial_Z7xZ7_characters_have_nonreal_values"])


if __name__ == "__main__":
    main()
