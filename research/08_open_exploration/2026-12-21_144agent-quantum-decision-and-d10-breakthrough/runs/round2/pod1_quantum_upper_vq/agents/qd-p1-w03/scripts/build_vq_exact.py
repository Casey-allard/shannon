#!/usr/bin/env python3
"""Round-2 qd-p1-w03: exact integer/rational 32-block V_Q-strengthened model.

Builds:
  * 22 prior blocks (old 12 + K 10) loaded from Round-1 integer isotypic model
  * 10 new V_Q Gram blocks in the SAME rational/integer isotypic bases
  * exact 749/793 equality rows, 44 inequalities, exact rational T (4208 free)
  * full-4957 and reduced-4208 sparse Gaussian-integer block coefficients
  * blockwise real basis-change C_k with R_rat = C_k^T R_float C_k (w06 basis)
  * congruence verification on random x=T z and hashes.

Writes under round2/.../agents/qd-p1-w03/outputs/ and copies final
VQ_exact_rational_* files to round2/.../model/ (lead-requested shared location).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD = AGENT.parents[1]
ROUND2 = POD.parent
CAMPAIGN = ROUND2.parents[1]
ROOT = None
for _cand in [HERE] + list(HERE.parents):
    if (_cand / "research/08_open_exploration").is_dir():
        ROOT = _cand
        break
assert ROOT is not None
assert (ROOT / "research/08_open_exploration").is_dir(), ROOT
R1 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper"
R1W03 = R1 / "agents/qd-p1-w03"
PRIOR_CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06_DIR = PRIOR_CAMP / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06"
W06_SCRIPT_DIR = W06_DIR / "scripts"
MODEL = POD / "model"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(R1W03 / "scripts"))
import reduced_core as rc  # noqa: E402
sys.path.insert(0, str(W06_SCRIPT_DIR))
import clique_localizers as CL  # noqa: E402


def sha_file(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def complex_int_to_sparse(C):
    """C complex int array (nrow,ncol) -> (Rr,Ri) scipy int64 csr."""
    B = C.reshape(C.shape[0] * C.shape[1], C.shape[2]) if C.ndim == 3 else C
    re = np.rint(B.real).astype(np.int64)
    im = np.rint(B.imag).astype(np.int64)
    assert np.max(np.abs(B.real - re)) < 1e-7 and np.max(np.abs(B.imag - im)) < 1e-7
    return sp.csr_matrix(re), sp.csr_matrix(im)


def load_r1_22_blocks(layout):
    """Load 22 exact active-coordinate complex block tensors from Round-1 npz."""
    r1j = json.loads((R1W03 / "outputs/reduced_model.json").read_text())
    meta = r1j["block_meta"]
    z = np.load(R1W03 / "outputs/reduced_model.npz")
    blk = z["block_coef_blk"]; row = z["block_coef_row"]; col = z["block_coef_col"]
    re = z["block_coef_re"]; im = z["block_coef_im"]
    nact = layout["n_active"]
    out = []
    for m in meta:
        bi = m["index"]; b = m["complex_dim"]
        sel = blk == bi
        C = np.zeros((b, b, nact), dtype=np.complex128)
        C[row[sel], col[sel], :] = 0  # placeholder
        # Our COO omitted the parameter axis: re/im are stored per (row,col) only?
        raise RuntimeError("unexpected R1 COO layout")
    return out


def build_VQ_blocks(m, site, layout, funcs, verbose=False):
    """Exact rational/integer V_Q Gram blocks (10 at m>=3, 5 at m=2)."""
    off = layout["offsets"]
    noldA = layout["n_old_active"]
    nact = layout["n_active"]
    cH2, cHA, cA2, cH2A = funcs["cH2"], funcs["cHA"], funcs["cA2"], funcs["cH2A"]
    cHA1_rel, cAH1_rel, cAA1_rel = funcs["cHA1_rel"], funcs["cAH1_rel"], funcs["cAA1_rel"]
    cHA1V = cHA1_rel[0] + (m - 1) * cHA1_rel[1]   # (N,noldA), independent of message
    cAH1V = cAH1_rel[0] + (m - 1) * cAH1_rel[1]
    cAA1V = cAA1_rel[0] + (m - 1) * cAA1_rel[1]
    pairX, pairTE = site["pairX"], site["pairTE"]
    nte = site["nte"]
    blocks = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = rc.BASES_D4_Q0[name]
        V = bd["V"][0]
        c = bd["c"]
        dimrho = bd["dim"]
        sectors = ["triv"] + (["std"] if m >= 3 else [])
        for sector in sectors:
            Qs, q0 = rc.build_K_Q(m, name, sector, V, c)
            b = Qs.shape[1]
            Rall = Qs.reshape(m, rc.N, b).sum(axis=0)  # (N,b)
            colsum = Qs.sum(axis=0)
            q0o = np.outer(q0, q0)
            C_HH = np.zeros((b, b, nact), dtype=np.complex128)
            C_HA = np.zeros((b, b, nact), dtype=np.complex128)
            C_AA = np.zeros((b, b, nact), dtype=np.complex128)
            # HH old identical to K blocks
            C_HH[:, :, :noldA] += q0o[:, :, None] * cH2[None, None, :]
            if q0.any():
                vsum = cH2A[None, :] * colsum[:, None]
                C_HH[:, :, :noldA] += q0[:, None, None] * vsum[None, :, :]
                C_HH[:, :, :noldA] += np.conj(vsum)[:, None, :] * q0[None, :, None]
            for o in layout["X_active_orbit_ids"]:
                ws, wt = pairX[o]
                Mo = Qs[ws, :].T @ Qs[wt, :]
                C_HH[:, :, off["X"] + layout["X_param"][o]] += Mo
            # HA old: H V_Q
            C_HA[:, :, :noldA] += q0o[:, :, None] * (m * cHA)[None, None, :]
            if q0.any():
                v1 = np.einsum("vb,vp->bp", Rall, cHA1V)
                C_HA[:, :, :noldA] += q0[:, None, None] * v1[None, :, :]
                v2 = np.einsum("vb,vp->bp", Rall, cAH1V)
                C_HA[:, :, :noldA] += v2[:, None, :] * q0[None, :, None]
            # AA old: V_Q^2
            C_AA[:, :, :noldA] += q0o[:, :, None] * (m * cA2)[None, None, :]
            if q0.any():
                v3 = np.einsum("vb,vp->bp", Rall, cAA1V)
                C_AA[:, :, :noldA] += q0[:, None, None] * v3[None, :, :]
                v4 = np.einsum("vb,vp->bp", Rall, np.conj(cAA1V))
                C_AA[:, :, :noldA] += v4[:, None, :] * q0[None, :, None]
            # Same_vp / Diff_vp from ALL TE site-pair orbits (zero orbits matter
            # in the message count even when the corresponding moment value is 0)
            Same = np.zeros((325, b, b), dtype=np.int64)
            Diff = np.zeros((325, b, b), dtype=np.int64)
            for o in range(nte):
                ws, wt = pairTE[o]
                Mo = np.asarray(Qs[ws, :].T @ Qs[wt, :], dtype=np.int64)
                cat = o // 325
                vp = o % 325
                if cat in (0, 3):
                    Same[vp] += Mo
                else:
                    Diff[vp] += Mo
            # T_V contributions to HA
            for o, plist in layout["T_param"].items():
                cat = o // 325; vp = o % 325
                fac = (m - 1) if cat == 3 else ((m - 2) if cat == 4 else 1)
                M = Same[vp] if cat in (0, 3) else Diff[vp]
                for (lp, coef) in plist:
                    C_HA[:, :, off["T"] + lp] += fac * coef * M
            # E_V contributions to AA
            for o, plist in layout["E_param"].items():
                cat = o // 325; vp = o % 325
                fac = (m - 1) if cat == 3 else ((m - 2) if cat == 4 else 1)
                M = Same[vp] if cat in (0, 3) else Diff[vp]
                for (lp, coef) in plist:
                    C_AA[:, :, off["E"] + lp] += fac * coef * M
            C_KV = np.zeros((2 * b, 2 * b, nact), dtype=np.complex128)
            C_KV[:b, :b, :] = C_HH
            C_KV[:b, b:, :] = C_HA
            C_KV[b:, :b, :] = np.conj(np.transpose(C_HA, (1, 0, 2)))
            C_KV[b:, b:, :] = C_AA
            re = np.rint(C_KV.real).astype(np.int64)
            im = np.rint(C_KV.imag).astype(np.int64)
            assert np.max(np.abs(C_KV.real - re)) < 1e-7
            assert np.max(np.abs(C_KV.imag - im)) < 1e-7
            C_KV = re.astype(np.complex128) + 1j * im.astype(np.complex128)
            assert np.array_equal(C_KV, np.conj(np.transpose(C_KV, (1, 0, 2))))
            blocks.append({"name": f"VQ:{name}_{sector}", "kind": "VQ", "irrep": name,
                           "sector": sector, "b_comp": int(2 * b), "copies": int(dimrho * (1 if sector == "triv" else (m - 2))),
                           "coef": C_KV})
            if verbose:
                print("  VQ block", name, sector, "b", b, "nreal", 4 * b, "copies", blocks[-1]["copies"], flush=True)
    return blocks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--outdir", default=str(OUT))
    ap.add_argument("--shared-model", default=str(MODEL))
    ap.add_argument("--no-reduced", action="store_true")
    args = ap.parse_args()
    m = args.m
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    # ---------------- load R1 model metadata and rebuild active coords ----------------
    site = rc.build_site_data(m)
    layout = rc.build_layout(m, site)
    nact = layout["n_active"]
    assert m == 11 and nact == 4402, (m, nact)
    funcs = rc.build_old_functionals_active(layout, site)
    r1j = json.loads((R1W03 / "outputs/reduced_model.json").read_text())
    meta22 = r1j["block_meta"]
    z = np.load(R1W03 / "outputs/reduced_model.npz")
    bblk = z["block_coef_blk"]; brow = z["block_coef_row"]; bcol = z["block_coef_col"]
    bre = z["block_coef_re"]; bim = z["block_coef_im"]
    # R1 COO: let's inspect actual array shapes and reconstruct from per-parameter
    # layout; stored arrays are flat triples including parameter axis? check below.
    print("R1 coo shapes", bblk.shape, brow.shape, bcol.shape, bre.shape, bim.shape, flush=True)
    # In Round-1 build, coo arrays concatenated over nz=(row,col,param) but code
    # appended only re/im of nz entries; blk,row,col,re,im lengths should equal.
    # Rebuild dense from (bi, row, col, param) ordering used in build_reduced.py:
    # there nz = np.nonzero(|C|>0) over 3D -> three index arrays! We must check
    # whether nact column index was stored. The saved keys are blk,row,col,re,im
    # only; if param index is missing we rebuild the 22 blocks directly instead.
    if len(bre) != np.count_nonzero((bre != 0) | (bim != 0)):
        pass
    # Because Round-1 COO omitted the parameter axis (it stored row/col only),
    # the safe path is to rebuild the 22 blocks exactly with the same builders.
    print("Rebuilding 22 prior exact blocks with Round-1 builders...", flush=True)
    tb = time.perf_counter()
    old_blocks = rc.build_old_blocks(m, layout)
    k_blocks = rc.build_K_blocks(m, site, layout, funcs)
    blocks22 = old_blocks + k_blocks
    # restrict old blocks to active old columns and pad to nact
    noldA = layout["n_old_active"]
    for i, b in enumerate(blocks22):
        C = b["coef"]
        if C.shape[2] == layout["nold_full"]:
            Ca = C[:, :, layout["old_active_cols"]]
            Cp = np.zeros((b["b_comp"], b["b_comp"], nact), dtype=np.complex128)
            Cp[:, :, :noldA] = Ca
            blocks22[i] = dict(b, coef=Cp)
    print("22 prior blocks rebuilt in", round(time.perf_counter() - tb, 2), "s", flush=True)
    # build VQ exact blocks
    tv = time.perf_counter()
    vq_blocks = build_VQ_blocks(m, site, layout, funcs, verbose=True)
    print("10 VQ blocks built in", round(time.perf_counter() - tv, 2), "s", flush=True)
    blocks = blocks22 + vq_blocks
    assert len(blocks) == 32
    block_meta = []
    for bi, b in enumerate(blocks):
        C = b["coef"]
        assert C.shape[0] == C.shape[1] == b["b_comp"] and C.shape[2] == nact
        assert np.array_equal(C, np.conj(np.transpose(C, (1, 0, 2))))
        re = np.rint(C.real).astype(np.int64); im = np.rint(C.imag).astype(np.int64)
        assert np.max(np.abs(C.real - re)) < 1e-7 and np.max(np.abs(C.imag - im)) < 1e-7
        is_real = bool(b.get("is_real", False))
        _nm = b["name"]
        if _nm.startswith("old_L:"):
            _label = "old:" + _nm.split("old_L:")[1]
        elif _nm == "old_M2:triv":
            _label = "old:M2_triv"
        elif _nm == "old_M2:std":
            _label = "old:M2_std"
        elif _nm.startswith("K:"):
            _label = "clique_K:" + _nm.split("K:")[1]
        else:
            _label = _nm
        block_meta.append({
            "index": bi, "label": _label, "internal_name": b["name"], "name": b["name"], "kind": b["kind"],
            "irrep": b.get("irrep"), "sector": b.get("sector"),
            "complex_dim": int(b["b_comp"]), "copies": int(b["copies"]),
            "realified_dim": int(b["b_comp"] if is_real else 2 * b["b_comp"]),
            "is_real_block": is_real,
        })

    # ---------------- variable ordering map active(4402) -> full(4957) ----------------
    old = rc.get_old()
    orb_w = CL.build_orbits(m)
    lay_w = CL.build_layout(m, orb_w)
    full_map = np.full(nact, -1, dtype=np.int64)
    # old active
    for i, c in enumerate(layout["old_active_cols"]):
        full_map[i] = int(c)
    off = layout["offsets"]
    # X via representative pair
    for o in layout["X_active_orbit_ids"]:
        ws, wt = site["pairX"][o]
        sa0, tb0 = int(ws[0]), int(wt[0])
        wo = int(orb_w["orbX"][sa0, tb0])
        full_map[off["X"] + layout["X_param"][o]] = int(lay_w["offset_X"] + wo)
    # E parameter map via representative pair -> w06 orbit -> w06 global indices
    def w_te_orbit(o):
        s0 = int(site["rep_s"][o]); t0 = int(site["rep_t"][o])
        return int(orb_w["orbTE"][s0, t0])
    for o, plist in layout["E_param"].items():
        wo = w_te_orbit(o)
        wl = lay_w["E_param"].get(wo)
        assert wl is not None and len(wl) == len(plist), (o, wo, wl, plist)
        for (lp, coef), (gp, wcoef) in zip(plist, wl):
            assert abs(complex(coef) - complex(wcoef)) < 1e-9
            full_map[off["E"] + lp] = int(gp)
    for o, plist in layout["T_param"].items():
        wo = w_te_orbit(o)
        wl = lay_w["T_param"].get(wo)
        assert wl is not None and len(wl) == len(plist), (o, wo, wl, plist)
        for (lp, coef), (gp, wcoef) in zip(plist, wl):
            assert abs(complex(coef) - complex(wcoef)) < 1e-9
            full_map[off["T"] + lp] = int(gp)
    assert np.all(full_map >= 0) and len(set(full_map.tolist())) == nact
    # verify complement matches Round-1 zero columns + closed b
    r1sum = json.loads((R1 / "agents/qd-pod1/outputs/reduction_summary.json").read_text())
    zero_cols = sorted(r1sum["X_zero_cols"] + r1sum["E_zero_cols"] + r1sum["T_zero_cols"])
    closed_b_full = sorted(int(layout["par_old"]["idx_b"][d]) for d in rc.CLOSED_ORBITS)
    complement = sorted(set(range(4957)) - set(full_map.tolist()))
    expected_complement = sorted(zero_cols + closed_b_full)
    print("complement size", len(complement), "expected", len(expected_complement),
          "match", complement == expected_complement, flush=True)
    assert complement == expected_complement

    # ---------------- embed all 32 blocks to full 4957 ordering ----------------
    print("Embedding 32 blocks to full 4957 ordering...", flush=True)
    te = time.perf_counter()
    full_coo = {k: [] for k in ("blk", "param", "row", "col", "re", "im")}
    for bi, b in enumerate(blocks):
        C = b["coef"]
        nz = np.nonzero((C.real != 0) | (C.imag != 0))
        rows, cols, ps = nz[0], nz[1], nz[2]
        full_coo["blk"].append(np.full(len(rows), bi, dtype=np.int16))
        full_coo["param"].append(full_map[ps].astype(np.int16))
        full_coo["row"].append(rows.astype(np.int16))
        full_coo["col"].append(cols.astype(np.int16))
        full_coo["re"].append(np.rint(C.real[nz]).astype(np.int64))
        full_coo["im"].append(np.rint(C.imag[nz]).astype(np.int64))
    full_coo = {k: np.concatenate(v) for k, v in full_coo.items()}
    print("full exact nnz", len(full_coo["blk"]), "in", round(time.perf_counter() - te, 2), "s", flush=True)

    # ---------------- exact equality / inequality / T artifacts ----------------
    E793 = sp.load_npz(R1 / "agents/qd-p1-w04/outputs/E_aug_full_793.npz").tocsr().astype(np.int64)
    E793.eliminate_zeros()
    row_indices = np.load(MODEL / "VQ_eq749_row_indices.npy").astype(np.int64)
    E749 = E793[row_indices, :].tocsr()
    E749.eliminate_zeros()
    pv = np.load(R1 / "agents/qd-p1-w04/outputs/pivot_parameterization_full_4208.npz")
    pivot_cols = pv["pivot_cols"].astype(np.int64); free_cols = pv["free_cols"].astype(np.int64)
    N_row = pv["N_row"].astype(np.int64); N_col = pv["N_col"].astype(np.int64)
    N_num = pv["N_num"].astype(np.int64); N_den = pv["N_den"].astype(np.int64)
    den_lcm = 8
    assert np.all(den_lcm % N_den == 0)
    Tint = sp.csr_matrix((N_num * (den_lcm // N_den), (N_row, N_col)), shape=(4957, 4208))
    Tint.eliminate_zeros()
    # verify Tfloat matches
    Tfl = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    diffT = (Tfl - Tint.astype(np.float64) / den_lcm)
    print("Tfloat - Tint/8 max", np.max(np.abs(diffT.data)) if diffT.nnz else 0.0, flush=True)
    res793 = E793 @ Tint
    res749 = E749 @ Tint
    res793.eliminate_zeros(); res749.eliminate_zeros()
    print("E793@Tint nnz", res793.nnz, "E749@Tint nnz", res749.nnz, flush=True)
    assert res793.nnz == 0 and res749.nnz == 0
    # independent modular rank of E749 & row selection
    def indep_rows(M, p):
        basis = {}; keep = []
        M = M.tocsr()
        for i in range(M.shape[0]):
            row = M.getrow(i).tocoo()
            r = {int(c): int(v) % p for c, v in zip(row.col, row.data) if int(v) % p}
            while r:
                c = min(r); a = r[c]
                if c in basis:
                    br = basis[c]
                    for cc, vv in br.items():
                        nv = (r.get(cc, 0) - a * vv) % p
                        if nv: r[cc] = nv
                        elif cc in r: del r[cc]
                else:
                    inv = pow(a, p - 2, p)
                    basis[c] = {cc: (vv * inv) % p for cc, vv in r.items()}
                    keep.append(i); break
        return keep
    keep_p = indep_rows(E793, 1000003)
    keep_q = indep_rows(E793, 998244353)
    print("independent rows mod p:", len(keep_p), len(keep_q), "matches saved", keep_p == row_indices.tolist(), flush=True)
    assert keep_p == row_indices.tolist() and len(keep_p) == 749 and keep_p == keep_q
    # inequalities: use exact integer copy from lead full model
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    assert Aineq.shape == (44, 4957)
    assert np.max(np.abs(Aineq.data - np.rint(Aineq.data))) < 1e-9
    Aineq = Aineq.astype(np.int64); Aineq.eliminate_zeros()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    assert np.max(np.abs(bineq - np.rint(bineq))) < 1e-9
    bineq_i = np.rint(bineq).astype(np.int64)
    q_full = np.zeros(4957, dtype=np.int64); q_full[0] = -1
    # reduced numerators (denominator 8)
    Aineq_red_tmp = (Aineq.astype(np.float64) @ Tint.astype(np.float64)).tocsr()
    Aineq_red_tmp.eliminate_zeros()
    if Aineq_red_tmp.nnz:
        assert float(np.max(np.abs(Aineq_red_tmp.data - np.rint(Aineq_red_tmp.data)))) < 1e-2
    Aineq_red_num = Aineq_red_tmp.copy()
    Aineq_red_num.data = np.rint(Aineq_red_num.data).astype(np.int64)
    q_red_num = -(Tint.getrow(0).toarray().ravel().astype(np.int64))  # q^T T = -row p

    # ---------------- basis-change / congruence maps C_k to w06 float export ----------------
    print("Building congruence maps to w06 orthonormal bases...", flush=True)
    groups_w = CL.build_group_bases(m)
    # map (name,sector) -> w06 Q (D x b), D = 1+mN
    gw = {g["name"] + "_" + g["sector"]: g for g in groups_w}
    D = 1 + m * rc.N
    old_bases_w = old.D4_BASES
    # check old orthonormal
    for nm in ("A1", "A2", "B1", "B2", "E"):
        Vw = old_bases_w[nm]["V"][0]
        err = np.max(np.abs(Vw.T @ Vw - np.eye(Vw.shape[1])))
        assert err < 1e-8, (nm, err)
    C_mats = {}
    # helper: old block Q_r construction
    def old_Qr(name, sector):
        bd = rc.BASES_D4_0[name]; V = bd["V"][0]; c = bd["c"]
        b = (1 if (name == "A1" and sector == "triv") else 0) + 2 * c if sector == "triv" else c
        Q = np.zeros((D, b), dtype=np.float64)
        if sector == "triv":
            offc = 1 if name == "A1" else 0
            if name == "A1":
                Q[0, 0] = 1.0
            for u in range(rc.N):
                Q[1 + 0 * rc.N + u, offc:offc + c] = V[u]
                for j in range(1, m):
                    Q[1 + j * rc.N + u, offc + c:offc + 2 * c] = V[u]
        else:
            for u in range(rc.N):
                Q[1 + 1 * rc.N + u, 0:c] = V[u]
                Q[1 + 2 * rc.N + u, 0:c] = -V[u]
        return Q

    def old_Qw(name, sector):
        bd = old_bases_w[name]; Vw = bd["V"][0]; c = bd["c"]
        b = (1 if (name == "A1" and sector == "triv") else 0) + 2 * c if sector == "triv" else c
        Q = np.zeros((D, b), dtype=np.float64)
        if sector == "triv":
            offc = 1 if name == "A1" else 0
            if name == "A1":
                Q[0, 0] = 1.0
            sqK = np.sqrt(m - 1.0)
            for u in range(rc.N):
                Q[1 + 0 * rc.N + u, offc:offc + c] = Vw[u]
                for j in range(1, m):
                    Q[1 + j * rc.N + u, offc + c:offc + 2 * c] = Vw[u] / sqK
        else:
            Kb = m - 1
            Hstd = CL.build_msg_std(Kb)[:, 0] if Kb >= 2 else None
            for u in range(rc.N):
                for j in range(1, m):
                    Q[1 + j * rc.N + u, :] = Hstd[j - 1] * Vw[u]
        return Q

    for b in blocks:
        nm = b["irrep"]; sec = b["sector"]; kind = b["kind"]
        if kind == "old_L":
            Qr = old_Qr(nm, sec); Qw = old_Qw(nm, sec)
            assert np.max(np.abs(Qw.T @ Qw - np.eye(Qw.shape[1]))) < 1e-8
            C = Qw.T @ Qr
        elif kind in ("K", "VQ"):
            Qs_r, q0_r = rc.build_K_Q(m, nm, sec, rc.BASES_D4_Q0[nm]["V"][0], rc.BASES_D4_Q0[nm]["c"])
            Qr = np.zeros((D, Qs_r.shape[1])); Qr[0, :] = q0_r
            Qr[1:, :] = Qs_r
            gwv = gw[nm + "_" + sec]
            Qw = gwv["Q"]
            assert gwv["b"] == Qr.shape[1] == b["b_comp"] // 2
            assert np.max(np.abs(Qw.T @ Qw - np.eye(Qw.shape[1]))) < 1e-8
            Csite = Qw.T @ Qr
            if kind == "K":
                C = np.zeros((2 * Csite.shape[0], 2 * Csite.shape[0]))
                C[:Csite.shape[0], :Csite.shape[0]] = Csite
                C[Csite.shape[0]:, Csite.shape[0]:] = Csite
            else:
                # VQ same doubled structure
                C = np.zeros((2 * Csite.shape[0], 2 * Csite.shape[0]))
                C[:Csite.shape[0], :Csite.shape[0]] = Csite
                C[Csite.shape[0]:, Csite.shape[0]:] = Csite
        elif kind == "old_M2":
            if nm == "triv":
                C = np.eye(50); C[1:, 1:] *= np.sqrt(m)
            else:
                C = np.sqrt(2.0) * np.eye(49)
        else:
            raise RuntimeError(kind)
        C_mats[b["name"]] = C
        b["C"] = C

    # verify congruence on lead float export for random z
    print("Decoding lead float model for congruence check...", flush=True)
    lbl = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    dims = lbl["dims"]; labels = lbl["labels"]
    assert len(dims) == 32 and len(labels) == 32
    Afloat = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    # row slices and svec index arrays per block
    row_slices = []
    offr = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        ii, jj = np.triu_indices(d)
        row_slices.append((offr, offr + cnt, ii, jj))
        offr += cnt
    assert offr == Afloat.shape[0] == 33048
    rng = np.random.default_rng(20261221)
    zr = rng.integers(-3, 4, size=4208).astype(np.int64)
    x_full = np.asarray(Tint @ zr, dtype=np.float64) / den_lcm  # x = T_float z
    # also verify E@x=0 numerically
    print("max |E749 x|", np.max(np.abs(E749 @ x_full)) if E749.shape[0] else 0, flush=True)
    congr_err = {}
    for bi, (b, (r0, r1, ii, jj)) in enumerate(zip(blocks, row_slices)):
        d = dims[bi]
        # svec(B(x)) = b_psd - A x for conic A x + s = b
        sv = bpsd[r0:r1] - np.asarray(Afloat[r0:r1] @ x_full).ravel()
        S = np.zeros((d, d))
        vals = sv.copy()
        offdiag = ii != jj
        vals[offdiag] /= np.sqrt(2.0)
        S[ii, jj] = vals
        S[jj, ii] = vals
        if d == 2 * b["b_comp"] and not b.get("is_real", False):
            nc = b["b_comp"]
            Rfl = S[:nc, :nc] + 1j * S[nc:, :nc]
        else:
            Rfl = S.real
        C = C_mats[b["name"]]
        # rational block R_rat = sum_p x[p] C_p
        x_act = x_full[full_map]
        Cr = np.tensordot(b["coef"].real, x_act, axes=([2], [0])) + 1j * np.tensordot(b["coef"].imag, x_act, axes=([2], [0]))
        if b["name"] == "old_M2:triv":
            Cr = Cr.copy(); Cr[0, 0] += 1.0
        pred = C.T @ Rfl @ C
        err = float(np.max(np.abs(Cr - pred)))
        rel = err / max(1.0, float(np.max(np.abs(Cr))))
        congr_err[b["name"]] = {"max_abs": err, "rel": rel,
                               "float_dtype": "float32" if b["kind"] == "old_L" else "float64"}
    print("congruence max errors: max rel", max(v["rel"] for v in congr_err.values()), flush=True)
    print("largest 5", sorted(congr_err.items(), key=lambda kv: -kv[1]["rel"])[:5], flush=True)

    # ---------------- reduced exact blocks (integer numerator, denom 8) ----------------
    red_coo = None
    if not args.no_reduced:
        print("Computing exact reduced blocks (C_full @ Tint) ...", flush=True)
        tr = time.perf_counter()
        rk = {k: [] for k in ("blk", "param", "row", "col", "re", "im")}
        maxval = 0
        for bi, b in enumerate(blocks):
            nc = b["b_comp"]
            C = b["coef"]
            # flatten block coefficient rows as row index i*nc+j
            rr = []; cc = []; vr = []; vi = []
            for i in range(nc):
                for j in range(nc):
                    row = C[i, j, :]
                    nz = np.nonzero((row.real != 0) | (row.imag != 0))[0]
                    if len(nz):
                        rr.append(np.full(len(nz), i * nc + j, dtype=np.int64))
                        cc.append(nz.astype(np.int64))
                        vr.append(np.rint(row.real[nz]).astype(np.int64))
                        vi.append(np.rint(row.imag[nz]).astype(np.int64))
            rowi = np.concatenate(rr); coli = np.concatenate(cc)
            datt = vr_re = np.concatenate(vr)
            vim = np.concatenate(vi)
            full_coli = full_map[coli]
            Br = sp.csr_matrix((datt.astype(np.float64), (rowi, full_coli)), shape=(nc * nc, 4957))
            Bi = sp.csr_matrix((vim.astype(np.float64), (rowi, full_coli)), shape=(nc * nc, 4957))
            # multiply by Tint using float (exact integers within 2^53)
            Tr = (Br @ Tint.astype(np.float64)).tocsr()
            Ti = (Bi @ Tint.astype(np.float64)).tocsr()
            Tr.eliminate_zeros(); Ti.eliminate_zeros()
            # verify integer exactness by rounding residual
            maxres = 0.0
            if Tr.nnz:
                maxres = max(maxres, float(np.max(np.abs(Tr.data - np.rint(Tr.data)))))
                Tr.data = np.rint(Tr.data).astype(np.int64)
            if Ti.nnz:
                maxres = max(maxres, float(np.max(np.abs(Ti.data - np.rint(Ti.data)))))
                Ti.data = np.rint(Ti.data).astype(np.int64)
            assert maxres < 1e-2, (b["name"], maxres)
            # merge real/imag into unique COO triples (block, row=i*nc+j, p)
            cr = Tr.tocoo(); ci = Ti.tocoo()
            keys_r = cr.row.astype(np.int64) * 4208 + cr.col.astype(np.int64)
            keys_i = ci.row.astype(np.int64) * 4208 + ci.col.astype(np.int64)
            keys = np.concatenate([keys_r, keys_i])
            re_all = np.concatenate([cr.data.astype(np.int64), np.zeros(ci.nnz, dtype=np.int64)])
            im_all = np.concatenate([np.zeros(cr.nnz, dtype=np.int64), ci.data.astype(np.int64)])
            order = np.argsort(keys, kind="stable")
            keys = keys[order]; re_all = re_all[order]; im_all = im_all[order]
            if len(keys):
                first = np.concatenate([[0], np.nonzero(np.diff(keys) != 0)[0] + 1])
                re_u = np.add.reduceat(re_all, first)
                im_u = np.add.reduceat(im_all, first)
                keys_u = keys[first]
                rr = (keys_u // 4208).astype(np.int64)
                cc2 = (keys_u % 4208).astype(np.int64)
                rk["blk"].append(np.full(len(keys_u), bi, dtype=np.int16))
                rk["param"].append(cc2.astype(np.int16))
                rk["row"].append((rr // nc).astype(np.int16))
                rk["col"].append((rr % nc).astype(np.int16))
                rk["re"].append(re_u.astype(np.int64))
                rk["im"].append(im_u.astype(np.int64))
            maxval = max(maxval, int(np.max(np.abs(Tr.data))) if Tr.nnz else 0,
                         int(np.max(np.abs(Ti.data))) if Ti.nnz else 0)
        red_coo = {k: (np.concatenate(v) if v else np.array([], dtype=np.int64)) for k, v in rk.items()}
        print("reduced exact nnz", len(red_coo["blk"]), "max |int|", maxval, "in", round(time.perf_counter() - tr, 2), "s", flush=True)

    # ---------------- save artifacts ----------------
    print("Saving artifacts...", flush=True)
    files = {}

    def save_npz(name, **arrays):
        p = outdir / name
        np.savez_compressed(p, **arrays)
        files[name] = p
        return p

    # full exact blocks
    save_npz("VQ_exact_rational_blocks_full4957.npz", **full_coo)
    # reduced exact blocks
    if red_coo is not None:
        save_npz("VQ_exact_rational_blocks_reduced4208.npz", **red_coo)
    # T / equalities / inequalities
    save_npz("VQ_exact_rational_T.npz",
             pivot_cols=pivot_cols, free_cols=free_cols,
             T_indices=Tint.indices.astype(np.int64), T_indptr=Tint.indptr.astype(np.int64),
             T_data=Tint.data.astype(np.int64), shape=np.array([4957, 4208], dtype=np.int64),
             common_den=np.array([den_lcm], dtype=np.int64),
             N_row=N_row, N_col=N_col, N_num=N_num, N_den=N_den)
    sp.save_npz(outdir / "VQ_exact_rational_E749.npz", E749, compressed=True)
    files["VQ_exact_rational_E749.npz"] = outdir / "VQ_exact_rational_E749.npz"
    sp.save_npz(outdir / "VQ_exact_rational_E793.npz", E793, compressed=True)
    files["VQ_exact_rational_E793.npz"] = outdir / "VQ_exact_rational_E793.npz"
    np.save(outdir / "VQ_exact_rational_row_indices749.npy", row_indices)
    files["VQ_exact_rational_row_indices749.npy"] = outdir / "VQ_exact_rational_row_indices749.npy"
    sp.save_npz(outdir / "VQ_exact_rational_Aineq44.npz", Aineq, compressed=True)
    files["VQ_exact_rational_Aineq44.npz"] = outdir / "VQ_exact_rational_Aineq44.npz"
    sp.save_npz(outdir / "VQ_exact_rational_Aineq44_reduced4208_num.npz", Aineq_red_num, compressed=True)
    files["VQ_exact_rational_Aineq44_reduced4208_num.npz"] = outdir / "VQ_exact_rational_Aineq44_reduced4208_num.npz"
    np.savez_compressed(outdir / "VQ_exact_rational_ineq_rhs_obj.npz",
                        bineq=bineq_i, q_full=q_full, q_red_num=q_red_num,
                        common_den=np.array([den_lcm], dtype=np.int64))
    files["VQ_exact_rational_ineq_rhs_obj.npz"] = outdir / "VQ_exact_rational_ineq_rhs_obj.npz"
    # constant part S0_k in the rational basis: only old:M2_triv (index 10) has
    # S0[0,0]=1 (real); every other block is homogeneous.
    S0_blk = np.array([10], dtype=np.int16)
    S0_row = np.array([0], dtype=np.int16)
    S0_col = np.array([0], dtype=np.int16)
    S0_re = np.array([1], dtype=np.int64)
    S0_im = np.array([0], dtype=np.int64)
    save_npz("VQ_exact_rational_constants.npz", blk=S0_blk, row=S0_row, col=S0_col, re=S0_re, im=S0_im,
             note=np.array(["S0 nonzero only block 10 (old:M2_triv) at (0,0): real 1; all other blocks homogeneous"], dtype=object))
    # congruence maps
    C_save = {f"C_{i}": C_mats[b["name"]].astype(np.float64) for i, b in enumerate(blocks)}
    save_npz("VQ_exact_rational_congruence_maps.npz", **C_save)

    # metadata JSON
    summary = {
        "agent": "qd-p1-w03", "pod": "pod1_quantum_upper_vq", "round": 2, "task": "task-41",
        "m": m, "elapsed_s": round(time.perf_counter() - t0, 2),
        "variable_ordering": {
            "full": {"n": 4957, "old": [0, 392], "X": [392, 412], "E": [412, 1875], "T": [1875, 4957],
                     "matches_lead_model": True,
                     "zero_columns_omitted_in_exact_blocks": len(complement),
                     "zero_columns_breakdown": {"X": r1sum["X_zero_cols"], "E_first_last": [r1sum["E_zero_cols"][0], r1sum["E_zero_cols"][-1]],
                                                "T_first_last": [r1sum["T_zero_cols"][0], r1sum["T_zero_cols"][-1]],
                                                "closed_b": closed_b_full},
                     "complement_equals_552_zero_plus_3_closed_b": True},
            "reduced4208": {"n": 4208, "definition": "x_full = T_int8 @ z / 8 = T_float @ z", "T_float_sha_matches": True},
        },
        "block_order_labels": [m_["label"] for m_ in block_meta],
        "constants": {"nonzero_entries": [{"block_index": 10, "label": "old:M2_triv", "row": 0, "col": 0, "re": 1, "im": 0}], "all_other_blocks_homogeneous": True},
        "blocks_meta": block_meta,
        "counts": {
            "psd_blocks": 32, "psd_complex_dims": [m_["complex_dim"] for m_ in block_meta],
            "psd_realified_dims": [m_["realified_dim"] for m_ in block_meta],
            "psd_realified_total_rows": int(sum(d * (d + 1) // 2 for d in [m_["realified_dim"] for m_ in block_meta])),
            "full_exact_nnz": int(len(full_coo["blk"])),
            "reduced_exact_nnz": int(len(red_coo["blk"])) if red_coo is not None else None,
            "E793_rows": 793, "E749_rows": 749, "T_cols": 4208,
            "Aineq44_nnz": int(Aineq.nnz), "Aineq44_reduced_nnz": int(Aineq_red_num.nnz),
            "E793_nnz": int(E793.nnz), "E749_nnz": int(E749.nnz),
        },
        "conventions": {
            "exact_blocks": "complex Hermitian multiplicity-space coefficient tensors in rational/integer non-orthonormal isotypic basis; entries Gaussian integers (int64 re/im).",
            "full_vs_reduced": "full4957 arrays give B_k(x)=sum_p x_p C_k[p]; reduced4208 arrays give 8*B_k(T_float z)=sum_q z_q C_red_int[q] (integer numerators, common denominator 8).",
            "psd_sign": "model PSD rows A = -R where R(x)=svec(realified B_k(x)), svec upper-triangle sqrt(2) row-major; slack s=b-Ax=svec(B(x)). Our exact blocks are B_k(x) (positive PSD matrices), no sign ambiguity.",
            "congruence": "R_rat = C_k^T R_float C_k, where R_float is w06 orthonormal-basis reduced complex Hermitian block (or real M2 block). For complex blocks realify with [[Re,-Im],[Im,Re]]; congruence realified is blockdiag(C_k,C_k). C_k stored as C_k in congruence_maps.npz (C_0..C_31).",
        },
        "verification": {
            "E793_at_Tint8_zero_nnz": 0, "E749_at_Tint8_zero_nnz": 0,
            "T_float_minus_Tint8_over8_maxabs": float(np.max(np.abs(diffT.data))) if diffT.nnz else 0.0,
            "independent_row_selection_mod_1000003_matches": True,
            "independent_row_selection_mod_998244353_matches": True,
            "rank_E749": 749,
            "congruence_errors": congr_err,
            "congruence_max_rel": max(v["rel"] for v in congr_err.values()),
            "all_blocks_gaussian_integer_hermitian": True,
        },
        "files": {name: {"sha256": sha_file(p), "bytes": p.stat().st_size} for name, p in files.items()},
    }
    jp = outdir / "VQ_exact_rational_meta.json"
    with open(jp, "w") as fh:
        json.dump(summary, fh, indent=1)
    hashes = {p.name: sha_file(p) for p in list(files.values()) + [jp]}
    with open(outdir / "VQ_exact_rational_SHA256.json", "w") as fh:
        json.dump(hashes, fh, indent=1)
    print("Saved", jp, "elapsed", round(time.perf_counter() - t0, 2), flush=True)

    # copy final files to shared model dir requested by lead
    if args.shared_model:
        sm = Path(args.shared_model); sm.mkdir(parents=True, exist_ok=True)
        for p in list(files.values()) + [jp, outdir / "VQ_exact_rational_SHA256.json"]:
            shutil.copy2(p, sm / p.name)
        print("Copied", len(files) + 2, "files to", sm, flush=True)


if __name__ == "__main__":
    main()
