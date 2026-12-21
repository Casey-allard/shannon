#!/usr/bin/env python3
"""Reuse the upper-half degree-4 clique-localizer formulation (w06) as sparse
svec-form SDP data for the direct-CLARABEL conditioning pipeline.

Modes (all are *valid* relaxations; K is the full w06 master localizer SDP):
  old : degree-3 NPA-2 baseline (392 old vars)
  X   : old + L_{H^2} (20 new X vars)
  E   : old + L_{B_0(Q0)^2} (1463 new E vars at m=11)
  HE  : old + L_{H^2} + L_{B_0(Q0)^2}
  HmB : old + L_{(H-B_0(Q0))^2} (adds X,T,E; 4957 vars)
  K   : old + full 2x2 master block [[L_H2,L_HB],[L_BH,L_B2]] (w06 SDP)

Reads w06's clique_localizers.py (read-only) and the old campaign module that
w06 itself imports.  Writes nothing outside this directory.
"""
from __future__ import annotations

import importlib.util
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from direct_sdp import Block, SDPData, SvecBlock, realify_block, tri_indices

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]
W06_SCRIPT = (
    ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs"
    / "round1"
    / "pod4_quantum_alpha"
    / "upper"
    / "agents"
    / "lq-p4u-w06"
    / "clique_localizers.py"
)

_W06 = None


def w06_module():
    global _W06
    if _W06 is None:
        spec = importlib.util.spec_from_file_location("w06_clique_localizers_readonly", str(W06_SCRIPT))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _W06 = mod
    return _W06


def _tri_cols(b: int):
    idx = tri_indices(b)
    ii = np.array([t[0] for t in idx])
    jj = np.array([t[1] for t in idx])
    ww = np.array([t[2] for t in idx])
    return ii, jj, ww


def svec_block_real(name: str, coef3: np.ndarray, const2: np.ndarray, nsel: int, sel_global=None, glob_offset: int = 0):
    """Real symmetric block: coef3 (b,b,k) where columns are global[glob_offset:glob_offset+k]."""
    b = const2.shape[0]
    ii, jj, ww = _tri_cols(b)
    nb = len(ii)
    k = coef3.shape[2]
    rows = []
    # build dense (nb, k) then sparse
    dense = coef3[ii, jj, :] * ww[:, None]
    C = np.zeros((nb, nsel))
    if sel_global is None:
        C[:, glob_offset : glob_offset + k] = dense
    else:
        C[:, sel_global] = dense
    Ms = sp.csr_matrix(C)
    const = const2[ii, jj] * ww
    return SvecBlock(name=name, d=b, const_svec=np.asarray(const, dtype=float), coef_svec=Ms)


def _complex_to_real_svec_rows(b: int):
    """Mapping from svec rows of realification (size 2b, d=2b) to complex entries.

    Returns lists (i0, j0, part, sign, weight) where part=0 real, 1 imag.
    For each upper-triangle row (p,q) of R=[[Re C,-Im C],[Im C,Re C]]:
      p<b,q<b: (+ Re C[p,q])
      p<b,q>=b: (- Im C[p,q-b])
      p>=b,q<b: (+ Im C[p-b,q])
      p>=b,q>=b: (+ Re C[p-b,q-b])
    multiplied by sqrt2 off-diagonal.
    """
    d = 2 * b
    ii, jj, ww = _tri_cols(d)
    i0 = np.where(ii < b, ii, ii - b)
    j0 = np.where(jj < b, jj, jj - b)
    okA = (ii < b) & (jj < b)
    okB = (ii < b) & (jj >= b)
    okC = (ii >= b) & (jj < b)
    okD = (ii >= b) & (jj >= b)
    part = np.where(okA | okD, 0, 1)
    sign = np.ones(len(ii))
    sign[okB] = -1.0
    return i0, j0, part, sign, ww


def svec_block_hermitian(
    name: str,
    coef_c: np.ndarray,
    const_c: np.ndarray,
    nsel: int,
    sel_global=None,
    glob_offset: int = 0,
):
    """Hermitian complex block -> realized real SvecBlock.

    coef_c: (b,b,k) complex Hermitian coefficient matrices for global columns.
    sel_global: optional index array mapping local columns 0..k-1 to selected columns.
    """
    b = const_c.shape[0]
    d = 2 * b
    k = coef_c.shape[2]
    nb = d * (d + 1) // 2
    i0, j0, part, sign, ww = _complex_to_real_svec_rows(b)
    C = np.zeros((nb, k))
    v = coef_c[i0, j0, :]
    C[part == 0] = v[part == 0].real
    C[part == 1] = v[part == 1].imag
    C *= (sign * ww)[:, None]
    if sel_global is None:
        Cfull = np.zeros((nb, nsel))
        Cfull[:, glob_offset : glob_offset + k] = C
    else:
        Cfull = np.zeros((nb, nsel))
        Cfull[:, sel_global] = C
    Ms = sp.csr_matrix(Cfull)
    # constant svec
    const = np.zeros((d, d))
    const[:b, :b] = const_c.real
    const[:b, b:] = -const_c.imag
    const[b:, :b] = const_c.imag
    const[b:, b:] = const_c.real
    ii, jj, w2 = _tri_cols(d)
    const_svec = const[ii, jj] * w2
    return SvecBlock(name=name, d=d, const_svec=const_svec, coef_svec=Ms)


def _old_blocks_as_svec(old, m: int, par, nsel: int, nold: int):
    out = []
    blocks = old.build_localizing_blocks(m, par)
    mblocks = old.build_m_blocks(m, par)
    for blk in list(blocks) + list(mblocks):
        name = blk["name"]
        if blk.get("sector") in ("triv", "std"):
            name = name + "_" + blk["sector"]
        coef = np.asarray(blk["coef"], dtype=complex)
        const = np.asarray(blk["const"], dtype=complex)
        cplx = bool(np.max(np.abs(coef.imag)) > 0 or np.max(np.abs(const.imag)) > 0)
        if cplx:
            out.append(SvecBlock(name="old:" + name, d=2 * blk["size"], const_svec=None, coef_svec=None))  # placeholder
            out.pop()
            sb = svec_block_hermitian(
                "old:" + name, coef[:, :, :nold], const, nsel, sel_global=np.arange(nold)
            )
            out.append(sb)
        else:
            sb = svec_block_real(
                "old:" + name, coef[:, :, :nold].real, const.real, nsel, sel_global=np.arange(nold)
            )
            out.append(sb)
    return out


def svec_block_K_direct(name, b, HH, HA, AA, nsel, nold, nX, nE, nT):
    """Memory-lean exact svec block for the realification of
    K = [[HH, HA], [HA^dagger, AA]] (2b x 2b complex -> 4b x 4b real),
    using the quadrant structure of R = [[Re K, -Im K],[Im K, Re K]] and the
    selected-column layout [old | X | E | T].
    """
    import scipy.sparse as sp
    sel_H = np.arange(nold + nX)
    sel_HA = np.concatenate([np.arange(nold), np.arange(nold + nX + nE, nsel)])
    sel_AA = np.concatenate([np.arange(nold), np.arange(nold + nX, nold + nX + nE)])
    n2 = 2 * b
    d = 4 * b
    nb = d * (d + 1) // 2
    rows_l, cols_l, vals_l = [], [], []

    def add_group(a, c, entries, block_kind, selmap, weight_off):
        # entries: list of (ii, jj, source array, coef_sign, part) where part 0/1
        # all entries are off-diagonal quadrants (a<c) or symmetric diag (a==c)
        k = len(selmap)
        for ii, jj, src, sgn, part in entries:
            if a == c:
                J = a * b + jj
                I = a * b + ii
                w = 1.0 if ii == jj else weight_off
            else:
                J = c * b + jj
                I = a * b + ii
                w = weight_off
            ridx = J * (J + 1) // 2 + I
            v = src[:, part] if False else None
            # src is (b,b,k) complex -> take part
            rowvec = src[ii, jj, :].real if part == 0 else src[ii, jj, :].imag
            rowvec = np.asarray(rowvec, dtype=float) * (sgn * w)
            nz = np.nonzero(rowvec)[0]
            if nz.size:
                rows_l.append(np.full(nz.size, ridx, dtype=np.int32))
                cols_l.append(selmap[nz].astype(np.int32))
                vals_l.append(rowvec[nz])

    # diagonal quadrants (a==c), iterate ii<=jj
    tri = [(ii, jj) for jj in range(b) for ii in range(jj + 1)]
    add_group(0, 0, [(ii, jj, HH, +1.0, 0) for ii, jj in tri], "HH", sel_H, np.sqrt(2.0))
    add_group(1, 1, [(ii, jj, AA, +1.0, 0) for ii, jj in tri], "AA", sel_AA, np.sqrt(2.0))
    add_group(2, 2, [(ii, jj, HH, +1.0, 0) for ii, jj in tri], "HH", sel_H, np.sqrt(2.0))
    add_group(3, 3, [(ii, jj, AA, +1.0, 0) for ii, jj in tri], "AA", sel_AA, np.sqrt(2.0))
    # off-diagonal quadrants a<c: all ii,jj
    all_pairs = [(ii, jj) for ii in range(b) for jj in range(b)]
    # (0,1) = Re HA
    add_group(0, 1, [(ii, jj, HA, +1.0, 0) for ii, jj in all_pairs], "ReHA", sel_HA, np.sqrt(2.0))
    # (0,3) = Im HA
    add_group(0, 3, [(ii, jj, HA, +1.0, 1) for ii, jj in all_pairs], "ImHA", sel_HA, np.sqrt(2.0))
    # (1,2) = -Im HA^T
    add_group(1, 2, [(ii, jj, HA, -1.0, 1) for ii, jj in all_pairs], "ImHAT", sel_HA, np.sqrt(2.0))
    # need transpose for (1,2): handled below by swapping via entry index; rebuild explicitly
    rows_l = rows_l[:-0] if False else rows_l
    # The above loop for (1,2) used HA[ii,jj]; we need HA[jj,ii]. Rebuild the last group.
    # (To keep code simple we recompute using a transposed array view.)
    HA_T = np.transpose(HA, (1, 0, 2))
    # remove entries just added for (1,2): we did not tag them; instead redo cleanly below.
    # Reset and rebuild all off-diagonal groups with explicit sources.
    return _svec_block_K_build(name, b, HH, HA, AA, nsel, nold, nX, nE, nT)


def _svec_block_K_build(name, b, HH, HA, AA, nsel, nold, nX, nE, nT):
    import scipy.sparse as sp
    sel_H = np.arange(nold + nX)
    sel_HA = np.concatenate([np.arange(nold), np.arange(nold + nX + nE, nsel)])
    sel_AA = np.concatenate([np.arange(nold), np.arange(nold + nX, nold + nX + nE)])
    d = 4 * b
    nb = d * (d + 1) // 2
    rows_l, cols_l, vals_l = [], [], []
    s2 = np.sqrt(2.0)

    def append_entries(a, c, tri_only, sources, selmap):
        # sources: list of (matrix (b,b,k), part, sign); entries summed for each (ii,jj)
        r_idx_list, c_idx_list, v_list = [], [], []
        if tri_only:
            pairs = [(ii, jj) for jj in range(b) for ii in range(jj + 1)]
        else:
            pairs = [(ii, jj) for ii in range(b) for jj in range(b)]
        for ii, jj in pairs:
            if a == c:
                J = a * b + jj; I = a * b + ii
                w = 1.0 if ii == jj else s2
            else:
                J = c * b + jj; I = a * b + ii
                w = s2
            rowvec = np.zeros(len(selmap))
            for (mat, part, sgn) in sources:
                arr = mat[ii, jj, :]
                rowvec += sgn * (arr.real if part == 0 else arr.imag)
            rowvec *= w
            nz = np.nonzero(rowvec)[0]
            if nz.size:
                ridx = J * (J + 1) // 2 + I
                rows_l.append(np.full(nz.size, ridx, dtype=np.int32))
                cols_l.append(selmap[nz].astype(np.int32))
                vals_l.append(rowvec[nz])

    # diagonals
    append_entries(0, 0, True, [(HH, 0, +1.0)], sel_H)
    append_entries(1, 1, True, [(AA, 0, +1.0)], sel_AA)
    append_entries(2, 2, True, [(HH, 0, +1.0)], sel_H)
    append_entries(3, 3, True, [(AA, 0, +1.0)], sel_AA)
    HA_T = np.transpose(HA, (1, 0, 2))
    # off-diagonal upper blocks
    append_entries(0, 1, False, [(HA, 0, +1.0)], sel_HA)
    append_entries(0, 3, False, [(HA, 1, -1.0)], sel_HA)
    append_entries(1, 2, False, [(HA_T, 1, +1.0)], sel_HA)
    append_entries(1, 3, False, [(AA, 1, -1.0)], sel_AA)
    append_entries(2, 3, False, [(HA, 0, +1.0)], sel_HA)
    rows = np.concatenate(rows_l) if rows_l else np.zeros(0, dtype=np.int32)
    cols = np.concatenate(cols_l) if cols_l else np.zeros(0, dtype=np.int32)
    vals = np.concatenate(vals_l) if vals_l else np.zeros(0)
    Ms = sp.csr_matrix((vals, (rows, cols)), shape=(nb, nsel))
    Ms.sum_duplicates()
    return SvecBlock(name=name, d=d, const_svec=np.zeros(nb), coef_svec=Ms)


def build_clique_data(m: int, mode: str = "HE", verbose: bool = True):
    """Return (SDPData, aux dict) for the requested valid degree-4 sub-relaxation."""
    t0 = time.perf_counter()
    w06 = w06_module()
    old = w06.OLD
    orb = w06.build_orbits(m)
    layout = w06.build_layout(m, orb)
    groups = w06.build_group_bases(m)
    funcs = w06.build_old_functionals(m, layout, orb)
    blocks = w06.build_reduced_blocks(m, layout, orb, funcs, groups)["blocks"]
    par = layout["par_old"]
    nold = layout["nold"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    useX = mode in ("X", "HE", "HmB", "K")
    useE = mode in ("E", "HE", "HmB", "K")
    useT = mode in ("HmB", "K")
    if mode == "old":
        useX = useE = useT = False

    # selected global columns
    sel = list(range(nold))
    if useX:
        sel += list(range(offX, offX + nX))
    if useE:
        sel += list(range(offE, offE + nE))
    if useT:
        sel += list(range(offT, offT + nT))
    sel_global = np.array(sel, dtype=int)
    nsel = len(sel)
    g2s = -np.ones(layout["npar"], dtype=int)
    g2s[sel_global] = np.arange(nsel)
    old_cols = np.arange(nold)

    out_blocks = []
    # --- old blocks ---
    out_blocks.extend(_old_blocks_as_svec(old, m, par, nsel, nold))

    # --- new blocks per w06 reduced block ---
    for blk in blocks:
        b = blk["b"]
        nm = blk["name"]
        HH = blk["HH_coef"]  # (b,b,nold+nX)
        HA = blk["HA_coef"]  # (b,b,nold+nT)
        AA = blk["AA_coef"]  # (b,b,nold+nE)
        if mode == "X":
            sb = svec_block_real("X:" + nm, HH.real, np.zeros((b, b)), nsel, sel_global=g2s[0 : nold + nX] if False else None)
            # local columns 0..nold+nX-1 map to selected 0..nold+nX-1 (X was included)
            out_blocks.append(svec_block_real("X:" + nm, HH.real, np.zeros((b, b)), nsel, sel_global=np.arange(nold + nX)))
        elif mode == "E":
            # AA columns: old 0..nold-1 then E 0..nE-1 -> selected cols old then E
            sel_AA = np.concatenate([np.arange(nold), np.arange(nold, nold + nE)])
            out_blocks.append(
                svec_block_hermitian("E:" + nm, AA, np.zeros((b, b)), nsel, sel_global=sel_AA)
            )
        elif mode == "HE":
            out_blocks.append(
                svec_block_real("X:" + nm, HH.real, np.zeros((b, b)), nsel, sel_global=np.arange(nold + nX))
            )
            sel_AA = np.concatenate([np.arange(nold), np.arange(nold + nX, nold + nX + nE)])
            out_blocks.append(
                svec_block_hermitian("E:" + nm, AA, np.zeros((b, b)), nsel, sel_global=sel_AA)
            )
        elif mode in ("HmB", "K"):
            # Build full complex coefficient matrix in selected coordinates.
            # local column maps
            # HH: old -> selected old; X local (nold..) -> selected nold..nold+nX-1
            # HA: old -> selected old; T local -> selected old+nX+nE..+nT
            # AA: old -> selected old; E local -> selected nold+nX..+nE
            cols = nsel
            H3 = np.zeros((b, b, cols), dtype=complex)
            H3[:, :, :nold] += HH[:, :, :nold]
            H3[:, :, nold : nold + nX] += HH[:, :, nold : nold + nX]
            A3 = np.zeros((b, b, cols), dtype=complex)
            A3[:, :, :nold] += AA[:, :, :nold]
            A3[:, :, nold + nX : nold + nX + nE] += AA[:, :, nold:]
            # HA selected: old -> 0..nold-1, T local -> last nT columns
            HA3 = np.zeros((b, b, cols), dtype=complex)
            HA3[:, :, :nold] += HA[:, :, :nold]
            HA3[:, :, cols - nT :] += HA[:, :, nold:]
            if mode == "HmB":
                M = H3 + A3 - HA3 - np.conjugate(np.transpose(HA3, (1, 0, 2)))
                # project to Hermitian (should already be exact up to roundoff)
                M = 0.5 * (M + np.conjugate(np.transpose(M, (1, 0, 2))))
                out_blocks.append(
                    svec_block_hermitian("HmB:" + nm, M, np.zeros((b, b)), nsel)
                )
            else:  # K
                out_blocks.append(
                    _svec_block_K_build("K:" + nm, b, HH, HA, AA, nsel, nold, nX, nE, nT)
                )
        else:
            raise ValueError(mode)

    # --- old equalities / inequalities embedded in nsel variables ---
    E_sum = np.asarray(old.build_sum_constraints(m, par)[0], dtype=float)
    eq_rows = [E_sum]
    for d in old.CLOSED_ORBITS:
        row = np.zeros(nold)
        row[par["idx_b"][d]] = 1.0
        eq_rows.append(row[None, :])
    eq_old = np.vstack(eq_rows)
    eq_full = np.zeros((eq_old.shape[0], nsel))
    eq_full[:, :nold] = eq_old
    eq_rhs = np.zeros(eq_full.shape[0])

    rows = []
    rhs = []

    def add(row, bound):
        rows.append(np.asarray(row, dtype=float))
        rhs.append(float(bound))

    def unit(i):
        r = np.zeros(nold)
        r[i] = 1.0
        return r

    p_idx_old = par["idx_p"]
    idx_a = par["idx_a"]
    idx_b = par["idx_b"]
    counts = np.asarray(old.ORBIT_COUNTS, dtype=float)
    S_row = np.zeros(nold)
    for d in range(old.N_ORBITS):
        S_row[idx_a[d]] += counts[d]
    add(-unit(p_idx_old), 0.0)
    add(old.N * unit(p_idx_old), 1.0)
    add(S_row - unit(p_idx_old), 0.0)
    add(unit(idx_a[0]) - S_row, 0.0)
    for d in range(old.N_ORBITS):
        add(unit(idx_a[d]) - S_row, 0.0)
        add(unit(idx_b[d]) - S_row, 0.0)
        add(-unit(idx_a[d]), 0.0)
        add(-unit(idx_b[d]), 0.0)
    ineq_old = np.vstack(rows)
    ineq_full = np.zeros((ineq_old.shape[0], nsel))
    ineq_full[:, :nold] = ineq_old
    ineq_rhs = np.array(rhs)

    p_idx = par["idx_p"]
    q_max_p = np.zeros(nsel)
    q_max_p[p_idx] = -1.0

    data = SDPData(
        n=nsel,
        blocks=out_blocks,
        eq_rows=eq_full,
        eq_rhs=eq_rhs,
        ineq_rows=ineq_full,
        ineq_rhs=ineq_rhs,
        p_idx=p_idx,
        q_max_p=q_max_p,
        meta={
            "formulation": "w06_clique_localizer_degree4",
            "mode": mode,
            "m": m,
            "nold": nold,
            "nsel": nsel,
            "nX": nX if useX else 0,
            "nE": nE if useE else 0,
            "nT": nT if useT else 0,
            "global_sel": [int(x) for x in sel_global],
        },
    )
    aux = {
        "layout": layout,
        "orb": orb,
        "groups": groups,
        "funcs": funcs,
        "blocks_w06": blocks,
        "g2s": g2s,
        "sel_global": sel_global,
        "build_time_s": time.perf_counter() - t0,
    }
    if verbose:
        print(
            f"built clique data m={m} mode={mode}: nsel={nsel} blocks={len(out_blocks)} "
            f"nnz={sum(b.coef_svec.nnz for b in out_blocks)} time={aux['build_time_s']:.1f}s",
            flush=True,
        )
    return data, aux


if __name__ == "__main__":
    import sys

    mode = sys.argv[1] if len(sys.argv) > 1 else "HE"
    m = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    d, aux = build_clique_data(m, mode)
    for b in d.blocks:
        print(b.name, b.size, b.coef_svec.shape, b.coef_svec.nnz)
