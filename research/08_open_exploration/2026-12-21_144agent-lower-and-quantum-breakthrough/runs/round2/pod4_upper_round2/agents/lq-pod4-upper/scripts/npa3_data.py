#!/usr/bin/env python3
"""Reuse the read-only exact degree-3 reduced formulation of the old campaign
(2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py) and expose it as a
direct-CLARABEL ``SDPData`` object.

Only reads the old campaign script; writes nothing outside this directory.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

from direct_sdp import Block, SDPData, realify_block

HERE = Path(__file__).resolve().parent
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
OLD_SCRIPT = (
    ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-20_alpha-star-c7-sq-close"
    / "checks"
    / "npa2_sdp.py"
)

_OLD = None


def old_module():
    global _OLD
    if _OLD is None:
        spec = importlib.util.spec_from_file_location("old_npa2_sdp_readonly", str(OLD_SCRIPT))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _OLD = mod
    return _OLD


def build_npa3(m: int = 11):
    """Return (SDPData, aux dict) for the old degree-3 (NPA-2) reduced SDP."""
    old = old_module()
    par = old.build_parameterization(m)
    blocks = old.build_localizing_blocks(m, par)
    mblocks = old.build_m_blocks(m, par)
    E_sum, rank = old.build_sum_constraints(m, par)
    n = par["npar"]

    out_blocks = []
    names = []
    for blk in list(blocks) + list(mblocks):
        name = blk["name"] + ("_" + blk["sector"] if blk["sector"] not in ("M2",) and not blk["name"].startswith("M2") else ("" if blk["sector"] == "M2" else "_" + blk["sector"]))
        if blk["sector"] in ("triv", "std") and "_triv" not in blk["name"] and "_std" not in blk["name"]:
            name = blk["name"] + "_" + blk["sector"]
        elif blk["sector"] == "M2":
            name = blk["name"]
        coef = np.asarray(blk["coef"])
        const = np.asarray(blk["const"])
        # Hermitian blocks: realify; real blocks (M2, and any with zero imag): take real
        max_im = float(np.max(np.abs(coef.imag))) if coef.size else 0.0
        max_im_c = float(np.max(np.abs(const.imag))) if const.size else 0.0
        if max_im > 0 or max_im_c > 0:
            b = realify_block(name, coef, const)
        else:
            b = Block(name=name, coef=coef.real.copy(), const=const.real.copy())
        out_blocks.append(b)
        names.append(name)

    # equality rows: old sum constraints + closed-orbit b zeros (+ S_a=S_b already present)
    eq_rows = [np.asarray(E_sum, dtype=float)]
    for d in old.CLOSED_ORBITS:
        row = np.zeros(n)
        row[par["idx_b"][d]] = 1.0
        eq_rows.append(row[None, :])
    eq_rows = np.vstack(eq_rows)
    eq_rhs = np.zeros(eq_rows.shape[0])

    # scalar inequalities (same as old assemble_sdp2)
    rows = []
    rhs = []

    def add(row, bound):
        rows.append(np.asarray(row, dtype=float))
        rhs.append(float(bound))

    def unit(i):
        r = np.zeros(n)
        r[i] = 1.0
        return r

    p_idx = par["idx_p"]
    idx_a = par["idx_a"]
    idx_b = par["idx_b"]
    counts = old.ORBIT_COUNTS
    S_row = np.zeros(n)
    for d in range(old.N_ORBITS):
        S_row[idx_a[d]] += counts[d]
    add(-unit(p_idx), 0.0)  # p >= 0
    add(old.N * unit(p_idx), 1.0)  # N p <= 1
    add(S_row - unit(p_idx), 0.0)  # S <= p
    add(unit(idx_a[0]) - S_row, 0.0)  # a0 <= S
    for d in range(old.N_ORBITS):
        add(unit(idx_a[d]) - S_row, 0.0)
        add(unit(idx_b[d]) - S_row, 0.0)
        add(-unit(idx_a[d]), 0.0)
        add(-unit(idx_b[d]), 0.0)
    ineq_rows = np.vstack(rows)
    ineq_rhs = np.array(rhs)

    q_max_p = np.zeros(n)
    q_max_p[p_idx] = -1.0

    data = SDPData(
        n=n,
        blocks=out_blocks,
        eq_rows=eq_rows,
        eq_rhs=eq_rhs,
        ineq_rows=ineq_rows,
        ineq_rhs=ineq_rhs,
        p_idx=p_idx,
        q_max_p=q_max_p,
        meta={
            "formulation": "old_degree3_npa2_reduced",
            "m": m,
            "npar": n,
            "sum_identity_rows": int(E_sum.shape[0]),
            "sum_identity_rank": int(rank),
            "block_names_original": names,
        },
    )
    aux = {
        "par": par,
        "blocks": blocks,
        "mblocks": mblocks,
        "E_sum": E_sum,
        "rank": rank,
        "old": old,
    }
    return data, aux


if __name__ == "__main__":
    d10, aux10 = build_npa3(10)
    print("npar", d10.n, "blocks", [(b.name, b.size) for b in d10.blocks])
    print("eq rows", d10.eq_rows.shape, "ineq rows", d10.ineq_rows.shape)
