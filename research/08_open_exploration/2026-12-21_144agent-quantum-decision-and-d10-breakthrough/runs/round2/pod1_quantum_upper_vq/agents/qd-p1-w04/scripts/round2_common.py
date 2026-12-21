#!/usr/bin/env python3
"""Round-2 qd-p1-w04 helpers: load VQ model/prior orbits read-only."""
from __future__ import annotations
import sys, json, hashlib
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
ROUND2 = AGENT.parents[1]  # .../runs/round2/pod1_quantum_upper_vq
ROOT = None
for p in [HERE] + list(HERE.parents):
    if (p / "research" / "08_open_exploration").is_dir():
        ROOT = p; break
assert ROOT is not None
MODEL = ROUND2 / "model"
OUT = AGENT / "outputs"
PRIOR_W06 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06"
ROUND1_W04 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w04"
N = 4957
N_ROWS_793 = 793
N_FREE = 4208


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_w06():
    if str(PRIOR_W06 / "scripts") not in sys.path:
        sys.path.insert(0, str(PRIOR_W06 / "scripts"))
    import clique_localizers as CL
    return CL


def build_model():
    CL = load_w06()
    orb = CL.build_orbits(11)
    layout = CL.build_layout(11, orb)
    return CL, orb, layout


def load_E793():
    return sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsc().astype(np.int64)


def load_T_float():
    return sp.load_npz(MODEL / "VQ_T_4208_float.npz")


def load_round1_T_rational():
    z = np.load(ROUND1_W04 / "outputs" / "pivot_parameterization_full_4208.npz")
    return z


def rref_mod(rows, ncols, p):
    """Exact RREF over F_p for sparse dict rows."""
    piv = {}
    for row in rows:
        cur = {int(c): int(v) % p for c, v in row.items() if int(v) % p}
        for pc in list(piv.keys()):
            if pc in cur:
                f = cur[pc]; pr = piv[pc]
                for k, v in pr.items():
                    nv = (cur.get(k, 0) - f * v) % p
                    if nv: cur[k] = nv
                    else: cur.pop(k, None)
        if not cur:
            continue
        c = min(cur); inv = pow(cur[c], p - 2, p)
        cur = {k: (v * inv) % p for k, v in cur.items()}
        for pc in list(piv.keys()):
            qr = piv[pc]
            if c in qr:
                f = qr[c]
                for k, v in cur.items():
                    nv = (qr.get(k, 0) - f * v) % p
                    if nv: qr[k] = nv
                    else: qr.pop(k, None)
        piv[c] = cur
    return piv


def rows_from_csr(M):
    csr = M.tocsr()
    out = []
    for r in range(csr.shape[0]):
        st, en = csr.indptr[r], csr.indptr[r + 1]
        out.append({int(c): int(round(v)) for c, v in zip(csr.indices[st:en], csr.data[st:en]) if v != 0})
    return out


def sparse_rref(rows, ncols, verbose=False):
    """True incremental sparse RREF over Q. Returns dict pivot_col -> normalized row."""
    from fractions import Fraction
    piv = {}
    for row in rows:
        cur = {int(c): Fraction(int(v)) for c, v in row.items() if v != 0}
        for pc in sorted(piv.keys()):
            if pc in cur:
                f = cur[pc]; pr = piv[pc]
                for k, v in pr.items():
                    nv = cur.get(k, 0) - f * v
                    if nv == 0: cur.pop(k, None)
                    else: cur[k] = nv
        if not cur:
            continue
        c = min(cur); pv = cur[c]
        cur = {k: v / pv for k, v in cur.items()}
        for pc in list(piv.keys()):
            qr = piv[pc]
            if c in qr:
                f = qr[c]
                for k, v in cur.items():
                    nv = qr.get(k, 0) - f * v
                    if nv == 0: qr.pop(k, None)
                    else: qr[k] = nv
        piv[c] = cur
    return piv


def reduce_against(piv, row):
    """Return remainder dict of row reduced by true RREF piv (empty iff in span)."""
    from fractions import Fraction
    cur = {int(c): Fraction(int(v)) for c, v in row.items() if v != 0}
    for pc in sorted(piv.keys()):
        if pc in cur:
            f = cur[pc]; pr = piv[pc]
            for k, v in pr.items():
                nv = cur.get(k, 0) - f * v
                if nv == 0: cur.pop(k, None)
                else: cur[k] = nv
    return cur
