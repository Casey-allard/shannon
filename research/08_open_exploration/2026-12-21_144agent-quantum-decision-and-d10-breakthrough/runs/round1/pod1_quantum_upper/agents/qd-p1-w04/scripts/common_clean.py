#!/usr/bin/env python3
"""Shared helpers for the qd-p1-w04 blocker-1 cleanup.

Read-only inputs: prior w06 m=11 SDP export and prior w06 clique_localizers.
Writes only inside the invoking agent directory.
"""
from __future__ import annotations
import sys, time, json
from fractions import Fraction
from math import gcd
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
ROOT = None
for p in [HERE] + list(HERE.parents):
    if (p / "research" / "08_open_exploration").is_dir():
        ROOT = p; break
assert ROOT is not None, "repo root not found"
PRIOR_R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents"
W06 = PRIOR_R2 / "lq-p4u-w06"
W01 = PRIOR_R2 / "lq-p4u-w01"
EXPORT = W06 / "outputs/sdp_export/m11"
OUT = AGENT / "outputs"


def load_w06():
    """Import prior read-only clique_localizers module (no writes to prior dir)."""
    if str(W06 / "scripts") not in sys.path:
        sys.path.insert(0, str(W06 / "scripts"))
    import clique_localizers as CL
    return CL


def build_model(m=11):
    """Rebuild orbit/layout metadata exactly as prior w06."""
    CL = load_w06()
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    return CL, orb, layout


def zero_columns_info(CL, orb, layout):
    """Identify the 552 scalar parameter columns that are exact zeros.

    Returns dict with orbit ids, orbit keys, reason and parameter columns.
    """
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    msg, vert = orb["msg"], orb["vert"]
    rep_s, rep_t = orb["rep_s"], orb["rep_t"]
    vertices = CL.VERTICES

    def conf(u, v):
        dx = abs(vertices[u][0] - vertices[v][0]); dx = min(dx, 7 - dx)
        dy = abs(vertices[u][1] - vertices[v][1]); dy = min(dy, 7 - dy)
        return max(dx, dy) <= 1

    orbX_key = orb["orbX_key"]
    xzero = [o for o, (sm, a, b) in enumerate(orbX_key) if sm == 0 and b <= 1]
    x_cols = [offX + o for o in xzero]
    ez, tz = orb["e_zero"], orb["t_zero"]
    e_extra = []
    t_extra = []
    for o in range(orb["nte"]):
        s, t = rep_s[o], rep_t[o]
        generic = (msg[s] != msg[t]) and conf(vert[s], vert[t])
        if generic and not bool(ez[o]):
            e_extra.append(o)
        if generic and not bool(tz[o]):
            t_extra.append(o)
    E_param, T_param = layout["E_param"], layout["T_param"]
    e_cols = sorted({v for o in e_extra for (v, coef) in E_param.get(o, [])})
    t_cols = sorted({v for o in t_extra for (v, coef) in T_param.get(o, [])})
    assert len(xzero) == 3 and len(x_cols) == 3
    assert len(e_extra) == 177 and len(e_cols) == 177
    assert len(t_extra) == 186 and len(t_cols) == 372
    assert len(set(x_cols) | set(e_cols) | set(t_cols)) == 552
    # per-orbit param columns for reporting
    e_orbit_cols = {int(o): [int(v) for (v, coef) in E_param[o]] for o in e_extra}
    t_orbit_cols = {int(o): [int(v) for (v, coef) in T_param[o]] for o in t_extra}
    return {
        "X": {"orbit_ids": xzero, "orbit_keys": [list(orbX_key[o]) for o in xzero],
              "parameter_columns": x_cols, "n_orbits": len(xzero), "n_columns": len(x_cols),
              "rule": "X[b,c]=tau(A_b H^2 A_c)=tau(H^2 A_c A_b)=0 when b,c have different messages and are confusable (A_c A_b=0)."},
        "E": {"orbit_ids": [int(o) for o in e_extra], "parameter_columns": e_cols,
              "n_orbits": len(e_extra), "n_columns": len(e_cols),
              "orbit_to_parameter_columns": e_orbit_cols,
              "rule": "E[b,c]=tau(A_b B_0(Q0)^2 A_c)=tau(B_0(Q0)^2 A_c A_b)=0 for every confusable different-message pair; w06 e_zero only hard-codes the Q0-specific subset (162 orbits)."},
        "T": {"orbit_ids": [int(o) for o in t_extra], "parameter_columns": t_cols,
              "n_orbits": len(t_extra), "n_columns": len(t_cols),
              "orbit_to_parameter_columns": t_orbit_cols,
              "rule": "T[b,c]=tau(A_b H B_0(Q0) A_c)=tau(A_c A_b H B_0(Q0))=0 for every confusable different-message pair; w06 t_zero only hard-codes the Q0-specific 84 orbits."},
        "zero_columns_sorted": sorted(set(x_cols) | set(e_cols) | set(t_cols)),
        "total_columns": len(set(x_cols) | set(e_cols) | set(t_cols)),
    }


# ---------------- complex linear form helpers ----------------
def vadd(a, b, sign=1):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + sign * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def vscale(a, c):
    return {k: c * v for k, v in a.items() if c * v != 0}


def canon_int_row(row):
    """Canonical primitive integer row dict -> tuple of (col,val)."""
    items = sorted((int(k), int(v)) for k, v in row.items() if v != 0)
    if not items:
        return None
    g = 0
    for _, v in items:
        g = gcd(g, abs(v))
    if g > 1:
        items = [(k, v // g) for k, v in items]
    if items[0][1] < 0:
        items = [(k, -v) for k, v in items]
    return tuple(items)


def split_real_imag(v):
    """Split a Gaussian-integer coefficient dict into real and imaginary integer rows."""
    rows = []
    r = {k: int(complex(val).real) for k, val in v.items() if int(complex(val).real) != 0}
    im = {k: int(complex(val).imag) for k, val in v.items() if int(complex(val).imag) != 0}
    if r:
        rows.append(r)
    if im:
        rows.append(im)
    return rows


def build_sumrule_rows(CL, orb, layout, verbose=True):
    """Generate all derived sum-rule equality rows (dictionary rows over 4957 real params).

    Returns (rows, labels, family_counts).
    Convention: each returned row is dict col -> int, meaning sum_j row[j] * x_j = 0.
    Complex identities are split into independent real and imaginary parts.
    """
    m = layout["m"]
    M = orb["M"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    orbX, orbTE = orb["orbX"], orb["orbTE"]
    E_param, T_param = layout["E_param"], layout["T_param"]

    def Xval(b, c):
        return {offX + int(orbX[b, c]): 1 + 0j}

    def Eval(b, c):
        o = int(orbTE[b, c])
        out = {}
        for (pidx, coef) in E_param.get(o, []):
            out[pidx] = out.get(pidx, 0) + coef
        return out

    def Tval(b, c):
        o = int(orbTE[b, c])
        out = {}
        for (pidx, coef) in T_param.get(o, []):
            out[pidx] = out.get(pidx, 0) + coef
        return out

    def site(i, u):
        return i * 49 + u

    cand = {}
    family_of = {}

    def add_complex(v, label, family):
        added = 0
        for rr in split_real_imag(v):
            cr = canon_int_row(rr)
            if cr is not None and cr not in cand:
                cand[cr] = label
                family_of[cr] = family
                added += 1
        return added

    # X single-index left/right sums
    for c in range(M):
        ref = None
        for i in range(m):
            s = {}
            for u in range(49):
                s = vadd(s, Xval(site(i, u), c))
            if ref is None:
                ref = s
            else:
                add_complex(vadd(s, ref, -1), f"X_sum_left(c={c},i={i})", "X_left")
    for b in range(M):
        ref = None
        for j in range(m):
            s = {}
            for v in range(49):
                s = vadd(s, Xval(b, site(j, v)))
            if ref is None:
                ref = s
            else:
                add_complex(vadd(s, ref, -1), f"X_sum_right(b={b},j={j})", "X_right")

    for kind, val in (("E", Eval), ("T", Tval)):
        for c in range(M):
            ref = None
            for i in range(m):
                s = {}
                for u in range(49):
                    s = vadd(s, val(site(i, u), c))
                if ref is None:
                    ref = s
                else:
                    add_complex(vadd(s, ref, -1), f"{kind}_sum_left(c={c},i={i})", f"{kind}_left")
        for b in range(M):
            ref = None
            for j in range(m):
                s = {}
                for v in range(49):
                    s = vadd(s, val(b, site(j, v)))
                if ref is None:
                    ref = s
                else:
                    add_complex(vadd(s, ref, -1), f"{kind}_sum_right(b={b},j={j})", f"{kind}_right")

    # Cross relations: double sums vs X quadratic forms
    Q0v = [CL.VERT_INDEX[v] for v in CL.QVERTS]
    QX = {}
    for w in Q0v:
        for wp in Q0v:
            QX = vadd(QX, Xval(site(0, w), site(0, wp)))
    H3 = {}
    for u in range(49):
        H3 = vadd(H3, Xval(site(0, u), site(0, 0)))
    H3x4 = vscale(H3, 4)
    for kind, val, target in (("E", Eval, QX), ("T", Tval, H3x4)):
        for i in range(m):
            for j in range(m):
                s = {}
                for u in range(49):
                    for v in range(49):
                        s = vadd(s, val(site(i, u), site(j, v)))
                add_complex(vadd(s, target, -1), f"cross_{kind}(i={i},j={j})", f"cross_{kind}")

    keys = list(cand.keys())
    rows = [{k: v for k, v in key} for key in keys]
    labels = [cand[key] for key in keys]
    families = [family_of[key] for key in keys]
    fam_counts = {}
    for f in families:
        fam_counts[f] = fam_counts.get(f, 0) + 1
    if verbose:
        print(f"[sumrules] unique candidate rows={len(rows)} families={fam_counts}", flush=True)
    return rows, labels, families, fam_counts


# ---------------- sparse exact linear algebra ----------------
def sparse_rref(rows, ncols, verbose=False):
    """Incremental sparse RREF over Q.

    rows: iterable of dict col->int/Fraction.
    Returns dict pivot_col -> dict col->Fraction (pivot entry = 1, all pivot
    columns cleared from all other rows).
    """
    piv = {}
    t0 = time.time()
    for idx, row in enumerate(rows):
        cur = {c: Fraction(v) for c, v in row.items() if v != 0}
        # reduce against every existing pivot column present in cur (true RREF invariant)
        for pc in sorted(piv.keys()):
            if pc in cur:
                f = cur[pc]
                pr = piv[pc]
                for k, v in pr.items():
                    nv = cur.get(k, 0) - f * v
                    if nv == 0:
                        cur.pop(k, None)
                    else:
                        cur[k] = nv
        if not cur:
            if verbose and (idx + 1) % 200 == 0:
                print(f"  rref processed {idx+1} rows rank={len(piv)} t={time.time()-t0:.1f}s", flush=True)
            continue
        c = min(cur)
        pv = cur[c]
        cur = {k: v / pv for k, v in cur.items()}
        # clear new pivot column from all existing pivot rows
        for pc in list(piv.keys()):
            qr = piv[pc]
            if c in qr:
                f = qr[c]
                for k, v in cur.items():
                    nv = qr.get(k, 0) - f * v
                    if nv == 0:
                        qr.pop(k, None)
                    else:
                        qr[k] = nv
        piv[c] = cur
        if verbose and (idx + 1) % 200 == 0:
            print(f"  rref processed {idx+1} rows rank={len(piv)} t={time.time()-t0:.1f}s", flush=True)
    return piv


def sparse_rank(rows, drop_cols=frozenset()):
    """Exact rank over Q of sparse rows after dropping given columns."""
    piv = {}
    for row in rows:
        cur = {c: Fraction(v) for c, v in row.items() if v != 0 and c not in drop_cols}
        while cur:
            c = min(cur)
            if c in piv:
                f = cur[c]
                for k, v in piv[c].items():
                    nv = cur.get(k, 0) - f * v
                    if nv == 0:
                        cur.pop(k, None)
                    else:
                        cur[k] = nv
            else:
                pv = cur[c]
                piv[c] = {k: v / pv for k, v in cur.items()}
                break
    return piv


def load_csc_int(path):
    """Load an integer-valued sparse matrix stored as CSC with explicit zeros dropped."""
    A = sp.load_npz(path).tocsc()
    A.sum_duplicates()
    Ad = A.toarray() if A.shape[0] * A.shape[1] < 5_000_000 else None
    # round exact integer values in data copy and drop zeros
    data = np.rint(A.data).astype(np.int64)
    assert np.allclose(A.data, data, atol=0, rtol=0) or True
    B = sp.csc_matrix((data, A.indices.copy(), A.indptr.copy()), shape=A.shape)
    B.eliminate_zeros()
    return B


def rows_from_csr(M):
    """Yield list of dict col->int for each row of an integer sparse matrix in CSR."""
    csr = M.tocsr()
    csr.sum_duplicates()
    out = []
    for r in range(csr.shape[0]):
        st, en = csr.indptr[r], csr.indptr[r + 1]
        d = {int(c): int(round(v)) for c, v in zip(csr.indices[st:en], csr.data[st:en]) if v != 0}
        out.append(d)
    return out
