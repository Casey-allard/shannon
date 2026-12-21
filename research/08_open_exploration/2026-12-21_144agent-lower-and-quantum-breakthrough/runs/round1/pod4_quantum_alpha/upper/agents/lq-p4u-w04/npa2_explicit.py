#!/usr/bin/env python3
"""npa2_explicit.py -- explicit-form SDP view of the baseline degree-3 NPA-2 SDP.

Reads (read-only) the closed old-campaign implementation
    research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py
and converts its symmetry-reduced blocks / sum constraints / scalar constraints
into the explicit form consumed by explicit_sdp.py:
    maximize c^T x  s.t.  M_j(x) >= 0,  E x = e,  G x <= h.

The raw (pre-reduction) parameterization, moments and block formulas are those
of the old campaign (392 real parameters at m=11: p, ten a_d, ten b_d and 371
real third moments).  No value is taken from the old results JSON; the SDP is
re-built from the old construction code.  The old results JSON is only used
for an independent numerical cross-check of the optimal p (see README).

Normalization reminder (from the old notes, confirmed by the lead):
    tau = Tr/d, tau(1) = 1, tau(H) = 1/d, but tau(H X) = tau(X) is NOT valid in
    general.  This SDP uses only p = tau(A_a), a_d/b_d = two-point values,
    T3 = tau(A_b A_{a0} A_c) = tau(A_b A_{a0}^{1/2} A_c A_{a0}^{1/2}) localizers,
    and the valid consequences S_a=S_b, S<=p, a_d,b_d<=S, p>=0, N p<=1.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

from explicit_sdp import ExplicitSDP

_OLD = None


def old_path() -> Path:
    root = Path(__file__).resolve().parents[9]
    return (root / "research" / "08_open_exploration" / "2026-12-20_alpha-star-c7-sq-close"
            / "checks" / "npa2_sdp.py")


def old_module():
    global _OLD
    if _OLD is None:
        p = old_path()
        spec = importlib.util.spec_from_file_location("npa2_old_readonly", str(p))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _OLD = mod
    return _OLD


def _block_to_explicit(blk: dict) -> dict:
    coef = np.asarray(blk["coef"], dtype=complex)      # old layout (b,b,n)
    const = np.asarray(blk["const"], dtype=complex)    # (b,b)
    coef_nbb = np.transpose(coef, (2, 0, 1))           # (n,b,b)
    return {"name": blk["name"] if blk["sector"] == "M2" else blk["name"] + "_" + blk["sector"],
            "const": const, "coef": coef_nbb,
            "meta": {"old_name": blk["name"], "sector": blk["sector"], "size": int(blk["size"])}}


def build_npa2_explicit(m: int, p_fixed=None, scaled: bool = False, objective: str = "max_p"):
    """Return (sdp, info dict).  Variables: x (original) or y = x/scale if scaled.

    scaled=True uses the old campaign's column_norm_scale (diagonal variable
    scaling) as a numerical-conditioning aid; the SDP is the same problem in
    y = x / scale coordinates.  x = scale * y is recorded in info.
    """
    old = old_module()
    par = old.build_parameterization(m)
    blocks = old.build_localizing_blocks(m, par)
    mblocks = old.build_m_blocks(m, par)
    E_sum, rank = old.build_sum_constraints(m, par)
    n = par["npar"]
    if scaled:
        scale = np.asarray(old.column_norm_scale(blocks, mblocks, par), dtype=float)
    else:
        scale = np.ones(n)

    ex_blocks = []
    for blk in list(blocks) + list(mblocks):
        e = _block_to_explicit(blk)
        e["coef"] = e["coef"] * scale[:, None, None]  # y_k coefficient * scale_k
        ex_blocks.append(e)

    # ---- equality rows E x = e (in y coordinates: E diag(scale) y = e) ----
    E_rows = []
    e_vals = []
    for d in old.CLOSED_ORBITS:
        row = np.zeros(n); row[par["idx_b"][d]] = 1.0
        E_rows.append(row); e_vals.append(0.0)
    for row in np.asarray(E_sum, dtype=float):
        E_rows.append(row.copy()); e_vals.append(0.0)
    # S_a - S_b = 0 (old assemble_sdp2 adds this separately; duplicates the
    # level-2 row of E_sum, kept to match the old assembled problem exactly)
    row = np.zeros(n)
    for d in range(old.N_ORBITS):
        row[par["idx_a"][d]] += old.ORBIT_COUNTS[d]
        row[par["idx_b"][d]] -= old.ORBIT_COUNTS[d]
    E_rows.append(row); e_vals.append(0.0)
    if p_fixed is not None:
        row = np.zeros(n); row[par["idx_p"]] = 1.0
        E_rows.append(row); e_vals.append(float(p_fixed))
    E = np.array(E_rows) * scale[None, :]
    e = np.array(e_vals, dtype=float)

    # ---- inequality rows G x <= h (y coordinates: G diag(scale) y <= h) ----
    G_rows = []
    h_vals = []
    ixp = par["idx_p"]
    ia = par["idx_a"]
    ib = par["idx_b"]
    N = old.N

    def add_ineq(row, rhs):
        G_rows.append(np.asarray(row, dtype=float)); h_vals.append(float(rhs))

    row = np.zeros(n); row[ixp] = -1.0; add_ineq(row, 0.0)          # p >= 0
    row = np.zeros(n); row[ixp] = float(N); add_ineq(row, 1.0)      # N p <= 1
    Sa = np.zeros(n)
    for d in range(old.N_ORBITS):
        Sa[ia[d]] += old.ORBIT_COUNTS[d]
    row = Sa.copy(); row[ixp] -= 1.0; add_ineq(row, 0.0)            # S <= p
    row = np.zeros(n); row[ia[0]] = 1.0; row -= Sa; add_ineq(row, 0.0)  # a0 <= S
    for d in range(old.N_ORBITS):
        row = np.zeros(n); row[ia[d]] = 1.0; row -= Sa; add_ineq(row, 0.0)  # a_d <= S
        row = np.zeros(n); row[ib[d]] = 1.0; row -= Sa; add_ineq(row, 0.0)  # b_d <= S
        row = np.zeros(n); row[ia[d]] = -1.0; add_ineq(row, 0.0)            # a_d >= 0
        row = np.zeros(n); row[ib[d]] = -1.0; add_ineq(row, 0.0)            # b_d >= 0
    G = np.array(G_rows) * scale[None, :]
    h = np.array(h_vals, dtype=float)

    c = np.zeros(n)
    if p_fixed is None and objective == "max_p":
        c[ixp] = 1.0
    c = c * scale

    sdp = ExplicitSDP(n=n, c=c, blocks=ex_blocks, E=E, e=e, G=G, h=h,
                      name=f"npa2_degree3_m{m}" + ("_scaled" if scaled else "")
                           + (f"_pfix{p_fixed}" if p_fixed is not None else ""))
    sdp.coord_scale = scale
    sdp.par = par
    sdp.old = old
    info = {
        "m": int(m), "npar": int(n), "scaled": bool(scaled), "p_fixed": p_fixed,
        "objective": "max_p" if (p_fixed is None and objective == "max_p") else "feasibility",
        "n_equality_rows": int(E.shape[0]), "n_inequality_rows": int(G.shape[0]),
        "equality_rank": int(rank),
        "block_names": [b["name"] for b in ex_blocks],
        "block_sizes": [int(b["const"].shape[0]) for b in ex_blocks],
        "block_complex": [bool(np.max(np.abs(b["const"].imag)) > 0 or
                               np.max(np.abs(b["coef"].imag)) > 0) for b in ex_blocks],
        "coord_scale_min": float(np.min(scale)), "coord_scale_max": float(np.max(scale)),
        "closed_b_orbits": [int(d) for d in old.CLOSED_ORBITS],
        "closed_b_params": [int(par["idx_b"][d]) for d in old.CLOSED_ORBITS],
    }
    return sdp, info


if __name__ == "__main__":
    import sys, time
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    t0 = time.perf_counter()
    sdp, info = build_npa2_explicit(m)
    print("built", sdp.name, "n", sdp.n, "blocks", info["block_sizes"], "complex", info["block_complex"],
          "time", time.perf_counter() - t0)
    print("n_eq", sdp.E.shape, "n_ineq", sdp.G.shape, "c nonzero", np.nonzero(sdp.c)[0])


# ---------------------------------------------------------------------------
# Exact rational primal witness at m=10: symmetry-averaged classical Hales code
# ---------------------------------------------------------------------------
# A maximum independent set of C7 strong-square (size 10), found by exact MILP
# (scipy.optimize.milp, HiGHS) and re-verified by direct pairwise check.
HALES_S_10 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def verify_hales_set(S=None):
    S = HALES_S_10 if S is None else S
    V = [(a, b) for a in range(7) for b in range(7)]
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            dx = (S[i][0] - S[j][0]) % 7
            dy = (S[i][1] - S[j][1]) % 7
            if max(min(dx, 7 - dx), min(dy, 7 - dy)) <= 1:
                return False, (S[i], S[j])
    return (len(set(S)) == len(S) == 10), None


def _aut_maps():
    """All 392 automorphisms of C7 strong-square as vertex index maps."""
    out = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                for t1 in range(7):
                    for t2 in range(7):
                        perm = []
                        for v in range(49):
                            a, b = divmod(v, 7)
                            if sw:
                                aa, bb = (s1 * b) % 7, (s2 * a) % 7
                            else:
                                aa, bb = (s1 * a) % 7, (s2 * b) % 7
                            perm.append(((aa + t1) % 7) * 7 + (bb + t2) % 7)
                        out.append(tuple(perm))
    assert len(set(out)) == 392
    return out


_AUT = None


def aut_maps():
    global _AUT
    if _AUT is None:
        _AUT = _aut_maps()
    return _AUT


def hales_moment_vector(m: int = 10, S=None):
    """Exact rational degree-3 moment vector of the symmetry-averaged classical
    Hales code: x_p=1/49, a_(0,0)=1/49, a_d=0 (d!=0), b_d = N_d/(m(m-1)*49*n_d),
    and the third moments are the exact orbit averages of the rank-one classical
    protocol.  Returns (x_list_of_Fraction, info).
    """
    from fractions import Fraction
    S = HALES_S_10 if S is None else S
    ok, bad = verify_hales_set(S)
    assert ok, bad
    old = old_module()
    par = old.build_parameterization(m)
    n = par["npar"]
    x = [Fraction(0)] * n
    ia, ib, ixp = par["idx_a"], par["idx_b"], par["idx_p"]
    V = old.VERTICES
    Sidx = [VERT_INDEX_HALES[v] for v in S]

    # ---------- level 1 and level 2 ----------
    x[ixp] = Fraction(1, old.N)
    x[ia[0]] = Fraction(1, old.N)
    # b_d: displacement-orbit counts of ordered distinct pairs in S
    from collections import Counter
    disp_count = Counter()
    for i in Sidx:
        for j in Sidx:
            if i != j:
                a1, b1 = V[i]; a2, b2 = V[j]
                d = old.OIDX[old.vertex_orbit(a2 - a1, b2 - b1)]
                disp_count[d] += 1
    for d in range(old.N_ORBITS):
        if d in old.CLOSED_ORBITS:
            continue
        nd = Fraction(int(old.ORBIT_COUNTS[d]))
        x[ib[d]] = Fraction(disp_count[d], m * (m - 1)) / (49 * nd)

    # ---------- helpers ----------
    triple = old.TRIPLE_DATA
    cyc_reps = triple["cyc_reps"]
    v_reps = triple["v_reps"]
    VO_ARR = triple["vo"]
    SAME_IDX = triple["same_idx"]

    # canonical form of ordered vertex triple (uses the old module's exact
    # integer canonicalization under Aut)
    def canon(u, v, w):
        return old._canon_vertex_triple(V[u], V[v], V[w])

    def triple_orbit_size(rep):
        """|Aut-orbit| of an ordered vertex triple."""
        u, v, w = rep
        imgs = set()
        for p in aut_maps():
            imgs.add((p[u], p[v], p[w]))
        return len(imgs)

    # multiset canonical forms of ordered triples of S (for messages distinct)
    from collections import Counter
    S_canon = Counter()
    for i in Sidx:
        for j in Sidx:
            if j == i:
                continue
            for k in Sidx:
                if k == i or k == j:
                    continue
                S_canon[canon(i, j, k)] += 1

    # ---------- third moments ----------
    info = {"p": str(x[ixp]), "n_third_assigned": 0}
    for fam in old.FAMILIES:
        if not par["info"][fam]["active"]:
            continue
        norb = par["info"][fam]["norb"]
        for o in range(norb):
            code = par["tcode"][fam][o]
            if code is None:
                continue
            ir, sr, ii, si = code
            if ii >= 0 and si == -1:
                continue  # assigned from the reversal partner
            if fam == "same":
                rep = cyc_reps[o]
                u, v, w = rep
                val = Fraction(1, old.N) if (u == v == w) else Fraction(0)
            elif fam == "two":
                rep = v_reps[o]
                u, v, w = rep
                if u == v and w != u:
                    a1, b1 = V[u]; a2, b2 = V[w]
                    d = old.OIDX[old.vertex_orbit(a2 - a1, b2 - b1)]
                    nd = Fraction(int(old.ORBIT_COUNTS[d]))
                    val = Fraction(disp_count[d], m * (m - 1)) / (49 * nd)
                else:
                    val = Fraction(0)
                # safety: the two-equal moment of a symmetric averaged functional
                # is symmetric in the coinciding slots, hence real (Im=0)
            else:  # 'dist'
                rep = cyc_reps[o]
                u, v, w = rep
                if len({u, v, w}) == 3:
                    c = canon(u, v, w)
                    val = Fraction(S_canon.get(c, 0), m * (m - 1) * (m - 2) * triple_orbit_size(rep))
                else:
                    val = Fraction(0)
            # real/imag components
            x[ir] += sr * val
            if ii >= 0 and si == 1:
                # val is real; imaginary part zero
                pass
            info["n_third_assigned"] += 1
    # a,b closed orbits must be zero (already) and a_d=0 for d!=0 (already)
    info["S"] = [list(v) for v in S]
    return x, info


# vertex index helper consistent with old.VERTICES ordering (a*7+b)
VERT_INDEX_HALES = {(a, b): a * 7 + b for a in range(7) for b in range(7)}
