"""Shared helpers for qd-p2-w16 structural/spectral analysis.

Read-only inputs: prior campaign common/c7sq.py and Round-2 near-candidate
.npz arrays.  Write only inside this agent directory.
"""
import os, sys, json, math
import numpy as np

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMPAIGN = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PRIOR = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
PRIOR_R1 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha")
MYDIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(MYDIR, "outputs")
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, os.path.join(PRIOR, "common"))
import c7sq  # noqa: E402

NV = c7sq.NV
VERT = c7sq.VERT
M = c7sq.M
EDGES = c7sq.EDGES
N7 = 7

# main candidate table (read-only prior round-2 arrays)
CANDIDATES = [
    ("w06_polished_d6", "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz", "d6_lead"),
    ("w06_polished_d5", "agents/lq-p4l-w06/outputs/arrays/polished_d5.npz", "d5_polished"),
    ("w06_polished_d4", "agents/lq-p4l-w06/outputs/arrays/polished_d4.npz", "d4_polished"),
    ("w08_gns_r16_Gu", "agents/lq-p4l-w08/outputs/improved/gns_r16.npz", "gns_Gu"),
    ("lead_gc_r16", "agents/lq-pod4-lower/outputs/gns_r16_correct/gns_r16_correct_candidate.npz", "gns_Gc"),
    ("w09_gns_d6_r36", "agents/lq-p4l-w09/outputs/candidates/GNS_d6_r36_trace1.npz", "gns_Gu_raw"),
    ("w09_gns_d5_r25", "agents/lq-p4l-w09/outputs/candidates/GNS_d5_r25_trace1.npz", "gns_Gu_raw"),
    ("w09_gns_d4_r16", "agents/lq-p4l-w09/outputs/candidates/GNS_d4_r16_trace1.npz", "gns_Gu_raw"),
    ("w08_w07_r12_s2", "agents/lq-p4l-w08/outputs/improved/w07_r12_s2.npz", "w07_s2"),
    ("w08_w07_r11_s2", "agents/lq-p4l-w08/outputs/improved/w07_r11_s2.npz", "w07_s2"),
    ("w08_w07_r10_s2", "agents/lq-p4l-w08/outputs/improved/w07_r10_s2.npz", "w07_s2"),
    ("w08_w07_r9_s2", "agents/lq-p4l-w08/outputs/improved/w07_r9_s2.npz", "w07_s2"),
    ("w08_w05_r5_cplx", "agents/lq-p4l-w08/outputs/improved/w05_r5_cplx.npz", "w05_cplx"),
    ("w08_w02_r3_uniform", "agents/lq-p4l-w08/outputs/improved/w02_r3_uniform.npz", "w02_uniform"),
]

def cand_path(rel):
    return os.path.join(PRIOR, rel)

def load_cand(name):
    for nm, rel, grp in CANDIDATES:
        if nm == name:
            z = np.load(cand_path(rel))
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
            return rho, betas, rel, grp
    raise KeyError(name)

def herm(A):
    return 0.5 * (A + np.swapaxes(A.conj(), -1, -2))

def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.floating, float)):
        v = float(x)
        if not math.isfinite(v):
            return str(v)
        return v
    return x

def qstats(a, qs=(0.0, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0)):
    a = np.asarray(a, dtype=float).ravel()
    if a.size == 0:
        return {}
    return {"n": int(a.size),
            "min": float(a.min()), "max": float(a.max()),
            "mean": float(a.mean()),
            "median": float(np.median(a)),
            "quantiles": {str(q): float(np.quantile(a, q)) for q in qs}}

def rank_count(ev, tol, relative=True, ref=None):
    ev = np.asarray(ev)
    if ev.size == 0:
        return 0
    if relative:
        rf = float(ev.max()) if ref is None else float(ref)
        if rf <= 0:
            return 0
        return int(np.sum(ev > tol * rf))
    return int(np.sum(ev > tol))

def fit_rank(ev, tol, relative=True, ref=None):
    return rank_count(ev, tol, relative=relative, ref=ref)

def make_cliques():
    """49 maximal 2x2 cliques of C7 strong C7 (coordinate edges in C7 x C7)."""
    idx = {v: k for k, v in enumerate(VERT)}
    cliques = []
    for a in range(N7):
        for b in range(N7):
            q = [(a, b), ((a + 1) % N7, b), (a, (b + 1) % N7), ((a + 1) % N7, (b + 1) % N7)]
            q = [idx[v] for v in q]
            cliques.append(q)
    # verification: every clique is a 4-clique in confusability mask; each vertex in 4 cliques
    for q in cliques:
        assert len(set(q)) == 4
        for x in range(4):
            for y in range(x + 1, 4):
                assert M[q[x], q[y]] > 0
    counts = np.zeros(NV, int)
    for q in cliques:
        for v in q:
            counts[v] += 1
    assert (counts == 4).all()
    return cliques

CLIQUES = make_cliques()
# confusable ordered pairs u,v (incl diagonal u=v)
CONF_ORDERED = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
# non-confusable ordered pairs
NONCONF_ORDERED = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] == 0]

# orbit helpers (Aut(C7^2) = D7 wr S2)
def cdist(a, b):
    d = abs((a - b) % 7)
    return min(d, 7 - d)

def orb_of(u, v):
    a = cdist(VERT[u][0], VERT[v][0])
    b = cdist(VERT[u][1], VERT[v][1])
    return tuple(sorted((a, b)))

ORBITS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
CONF_ORBITS = {(0, 0), (0, 1), (1, 1)}
PAIR_ORB = np.array([[ORBITS.index(orb_of(u, v)) for v in range(NV)] for u in range(NV)], dtype=int)
ORB_MATS = np.array([[[1.0 if PAIR_ORB[u, v] == k else 0.0 for v in range(NV)]
                      for u in range(NV)] for k in range(len(ORBITS))])
ORB_COUNTS = [int(ORB_MATS[k].sum()) for k in range(len(ORBITS))]
ORB_DIAG_COUNTS = [int(np.trace(ORB_MATS[k])) for k in range(len(ORBITS))]

def _crand(rng, shape):
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2.0)

def fast_cross_residual(rho, betas):
    """Vectorised max ||beta_i^u beta_j^v||_F over i<j, M_uv=1."""
    m, nv, r, _ = betas.shape
    bh = np.swapaxes(betas.conj(), -1, -2)  # placeholder
    worst = 0.0
    per_pair = {}
    for i in range(m):
        for j in range(i + 1, m):
            # products for all ordered confusable u,v: loop u with 9 v
            mx = 0.0
            for u in range(nv):
                vs = np.nonzero(M[u] > 0)[0]
                if len(vs) == 0:
                    continue
                P = betas[i, u] @ betas[j, vs]  # (9,r,r)
                nrm = np.sqrt(np.einsum('kab,kba->k', P.transpose(0, 2, 1).conj(), P).real) if False else None
                # Frobenius norm^2 = Tr(P^H P)
                Ph = np.swapaxes(P.conj(), -1, -2)
                n2 = np.einsum('kab,kab->k', Ph, P).real
                val = float(np.sqrt(np.maximum(n2, 0.0)).max())
                if val > mx:
                    mx = val
            per_pair[(i, j)] = mx
            if mx > worst:
                worst = mx
    return worst, per_pair
