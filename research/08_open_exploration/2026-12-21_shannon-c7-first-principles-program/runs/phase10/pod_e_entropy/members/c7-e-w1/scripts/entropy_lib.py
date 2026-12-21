"""Common library for Track C1 (Pod E, member c7-e-w1).

All quantities are defined in the README definition sheet. Natural logs throughout.
Index convention: word x = (x_1,...,x_n) in Z_7^n, encoded in base 7 lexicographic order
(index = sum_i x_i 7^{n-i}), matching checks/lock_target.py and the earlier saved arrays.
"""
import itertools, math, ast
from fractions import Fraction as F
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[6] if False else Path(__file__).resolve()
# resolve repo root robustly: walk up until research/ exists
def repo_root():
    p = Path(__file__).resolve()
    for q in [p] + list(p.parents):
        if (q / 'research').is_dir() and (q / 'memory').is_dir():
            return q
    raise RuntimeError('repo root not found')
REPO = repo_root()
MEMBER = Path(__file__).resolve().parent.parent
POD = MEMBER.parent.parent
OUT = MEMBER / 'outputs'
SCRIPTS = MEMBER / 'scripts'
PHASE0_MEMBER = REPO / 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1'

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def states(n):
    return list(itertools.product(range(7), repeat=n))

def index_of(x):
    v = 0
    for k in x:
        v = 7 * v + k
    return v

def W1_float(s):
    W = np.eye(7, dtype=float)
    for i in range(7):
        W[i, (i + 1) % 7] = s
        W[i, (i - 1) % 7] = s
    return W

def W1_frac(s):
    s = F(s)
    W = [[F(0)] * 7 for _ in range(7)]
    for i in range(7):
        W[i][i] = F(1)
        W[i][(i + 1) % 7] = s
        W[i][(i - 1) % 7] = s
    return W

def tensor_W(s, n):
    W = np.eye(1)
    W1 = W1_float(s)
    for _ in range(n):
        W = np.kron(W, W1)
    return W

_ADJ = {}
def adj_count_matrix(n):
    """A_n[x,y] = number of coordinates i with x_i ~ y_i in C7 (adjacent, distinct)."""
    if n in _ADJ:
        return _ADJ[n]
    S = states(n)
    na = len(S)
    A = np.zeros((na, na), dtype=np.int8)
    for i, x in enumerate(S):
        for j, y in enumerate(S):
            c = 0
            for u, v in zip(x, y):
                if (u - v) % 7 in (1, 6):
                    c += 1
            A[i, j] = c
    _ADJ[n] = A
    return A

def neighbor_lists(n, s):
    """NBR[i] = list of (j, W_ij, a_ij) for W_ij > 0 at parameter s (requires s>0)."""
    S = states(n)
    out = []
    for x in S:
        row = []
        for j, y in enumerate(S):
            a = 0
            ok = True
            for u, v in zip(x, y):
                d = (u - v) % 7
                if d in (1, 6):
                    a += 1
                elif d != 0:
                    ok = False
                    break
            if ok:
                row.append((j, s ** a, a))
        out.append(row)
    return out

def features(p, s, n):
    """All Track-C1 statistics at law p (numpy array length 7^n) and s>0.

    Requires s>0. For a KKT/global minimizer the q-marginals equal p.
    """
    p = np.asarray(p, dtype=float)
    p = p / p.sum()
    W = tensor_W(s, n)
    m = float(p @ W @ p)
    A = adj_count_matrix(n).astype(float)
    q = np.outer(p, p) * W / m
    E = float((q * A).sum())
    # h(x) = E_q[a|X=x] = sum_y q(x,y) a(x,y) / p_x
    h = np.zeros_like(p)
    nz = p > 1e-300
    h[nz] = (q[nz] * A[nz]).sum(axis=1) / p[nz]
    Vh = float((p * (h - E) ** 2).sum())
    Vara = float((q * (A - E) ** 2).sum())
    u = h - E
    r = A - h[:, None] - h[None, :] + E
    Varr = float((q * r * r).sum())
    Theta = 2.0 * Vh - (Vara - E)
    C1 = 2.0 * Vh + E - Varr
    supp = np.where(p > 1e-13)[0]
    ps = p[supp]
    Wss = W[np.ix_(supp, supp)]
    us = u[supp]
    K = Wss * ps[None, :] / m          # K_xy = p_y W_xy / m
    Kuu = float(ps @ (us * (K @ us)))
    # symmetrized on L^2(p): S = diag(sqrt p) K diag(1/sqrt p) = sqrt(p_x p_y) W_xy/m
    Ssym = np.sqrt(ps)[:, None] * Wss * np.sqrt(ps)[None, :] / m
    lamK = np.linalg.eigvalsh(Ssym)    # includes the eigenvalue 1 (constant vector)
    # remove constant direction in L^2(p): v0 = sqrt(p)
    v0 = np.sqrt(ps); v0 = v0 / np.linalg.norm(v0)
    P = np.eye(len(supp)) - np.outer(v0, v0)
    Msym = P @ Ssym @ P
    rhs = np.sqrt(ps) * us
    # solve on range; lstsq is safe for the degenerate u1 faces
    yv = np.linalg.lstsq(Msym, rhs, rcond=None)[0]
    Kinvu = float(yv @ rhs)
    Phi = 2.0 * Kinvu - (Vara - E)
    H = float(-(p[nz] * np.log(p[nz])).sum())
    Delta = (H + math.log(m)) / n
    Lam = E / n
    mask = W > 0
    logWm = np.zeros_like(W)
    logWm[mask] = np.log(W[mask] / m)
    Iq = float((q * logWm).sum())
    Hq = float(-(q[q > 0] * np.log(q[q > 0])).sum())
    HYX = H - Iq
    # tangent Hessian of objective on support: W_SS restricted to {sum v=0}
    k = len(supp)
    if k >= 2:
        # orthonormal basis of sum-zero subspace (Helmert)
        B = np.zeros((k, k - 1))
        for j in range(k - 1):
            B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
            B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
        Htan = B.T @ Wss @ B
        lam_tan = np.linalg.eigvalsh(Htan)
    else:
        lam_tan = np.array([np.inf])
    # extra mutual informations involving the overlap a
    # joint (X, a) under q
    a_vals = A.astype(int)
    qx_a = np.zeros((len(p), n + 1))
    # accumulate q over y for each x: vectorized via row blocks
    for a in range(n + 1):
        Ma = (a_vals == a)
        qx_a[:, a] = (q * Ma).sum(axis=1)
    q_a = qx_a.sum(axis=0)
    IXa = 0.0
    for x in np.where(p > 1e-300)[0]:
        for a in range(n + 1):
            v = qx_a[x, a]
            if v > 1e-300 and p[x] > 0 and q_a[a] > 0:
                IXa += v * math.log(v / (p[x] * q_a[a]))
    # H(a|X) etc
    Ha = float(-(q_a[q_a > 0] * np.log(q_a[q_a > 0])).sum())
    return dict(
        n=n, s=float(s), m=m, H=H, Delta=Delta, Lambda=Lam, E=E, Vh=Vh, Vara=Vara, Varr=Varr,
        Kuu=Kuu, Theta=Theta, C1=C1, Phi=Phi, Iq=Iq, Hq=Hq, HYX=HYX, IXa=IXa, Ha=Ha,
        qx=float((p * p).sum() / m), supp_size=int(len(supp)),
        lam_min_K_T=float(min(lamK - 0.0)) if False else float(lamK[0]),
        lam_max_K=float(lamK[-1]),
        lam_min_Wtan=float(lam_tan[0]) if k >= 2 else None,
        sum_q_minus_p=float(np.abs(q.sum(axis=0) - p).max()),
        HYX_identity_res=float(abs(HYX - n * (Delta + Lam * math.log(1.0 / s)))),
        Theta_identity_res=float(abs(C1 - (Theta + 2.0 * (Vh - Kuu)))),
    )

def pstar_exact():
    """Return exact p* (dict index -> Fraction) parsed from the prior exact checkpoint."""
    prior = REPO / 'research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py'
    tree = ast.parse(prior.read_text())
    S87 = N87 = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id == 'S87':
                S87 = ast.literal_eval(node.value)
            if node.targets[0].id == 'N87':
                N87 = ast.literal_eval(node.value)
    assert S87 is not None and N87 is not None and len(S87) == len(N87) == 87
    D = 623985576
    p = {i: F(N, D) for i, N in zip(S87, N87)}
    assert sum(p.values()) == 1
    return p, S87, N87, D

def pstar_numpy():
    p, S87, N87, D = pstar_exact()
    v = np.zeros(343)
    for i, val in p.items():
        v[i] = float(val)
    return v

S20 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]

def solve_frac(A, b):
    """Exact Gaussian elimination over Q; returns None if singular."""
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c] != 0:
                piv = r; break
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                fac = M[r][c]
                M[r] = [M[r][j] - fac * M[c][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]

def kkt_solve_support(n, s_frac, S):
    """Solve W_SS p = m 1, sum p = 1 exactly on support S (0-based indices).
    Returns (dict idx->Fraction, m Fraction) or None if singular / nonpositive."""
    s = F(s_frac)
    S = list(S); k = len(S)
    # W_ij entry: product over coordinates: 1 if equal, s if adjacent, 0 else
    def entry(i, j):
        xi = states(n)[i]; xj = states(n)[j]
        w = F(1)
        for u, v in zip(xi, xj):
            d = (u - v) % 7
            if d in (1, 6):
                w *= s
            elif d != 0:
                return F(0)
        return w
    A = [[entry(S[a], S[b]) for b in range(k)] + [F(-1)] for a in range(k)]
    A += [[F(1)] * k + [F(0)]]
    b = [F(0)] * k + [F(1)]
    sol = solve_frac(A, b)
    if sol is None:
        return None
    pS = sol[:k]; m = sol[k]
    return {S[a]: pS[a] for a in range(k)}, m

CODE10_2D = [0, 2, 11, 14, 16, 25, 29, 34, 38, 47]

def code33_3d():
    """Decode the first 33-word independent set in C7^{boxtimes 3} from the read-only orbit file."""
    path = REPO / 'search/upper/c7_cube_33_orbits.txt'
    rows = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith('#')]
    f = rows[0].split()
    masks = [int(h, 16) for h in f[3:10]]
    pts = [(s, b // 7, b % 7) for s, mk in enumerate(masks) for b in range(49) if (mk >> b) & 1]
    assert len(pts) == 33 and len(set(pts)) == 33
    idxs = [index_of(x) for x in pts]
    # verify independence in the strong product: total adjacent-or-equal coordinate count is < 3 for every pair
    for i in range(33):
        for j in range(i + 1, 33):
            u, v = pts[i], pts[j]
            neq = sum(1 for a, b in zip(u, v) if a == b or (a - b) % 7 in (1, 6))
            assert neq < 3, (u, v)
    return sorted(idxs)
