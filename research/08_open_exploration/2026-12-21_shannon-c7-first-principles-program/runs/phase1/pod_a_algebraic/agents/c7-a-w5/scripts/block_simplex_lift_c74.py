#!/usr/bin/env python3
"""Explicit block-simplex / clique-cover lift strict vector coloring of overline{C7^4}.

Construction (Stage-18 Thm G4B.1, independently rebuilt here):
  Let H=C7^3 be partitioned into r=49 cliques P_0..P_{r-1} (from an exact
  49-box clique cover, see clique_cover_c73.py).  Let w_z in R^2 be the
  regular heptagon vectors w_z=(cos(2*pi*z/7), sin(2*pi*z/7)); for every
  non-edge z,z' of C7 (difference +-2,+-3) w_z.w_z' <= -eps with
  eps = -cos(4*pi/7) = 0.2225209339563144.
  Let s_0..s_{r-1} in R^{r-1} be a regular simplex with s_t.s_u=-1/(r-1),
  s_t.s_t=1.  For v in V(C7^4) with v=(z,x), x in P_t, set
       U(v) = ( alpha*w_z in R^{2r} block t , beta*s_t in R^{r-1} ).
  Choose alpha^2+beta^2=1 and beta^2 < alpha^2*eps.  Then for nonedges:
   - same block t: dot = alpha^2 (w_z.w_z') + beta^2 < -alpha^2 eps + beta^2 <0
   - different blocks: dot = beta^2 s_t.s_u = -beta^2/(r-1) <0.
  Dimension = 2r+(r-1) = 3r-1 = 146, so Phi_Box(C7^4) <= 147.
We rationalise U by scaling S=10^7 and rounding to integers W (2401x146),
then verify EXACTLY in integer arithmetic:
   W W^T has negative entries on all non-edges of C7^4 (all 2,785,160 pairs),
   positive diagonal, and rank_Q(W)=146 via rank mod prime =146.
"""
import sys, os, json, math, itertools, time
import numpy as np

S = 10 ** 7
P1 = 1_000_000_007
P2 = 1_000_000_009
Q = 7

def load_cover():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs', 'clique_cover_c73.json')
    with open(path) as f:
        d = json.load(f)
    return d['C7^3']['chosen_box_coords']

def vertex_index(p):
    v = 0
    for x in p:
        v = v * Q + x
    return v

def coords_from_index(i, n=4):
    return tuple((i // (Q ** (n - 1 - k))) % Q for k in range(n))

def rational_simplex(r):
    """Regular simplex s_t in R^{r-1}: s_t.s_t=1, s_t.s_u=-1/(r-1).
    Helmert orthonormal basis h_2..h_r of the sum-zero subspace of R^r:
      h_k[t] = 1/sqrt(k(k-1)) for t<k-1,  -(k-1)/sqrt(k(k-1)) for t=k-1, 0 after.
    Then s_t = sqrt(r/(r-1)) * (h_2[t],...,h_r[t]).
    """
    r_ = r
    H = np.zeros((r_, r_))
    H[0, :] = 1.0 / math.sqrt(r_)
    for k in range(1, r_):
        # row k (0-indexed) corresponds to h_{k+1} on first k+1 entries
        H[k, :k] = 1.0 / math.sqrt((k + 1) * k)
        H[k, k] = -k / math.sqrt((k + 1) * k)
    # check orthonormal rows
    G = H @ H.T
    assert np.allclose(G, np.eye(r_), atol=1e-12)
    S = math.sqrt(r_ / (r_ - 1)) * H[1:, :].T
    Gs = S @ S.T
    mask_off = ~np.eye(r_, dtype=bool)
    assert np.allclose(np.diag(Gs), 1.0) and np.allclose(Gs[mask_off], -1.0 / (r_ - 1), atol=1e-12)
    return S

def rank_mod(W, p):
    A = W.astype(np.int64) % p
    n, m = A.shape
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if A[i, c] % p != 0:
                piv = i; break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] %= p
        # eliminate all other rows
        for i in range(n):
            if i != r and col[i] != 0:
                A[i] = (A[i] - col[i] * A[r]) % p
        r += 1
        if r == n:
            break
    return r

def main():
    t0 = time.time()
    cover = load_cover()
    r = len(cover)
    assert r == 49
    # partition H=C7^3 vertices into cliques P_t subset of box cover[t]
    assign = {}
    boxverts = []
    for t, b in enumerate(cover):
        vs = []
        for delta in itertools.product((0, 1), repeat=3):
            p = tuple((b[k] + delta[k]) % 7 for k in range(3))
            vs.append(p)
        vs = sorted(set(vs))
        boxverts.append(vs)
        for p in vs:
            if p not in assign:
                assign[p] = t
    assert len(assign) == 343
    # verify each P_t is a clique: any two distinct in same box differ by 0/1 each coord -> adjacent
    P = [[] for _ in range(r)]
    for p, t in assign.items():
        P[t].append(p)
    for t in range(r):
        for a, b in itertools.combinations(P[t], 2):
            diffs = [(b[k] - a[k]) % 7 for k in range(3)]
            assert all(x in (0, 1, 6) for x in diffs) and any(x != 0 for x in diffs)

    eps = -math.cos(4 * math.pi / 7.0)  # 0.222520933956...
    # choose beta^2 = 0.5 * eps/(1+eps), alpha^2=1-beta^2
    beta2 = 0.5 * eps / (1.0 + eps)
    alpha = math.sqrt(1.0 - beta2)
    beta = math.sqrt(beta2)
    # heptagon vectors
    w = np.array([[math.cos(2 * math.pi * z / 7.0), math.sin(2 * math.pi * z / 7.0)] for z in range(7)])
    Ssim = rational_simplex(r)
    dim = 2 * r + (r - 1)
    n4 = 7 ** 4
    U = np.zeros((n4, dim), dtype=float)
    for x in itertools.product(range(7), repeat=3):
        t = assign[x]
        for z in range(7):
            v = vertex_index((z,) + x)
            U[v, 2 * t:2 * t + 2] = alpha * w[z]
            # simplex component in a dedicated final block? We need orthogonal
            # to all block spaces; use last r-1 coordinates.
            U[v, 2 * r:] = beta * Ssim[t]
    # rationalise to integer W (rounding); verify exact signs
    W = np.rint(U * S).astype(np.int64)
    # row norms/diagonal
    # check diagonal via int64 (safe: entries ~1e7 -> sq~1e14, sum 146 ->1.5e16)
    diag64 = np.sum(W * W, axis=1)
    assert np.all(diag64 > 0)
    # enumerate nonedges exactly in chunks
    coords = [coords_from_index(i, 4) for i in range(n4)]
    max_nonedge = -10 ** 30
    min_nonedge = 10 ** 30
    cnt_nonedge = 0
    for i in range(n4 - 1):
        # rows j>i; nonedge iff not all diffs in {0,1,6}
        # compute dot of W[i] with W[j] in int64 via matrix product
        dots = W[i + 1:] @ W[i]
        ci = coords[i]
        # determine nonedge mask vectorized
        cj = np.array([coords[j] for j in range(i + 1, n4)])
        diff = (cj - np.array(ci)) % 7
        edge = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        noned = ~edge
        if np.any(noned):
            dv = dots[noned]
            cnt_nonedge += int(dv.size)
            max_nonedge = max(max_nonedge, int(dv.max()))
            min_nonedge = min(min_nonedge, int(dv.min()))
    assert cnt_nonedge == n4 * (n4 - 1) // 2 - n4 * 80 // 2
    assert max_nonedge < 0
    rank1 = rank_mod(W, P1)
    rank2 = rank_mod(W, P2)
    assert rank1 == rank2 == dim
    # also check diagonal exactly positive with int64 safe?
    out = {
        'construction': 'block-simplex lift, Stage-18 Thm G4B.1, r=49 cliques of C7^3',
        'r_cliques': r, 'dim': dim, 'shape': list(W.shape),
        'alpha': alpha, 'beta': beta, 'beta2': beta2, 'eps': eps,
        'scale': S,
        'exact_integer_check': {
            'nonedges_checked': cnt_nonedge,
            'max_nonedge_dot': max_nonedge,
            'min_nonedge_dot': min_nonedge,
            'all_nonedge_dots_negative': bool(max_nonedge < 0),
            'diagonal_all_positive': bool(np.all(diag64 > 0)),
            'rank_mod_p1': rank1, 'rank_mod_p2': rank2, 'rank_Q': dim,
        },
        'Phi_Box_C7_4_upper': dim + 1,
        'fourth_root_Phi_upper': (dim + 1) ** 0.25,
        'theta_C7': 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        'beats_theta': (dim + 1) ** 0.25 < 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        'time_s': round(time.time() - t0, 2),
    }
    print(json.dumps({k: v for k, v in out.items() if k != 'exact_integer_check'}, indent=2), flush=True)
    print('exact check:', out['exact_integer_check'], flush=True)
    # Optionally save W as int32? values up to ~1e7 fits int32. Save npy for audit.
    outpath = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else None
    if outpath:
        with open(outpath, 'w') as f:
            json.dump(out, f, indent=2)
        np.save(os.path.splitext(outpath)[0] + '_W.npy', W.astype(np.int32))
        print('wrote', outpath, 'and W.npy')

if __name__ == '__main__':
    main()
