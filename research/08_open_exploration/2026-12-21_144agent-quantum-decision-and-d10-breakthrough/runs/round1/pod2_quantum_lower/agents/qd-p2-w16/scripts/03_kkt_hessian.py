#!/usr/bin/env python3
"""First-order KKT / stationarity and Hessian-spectrum diagnostics at the
d=6 polished lead and the Gc r=16 candidate (plus reference candidates).

Variables: Hermitian beta_i^u (m=11, 49 sites, r x r).
Objective: F(beta) = sum_{i != j} sum_{u,v} M_uv Tr((beta_i^u)^2 (beta_j^v)^2)
           = 2 sum_{i<j} sum_{u~v ordered} ||beta_i^u beta_j^v||_F^2.
Constraints: sum_u beta_i^u = rho (same for all i), Tr rho = 1, beta_i^u >= 0.

All results are numerical diagnostics; no exact witness / no <1e-12 claim.
"""
import os, sys, json, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common_struct as cs
from common_struct import clean

OUT = cs.OUT
LOG = []
M = cs.M
NV = cs.NV
MASK = cs.M

def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)

# ---------- objective, gradient, Hessian-vector product ----------
def S_of(b):
    """S[j,u] = sum_v M_uv (b[j,v])^2."""
    m, nv, r, _ = b.shape
    b2 = b @ b
    flat = b2.transpose(1, 0, 2, 3).reshape(nv, m * r * r)
    out = (M @ flat).reshape(nv, m, r, r).transpose(1, 0, 2, 3)
    return out, b2

def objective_grad(b):
    """Return F, C, G for Hermitian b shape (m,nv,r,r)."""
    m, nv, r, _ = b.shape
    S, b2 = S_of(b)
    C = S.sum(axis=0)[None, :, :, :] - S      # C_i^u = sum_{j!=i} S_j^u
    G = 2.0 * (C @ b + b @ C)
    F = float(np.einsum('iuab,iuba->', b2, C).real)
    return F, C, G

def hvp_from_C(b, C, db):
    """Hessian of F at b applied to Hermitian direction db."""
    m, nv, r, _ = b.shape
    db2 = db @ b + b @ db
    flat = db2.transpose(1, 0, 2, 3).reshape(nv, m * r * r)
    dS = (M @ flat).reshape(nv, m, r, r).transpose(1, 0, 2, 3)
    dC = dS.sum(axis=0)[None, :, :, :] - dS
    return 2.0 * (dC @ b + C @ db + db @ C + b @ dC)

def inner(A, B):
    """Real Frobenius inner product on arrays of Hermitian matrices."""
    return float(np.vdot(A, B).real)

def proj_affine(X):
    """Orthogonal projection onto tangent space T_aff of the equality
    constraints sum_u d_i^u = d_rho (same for all i), Tr d_rho=0."""
    m, nv, r, _ = X.shape
    B = X.mean(axis=1)                  # (m,r,r)
    S = B.sum(axis=0)                   # (r,r)
    trS = np.trace(S).real
    S0 = S - (trS / r) * np.eye(r, dtype=complex)
    return X - B[:, None, :, :] + (S0 / m)[None, None, :, :]

def real_encode(H):
    """Hermitian (...,r,r) -> real vector with Euclidean inner product equal
    to Tr(A B).  diag coords = real diag; offdiag coords = sqrt2*Re, sqrt2*Im."""
    H = np.asarray(H)
    r = H.shape[-1]
    out = [H[..., a, a].real for a in range(r)]
    for a in range(r):
        for b in range(a + 1, r):
            out.append(np.sqrt(2.0) * H[..., a, b].real)
    for a in range(r):
        for b in range(a + 1, r):
            out.append(np.sqrt(2.0) * H[..., a, b].imag)
    return np.stack(out, axis=-1)

def real_decode(v, shape_prefix, r):
    """Inverse of real_encode. v shape (..., r*r)."""
    v = np.asarray(v)
    prefix = v.shape[:-1]
    H = np.zeros(prefix + (r, r), dtype=np.complex128)
    idx = 0
    for a in range(r):
        H[..., a, a] = v[..., idx]; idx += 1
    for a in range(r):
        for b in range(a + 1, r):
            x = v[..., idx] / np.sqrt(2.0); idx += 1
            H[..., a, b] = x
            H[..., b, a] = x
    for a in range(r):
        for b in range(a + 1, r):
            x = v[..., idx] / np.sqrt(2.0); idx += 1
            H[..., a, b] += 1j * x
            H[..., b, a] -= 1j * x
    return H

def project_psd_tangent_metric(G, evals, evecs, kernel_tol):
    """Metric projection of G onto PSD tangent cone at each beta block
    (kernel = evals <= kernel_tol), in the eigenbasis of beta:
    replace K-K block by its positive part; keep other blocks."""
    m, nv, r, _ = G.shape
    out = np.empty_like(G)
    for i in range(m):
        for u in range(nv):
            idx = np.where(evals[i, u] <= kernel_tol)[0]
            if idx.size == 0:
                out[i, u] = G[i, u]
                continue
            U = evecs[i, u][:, idx]           # (r,k)
            Gp = U.conj().T @ G[i, u] @ U     # k x k
            Gp = 0.5 * (Gp + Gp.conj().T)
            w, V = np.linalg.eigh(Gp)
            wp = np.maximum(w, 0.0)
            pos = (V * wp[None, :]) @ V.conj().T
            # add positive-part KK block back in (original G already has Gp there)
            out[i, u] = G[i, u] + U @ (pos - Gp) @ U.conj().T
            out[i, u] = 0.5 * (out[i, u] + out[i, u].conj().T)
    return out

def solve_cg(apply_M, rhs, maxiter=400, tol=1e-13):
    """Conjugate gradient for Hermitian PSD operator in Frobenius inner product."""
    x = np.zeros_like(rhs)
    r = rhs - apply_M(x)
    p = r.copy()
    rs = inner(r, r)
    r0 = np.sqrt(max(rs, 0.0))
    if r0 == 0:
        return x, 0, 0.0
    for it in range(maxiter):
        Ap = apply_M(p)
        denom = inner(p, Ap)
        if abs(denom) < 1e-300:
            break
        alpha = rs / denom
        x = x + alpha * p
        r = r - alpha * Ap
        rs_new = inner(r, r)
        if np.sqrt(max(rs_new, 0.0)) <= tol * r0:
            return x, it + 1, float(np.sqrt(max(rs_new, 0.0)) / r0)
        beta = rs_new / rs
        p = r + beta * p
        rs = rs_new
    return x, maxiter, float(np.sqrt(max(rs, 0.0)) / r0)

def kkt_analysis(b, evals, evecs, kernel_rule):
    """Solve for best equality multiplier Lambda_i and test the conic KKT
    conditions  G_i^u - Lambda_i = Z_i^u >= 0, Z_i^u beta_i^u = 0,
    sum_i Lambda_i = scalar I.
    kernel_rule: ('abs', tol) or ('none', 0)."""
    m, nv, r, _ = b.shape
    F, C, G = objective_grad(b)
    # kernel projections P_K^u
    if kernel_rule[0] == 'none':
        Pker = np.zeros((nv, r, r), dtype=complex)
        dims = np.zeros(nv, dtype=int)
    else:
        tol = kernel_rule[1]
        Pker = np.zeros((nv, r, r), dtype=complex)
        dims = np.zeros(nv, dtype=int)
        for u in range(nv):
            idx = np.where(evals[0, u] <= tol * max(1.0, float(evals[0, u].max())))[0]
            # use same index rule per block below; here store masked later
            # (we instead build per (i,u) in loop below)
            Pker[u] = 0
        Pker = None
    Gnorm = np.sqrt(inner(G, G))
    # Build per-block kernel selection
    Kmask = np.zeros((m, nv, r), dtype=bool)
    if kernel_rule[0] != 'none':
        tol = kernel_rule[1]
        rel = kernel_rule[0] == 'rel'
        for i in range(m):
            for u in range(nv):
                ref = float(evals[i, u].max()) if rel else 1.0
                Kmask[i, u] = evals[i, u] <= tol * max(ref, 1e-300)
    # For each message i solve least squares for Lambda_i:
    # T_u(Lambda) = T_u(G_i^u), T_u(X)=X-P_K X P_K (removes K-K block).
    # Normal equations: M(Lambda) = sum_u T_u(Lambda) = rhs = sum_u T_u(G_i^u).
    Lam = np.zeros((m, r, r), dtype=complex)
    cg_info = []
    for i in range(m):
        UK = []
        for u in range(nv):
            idx = np.where(Kmask[i, u])[0]
            UK.append(evecs[i, u][:, idx] if idx.size else None)
        def T_u(X, u):
            U = UK[u]
            if U is None:
                return X
            return X - U @ (U.conj().T @ X @ U) @ U.conj().T
        rhs = np.zeros((r, r), dtype=complex)
        for u in range(nv):
            rhs += T_u(G[i, u], u)
        def apply_M(X):
            out = np.zeros((r, r), dtype=complex)
            for u in range(nv):
                out += T_u(X, u)
            return out
        Li, iters, relres = solve_cg(apply_M, rhs)
        Li = 0.5 * (Li + Li.conj().T)
        Lam[i] = Li
        cg_info.append({"iterations": int(iters), "relative_residual": float(relres)})
    # conic residuals
    forb2 = 0.0; neg2 = 0.0; z_total2 = 0.0
    kk_min_eig = 1e9; kk_max_neg = 0.0; n_nonzero_kernel_blocks = 0
    for i in range(m):
        for u in range(nv):
            Z = G[i, u] - Lam[i]
            Z = 0.5 * (Z + Z.conj().T)
            z_total2 += inner(Z, Z)
            idx = np.where(Kmask[i, u])[0]
            if idx.size == 0:
                forb2 += inner(Z, Z)
                continue
            n_nonzero_kernel_blocks += 1
            U = evecs[i, u][:, idx]
            ZKK = U.conj().T @ Z @ U
            ZKK = 0.5 * (ZKK + ZKK.conj().T)
            w, V = np.linalg.eigh(ZKK)
            kk_min_eig = min(kk_min_eig, float(w.min()))
            kk_max_neg = max(kk_max_neg, float(np.sqrt(np.sum(np.maximum(-w, 0.0) ** 2))))
            neg2 += float(np.sum(np.maximum(-w, 0.0) ** 2))
            # forbidden part = Z - P_K Z P_K
            forb = Z - U @ ZKK @ U.conj().T
            forb2 += inner(forb, forb)
    # sum Lambda_i should be scalar I
    Lsum = Lam.sum(axis=0)
    Lsum0 = Lsum - (np.trace(Lsum).real / r) * np.eye(r, dtype=complex)
    Lsum_scalar_err = float(np.sqrt(inner(Lsum0, Lsum0)))
    Lsum_norm = float(np.sqrt(inner(Lsum, Lsum)))
    # projected gradient metrics
    Gaff = proj_affine(G)
    norm_Gaff = float(np.sqrt(inner(Gaff, Gaff)))
    # PSD-tangent metric: for a fixed representative kernel rule use Kmask;
    # clip only negative K-K parts of Gaff (and re-project affine once).
    Gclip = np.empty_like(Gaff)
    for i in range(m):
        for u in range(nv):
            idx = np.where(Kmask[i, u])[0]
            if idx.size == 0:
                Gclip[i, u] = Gaff[i, u]; continue
            U = evecs[i, u][:, idx]
            Gp = U.conj().T @ Gaff[i, u] @ U
            Gp = 0.5 * (Gp + Gp.conj().T)
            w, V = np.linalg.eigh(Gp)
            wp = np.minimum(w, 0.0)  # remove normal-cone (negative in our sign?) part
            Gclip[i, u] = Gaff[i, u] - U @ ((V * wp[None, :]) @ V.conj().T) @ U.conj().T
            Gclip[i, u] = 0.5 * (Gclip[i, u] + Gclip[i, u].conj().T)
    Gclip = proj_affine(Gclip)
    norm_Gclip = float(np.sqrt(inner(Gclip, Gclip)))
    return {
        "F_objective": F,
        "gradient_fro_norm": Gnorm,
        "affine_projected_gradient_norm": norm_Gaff,
        "affine_projected_gradient_ratio": norm_Gaff / Gnorm if Gnorm > 0 else 0.0,
        "psd_metric_projected_gradient_norm": norm_Gclip,
        "psd_metric_projected_gradient_ratio": norm_Gclip / Gnorm if Gnorm > 0 else 0.0,
        "kernel_count_blocks": int(Kmask.any(axis=2).sum()),
        "kernel_dim_histogram": {str(int(k)): int(np.sum(Kmask.sum(axis=2) == k)) for k in sorted(set(Kmask.sum(axis=2).ravel().tolist()))},
        "conic_KKT": {
            "Z_equals_G_minus_Lambda_fro_norm": float(np.sqrt(max(z_total2, 0.0))),
            "forbidden_block_residual_fro_norm": float(np.sqrt(max(forb2, 0.0))),
            "forbidden_block_residual_relative_to_G": float(np.sqrt(max(forb2, 0.0)) / max(Gnorm, 1e-300)),
            "KK_block_min_eigenvalue": float(kk_min_eig) if n_nonzero_kernel_blocks else None,
            "KK_block_negative_part_fro_norm": float(kk_max_neg),
            "sum_Lambda_traceless_fro_norm": Lsum_scalar_err,
            "sum_Lambda_fro_norm": Lsum_norm,
            "sum_Lambda_traceless_relative": Lsum_scalar_err / max(Lsum_norm, 1e-300),
            "cg": cg_info,
        },
    }

def hessian_analysis(b, evals, evecs, kernel_rule, n_random=24, lanczos_steps=30, seed=20261221):
    """Hessian quadratic form on affine tangent space (and a PSD-linearised
    random-direction control).  Also runs a short full-reorthogonalised Lanczos
    on the affine-tangent projected Hessian."""
    m, nv, r, _ = b.shape
    F, C, G = objective_grad(b)
    rng = np.random.default_rng(seed)
    # time one HVP
    def make_blocks_from_real(v):
        return real_decode(np.reshape(v, (m * nv, r * r)), (m * nv,), r).reshape(m, nv, r, r)
    def to_real(H):
        return real_encode(H.reshape(m * nv, r, r)).reshape(-1)
    D = m * nv * r * r
    def Haff_real(v):
        H = make_blocks_from_real(v)
        H = proj_affine(H)
        out = hvp_from_C(b, C, H)
        out = proj_affine(out)
        return to_real(out)
    # validation HVP against finite differences on a random Hermitian direction
    rb = rng.standard_normal((m, nv, r, r)) + 1j * rng.standard_normal((m, nv, r, r))
    rb = 0.5 * (rb + np.swapaxes(rb.conj(), -1, -2))
    rb = proj_affine(rb)
    eps = 1e-6
    Fp, _, Gp = objective_grad(b + eps * rb)
    Fm, _, Gm = objective_grad(b - eps * rb)
    fd_grad = (Fp - Fm) / (2 * eps)
    an_grad = inner(G, rb)
    Hr = hvp_from_C(b, C, rb)
    fd_grad2 = (Fp - 2 * F + Fm) / (eps ** 2)
    an_quad = inner(rb, Hr)
    # check analytic derivative of gradient along rb
    Gfd = (Gp - Gm) / (2 * eps)
    hvp_err = float(np.sqrt(inner(Gfd - Hr, Gfd - Hr)) / max(np.sqrt(inner(Gfd, Gfd)), 1e-300))
    # second directional derivative at b + eps rb vs b - eps rb to validate Hessian
    Fpp, _, _ = objective_grad(b + eps * rb)
    Fpm, _, _ = objective_grad(b - eps * rb)
    Fpp2, _, _ = objective_grad(b + 2 * eps * rb)
    Fmm2, _, _ = objective_grad(b - 2 * eps * rb)
    # 4th-order central second derivative? use HVP at b+-eps rb
    _, Cplus, _ = objective_grad(b + eps * rb)
    _, Cminus, _ = objective_grad(b - eps * rb)
    # HVP consistency of b+C vs finite diff already enough
    ray = []
    for k in range(n_random):
        z = rng.standard_normal(D)
        H = make_blocks_from_real(z)
        H = proj_affine(H)
        nrm = np.sqrt(inner(H, H))
        if nrm == 0:
            continue
        H = H / nrm
        # ensure still tangent (linear space; scaling ok)
        out = hvp_from_C(b, C, H)
        out = proj_affine(out)
        q = inner(H, out)
        # affine constraint violation norms
        ray.append(float(q))
    ray = np.array(ray)
    # PSD-linearised directions: project random affine tangent dir to have
    # zero K-K block on every singular block (alternating projection 8 sweeps)
    Kmask = np.zeros((m, nv, r), dtype=bool)
    if kernel_rule[0] != 'none':
        tol = kernel_rule[1]; rel = kernel_rule[0] == 'rel'
        for i in range(m):
            for u in range(nv):
                ref = float(evals[i, u].max()) if rel else 1.0
                Kmask[i, u] = evals[i, u] <= tol * max(ref, 1e-300)
    def proj_zero_KK(X):
        out = X.copy()
        for i in range(m):
            for u in range(nv):
                idx = np.where(Kmask[i, u])[0]
                if idx.size == 0:
                    continue
                U = evecs[i, u][:, idx]
                out[i, u] = X[i, u] - U @ (U.conj().T @ X[i, u] @ U) @ U.conj().T
                out[i, u] = 0.5 * (out[i, u] + out[i, u].conj().T)
        return out
    ray_lin = []
    for k in range(n_random):
        z = rng.standard_normal(D)
        H = make_blocks_from_real(z)
        for _ in range(12):
            H = proj_affine(H)
            H = proj_zero_KK(H)
        H = proj_affine(H); H = proj_zero_KK(H); H = proj_affine(H)
        nrm = np.sqrt(inner(H, H))
        if nrm < 1e-8:
            continue
        H = H / nrm
        out = hvp_from_C(b, C, H)
        out = proj_affine(out); out = proj_zero_KK(out); out = proj_affine(out)
        ray_lin.append(float(inner(H, out)))
    ray_lin = np.array(ray_lin)
    # short Lanczos on affine-tangent projected Hessian, full reorthogonalisation
    # start from random real vector
    v0 = rng.standard_normal(D)
    # make v0 tangent
    H0 = proj_affine(make_blocks_from_real(v0)); v0 = to_real(H0)
    v0 /= np.linalg.norm(v0)
    alphas = []; betas = []; V = [v0]
    w = Haff_real(v0)
    a0 = float(np.dot(v0, w)); alphas.append(a0)
    w = w - a0 * v0
    # full reorth
    for _ in range(lanczos_steps):
        for vv in V:
            w -= np.dot(vv, w) * vv
        bnorm = float(np.linalg.norm(w))
        if bnorm < 1e-10:
            break
        betas.append(bnorm)
        vnew = w / bnorm
        V.append(vnew)
        w = Haff_real(vnew)
        for vv in V:
            w -= np.dot(vv, w) * vv
        anew = float(np.dot(vnew, w))
        alphas.append(anew)
        w = w - anew * vnew
        for vv in V:
            w -= np.dot(vv, w) * vv
    kdim = len(alphas)
    # tridiagonal eig
    T = np.diag(alphas) + np.diag(betas, 1) + np.diag(betas, -1) if kdim > 0 else np.zeros((1, 1))
    tev = np.linalg.eigvalsh(T) if kdim else np.array([np.nan])
    return {
        "F_objective": F,
        "dimension_total_real_dof": int(D),
        "hvp_validation": {
            "directional_first_derivative_analytic": float(an_grad),
            "directional_first_derivative_fd": float(fd_grad),
            "first_derivative_rel_error": float(abs(an_grad - fd_grad) / max(abs(an_grad), 1e-300)),
            "directional_second_derivative_hessian_quad": float(an_quad),
            "directional_second_derivative_fd": float(fd_grad2),
            "second_derivative_rel_error": float(abs(an_quad - fd_grad2) / max(abs(an_quad), 1e-300)),
            "gradient_hvp_vs_fd_rel_error": hvp_err,
        },
        "affine_tangent_random_rayleigh": {
            "n": int(len(ray)),
            "min": float(ray.min()), "max": float(ray.max()),
            "median": float(np.median(ray)), "mean": float(ray.mean()),
            "count_negative": int(np.sum(ray < 0)),
        },
        "psd_linearised_tangent_random_rayleigh": {
            "n": int(len(ray_lin)),
            "min": float(ray_lin.min()) if len(ray_lin) else None,
            "max": float(ray_lin.max()) if len(ray_lin) else None,
            "median": float(np.median(ray_lin)) if len(ray_lin) else None,
            "count_negative": int(np.sum(ray_lin < 0)) if len(ray_lin) else 0,
        },
        "lanczos_affine_tangent": {
            "steps": int(kdim),
            "ritz_min_eigenvalue": float(tev.min()) if kdim else None,
            "ritz_max_eigenvalue": float(tev.max()) if kdim else None,
            "ritz_spectrum": [float(x) for x in tev],
            "alphas": [float(x) for x in alphas],
            "betas": [float(x) for x in betas],
        },
    }

def analyze_candidate(name, lanczos_steps=30, n_random=20):
    rho, betas, rel, grp = cs.load_cand(name)
    b = cs.herm(betas)
    m, nv, r, _ = b.shape
    t0 = time.time()
    evals, evecs = np.linalg.eigh(b)
    ver = cs.c7sq.verify_ensemble(rho, betas)
    rec = {"name": name, "r": r, "source_relpath": rel,
           "residual_metric": ver["residual_metric"],
           "sum_residual": ver["sum_residual"], "min_eig_beta": ver["min_eig_beta"]}
    # determine natural kernel rule from min positive / zero eigenvalues
    n_zero_abs = int(np.sum(np.abs(evals) < 1e-12))
    rec["count_abs_eig_below_1e-12"] = n_zero_abs
    rules = []
    if n_zero_abs > 0:
        rules.append(("abs", 1e-10))
        rules.append(("abs", 1e-6))
    rules.append(("none", 0.0))
    rec["kkt"] = {}
    for rule in rules:
        rn = "none" if rule[0] == "none" else "%s_%g" % (rule[0], rule[1])
        P("  KKT rule", rn, "...")
        rec["kkt"][rn] = kkt_analysis(b, evals, evecs, rule)
        k = rec["kkt"][rn]
        P("    |G|=%.3e |P_aff G|=%.3e (ratio %.3e) |P_psd G|=%.3e (ratio %.3e)" % (
            k["gradient_fro_norm"], k["affine_projected_gradient_norm"], k["affine_projected_gradient_ratio"],
            k["psd_metric_projected_gradient_norm"], k["psd_metric_projected_gradient_ratio"]))
        P("    conic: forbidden_rel=%.3e KK_min=%.3e sumLam_traceless_rel=%.3e cg_iters_max=%d" % (
            k["conic_KKT"]["forbidden_block_residual_relative_to_G"],
            k["conic_KKT"]["KK_block_min_eigenvalue"] if k["conic_KKT"]["KK_block_min_eigenvalue"] is not None else 0.0,
            k["conic_KKT"]["sum_Lambda_traceless_relative"],
            max(c["iterations"] for c in k["conic_KKT"]["cg"])))
        with open(os.path.join(OUT, "kkt_hessian_partial_%s.json" % name), "w") as f:
            json.dump(clean(rec), f, indent=1)
    # Hessian on affine tangent uses representative kernel rule (fine for all)
    rep_rule = rules[0]
    P("  Hessian analysis rule", rep_rule, "lanczos_steps", lanczos_steps, "...")
    rec["hessian"] = hessian_analysis(b, evals, evecs, rep_rule, n_random=n_random, lanczos_steps=lanczos_steps)
    hs = rec["hessian"]
    P("    hvp rel err=%.2e second-deriv rel err=%.2e" % (
        hs["hvp_validation"]["gradient_hvp_vs_fd_rel_error"],
        hs["hvp_validation"]["second_derivative_rel_error"]))
    P("    affine tangent Rayleigh min=%.3e max=%.3e neg=%d/%d" % (
        hs["affine_tangent_random_rayleigh"]["min"], hs["affine_tangent_random_rayleigh"]["max"],
        hs["affine_tangent_random_rayleigh"]["count_negative"], hs["affine_tangent_random_rayleigh"]["n"]))
    P("    psd-linearised Rayleigh min=%s max=%s neg=%d" % (
        hs["psd_linearised_tangent_random_rayleigh"]["min"],
        hs["psd_linearised_tangent_random_rayleigh"]["max"],
        hs["psd_linearised_tangent_random_rayleigh"]["count_negative"]))
    if hs["lanczos_affine_tangent"]["steps"]:
        P("    Lanczos(%d) Ritz min=%.3e max=%.3e" % (
            hs["lanczos_affine_tangent"]["steps"],
            hs["lanczos_affine_tangent"]["ritz_min_eigenvalue"],
            hs["lanczos_affine_tangent"]["ritz_max_eigenvalue"]))
    rec["elapsed_sec"] = round(time.time() - t0, 2)
    return rec

def main():
    names = os.environ.get("CANDS", "lead_gc_r16,w06_polished_d6").split(",")
    steps = int(os.environ.get("LANCZOS_STEPS", "25"))
    nrand = int(os.environ.get("N_RANDOM", "16"))
    outpath = os.path.join(OUT, os.environ.get("OUTJSON", "kkt_hessian.json"))
    out = {"script": "03_kkt_hessian.py", "agent": "qd-p2-w16",
           "status": "numerical_KKT_Hessian_diagnostics_not_code", "candidates": {}}
    if os.path.exists(outpath):
        try:
            with open(outpath) as f:
                prev = json.load(f)
            if isinstance(prev, dict) and prev.get("script") == "03_kkt_hessian.py":
                out["candidates"] = prev.get("candidates", {})
        except Exception:
            pass
    for name in names:
        P("=== KKT/Hessian", name, "===")
        rec = analyze_candidate(name, lanczos_steps=steps, n_random=nrand)
        out["candidates"][name] = rec
        with open(outpath, "w") as f:
            json.dump(clean(out), f, indent=1)
    with open(os.path.join(OUT, "kkt_hessian.log"), "w") as f:
        f.write("\n".join(LOG) + "\n")
    P("wrote", outpath)

if __name__ == "__main__":
    main()
