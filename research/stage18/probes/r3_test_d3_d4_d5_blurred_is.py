r"""
Stage 18 Round 3: Exact Blurred-Independent-Set Probe on Certified I_33 (d=3),
I_108 (d=4), and I_367 (d=5) from ShannonC7/SmallPowers.lean (RO) for the
4-Level Hierarchy: sigma_d(alpha_*) <= Q_*^(1/2d) <= T_{beta_7}^(1/2d) <= theta/alpha^{1/d}.
"""
import re
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta) / 2.0
kappa = astar / u1 - 1.0

def parse_trie_from_lean(lean_text, def_name):
    # Extract definition block starting at `def <def_name>` until blank line or next `def`/`theorem`/`/--`
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    assert m, f"Could not find {def_name}"
    body = m.group(1)
    # Tokenize into '(', ')', '.node', '.empty', '.leaf'
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", body)
    pos = 0
    def parse_expr():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            val = parse_expr()
            assert tokens[pos] == ")", f"Expected ), got {tokens[pos]} at {pos}"
            pos += 1
            return val
        elif tok == ".empty":
            pos += 1
            return None
        elif tok == ".leaf":
            pos += 1
            return "LEAF"
        elif tok == ".node":
            pos += 1
            children = [parse_expr() for _ in range(7)]
            return children
        else:
            raise ValueError(f"Unexpected token {tok}")
    tree = parse_expr()
    pts = []
    def dfs(node, prefix):
        if node is None:
            return
        if node == "LEAF":
            pts.append(prefix)
            return
        for digit, ch in enumerate(node):
            dfs(ch, prefix + (digit,))
    dfs(tree, ())
    return pts

with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as fh:
    lean_txt = fh.read()

I3 = parse_trie_from_lean(lean_txt, "c7Pow3Trie")
I4 = parse_trie_from_lean(lean_txt, "c7Pow4Trie")
# Check how 367 is stored: ps367Slice0..6!
I5 = []
for s in range(7):
    sub = parse_trie_from_lean(lean_txt, f"ps367Slice{s}")
    for pt in sub:
        I5.append((s,) + pt)

def verify_is(pts, d):
    arr = np.array(pts, dtype=int)
    assert arr.shape[1] == d
    # Pairwise check: diff in {-1,0,1}^d only on diagonal
    diffs = np.abs(arr[:, None, :] - arr[None, :, :])
    diffs = np.minimum(diffs, 7 - diffs)
    adj = np.all(diffs <= 1, axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj), "NOT an independent set!"
    return arr

A3 = verify_is(I3, 3)
A4 = verify_is(I4, 4)
A5 = verify_is(I5, 5)
print(f"Verified exact certified witnesses: |I3|={len(A3)}, |I4|={len(A4)}, |I5|={len(A5)} (0 edges each)!\n")

def apply_L(f, alpha, d):
    arr = f.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()

def eval_Qstar(f, alpha, d):
    Lf = apply_L(f, alpha, d)
    return float(np.sum(f * Lf * Lf))

def eval_Tbeta_and_grad(f, d):
    arr = f.reshape((7,) * d)
    val = 0.0
    grad = np.zeros_like(arr)
    def rec(ax, cur, coeff, axes_used):
        nonlocal val, grad
        if ax == d:
            val += coeff * float(np.sum(cur ** 3))
            g = (3.0 * coeff) * (cur ** 2)
            for a in reversed(axes_used):
                g = g + np.roll(g, 1, axis=a)
            grad += g
            return
        rec(ax + 1, cur, coeff * (1.0 - beta), axes_used)
        rec(ax + 1, cur + np.roll(cur, -1, axis=ax), coeff * (beta / 2.0), axes_used + (ax,))
    rec(0, arr, 1.0, ())
    return val, grad.ravel()

def indicator_from_pts(arr, d):
    f = np.zeros((7,) * d, dtype=float)
    f[tuple(arr.T)] = 1.0
    return f.ravel()

def min_quad_from_inits(d, inits, maxiter=400):
    N = 7 ** d
    best_v, best_p = 1e99, None
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-12: return 1e10, -np.ones_like(x)
        p = x / s
        La = apply_L(p, astar, d)
        val = (th ** d) * float(np.dot(p, La))
        gp = (th ** d) * 2.0 * La
        return val, (gp - float(np.dot(gp, p))) / s
    for x0 in inits:
        res = minimize(obj, x0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                       options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        if res.fun < best_v:
            best_v = res.fun
            best_p = res.x / np.sum(res.x)
    return best_v, best_p

def polish_Pplus_quad(d, p0, maxiter=400):
    f = p0 * (th ** d)
    for lam in [50.0, 2e3, 1e5, 5e6]:
        def obj(x):
            L1x = apply_L(x, u1, d)
            diff = L1x - 1.0
            La = apply_L(x, astar, d)
            val = float(np.dot(x, La)) / (th ** d) + lam * float(np.dot(diff, diff))
            g = (2.0 * La) / (th ** d) + 2.0 * lam * apply_L(diff, u1, d)
            return val, g
        res = minimize(obj, f, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * (7 ** d),
                       options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        f = res.x
    err = float(np.max(np.abs(apply_L(f, u1, d) - 1.0)))
    sig = float(np.dot(f, apply_L(f, astar, d))) / (th ** d)
    Qval = eval_Qstar(f, astar, d) / (th ** d)
    return sig, Qval, err, f

rng = np.random.default_rng(2026)

for d, A, maxit in [(3, A3, 500), (4, A4, 400), (5, A5, 300)]:
    N = 7 ** d
    ind = indicator_from_pts(A, d)
    # Build blurred IS initializations: ind + c * (L_1 ind) + eps * uniform!
    blur1 = apply_L(ind, 0.3, d)
    blur2 = apply_L(ind, 0.6, d)
    inits = [
        ind + 0.05,
        ind + 0.25,
        blur1 + 0.02,
        blur2 + 0.01,
        ind + 0.1 * rng.random(N),
        blur1 * (0.7 + 0.6 * rng.random(N)) + 1e-3,
    ]
    inits = [z / np.sum(z) for z in inits]
    v, p = min_quad_from_inits(d, inits, maxiter=maxit)
    f = p * (th ** d)
    Qv = eval_Qstar(f, astar, d) / (th ** d)
    eta = (th ** d) * float(np.dot(p, apply_L(p, u1, d)))
    rho = float(np.sum(f ** 2)) / (th ** d)
    print(f"=== d={d} (seeded from certified I_{len(A)}) ===")
    print(f"  UNR: sigma_d^(1/d)={v**(1/d):.10f} (UB={th/(v**(1/d)):.8f}) | Q*^(1/d)={Qv**(1/d):.10f} (Q*^(1/2d)={Qv**(1/(2*d)):.10f})")
    print(f"       eta_Lov={eta:.8f} | rho+^(1/d)={rho**(1/d):.6f} | nnz={np.sum(f>1e-4)}/{N}")
    if d <= 4:
        sig_p, Q_p, err_p, fp = polish_Pplus_quad(d, p, maxiter=350)
        print(f"  P_+: sigma_P+^(1/d)={sig_p**(1/d):.10f} | Q*_P+^(1/d)={Q_p**(1/d):.10f} | err={err_p:.2e}")
    if d <= 4:
        # Also test unrestricted T_beta starting from p and from ind + 0.05!
        def obj_T(x):
            s = float(np.sum(x))
            if s <= 1e-12: return 1e10, -np.ones_like(x)
            q = x / s
            tv, tg = eval_Tbeta_and_grad(q, d)
            tv *= (th ** (2 * d)); tg *= (th ** (2 * d))
            return tv, (tg - float(np.dot(tg, q))) / s
        best_T = 1e99
        for z0 in [p, (ind + 0.05) / np.sum(ind + 0.05), blur1 / np.sum(blur1)]:
            resT = minimize(obj_T, z0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                            options={"maxiter": 250, "ftol": 1e-14, "gtol": 1e-11})
            if resT.fun < best_T:
                best_T = resT.fun
        print(f"  UNR T_beta: T^(1/2d)={best_T**(1/(2*d)):.10f} (UB={th/(best_T**(1/(2*d))):.8f}) [raw I_{len(A)}: {(th**d/len(A))**(1/d):.8f}]")

print(f"\nDone in {time.time() - t0:.2f}s")
