"""
Stage 20 Cycle 1 - Wedge D (Track D2 Deep Strike: Experiments D2.4 & D2.5):
1. Experiment D2.4: Continuous [0, 7)^d Torus Relaxation & Cube-Absorption on Certified Records!
   Lift Lean-certified independent sets (d=3: 33, d=4: 108, d=5: 367, d=6: 1,109 from Pow6Lower.lean)
   into the continuous torus [0, 7)^d, inject +1..+5 extra unit cubes into the deepest continuous
   void pockets, and run smooth L_inf-overlap energy minimization (Adam + continuous sheared shifts)
   to test whether continuous phase slack escapes discrete single-vertex jamming (Wall 4 / Wall 32C)
   and absorbs extra cubes!
   (By ContinuousTorusAndCatalytic.lean, ANY zero-overlap continuous packing of size M in [0, 7)^d
   maps via coordinatewise floor() to a certified IS of C_7^d of size M!)
2. Experiment D2.5: True Non-Lattice Lagarias-Shor Piecewise-Linear Sheared Packings on [0, 7)^d
   (d=4, 5, 6) breaking Hajos's twin-column lock via symmetric nonlinear shifts on ALL axes + exact MIS!
"""
import re
import math
import time
import numpy as np
from ortools.sat.python import cp_model

def parse_trie7_expr(text, start_idx=0):
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', text[start_idx:])
    pos = [0]
    def parse():
        tok = tokens[pos[0]]
        if tok == '(':
            pos[0] += 1; res = parse(); pos[0] += 1; return res
        elif tok == '.empty':
            pos[0] += 1; return None
        elif tok == '.leaf':
            pos[0] += 1; return 'LEAF'
        elif tok == '.node':
            pos[0] += 1; return [parse() for _ in range(7)]
        raise ValueError(tok)
    return parse()

def trie_to_points(node, prefix=()):
    if node is None: return []
    if node == 'LEAF': return [prefix]
    pts = []
    for i, ch in enumerate(node):
        if ch is not None: pts.extend(trie_to_points(ch, prefix + (i,)))
    return pts

def load_certified_sets():
    sets = {}
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        src = f.read()
    # Find d=3 (33) and d=4 (108) Trie7 definitions
    for m in re.finditer(r'def\s+(\w+)\s*:\s*Trie7\s+(\d+)\s*:=\s*(.*?)(?=\n\n|\nprivate|\ntheorem|\ndef)', src, re.S):
        name, d_str, body = m.group(1), m.group(2), m.group(3)
        d = int(d_str)
        if d in (3, 4) and d not in sets:
            pts = trie_to_points(parse_trie7_expr(body))
            if (d == 3 and len(pts) == 33) or (d == 4 and len(pts) == 108):
                sets[d] = np.array(pts, dtype=np.float64)
    # d=5 (367)
    pts5 = []
    for s in range(7):
        ms = re.search(rf'def\s+ps367Slice{s}\s*:\s*Trie7\s+4\s*:=\s*(.*?)(?=\n\n|\ntheorem|\nprivate|\ndef)', src, re.S)
        if ms:
            pts5.extend([(s,) + p for p in trie_to_points(parse_trie7_expr(ms.group(1)))])
    if len(pts5) == 367:
        sets[5] = np.array(pts5, dtype=np.float64)
    # d=6 (1109) from Pow6Lower.lean
    with open("/home/callard/shannon/ShannonC7/Pow6Lower.lean", "r") as f:
        src6 = f.read()
    pts6 = []
    for s in range(7):
        ms = re.search(rf'def\s+d6_1109_Slice{s}\s*:\s*Trie7\s+5\s*:=\s*(.*?)(?=\n\n|\ntheorem|\nprivate|\ndef)', src6, re.S)
        if ms:
            pts6.extend([(s,) + p for p in trie_to_points(parse_trie7_expr(ms.group(1)))])
    if len(pts6) == 1109:
        sets[6] = np.array(pts6, dtype=np.float64)
    return sets

def torus7_signed_diff(X, Y):
    """Signed shortest difference (X - Y) in [-3.5, 3.5)."""
    diff = (X - Y + 3.5) % 7.0 - 3.5
    return diff

def max_overlap_and_count(X):
    """Exact max overlap max_{i<j} min_k (2 - |dx_k|_T) and count of conflicting pairs."""
    M, d = X.shape
    max_ov = 0.0
    n_conf = 0
    for i in range(M - 1):
        diff = np.abs(X[i+1:] - X[i])
        td = np.minimum(diff, 7.0 - diff)
        ov = np.min(2.0 - td, axis=1)  # > 0 iff ALL coords have td < 2!
        pos = ov[ov > 1e-12]
        if pos.size > 0:
            n_conf += int(pos.size)
            mv = float(np.max(pos))
            if mv > max_ov: max_ov = mv
    return max_ov, n_conf

def continuous_overlap_relax(X_init, steps=400, lr=0.04, seed=42):
    """
    Smoothly relax X in [0, 7)^d to minimize exact continuous cube overlap energy:
      E(X) = sum_{i<j} [ prod_k max(0, 2 - |x_{ik} - x_{jk}|_T) ]^2
    Note: E(X) == 0  <==>  X is a 100% ZERO-CONFLICT open-2 packing in [0, 7)^d!
    Uses Adam with exact analytical gradient of E(X)!
    """
    X = X_init.copy() % 7.0
    M, d = X.shape
    m_adam = np.zeros_like(X)
    v_adam = np.zeros_like(X)
    beta1, beta2, eps = 0.85, 0.99, 1e-8
    best_E = 1e30
    best_X = X.copy()
    best_conf = 999999

    for t in range(1, steps + 1):
        grad = np.zeros_like(X)
        E_tot = 0.0
        n_conf = 0
        # Fast pairwise active-conflict loop
        for i in range(M - 1):
            sd = torus7_signed_diff(X[i], X[i+1:])  # shape (M-1-i, d), X[i] - X[j]
            ad = np.abs(sd)
            ov = 2.0 - ad  # shape (M-1-i, d)
            active = np.all(ov > 0.0, axis=1)
            if not np.any(active):
                continue
            js = np.nonzero(active)[0]
            n_conf += int(js.size)
            ov_a = ov[js]       # > 0, shape (K, d)
            sd_a = sd[js]
            vol = np.prod(ov_a, axis=1)  # intersection volume of two 2-cubes! shape (K,)
            E_tot += float(np.sum(vol * vol))
            # d(vol^2) / d(x_{ik}) = 2 * vol * (vol / ov_{ak}) * (-sign(sd_{ak}))
            sgn = np.where(sd_a >= 0.0, 1.0, -1.0)
            g_pair = -2.0 * (vol[:, None] ** 2) / (ov_a + 1e-12) * sgn  # shape (K, d)
            grad[i] += np.sum(g_pair, axis=0)
            grad[i + 1 + js] -= g_pair

        if E_tot < best_E:
            best_E = E_tot
            best_X = X.copy()
            best_conf = n_conf
        if n_conf == 0:
            return best_X, 0.0, 0, t

        # Adam update
        lr_t = lr * (0.1 ** (t / steps))
        m_adam = beta1 * m_adam + (1.0 - beta1) * grad
        v_adam = beta2 * v_adam + (1.0 - beta2) * (grad * grad)
        m_hat = m_adam / (1.0 - beta1 ** t)
        v_hat = v_adam / (1.0 - beta2 ** t)
        X = (X - lr_t * m_hat / (np.sqrt(v_hat) + eps)) % 7.0

    return best_X, best_E, best_conf, steps

def find_deepest_void_points(X, n_add, rng, n_probe=4000):
    """Find `n_add` points in [0, 7)^d with smallest initial overlap energy against X."""
    M, d = X.shape
    cands = rng.uniform(0.0, 7.0, size=(n_probe, d))
    scores = np.zeros(n_probe)
    for idx in range(n_probe):
        diff = np.abs(X - cands[idx])
        td = np.minimum(diff, 7.0 - diff)
        ov = np.maximum(0.0, 2.0 - td)
        vol = np.prod(ov, axis=1)
        scores[idx] = float(np.sum(vol * vol))
    order = np.argsort(scores)
    return cands[order[:n_add]], scores[order[:n_add]]

def exp_d2_4_continuous_absorption():
    print("=== EXPERIMENT D2.4: Continuous [0, 7)^d Torus Relaxation & Cube-Absorption on Certified Records ===", flush=True)
    sets = load_certified_sets()
    rng = np.random.default_rng(2026)
    for d in sorted(sets.keys()):
        X0 = sets[d]
        M0 = len(X0)
        ov0, nc0 = max_overlap_and_count(X0)
        print(f"\n  [d={d}] Certified base |I|={M0} (initial overlaps={nc0}, rate={M0**(1/d):.6f}):", flush=True)
        # First check: inject +1 extra cube (for d=3,4,5,6) and run continuous relaxation!
        # Also test cold continuous packing at M0 and M0+1 for d=3, 4!
        n_trials = 6 if d <= 5 else 3
        steps = 400 if d <= 5 else 220
        best_res = (1e30, 999999, 999.0)
        t0 = time.time()
        for tr in range(n_trials):
            # Small random jitter inside [0, 0.25) breaks integer lattice symmetry while staying conflict-free!
            X_jit = (X0 + rng.uniform(0.0, 0.2, size=X0.shape)) % 7.0
            extra, init_sc = find_deepest_void_points(X_jit, 1, rng, n_probe=2500 if d <= 5 else 1500)
            X_start = np.vstack([X_jit, extra])
            X_end, E_end, nc_end, it_end = continuous_overlap_relax(X_start, steps=steps, lr=0.06, seed=tr)
            mov, nce = max_overlap_and_count(X_end)
            if E_end < best_res[0]:
                best_res = (E_end, nce, mov)
            if nce == 0:
                print(f"    *** BREAKTHROUGH! d={d} ABSORBED +1 CUBE -> M={M0+1} AT 0 OVERLAPS (iter={it_end})! ***", flush=True)
                break
        print(f"    Warm +1 absorption (M={M0+1}, {n_trials} trials, {time.time()-t0:.1f}s): min_E={best_res[0]:.6f}, min_conf_pairs={best_res[1]}, max_ov={best_res[2]:.5f}", flush=True)

        # Also test COLD continuous torus packing at M = M0 (for d=3, 4) to measure continuous basin jamming!
        if d in (3, 4):
            cold_best = (1e30, 999999, 999.0)
            for tr in range(4):
                Xc = rng.uniform(0.0, 7.0, size=(M0, d))
                Xe, Ee, nce, _ = continuous_overlap_relax(Xc, steps=500, lr=0.12, seed=100+tr)
                mov, nce2 = max_overlap_and_count(Xe)
                if Ee < cold_best[0]: cold_best = (Ee, nce2, mov)
            print(f"    Cold continuous packing (M={M0}, 4 trials): min_E={cold_best[0]:.6f}, min_conf_pairs={cold_best[1]}, max_ov={cold_best[2]:.5f}", flush=True)

# ============================================================================
# EXPERIMENT D2.5: Non-Lattice Lagarias-Shor Nonlinear Piecewise Shifts on [0, 7)^d
#   Breaking Hajos's twin-column lock (2*e_d in triangular 2*U*Z^d) by shifting ALL axes
#   via Lagarias-Shor / Mackey parity-coupled continuous offsets s_i(k_{-i})!
# ============================================================================
def exp_d2_5_lagarias_shor_nonlinear():
    print("\n=== EXPERIMENT D2.5: True Non-Lattice Lagarias-Shor Nonlinear Sheared Columns on [0, 7)^d ===", flush=True)
    # In R^d, Lagarias-Shor (1992) / Mackey (2002) break Hajos's twin-column lock by replacing
    # triangular 2*U*Z^d with non-lattice shifts x_i = (2*k_i + s_i(k_{-i} mod 2)) + shift_i in [0, 7)^d!
    # Crucially, k ranges over {0, 1, 2, 3}^d (or 4^d cubes cropped to [0, 7)^d, keeping all x in [0, 7)^d),
    # EXCEPT unlike Wall 32C (which locked s_i to discrete Z_7 integer shifts), here s_i in [0, 2)^d are
    # CONTINUOUS real shifts chosen to eliminate twin-column conflicts on ALL d axes simultaneously!
    rng = np.random.default_rng(31415)
    for d, rec in [(3, 33), (4, 108), (5, 367)]:
        # Wait: on [0, 7)^d, continuous shift table s[axis][parity_mask of other coords] in [0, 2)!
        # For d=3, 4, 5: 2^{d-1} = 4, 8, 16 parity classes per axis -> only d * 2^{d-1} continuous parameters!
        # Even better: optimize the continuous shift table S (shape d x 2^{d-1}) via SA/coordinate search
        # directly minimizing conflict edges of the cropped cube set, then solve exact CP-SAT MIS!
        n_par = 1 << (d - 1)
        # Base integer grid k in {0, 1, 2, 3}^d (4^d points, wait: 2*k_i + s_i in [0, 7) drops k_i=3 when s_i >= 1!)
        # Actually include k_i in {0, 1, 2, 3}, wrap or crop to [0, 7)!
        ks = np.array(np.meshgrid(*([np.arange(4)] * d))).T.reshape(-1, d)
        # Precompute parity index for each point & each axis
        par_idx = np.zeros((len(ks), d), dtype=int)
        for ax in range(d):
            bit = 0
            for j in range(d):
                if j == ax: continue
                par_idx[:, ax] |= ((ks[:, j] & 1) << bit)
                bit += 1

        def eval_shift_table(S_tab, g_shift):
            pts = np.empty_like(ks, dtype=np.float64)
            for ax in range(d):
                pts[:, ax] = 2.0 * ks[:, ax] + S_tab[ax, par_idx[:, ax]] + g_shift[ax]
            # Keep points strictly inside [0, 7)^d (incommensurate crop!)
            keep = np.all((pts >= 0.0) & (pts < 7.0 - 1e-12), axis=1)
            pts = pts[keep]
            M = len(pts)
            if M == 0: return pts, [], 0.0
            edges = []
            deg = np.zeros(M, dtype=int)
            for i in range(M - 1):
                diff = np.abs(pts[i+1:] - pts[i])
                td = np.minimum(diff, 7.0 - diff)
                js = np.nonzero(np.all(td < 2.0 - 1e-12, axis=1))[0]
                for off in js:
                    j = i + 1 + int(off)
                    edges.append((i, j))
                    deg[i] += 1; deg[j] += 1
            cw = float(np.sum(1.0 / (deg + 1.0)))
            return pts, edges, cw

        # Optimize S_tab (in [0, 2)) and g_shift (in [-1, 1)) by hill-climbing Caro-Wei lower bound!
        best_cw = 0.0
        best_S = None
        best_g = None
        for rst in range(8):
            S_tab = rng.uniform(0.0, 1.5, size=(d, n_par))
            g_sh = rng.uniform(-0.8, 0.8, size=d)
            _, _, cur_cw = eval_shift_table(S_tab, g_sh)
            for step in range(180 if d <= 4 else 90):
                S_new = S_tab.copy(); g_new = g_sh.copy()
                if rng.random() < 0.85:
                    ax = int(rng.integers(0, d)); pm = int(rng.integers(0, n_par))
                    S_new[ax, pm] = (S_new[ax, pm] + rng.normal(0.0, 0.35)) % 2.0
                else:
                    ax = int(rng.integers(0, d))
                    g_new[ax] = np.clip(g_new[ax] + rng.normal(0.0, 0.3), -1.0, 1.0)
                _, _, new_cw = eval_shift_table(S_new, g_new)
                if new_cw >= cur_cw:
                    S_tab, g_sh, cur_cw = S_new, g_new, new_cw
            if cur_cw > best_cw:
                best_cw = cur_cw; best_S = S_tab.copy(); best_g = g_sh.copy()

        pts, edges, cw = eval_shift_table(best_S, best_g)
        # Solve exact CP-SAT MIS on best Lagarias-Shor continuous-shift packing!
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x_{i}") for i in range(len(pts))]
        for u, v in edges:
            model.Add(xs[u] + xs[v] <= 1)
        model.Maximize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 5.0
        st = solver.Solve(model)
        mis = int(round(solver.ObjectiveValue()))
        print(f"  d={d} (rec={rec:3d}): best Lagarias-Shor parity-shift M_crop={len(pts)}, edges={len(edges)} (avg_deg={2*len(edges)/max(1,len(pts)):.2f}), CW={cw:.1f}, exact MIS={mis} ({solver.StatusName(st)}, rate={mis**(1/d):.5f})", flush=True)

if __name__ == "__main__":
    exp_d2_4_continuous_absorption()
    exp_d2_5_lagarias_shor_nonlinear()
