"""Lead object L1: box-secant rank r_+ and its asymptotic closure.
Verifies the C7^2 rank-10 PSD sign-rank witness (prior Track H read-only file)
and reports exact/proven finite-level calibrations. Writes JSON to ../outputs/."""
import hashlib, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)
REPO = HERE
while not os.path.isdir(os.path.join(REPO, "research", "08_open_exploration")):
    REPO = os.path.dirname(REPO)
WITNESS = os.path.join(REPO, "research", "08_open_exploration",
                       "2026-12-19_psd-signrank-and-trackm-nondnn", "checks",
                       "witness_c7sq_signrank_r10_verified.json")

def cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def strong_product_points(n, m):
    """Vertices of C_n^{boxtimes m} indexed 0..n^m-1 in lexicographic base-n."""
    pts = []
    for idx in range(n ** m):
        x = []
        t = idx
        for _ in range(m):
            x.append(t % n); t //= n
        pts.append(tuple(x))
    return pts

def is_edge_strong(n, x, y):
    if x == y:
        return False
    has_edge = False
    for a, b in zip(x, y):
        d = (a - b) % n
        if d in (1, n - 1):
            has_edge = True
        elif d != 0:
            return False
    return has_edge

res = {}
# --- C7^2 witness verification ---
with open(WITNESS, "rb") as f:
    raw = f.read()
res["witness_path"] = os.path.relpath(WITNESS, REPO)
res["witness_sha256"] = hashlib.sha256(raw).hexdigest()
w = json.loads(raw)
V = np.asarray(w["vectors"], dtype=np.float64)
assert V.shape == (49, 10), V.shape
G = V @ V.T
pts = strong_product_points(7, 2)
nonedge_vals = []
edge_vals = []
for i in range(49):
    for j in range(i + 1, 49):
        if is_edge_strong(7, pts[i], pts[j]):
            edge_vals.append(G[i, j])
        else:
            nonedge_vals.append(G[i, j])
eig = np.linalg.eigvalsh(G)
sv = np.linalg.svd(V, compute_uv=False)
res["c7sq_witness_check"] = {
    "n_vertices": 49, "ambient_dim": 10,
    "diag_min": float(np.min(np.diag(G))), "diag_max": float(np.max(np.diag(G))),
    "lambda_min": float(eig[0]),
    "rank_float_tol_1e-8": int(np.sum(sv > 1e-8)),
    "max_nonedge_dot": float(np.max(nonedge_vals)),
    "min_nonedge_dot": float(np.min(nonedge_vals)),
    "all_nonedge_strictly_negative": bool(np.max(nonedge_vals) < 0),
    "min_edge_dot": float(np.min(edge_vals)) if edge_vals else None,
    "max_edge_dot": float(np.max(edge_vals)) if edge_vals else None,
}
print("c7sq witness:", json.dumps(res["c7sq_witness_check"], indent=2))

# --- exact n=1 sign-rank calibrations via regular polygons (analytic) ---
def polygon_gram(n):
    V = np.array([[math.cos(2 * math.pi * i / n), math.sin(2 * math.pi * i / n)] for i in range(n)])
    return V @ V.T

res["n1_exact"] = {}
for n in (5, 7):
    G = polygon_gram(n)
    A = cycle(n)
    noned = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    res["n1_exact"][f"C{n}"] = {
        "rank": 2,
        "max_nonedge_dot": float(max(G[i, j] for i, j in noned)),
        "all_nonedge_negative": bool(all(G[i, j] < 0 for i, j in noned)),
        "r_plus": 2, "Phi_box": 3,
        "lower_bound_reason": "r_+>=2 since the non-edge graph contains an odd cycle (complement of C5 is C5; complement of C7 has triangles 0-2-4).",
    }

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
theta5 = math.sqrt(5)
res["finite_box_table"] = {
    "C5": {"alpha": 2, "r_plus_lower": 2, "r_plus_upper": 2,
           "Phi_lower": 3, "Phi_upper": 3, "Phi_root_lower": 3.0, "Phi_root_upper": 3.0,
           "theta": theta5},
    "C7": {"alpha": 3, "r_plus_lower": 2, "r_plus_upper": 2,
           "Phi_lower": 3, "Phi_upper": 3, "Phi_root_lower": 3.0, "Phi_root_upper": 3.0,
           "theta": theta7},
    "C5^2": {"alpha": 5, "r_plus_lower": 4, "r_plus_upper": 6,
             "Phi_lower": 5, "Phi_upper": 7,
             "Phi_root_lower": math.sqrt(5), "Phi_root_upper": math.sqrt(7),
             "note": "r_+<=6 prior Track H best numerical witness; r_+>=alpha-1=4 rigorous; prior reports r_+=6 numerically.",
             "theta": theta5},
    "C7^2": {"alpha": 10, "r_plus_lower": 9, "r_plus_upper": 10,
             "Phi_lower": 10, "Phi_upper": 11,
             "Phi_root_lower": math.sqrt(10), "Phi_root_upper": math.sqrt(11),
             "note": "r_+>=alpha-1=9; verified rank-10 witness gives r_+<=10; r=9 not found by prior search.",
             "theta_square": theta7 ** 2, "beats_theta_at_root_upper": bool(math.sqrt(11) < theta7)},
    "C7^3": {"alpha": 33, "alpha_status": "prior exact (not reproved in this run; this run MILP incumbent 33 only)",
             "r_plus_lower": 32, "r_plus_upper": 41,
             "Phi_lower": 33, "Phi_upper": 42,
             "Phi_root_lower": 33 ** (1/3), "Phi_root_upper": 42 ** (1/3),
             "note": "r_+<=41 from prior Track H rank-41 block witness (cited, not re-verified here); root upper 3.476 > theta.",
             "theta_cube": theta7 ** 3},
}
res["theta7_exact"] = theta7
res["theta7_formula"] = "7*cos(pi/7)/(1+cos(pi/7))"
res["sqrt11"] = math.sqrt(11)
res["sqrt11_below_theta7"] = bool(math.sqrt(11) < theta7)
res["gap_theta7_minus_sqrt11"] = theta7 - math.sqrt(11)
res["asymptotic_object"] = {
    "name": "box-secant capacity",
    "definition": "Theta_box(G) = liminf_{n->inf} (1 + r_+(G^{boxtimes n}))^{1/n}",
    "lower_bound": "Theta_box(G) >= Theta(G) because alpha(H) <= 1+r_+(H) for every H.",
    "target": "Theta_box(C7) <= sqrt(11) < theta(C7) (equivalently r_+(C7^{boxtimes 2k}) <= 11^k - 1 along a subsequence)",
    "status": "open; finite n=2 value sqrt(11) is below theta but n=3 is 42^(1/3)=3.476>theta; no all-n law.",
}
print("sqrt11", math.sqrt(11), "theta7", theta7, "gap", theta7 - math.sqrt(11))

with open(os.path.join(OUT, "lead_boxsecant.json"), "w") as f:
    json.dump(res, f, indent=2)
print("wrote lead_boxsecant.json")
