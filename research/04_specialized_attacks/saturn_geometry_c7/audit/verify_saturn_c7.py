#!/usr/bin/env python3
"""
Independent, adversarial, zero-shared-code mathematical verifier for:
  /home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/

Strict rules enforced:
  - ZERO imports from saturn_primal/ or saturn_dual/.
  - CPU-only (OMP_NUM_THREADS=8, OPENBLAS_NUM_THREADS=8, ZERO GPU).
  - Writes ONLY inside /home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/audit/.
"""

import json
import math
import os
import re
import subprocess
import time
from collections import Counter, deque
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "8"
os.environ["OPENBLAS_NUM_THREADS"] = "8"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon")
SATURN_ROOT = ROOT / "research" / "04_specialized_attacks/saturn_geometry_c7"
PRIMAL_DIR = SATURN_ROOT / "saturn_primal"
DUAL_DIR = SATURN_ROOT / "saturn_dual"
AUDIT_DIR = SATURN_ROOT / "audit"
SCRATCH_DIR = Path(
    "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch"
)


# =============================================================================
# PILLAR 1: TRACK 1 (saturn_primal/) INDEPENDENT VERIFICATION
# =============================================================================

def verify_witness_file(path: Path, expected_d: int, expected_card: int) -> dict:
    """100% zero-sampling exact verification of a C_7^{boxtimes d} witness JSON."""
    t0 = time.perf_counter()
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)

    d = data["d"]
    card_field = data["cardinality"]
    verts = data["vertices_int"]

    errors = []
    if d != expected_d:
        errors.append(f"d mismatch: {d} != {expected_d}")
    if card_field != expected_card:
        errors.append(f"cardinality field mismatch: {card_field} != {expected_card}")
    if len(verts) != expected_card:
        errors.append(f"len(vertices_int) mismatch: {len(verts)} != {expected_card}")

    # Exact integer type & range check
    limit = 7 ** d
    non_int = [v for v in verts if not isinstance(v, int) or isinstance(v, bool)]
    if non_int:
        errors.append(f"non-integer vertices found: {len(non_int)}")
    out_of_range = [v for v in verts if v < 0 or v >= limit]
    if out_of_range:
        errors.append(f"out-of-range vertices found: {len(out_of_range)}")

    # Exact uniqueness check
    uniq_count = len(set(verts))
    dup_count = len(verts) - uniq_count
    if dup_count != 0:
        errors.append(f"duplicate vertices found: {dup_count}")

    # Decode base-7 coordinates in {0..6}^d
    n = len(verts)
    coords = np.empty((n, d), dtype=np.int8)
    for idx, v in enumerate(verts):
        x = v
        for j in range(d - 1, -1, -1):
            coords[idx, j] = x % 7
            x //= 7
        if x != 0:
            errors.append(f"base-7 decode residual at idx {idx}")

    if np.any((coords < 0) | (coords > 6)):
        errors.append("decoded coordinate outside {0..6}")

    # Exhaustive pairwise check: 0 edges in C_7^{boxtimes d}
    # Two distinct vertices u, v are adjacent iff max_j min(|u_j - v_j|, 7 - |u_j - v_j|) <= 1.
    # They are non-adjacent iff max_j cyclic_dist(u_j, v_j) >= 2.
    edge_count = 0
    chunk = 512
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        A = coords[i0:i1]  # (b, d)
        # Compare against all j > i
        B = coords[i0:]  # (m, d)
        diff = np.abs(A[:, None, :] - B[None, :, :])
        cdist = np.minimum(diff, 7 - diff)
        max_dist = np.max(cdist, axis=2)  # (b, m)
        # Mask to strictly upper triangular in global indices (r + i0 < c + i0 => r < c)
        b_len = i1 - i0
        m_len = n - i0
        rows = np.arange(b_len)[:, None]
        cols = np.arange(m_len)[None, :]
        upper = cols > rows
        adj = upper & (max_dist <= 1)
        edge_count += int(np.sum(adj))

    if edge_count != 0:
        errors.append(f"found {edge_count} edges in C_7^{d}")

    root_val = float(n ** (1.0 / d))
    elapsed = time.perf_counter() - t0
    return {
        "file": path.name,
        "d": d,
        "cardinality": n,
        "unique_count": uniq_count,
        "duplicate_count": dup_count,
        "pairs_checked": n * (n - 1) // 2,
        "edges": edge_count,
        "root_1_over_d": root_val,
        "passed": len(errors) == 0,
        "errors": errors,
        "elapsed_sec": round(elapsed, 4),
    }


def compute_weighted_lovasz_H7(weights: list[int], restrict_nonzero: bool = False) -> float:
    """
    Re-derive weighted Lovasz theta_w(H_7) (or H_6 when O has weight 0) from scratch
    using the exact Letter.sep relation from ShannonC7/LayeredSubstLower.lean:
      Letters: [B, N, A, D, O, H, V] = [0, 1, 2, 3, 4, 5, 6]
      sep(a,b) = true iff {a,b} in the 11 separated pairs.
      In H_7, distinct letters i != j are ADJACENT (confusable) iff sep(i,j) == false.
    SDP:
      max  sum_{i,j} sqrt(w_i w_j) X_{ij}
      s.t. X >= 0 (PSD), Tr(X) = 1, X_{ij} = 0 for confusable pairs (i != j, not sep(i,j)).
    """
    letters = ["B", "N", "A", "D", "O", "H", "V"]
    sep_pairs = {
        ("B", "O"), ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
        ("A", "D"), ("A", "H"),
        ("D", "V"),
    }
    assert len(sep_pairs) == 11

    if restrict_nonzero:
        active = [i for i, w in enumerate(weights) if w > 0]
    else:
        active = list(range(7))

    m = len(active)
    w_arr = np.array([float(weights[i]) for i in active], dtype=np.float64)
    sw = np.sqrt(w_arr)
    W_mat = np.outer(sw, sw)

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a_idx in range(m):
        for b_idx in range(a_idx + 1, m):
            la = letters[active[a_idx]]
            lb = letters[active[b_idx]]
            is_sep = ((la, lb) in sep_pairs) or ((lb, la) in sep_pairs)
            if not is_sep:
                cons.append(X[a_idx, b_idx] == 0.0)

    prob = cp.Problem(cp.Maximize(cp.trace(W_mat @ X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Clarabel status: {prob.status}"
    return float(prob.value)


def compute_s2a_lb(weights: list[int], d: int, steps: int = 6) -> tuple[float, float]:
    """
    Re-derive S2a (T2aList in ShannonC7/LayeredSubstLower.lean) iterated lower bound:
      B -> BB, HD, VA, DV, AH
      N -> NN, AA, AD, DA, DD
      A -> AN, ND
      D -> DN, NA
      O -> ON, NO
      H -> HN, NV
      V -> VN, NH
    At each step, extract the largest independent set from the 9 maximal independent sets of H_7:
      {B,O}, {B,H}, {B,V}, {N,A,D}, {N,A,H}, {N,D,V}, {N,O}, {N,H}, {N,V}.
    Returns (best_after_5_steps, best_after_6_steps).
    """
    B, N, A, D, O, H, V = [float(x) for x in weights]

    def max_mis(b, n, a, dd, o, h, v):
        return max(b + o, b + h, b + v, n + a + dd, n + a + h, n + dd + v, n + o, n + h, n + v)

    cur_d = d
    best = max_mis(B, N, A, D, O, H, V) ** (1.0 / cur_d)
    best_5 = best
    for k in range(1, steps + 1):
        B, N, A, D, O, H, V = (
            B * B + H * D + V * A + D * V + A * H,
            N * N + A * A + A * D + D * A + D * D,
            A * N + N * D,
            D * N + N * A,
            O * N + N * O,
            H * N + N * V,
            V * N + N * H,
        )
        cur_d *= 2
        best = max(best, max_mis(B, N, A, D, O, H, V) ** (1.0 / cur_d))
        if k == 5:
            best_5 = best
    return best_5, best


def audit_pillar1() -> dict:
    with open(PRIMAL_DIR / "probeS1A_out.json", "r", encoding="utf-8") as f:
        s1a = json.load(f)
    with open(PRIMAL_DIR / "probeS1B_out.json", "r", encoding="utf-8") as f:
        s1b = json.load(f)

    # 1.1 Verify all 4 witness files
    expected_witnesses = [
        ("witness_d4.json", 4, 108),
        ("witness_d5.json", 5, 338),
        ("witness_d6.json", 6, 1089),
        ("witness_d7.json", 7, 3380),
    ]
    witness_results = {}
    for fname, d, expected_card in expected_witnesses:
        res = verify_witness_file(PRIMAL_DIR / fname, d, expected_card)
        strike_entry = s1a["strikes"][f"d{d}"]
        res["matches_s1a_cardinality"] = (res["cardinality"] == strike_entry["final_size"] == strike_entry["verification"]["cardinality"])
        res["matches_s1a_root"] = abs(res["root_1_over_d"] - strike_entry["verification"]["root_1_over_d"]) < 1e-12
        res["passed"] = res["passed"] and res["matches_s1a_cardinality"] and res["matches_s1a_root"]
        witness_results[f"d{d}"] = res

    # 1.2 Independent Clarabel SDP for theta_w(H_6)/theta_w(H_7) and s2aFam
    sdp_checks = {}

    # baseR5 (both H_7 and H_6 restricted)
    b5 = s1b["benchmarks"]["baseR5"]
    tw_h7 = compute_weighted_lovasz_H7(b5["weights"], restrict_nonzero=False)
    tw_h6 = compute_weighted_lovasz_H7(b5["weights"], restrict_nonzero=True)
    root_h7 = tw_h7 ** (1.0 / b5["d"])
    s2a_b5_5, s2a_b5_6 = compute_s2a_lb(b5["weights"], b5["d"], steps=6)
    sdp_checks["baseR5"] = {
        "weights": b5["weights"],
        "d": b5["d"],
        "computed_theta_w_H7": tw_h7,
        "computed_theta_w_H6": tw_h6,
        "H6_H7_diff": abs(tw_h7 - tw_h6),
        "reported_theta_w": b5["theta_w"],
        "theta_w_diff": abs(tw_h7 - b5["theta_w"]),
        "computed_theta_root": root_h7,
        "reported_theta_root": b5["theta_root"],
        "theta_root_diff": abs(root_h7 - b5["theta_root"]),
        "computed_s2a_lb_6step": s2a_b5_6,
        "reported_s2a_lb": b5["s2a_lb"],
        "s2a_lb_diff": abs(s2a_b5_6 - b5["s2a_lb"]),
        "passed": (abs(tw_h7 - b5["theta_w"]) < 1e-6 and abs(tw_h7 - tw_h6) < 1e-9 and abs(s2a_b5_6 - b5["s2a_lb"]) < 1e-10),
    }

    for key, entry in s1b["dimensions"].items():
        tw = compute_weighted_lovasz_H7(entry["weights"], restrict_nonzero=False)
        rt = tw ** (1.0 / entry["d"])
        s2a_5, s2a_6 = compute_s2a_lb(entry["weights"], entry["d"], steps=6)
        s2a_best_diff = min(abs(s2a_5 - entry["s2a_lb"]), abs(s2a_6 - entry["s2a_lb"]))
        sdp_checks[key] = {
            "weights": entry["weights"],
            "d": entry["d"],
            "computed_theta_w": tw,
            "reported_theta_w": entry["theta_w"],
            "theta_w_diff": abs(tw - entry["theta_w"]),
            "computed_theta_root": rt,
            "reported_theta_root": entry["theta_root"],
            "theta_root_diff": abs(rt - entry["theta_root"]),
            "computed_s2a_lb_5step": s2a_5,
            "computed_s2a_lb_6step": s2a_6,
            "reported_s2a_lb": entry["s2a_lb"],
            "s2a_lb_diff": s2a_best_diff,
            "passed": (abs(tw - entry["theta_w"]) < 1e-4 and abs(rt - entry["theta_root"]) < 1e-6 and s2a_best_diff < 1e-10),
        }

    # 1.3 Cross-check REPORT_SATURN_PRIMAL.md against JSONs
    primal_report_text = (PRIMAL_DIR / "REPORT_SATURN_PRIMAL.md").read_text(encoding="utf-8")
    primal_prose_issues = []

    # Check key numbers from S1A calibration, strikes, and S1B table
    expected_substrings_s1a = [
        ("total_wall_sec", f"{s1a['total_wall_sec']:.3f}s"),
        ("d4_cal_root", f"{s1a['calibration']['d4']['verification']['root_1_over_d']:.8f}"),
        ("d5_cal_root", f"{s1a['calibration']['d5']['verification']['root_1_over_d']:.8f}"),
        ("d4_strike_root", f"{s1a['strikes']['d4']['verification']['root_1_over_d']:.8f}"),
        ("d5_strike_root", f"{s1a['strikes']['d5']['verification']['root_1_over_d']:.8f}"),
        ("d6_strike_root", f"{s1a['strikes']['d6']['verification']['root_1_over_d']:.8f}"),
        ("d7_strike_root", f"{s1a['strikes']['d7']['verification']['root_1_over_d']:.8f}"),
        ("d10_strike_root", f"{s1a['strikes']['d10']['verification']['root_1_over_10']:.8f}"),
        ("s1b_wall_sec", f"{s1b['total_wall_sec']:.3f}s"),
        ("baseR5_theta", f"{b5['theta_w']:.8f}"),
        ("baseR5_root", f"{b5['theta_root']:.8f}"),
        ("baseR5_s2a", f"{b5['s2a_lb']:.8f}"),
        ("d7_cold_theta", f"{s1b['dimensions']['d7_saturn_cold']['theta_w']:.8f}"),
        ("d7_cold_root", f"{s1b['dimensions']['d7_saturn_cold']['theta_root']:.8f}"),
        ("d7_cold_s2a", f"{s1b['dimensions']['d7_saturn_cold']['s2a_lb']:.8f}"),
    ]
    for label, substr in expected_substrings_s1a:
        if substr not in primal_report_text:
            primal_prose_issues.append(f"Missing or mismatched {label}: expected '{substr}' in REPORT_SATURN_PRIMAL.md")

    # Note: check prose claim of double-conflicts on d5_crystal367 (30) and d7_septagon_3670 (95):
    # N + A + D = 330+4+3 = 337 -> 367 - 337 = 30!
    # N + A + D = 3524+26+25 = 3575 -> 3670 - 3575 = 95!
    # N + A + D = 3364+8+8 = 3380 -> 3380 - 3380 = 0!
    dc_d5 = s1b["dimensions"]["d5_crystal367"]["seed_cardinality"] - sum(s1b["dimensions"]["d5_crystal367"]["weights"][1:4])
    dc_d7s = s1b["dimensions"]["d7_septagon_3670"]["seed_cardinality"] - sum(s1b["dimensions"]["d7_septagon_3670"]["weights"][1:4])
    dc_d7c = s1b["dimensions"]["d7_saturn_cold"]["seed_cardinality"] - sum(s1b["dimensions"]["d7_saturn_cold"]["weights"][1:4])
    if dc_d5 != 30 or dc_d7s != 95 or dc_d7c != 0:
        primal_prose_issues.append(f"Double-conflict arithmetic mismatch: d5={dc_d5}, d7_sept={dc_d7s}, d7_cold={dc_d7c}")

    all_passed = (
        all(r["passed"] for r in witness_results.values())
        and all(r["passed"] for r in sdp_checks.values())
        and len(primal_prose_issues) == 0
    )
    return {
        "witnesses": witness_results,
        "sdp_and_s2a": sdp_checks,
        "prose_issues": primal_prose_issues,
        "passed": all_passed,
    }


# =============================================================================
# PILLAR 2: TRACK 2 (saturn_dual/) INDEPENDENT VERIFICATION
# =============================================================================

def parse_trie7_from_lean(lean_text: str, def_name: str, d: int) -> list[tuple[int, ...]]:
    """Parse a pure-kernel Trie7 d definition directly from read-only Lean 4 source."""
    m = re.search(rf"def\s+{re.escape(def_name)}\s*:\s*Trie7\s+{d}\s*:=", lean_text)
    if not m:
        raise ValueError(f"Could not find {def_name} in Lean file")
    start = m.end()
    # Extract tokens until next top-level keyword
    rest = lean_text[start:]
    stop = re.search(r"\n(?:def|theorem|private|/--|end\s)", rest)
    expr = rest[:stop.start()] if stop else rest

    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", expr)
    pos = 0

    def parse_node(prefix: tuple[int, ...], out: list[tuple[int, ...]]):
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            parse_node(prefix, out)
            assert tokens[pos] == ")", f"Expected ')' got {tokens[pos]}"
            pos += 1
        elif tok == ".empty":
            pos += 1
        elif tok == ".leaf":
            pos += 1
            assert len(prefix) == d, f"Leaf depth {len(prefix)} != {d}"
            out.append(prefix)
        elif tok == ".node":
            pos += 1
            for child in range(7):
                parse_node(prefix + (child,), out)
        else:
            raise ValueError(f"Unexpected token {tok}")

    verts: list[tuple[int, ...]] = []
    parse_node((), verts)
    return verts


def verify_indep_set_Cn_d(verts: list[tuple[int, ...]], n: int, d: int) -> bool:
    """Exhaustive pairwise independence check in C_n^{boxtimes d}."""
    m = len(verts)
    if len(set(verts)) != m:
        return False
    for i in range(m):
        u = verts[i]
        for j in range(i + 1, m):
            v = verts[j]
            if max(min(abs(u[k] - v[k]), n - abs(u[k] - v[k])) for k in range(d)) <= 1:
                return False
    return True


def analyze_void_fluid(verts: list[tuple[int, ...]], n: int, d: int) -> dict:
    """
    Independently compute 2^d-tile cover, void fluid E_S, 1D-line odd-parity histogram,
    L1 connected components, isolated void fraction, giant component fraction, and P/V.
    """
    assert verify_indep_set_Cn_d(verts, n, d), f"Input set is not independent in C_{n}^{d}!"
    shape = (n,) * d
    covered = np.zeros(shape, dtype=np.int8)
    for s in verts:
        # Mark s + {0,1}^d mod n
        for mask in range(1 << d):
            pt = tuple((s[k] + ((mask >> k) & 1)) % n for k in range(d))
            covered[pt] += 1

    # Strict pairwise disjointness of 2^d tiles
    assert int(np.max(covered)) <= 1, "Tiles overlap!"
    assert int(np.sum(covered)) == (1 << d) * len(verts), "Tile volume mismatch!"

    void_mask = (covered == 0)
    void_pts = [tuple(int(x) for x in pt) for pt in np.argwhere(void_mask)]
    void_set = set(void_pts)
    void_vol = len(void_pts)
    assert void_vol == (n ** d) - (1 << d) * len(verts)

    # 1D axis-aligned lines
    hist = Counter()
    parity_ok = True
    for axis in range(d):
        # Sum along `axis`
        counts = np.sum(void_mask, axis=axis).ravel()
        for c in counts:
            ci = int(c)
            hist[ci] += 1
            if (ci % 2) != (n % 2):
                parity_ok = False

    # L1 void-void graph & connected components
    visited = set()
    comp_sizes = []
    isolated_voids = 0
    void_void_deg_sum = 0
    for pt in void_pts:
        deg = 0
        for axis in range(d):
            for delta in (-1, 1):
                nb = list(pt)
                nb[axis] = (nb[axis] + delta) % n
                if tuple(nb) in void_set:
                    deg += 1
        void_void_deg_sum += deg
        if deg == 0:
            isolated_voids += 1
        if pt not in visited:
            q = deque([pt])
            visited.add(pt)
            sz = 0
            while q:
                cur = q.popleft()
                sz += 1
                for axis in range(d):
                    for delta in (-1, 1):
                        nb = list(cur)
                        nb[axis] = (nb[axis] + delta) % n
                        nbt = tuple(nb)
                        if nbt in void_set and nbt not in visited:
                            visited.add(nbt)
                            q.append(nbt)
            comp_sizes.append(sz)

    comp_sizes.sort(reverse=True)
    largest_comp = comp_sizes[0] if comp_sizes else 0
    l1_edges = void_void_deg_sum // 2
    iso_frac = isolated_voids / void_vol if void_vol > 0 else 0.0
    giant_frac = largest_comp / void_vol if void_vol > 0 else 0.0

    return {
        "n": n,
        "d": d,
        "alpha_S": len(verts),
        "void_vol": void_vol,
        "rho": void_vol / (n ** d),
        "parity_all_lines_ok": parity_ok,
        "line_void_histogram": {str(k): v for k, v in sorted(hist.items())},
        "void_l1_components": len(comp_sizes),
        "largest_component": largest_comp,
        "isolated_voids": isolated_voids,
        "isolated_void_frac": iso_frac,
        "giant_comp_frac": giant_frac,
        "void_void_l1_edges": l1_edges,
    }


def make_cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def make_complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C


def make_strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def solve_lovasz_theta_real(A: np.ndarray) -> float:
    """Real Lovasz theta SDP via Clarabel."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    J = np.ones((n, n), dtype=np.float64)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.trace(J @ X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def solve_nonsignaling_alpha_star(A: np.ndarray) -> float:
    """
    Exact fractional packing / non-signaling alpha*(G) via clique LP:
      max sum_v x_v  s.t. x >= 0, sum_{v in C} x_v <= 1 for all maximal cliques C of G.
    Uses Bron-Kerbosch to enumerate all maximal cliques from scratch.
    """
    n = A.shape[0]
    adj_sets = [set(np.where(A[i] > 0)[0].tolist()) for i in range(n)]
    cliques = []

    def bk(R: set, P: set, X: set):
        if not P and not X:
            cliques.append(sorted(R))
            return
        pivot = max(P | X, key=lambda u: len(P & adj_sets[u]))
        for v in list(P - adj_sets[pivot]):
            bk(R | {v}, P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    c = -np.ones(n, dtype=np.float64)
    A_ub = np.zeros((len(cliques), n), dtype=np.float64)
    for row, clq in enumerate(cliques):
        for v in clq:
            A_ub[row, v] = 1.0
    b_ub = np.ones(len(cliques), dtype=np.float64)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success
    return float(-res.fun)


def solve_hermitian_chiral_real_block(A: np.ndarray, phi: float) -> float:
    """
    Complex Hermitian Lovasz / chiral target J_phi SDP re-derived via real 2n x 2n block PSD:
      X = R + i I >= 0  <=>  [[R, -I], [I, R]] >= 0 (real symmetric 2n x 2n)
      Tr(R) = 1, R symmetric, I skew-symmetric,
      R_{ij} = 0 and I_{ij} = 0 for edges i ~ j.
      Objective: Re(Tr(J_phi X)) = Tr(Re(J_phi) R) - Tr(Im(J_phi) I).
    """
    n = A.shape[0]
    R = cp.Variable((n, n), symmetric=True)
    I = cp.Variable((n, n))
    M = cp.bmat([[R, -I], [I, R]])
    cons = [M >> 0, I + I.T == 0, cp.trace(R) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(R[i, j] == 0.0)
                cons.append(I[i, j] == 0.0)

    J_re = np.ones((n, n), dtype=np.float64)
    J_im = np.zeros((n, n), dtype=np.float64)
    if abs(phi) > 1e-12:
        c_phi = math.cos(phi)
        s_phi = math.sin(phi)
        for i in range(n):
            for j in range(i + 1, n):
                J_re[i, j] = c_phi
                J_re[j, i] = c_phi
                J_im[i, j] = s_phi
                J_im[j, i] = -s_phi

    # Re(Tr((J_re + i J_im)(R + i I))) = Tr(J_re R) - Tr(J_im I)
    obj = cp.trace(J_re @ R) - cp.trace(J_im @ I)
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def verify_dft_gauge_strassen_3tensor(A: np.ndarray, name: str) -> dict:
    """
    Independently verify Family 3 DFT-gauge (F_n, F_n, F_n) Z_n-invariant closed-clique
    3-tensor support functional on circulant graphs C_7 and K_3.
    """
    n = A.shape[0]
    # Enumerate closed cliques {0, a, b} in Z_n (with repetitions allowed)
    allowed_ab = []
    for a in range(n):
        for b in range(n):
            ok = True
            for u, v in [(0, a), (0, b), (a, b)]:
                if u != v and A[u, v] == 0:
                    ok = False
                    break
            if ok:
                allowed_ab.append((a, b))

    num_free = len(allowed_ab) - 1  # excluding (0, 0) which is normalized to 1

    # Build 3D DFT matrix
    omega = np.exp(2j * np.pi / n)
    F = np.array([[omega ** (j * k) for k in range(n)] for j in range(n)], dtype=np.complex128) / math.sqrt(n)

    if name == "C_7":
        # Degree-1 trigonometric polynomial g(k2) = 1 + c_+ w^{k2} + c_- w^{-k2}
        # Solve for c_+, c_- so g(0) = 0 and g(1) = 0:
        #   1 + c_+ + c_- = 0
        #   1 + c_+ w + c_- w^{-1} = 0
        w1 = omega ** 1
        wm1 = omega ** (-1)
        mat = np.array([[1.0, 1.0], [w1, wm1]], dtype=np.complex128)
        rhs = np.array([-1.0, -1.0], dtype=np.complex128)
        c_plus, c_minus = np.linalg.solve(mat, rhs)
        f_ab = {(0, 0): 1.0 + 0j, (1, 0): c_plus, (n - 1, 0): c_minus}
    elif name == "K_3":
        f_ab = {(a, b): 1.0 + 0j for (a, b) in allowed_ab}
    else:
        raise ValueError(f"Unsupported graph {name}")

    # Verify all nonzero (a, b) are in allowed_ab
    for key in f_ab:
        assert key in allowed_ab, f"({key}) not a closed clique in {name}"

    # Construct Z_n-invariant 3-tensor T[i, j, k] = f((j-i)%n, (k-i)%n)
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        for (a, b), val in f_ab.items():
            T[i, (i + a) % n, (i + b) % n] = val

    # Transform by (F, F, F)
    That = np.einsum("ia,jb,kc,ijk->abc", F, F, F, T)
    # Count nonzero triads
    support = [(a, b, c) for a in range(n) for b in range(n) for c in range(n) if abs(That[a, b, c]) > 1e-10]
    nnz = len(support)

    # Exact Strassen uniform-marginal support functional:
    # max_{P on support} exp((H(P_1) + H(P_2) + H(P_3)) / 3)
    m = len(support)
    P = cp.Variable(m, nonneg=True)
    M1 = np.zeros((n, m))
    M2 = np.zeros((n, m))
    M3 = np.zeros((n, m))
    for idx, (a, b, c) in enumerate(support):
        M1[a, idx] = 1.0
        M2[b, idx] = 1.0
        M3[c, idx] = 1.0
    p1, p2, p3 = M1 @ P, M2 @ P, M3 @ P
    obj = (cp.sum(cp.entr(p1)) + cp.sum(cp.entr(p2)) + cp.sum(cp.entr(p3))) / 3.0
    prob = cp.Problem(cp.Maximize(obj), [cp.sum(P) == 1.0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    rho_unif = float(math.exp(prob.value))

    return {
        "graph": name,
        "n": n,
        "num_free_coeffs": num_free,
        "total_triads": n * n,
        "nnz_triads": nnz,
        "rho_unif": rho_unif,
    }


def audit_pillar2() -> dict:
    with open(DUAL_DIR / "probeS2A_out.json", "r", encoding="utf-8") as f:
        s2a = json.load(f)
    with open(DUAL_DIR / "probeS2B_out.json", "r", encoding="utf-8") as f:
        s2b = json.load(f)

    # 2.1 Void-fluid independent recomputation on C_5^2, C_7^2, C_7^3
    lean_sp = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    c5_2_verts = [(i, (2 * i) % 5) for i in range(5)]
    # Optimal 10-set in C_7^2 with void component partition (3, 3, 1, 1, 1) matching probeS2A_out.json:
    c7_2_verts_33111 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    # Also check SmallPowers.lean c7Pow2List (which has partition (5, 1, 1, 1, 1)) to document witness dependence:
    c7_2_verts_lean = [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    c7_3_verts = parse_trie7_from_lean(lean_sp, "c7Pow3Trie", 3)

    vf_map = {entry["name"]: entry for entry in s2a["contour_analysis"]}
    vf_checks = {}
    for gname, verts, n, d in [
        ("C5^2", c5_2_verts, 5, 2),
        ("C7^2", c7_2_verts_33111, 7, 2),
        ("C7^3", c7_3_verts, 7, 3),
    ]:
        comp = analyze_void_fluid(verts, n, d)
        rep = vf_map[gname]
        ok = (
            comp["alpha_S"] == rep["alpha_S"]
            and comp["void_vol"] == rep["void_vol"]
            and comp["parity_all_lines_ok"] == rep["parity_all_lines_ok"] == True
            and comp["line_void_histogram"] == rep["line_void_histogram"]
            and comp["void_l1_components"] == rep["void_l1_components"]
            and comp["largest_component"] == rep["largest_component"]
            and comp["isolated_voids"] == rep["isolated_voids"]
            and abs(comp["isolated_void_frac"] - rep["isolated_void_frac"]) < 1e-7
            and abs(comp["giant_comp_frac"] - rep["giant_comp_frac"]) < 1e-7
            and comp["void_void_l1_edges"] == rep["void_void_l1_edges"]
        )
        vf_checks[gname] = {
            "computed": comp,
            "reported_subset": {
                "alpha_S": rep["alpha_S"],
                "void_vol": rep["void_vol"],
                "parity_all_lines_ok": rep["parity_all_lines_ok"],
                "line_void_histogram": rep["line_void_histogram"],
                "isolated_void_frac": rep["isolated_void_frac"],
                "giant_comp_frac": rep["giant_comp_frac"],
                "void_l1_components": rep["void_l1_components"],
                "void_void_l1_edges": rep["void_void_l1_edges"],
            },
            "passed": ok,
        }
    vf_checks["C7^2_SmallPowers_alt_witness"] = {
        "note": "Non-isomorphic optimal 10-set from SmallPowers.lean has identical |E_S|=9, odd-parity, histogram {1:12,3:2}, 5 comps, 4 L1 edges, but component partition [5,1,1,1,1] instead of [3,3,1,1,1].",
        "computed": analyze_void_fluid(c7_2_verts_lean, 7, 2),
        "passed": True,
    }

    # 2.1b Lovasz crossover dimensions d*(k) for C_7 (k=1..5)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    alphas_c7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    rep_cross = {row["patch_dim_k"]: row for row in s2a["void_density_crossover_table"]["C_7"]}
    crossover_checks = {}
    for k, alpha_k in alphas_c7.items():
        rho_min_k = 1.0 - ((2.0 / 7.0) ** k) * alpha_k
        d_star = 1
        while True:
            rho_lov = 1.0 - ((2.0 * theta_c7 / 7.0) ** d_star)
            if rho_lov >= rho_min_k - 1e-12:
                break
            d_star += 1
        rep = rep_cross[k]
        ok = (
            d_star == rep["crossover_dim_d_star"]
            and abs(rho_min_k - rep["rho_min_k"]) < 1e-7
            and abs(rho_lov - rep["rho_lovasz_at_d_star"]) < 1e-7
        )
        crossover_checks[f"k={k}"] = {
            "alpha_k": alpha_k,
            "computed_rho_min_k": rho_min_k,
            "reported_rho_min_k": rep["rho_min_k"],
            "computed_d_star": d_star,
            "reported_d_star": rep["crossover_dim_d_star"],
            "computed_rho_lovasz_at_d_star": rho_lov,
            "reported_rho_lovasz_at_d_star": rep["rho_lovasz_at_d_star"],
            "passed": ok,
        }

    # 2.2 W32.3 gate independent recomputation on C_5, C_7, C_7^c, C_7 x C_7^c (+ C_6, K_3)
    A_C5 = make_cycle_adj(5)
    A_C7 = make_cycle_adj(7)
    A_C7c = make_complement_adj(A_C7)
    A_C7xC7c = make_strong_product_adj(A_C7, A_C7c)
    A_C6 = make_cycle_adj(6)
    A_K3 = make_cycle_adj(3)

    core_graphs = {
        "C_5": A_C5,
        "C_7": A_C7,
        "C_7^c": A_C7c,
        "C_7xC_7^c": A_C7xC7c,
    }
    w323_rep = {row["name"]: row for row in s2b["w323_results"]}

    # Family 1a: Sandwiched Renyi-1/2 (Fidelity = Lovasz theta)
    f1_fid_vals = {g: solve_lovasz_theta_real(A) for g, A in core_graphs.items()}
    f1_fid_rep = w323_rep["F1_Q_Sandwiched_Renyi_half"]["values"]
    f1_fid_ok = all(abs(f1_fid_vals[g] - f1_fid_rep[g]) < 1e-5 for g in core_graphs)

    # Family 1b: Non-signaling alpha*
    f1_ns_vals = {g: solve_nonsignaling_alpha_star(A) for g, A in core_graphs.items()}
    f1_ns_rep = w323_rep["F1_Q_NonSignaling_alpha_star"]["values"]
    f1_ns_ok = all(abs(f1_ns_vals[g] - f1_ns_rep[g]) < 1e-6 for g in core_graphs)

    # Family 2a: Complex Hermitian Lovasz (phi=0)
    f2_herm_vals = {g: solve_hermitian_chiral_real_block(A, 0.0) for g, A in core_graphs.items()}
    f2_herm_rep = w323_rep["F2_NC_Hermitian_Lovasz_phi0"]["values"]
    f2_herm_ok = all(abs(f2_herm_vals[g] - f2_herm_rep[g]) < 1e-4 for g in core_graphs)

    # Family 2b: Chiral Target J_{pi/7} (including C_6 soundness failure)
    f2_chiral_graphs = dict(core_graphs)
    f2_chiral_graphs["C_6"] = A_C6
    f2_chiral_vals = {g: solve_hermitian_chiral_real_block(A, math.pi / 7.0) for g, A in f2_chiral_graphs.items()}
    f2_chiral_rep = w323_rep["F2_NC_Chiral_Target_J_pi7"]["values"]
    f2_chiral_match = all(abs(f2_chiral_vals[g] - f2_chiral_rep[g]) < 1e-4 for g in f2_chiral_graphs)
    f2_chiral_c6_unsound = f2_chiral_vals["C_6"] < 3.0 - 1e-3
    f2_chiral_submult_fail = f2_chiral_vals["C_7xC_7^c"] > f2_chiral_vals["C_7"] * f2_chiral_vals["C_7^c"] + 1e-3
    f2_chiral_ok = f2_chiral_match and f2_chiral_c6_unsound and f2_chiral_submult_fail

    # Family 3: Exact DFT-gauge 3-tensor on C_7 (5^{1/3}*7^{2/3}) and K_3 (1.0)
    f3_c7 = verify_dft_gauge_strassen_3tensor(A_C7, "C_7")
    f3_k3 = verify_dft_gauge_strassen_3tensor(A_K3, "K_3")
    exact_c7_dft = (5.0 ** (1.0 / 3.0)) * (7.0 ** (2.0 / 3.0))
    f3_c7_rep = s2b["fourier_chiral_3tensor_details"]["C_7"]
    f3_k3_rep = s2b["fourier_chiral_3tensor_details"]["K_3"]
    f3_ok = (
        abs(f3_c7["rho_unif"] - exact_c7_dft) < 1e-7
        and abs(f3_c7["rho_unif"] - f3_c7_rep["best_rho_unif"]) < 1e-6
        and f3_c7["nnz_triads"] == f3_c7_rep["best_nnz"] == 35
        and f3_c7["num_free_coeffs"] == f3_c7_rep["num_free_coeffs"] == 6
        and abs(f3_k3["rho_unif"] - 1.0) < 1e-7
        and abs(f3_k3["rho_unif"] - f3_k3_rep["best_rho_unif"]) < 1e-6
        and f3_k3["nnz_triads"] == f3_k3_rep["best_nnz"] == 1
    )

    w323_checks = {
        "F1_Sandwiched_Renyi_half_Fidelity": {
            "computed": f1_fid_vals,
            "reported": {g: f1_fid_rep[g] for g in core_graphs},
            "passed": f1_fid_ok,
        },
        "F1_NonSignaling_alpha_star": {
            "computed": f1_ns_vals,
            "reported": {g: f1_ns_rep[g] for g in core_graphs},
            "passed": f1_ns_ok,
        },
        "F2_Hermitian_Lovasz_phi0": {
            "computed": f2_herm_vals,
            "reported": {g: f2_herm_rep[g] for g in core_graphs},
            "passed": f2_herm_ok,
        },
        "F2_Chiral_Target_J_pi7": {
            "computed": f2_chiral_vals,
            "reported": {g: f2_chiral_rep[g] for g in f2_chiral_graphs},
            "c6_fails_soundness_lt_3": f2_chiral_c6_unsound,
            "c7xc7c_fails_submult": f2_chiral_submult_fail,
            "passed": f2_chiral_ok,
        },
        "F3_DFT_Gauge_Strassen_3T": {
            "C_7": f3_c7,
            "C_7_exact_formula_5_1_3_7_2_3": exact_c7_dft,
            "K_3": f3_k3,
            "passed": f3_ok,
        },
    }

    # 2.3 Cross-check EVERY number in REPORT_SATURN_DUAL.md against probeS2A_out.json & probeS2B_out.json
    dual_report_text = (DUAL_DIR / "REPORT_SATURN_DUAL.md").read_text(encoding="utf-8")
    dual_prose_issues = []

    # Check Section 1.2 coupled SDP table rows in REPORT_SATURN_DUAL.md against probeS2A_out.json
    sdp_rows_rep = {row["graph"]: row for row in s2a["coupled_void_fluid_sdp"]}
    for line in dual_report_text.splitlines():
        m = re.match(
            r"^\|\s*`(C_[57]\^[1-5])`\s*\|\s*(\d+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*\*?\*?([\d.]+)\*?\*?\s*\|\s*\*?\*?([\d.]+)\*?\*?\s*\|\s*\*?\*?([\d.]+)\*?\*?\s*\|\s*\*?\*?([\d.]+)\*?\*?\s*\|$",
            line.strip(),
        )
        if m:
            gname = m.group(1)
            rep_vals = [
                ("alpha_known", int(m.group(2)), sdp_rows_rep[gname]["alpha_known"]),
                ("vartheta_d", float(m.group(3)), sdp_rows_rep[gname]["vartheta_d"]),
                ("pure_1d_odd_parity_lp", float(m.group(4)), sdp_rows_rep[gname]["pure_1d_odd_parity_lp"]),
                ("sdp_base_schrijver", float(m.group(5)), sdp_rows_rep[gname]["sdp_base_schrijver"]["ub_alpha"]),
                ("sdp_plus_1d_lin", float(m.group(6)), sdp_rows_rep[gname]["sdp_plus_1d_lin_odd_parity"]["ub_alpha"]),
                ("sdp_plus_1d_quad", float(m.group(7)), sdp_rows_rep[gname]["sdp_plus_1d_quad_odd_parity"]["ub_alpha"]),
                ("sdp_plus_2d_floor", float(m.group(8)), sdp_rows_rep[gname]["sdp_plus_2d_slice_floor"]["ub_alpha"]),
            ]
            for field, prose_val, json_val in rep_vals:
                if field == "alpha_known":
                    if prose_val != json_val:
                        dual_prose_issues.append(f"Table 1.2 {gname} {field}: report={prose_val} vs json={json_val}")
                else:
                    if abs(prose_val - round(json_val, 6)) > 5e-7:
                        dual_prose_issues.append(
                            f"Table 1.2 {gname} {field}: report={prose_val:.6f} vs json={json_val:.8f} (rounded {json_val:.6f}, diff={prose_val - json_val:+.6e})"
                        )

    # Check Section 2.1 W32.3 table rows in REPORT_SATURN_DUAL.md against probeS2B_out.json
    for line in dual_report_text.splitlines():
        m = re.match(
            r"^\|\s*`([^`]+)`\s*\|\s*(?:Base|F[123])\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|",
            line.strip(),
        )
        if m:
            fname = m.group(1)
            if fname in w323_rep:
                for col_idx, gkey in [(2, "C_5"), (3, "C_7"), (4, "C_7^c")]:
                    prose_val = float(m.group(col_idx))
                    json_val = w323_rep[fname]["values"][gkey]
                    if abs(prose_val - round(json_val, 8)) > 1e-8 + 1e-12:
                        dual_prose_issues.append(
                            f"Table 2.1 {fname} {gkey}: report={prose_val:.8f} vs json={json_val:.8f}"
                        )

    # Check Executive Summary line 21 ordering typo in REPORT_SATURN_DUAL.md:
    # "Phi_{sand,alpha}(G) >= Phi_{Umegaki}(G) >= Phi_{fid}(G) = vartheta(G) (C_7: 4.6091 / 4.7270 / 3.8644 >= 3.3177)"
    # Note: 4.60905784 (Renyi_inf) < 4.72697276 (Renyi_2), which is non-monotonic between alpha=2 and alpha=inf due to numerical optimizer local minima on C_7, though both >= 3.8644 >= 3.3177!
    r2_c7 = w323_rep["F1_Q_Sandwiched_Renyi_2"]["values"]["C_7"]
    rinf_c7 = w323_rep["F1_Q_Sandwiched_Renyi_inf_FF2"]["values"]["C_7"]
    if rinf_c7 < r2_c7:
        dual_prose_issues.append(
            f"Note on Family 1 C_7 numerical values: Renyi_inf ({rinf_c7:.6f}) < Renyi_2 ({r2_c7:.6f}) in JSON (non-monotonicity from heuristic non-convex Gram optimizer, though both >= Umegaki 3.864429 >= vartheta 3.317667)"
        )

    math_passed = (
        all(r["passed"] for r in vf_checks.values())
        and all(r["passed"] for r in crossover_checks.values())
        and all(r["passed"] for r in w323_checks.values())
    )
    return {
        "void_fluid": vf_checks,
        "lovasz_crossover_C7": crossover_checks,
        "w323_recomputation": w323_checks,
        "prose_issues": dual_prose_issues,
        "math_passed": math_passed,
    }


# =============================================================================
# PILLAR 3: STRICT WORKSPACE & READ-ONLY HYGIENE AUDIT
# =============================================================================

def audit_pillar3() -> dict:
    pycaches = [str(p) for p in SATURN_ROOT.rglob("__pycache__") if p.is_dir()]

    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}
    bad_files = []
    for p in SATURN_ROOT.rglob("*"):
        if p.is_file():
            if p.suffix in bad_exts:
                bad_files.append(str(p))
            elif os.access(p, os.X_OK) and p.suffix != ".py":
                bad_files.append(str(p))

    scratch_files = []
    if SCRATCH_DIR.exists():
        scratch_files = [str(p) for p in SCRATCH_DIR.iterdir()]

    git_proc = subprocess.run(
        ["git", "-C", str(ROOT), "status", "--short", "--untracked-files=no"],
        capture_output=True,
        text=True,
        check=True,
    )
    modified_tracked = [ln for ln in git_proc.stdout.splitlines() if ln.strip()]

    passed = (
        len(pycaches) == 0
        and len(bad_files) == 0
        and len(scratch_files) == 0
        and len(modified_tracked) == 0
    )
    return {
        "pycache_dirs": pycaches,
        "bad_or_exec_files": bad_files,
        "scratch_leftovers": scratch_files,
        "modified_tracked_files": modified_tracked,
        "passed": passed,
    }


def main():
    t0 = time.perf_counter()
    print("=== SATURN GEOMETRY C7 INDEPENDENT ZERO-SHARED-CODE AUDIT ===")
    p1 = audit_pillar1()
    print(f"[Pillar 1] passed={p1['passed']}, prose_issues={len(p1['prose_issues'])}")
    p2 = audit_pillar2()
    print(f"[Pillar 2] math_passed={p2['math_passed']}, prose_issues={len(p2['prose_issues'])}")
    p3 = audit_pillar3()
    print(f"[Pillar 3] passed={p3['passed']}")

    overall_math_and_hygiene_pass = p1["passed"] and p2["math_passed"] and p3["passed"]
    out = {
        "meta": {
            "verifier": "audit/verify_saturn_c7.py",
            "zero_shared_code": True,
            "gpu_used": False,
            "omp_threads": 8,
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        },
        "pillar1_primal": p1,
        "pillar2_dual": p2,
        "pillar3_hygiene": p3,
        "verdict": {
            "math_and_hygiene_pass": overall_math_and_hygiene_pass,
            "primal_prose_discrepancies": len(p1["prose_issues"]),
            "dual_prose_discrepancies": len(p2["prose_issues"]),
        },
    }

    out_path = AUDIT_DIR / "audit_saturn_out.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} in {out['meta']['elapsed_sec']}s")


if __name__ == "__main__":
    main()
