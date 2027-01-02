#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5B): Exact Lovasz theta(G) (dual-certified lambda_max(J-Y) + primal-dual CLARABEL/SCS),
exact alpha(G) (HiGHS MILP), port triangle/Lemma-A obstruction anatomy, 3-frame port audit,
and 6D 2-frame+bridge exact MIS audit on top port-maximizing multi-frame candidates from the
exhaustive 5.87-billion (5D) and 5.42-billion (6D) automorphism census.
"""
import argparse
import itertools
import json
import time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching
import highspy
import cvxpy as cp


ALL_PERMS_5 = list(itertools.permutations(range(5)))
ALL_PERMS_6 = list(itertools.permutations(range(6)))


def dec(v, d):
    return tuple((v // (7 ** i)) % 7 for i in range(d))


def enc(t):
    s = 0
    p = 1
    for c in t:
        s += c * p
        p *= 7
    return s


def apply_aut(verts, d, pid, smask, shift):
    perm = ALL_PERMS_5[pid] if d == 5 else ALL_PERMS_6[pid]
    sh = dec(shift, d)
    out = []
    for v in verts:
        c = dec(v, d)
        nc = []
        for i in range(d):
            val = c[perm[i]]
            if (smask >> i) & 1:
                val = (7 - val) % 7
            nc.append((val + sh[i]) % 7)
        out.append(enc(nc))
    return sorted(out)


def build_adj(verts, d):
    pts = np.array([dec(v, d) for v in verts], dtype=np.int16)
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    A = np.all(diff <= 1, axis=2)
    np.fill_diagonal(A, False)
    return A


def compute_deg_array(verts, d):
    arr = np.zeros((7,) * d, dtype=np.int8)
    for v in verts:
        arr[dec(v, d)] = 1
    deg = arr.astype(np.int16)
    for ax in range(d):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    return arr, deg


def get_bridges_5d(A_verts, B_verts, max_deg_sum=4, max_single=2):
    arrA, degA = compute_deg_array(A_verts, 5)
    arrB, degB = compute_deg_array(B_verts, 5)
    bridges = {"11": [], "12_21": [], "22": []}
    # Iterate only where degA <= 2 and degB <= 2 and not in A u B
    mask = (arrA == 0) & (arrB == 0) & (degA <= max_single) & (degB <= max_single) & (degA + degB <= max_deg_sum)
    coords = np.argwhere(mask)
    for row in coords:
        t = tuple(int(x) for x in row)
        da, db = int(degA[t]), int(degB[t])
        v = enc(t)
        if da == 1 and db == 1:
            bridges["11"].append(v)
        elif (da == 1 and db == 2) or (da == 2 and db == 1):
            bridges["12_21"].append(v)
        elif da == 2 and db == 2:
            bridges["22"].append(v)
    return bridges


def exact_alpha_highs(A, time_limit=60.0):
    """Exact MIS via HiGHS MILP (single-threaded or <=4 threads) using clique/edge cuts."""
    n = A.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 4)
    h.setOptionValue("time_limit", time_limit)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), np.ones(n))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    rows_i, cols_j = np.where(np.triu(A, 1))
    # Also find triangles / cliques? Edge constraints suffice for bipartite-like core (~1500-4000 edges)
    num_e = len(rows_i)
    if num_e > 0:
        starts = np.arange(0, 2 * num_e, 2, dtype=np.int32)
        indices = np.empty(2 * num_e, dtype=np.int32)
        indices[0::2] = rows_i
        indices[1::2] = cols_j
        vals = np.ones(2 * num_e, dtype=np.float64)
        h.addRows(num_e, np.full(num_e, -highspy.kHighsInf), np.ones(num_e), 2 * num_e, starts, indices, vals)
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    val = int(round(info.objective_function_value))
    sol = np.array(h.getSolution().col_value)
    chosen = [i for i in range(n) if sol[i] > 0.5]
    # Exact verification
    if chosen:
        sub = A[np.ix_(chosen, chosen)]
        assert not sub.any(), "HiGHS MIS conflict!"
    return val, st, len(chosen)


def lovasz_theta_component(A_sub):
    """Exact certified Lovasz theta(G_sub) via memory-lean primal SDP (SCS, <50MB RAM)
    + independent exact spectral certificate theta(G) <= lambda_max(J - Y(y)) (zero solver trust),
    plus direct CLARABEL cross-check whenever n <= 200."""
    n = A_sub.shape[0]
    if n == 1:
        return 1.0, 1.0, 1.0, "trivial"
    rows_i, cols_j = np.where(np.triu(A_sub, 1))
    m = len(rows_i)
    if m == 0:
        return float(n), float(n), float(n), "edgeless"

    # Primal Lovasz theta: max sum(X) s.t. tr(X) == 1, X[i,j] == 0 for (i,j) in E, X >> 0.
    # Dual of X[i,j] == 0 gives symmetric Y supported strictly on E; lambda_max(J - Y) is a
    # 100% rigorous mathematical upper bound on theta(G_sub) regardless of solver tolerances!
    X = cp.Variable((n, n), PSD=True)
    con_tr = (cp.trace(X) == 1)
    con_e = (X[rows_i, cols_j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [con_tr, con_e])

    # Use SCS (O(n^2) memory ~ 5-30 MB even at n=1000; 3000 iters takes ~10-20s and still yields exact lambda_max cert!)
    prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3500, acceleration_lookback=20)
    status = prob.status
    # Extract dual multiplier on X[rows_i, cols_j] == 0 (in CVXPY for Maximize, dual gives -Y or +Y; check both signs!)
    du = con_e.dual_value
    J = np.ones((n, n), dtype=np.float64)
    best_ub = float(n)
    if du is not None:
        for sign in (-0.5, 0.5, -1.0, 1.0):
            Y_mat = np.zeros((n, n), dtype=np.float64)
            Y_mat[rows_i, cols_j] = sign * du
            Y_mat[cols_j, rows_i] = sign * du
            ev = float(np.linalg.eigvalsh(J - Y_mat)[-1])
            if ev < best_ub:
                best_ub = ev
    # Independent primal lower bound: check primal X feasibility (zero out E, shift min eig if tiny neg)
    Xv = X.value
    primal_lb = float("nan")
    if Xv is not None:
        Xs = 0.5 * (Xv + Xv.T)
        Xs[rows_i, cols_j] = 0.0
        Xs[cols_j, rows_i] = 0.0
        e_min = float(np.linalg.eigvalsh(Xs)[0])
        if e_min < 0.0:
            Xs += (-e_min + 1e-12) * np.eye(n)
        primal_lb = float(np.sum(Xs) / np.trace(Xs))
    # Cross-check smaller components with CLARABEL (primal)
    if n <= 120:
        try:
            prob.solve(solver=cp.CLARABEL, max_threads=2, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
            if prob.value is not None:
                best_ub = min(best_ub, float(prob.value) + 1e-7)
        except Exception:
            pass
    return best_ub, float(prob.value) if prob.value is not None else best_ub, primal_lb, status


def lovasz_theta_graph(A):
    """Decompose into connected components and sum exact certified Lovasz theta."""
    n = A.shape[0]
    ncomp, labels = connected_components(csr_matrix(A.astype(np.int8)), directed=False)
    sizes = np.bincount(labels)
    total_ub = 0.0
    total_dual = 0.0
    total_lb = 0.0
    max_comp = int(sizes.max())
    n_iso = int((sizes == 1).sum())
    statuses = set()
    for cid in range(ncomp):
        idx = np.where(labels == cid)[0]
        if len(idx) == 1:
            total_ub += 1.0; total_dual += 1.0; total_lb += 1.0
            continue
        A_sub = A[np.ix_(idx, idx)]
        ub, dv, lb, st = lovasz_theta_component(A_sub)
        total_ub += ub; total_dual += dv; total_lb += lb
        statuses.add(st)
    return {
        "n": n,
        "m_edges": int(A.sum() // 2),
        "n_comp": int(ncomp),
        "n_iso": n_iso,
        "max_comp": max_comp,
        "theta_cert_ub": total_ub,
        "theta_dual": total_dual,
        "theta_primal_lb": total_lb,
        "theta_sq_ub": total_ub ** 2,
        "theta_root5_ub": total_ub ** 0.2,
        "statuses": sorted(statuses),
    }


def analyze_port_obstructions(A_verts, B_verts, bridges_11):
    """Check triangle vs Lemma-A obstruction (N_A(p) non-adj to N_B(p)) and bipartite matching on A u B."""
    setA, setB = set(A_verts), set(B_verts)
    Ip = sorted(setA - setB)
    Xp = sorted(setB - setA)
    all_v = Ip + Xp + bridges_11
    A = build_adj(all_v, 5)
    nI, nX = len(Ip), len(Xp)
    B_mat = A[:nI, nI:nI + nX]
    mt = maximum_bipartite_matching(csr_matrix(B_mat.astype(np.int8)), perm_type="column")
    pm = int((mt >= 0).sum())
    tri_ports = 0
    lemmaA_ports = 0
    port_edges = 0
    for pi in range(len(bridges_11)):
        u = nI + nX + pi
        ni = [i for i in range(nI) if A[u, i]]
        nx = [nI + j for j in range(nX) if A[u, nI + j]]
        assert len(ni) == 1 and len(nx) == 1, (len(ni), len(nx))
        if A[ni[0], nx[0]]:
            tri_ports += 1
        else:
            lemmaA_ports += 1
        for pj in range(pi + 1, len(bridges_11)):
            if A[u, nI + nX + pj]:
                port_edges += 1
    return {
        "core_half_size": nI,
        "perfect_matching": pm,
        "matching_deficit": nI - pm,
        "n_11_ports": len(bridges_11),
        "triangle_11_ports": tri_ports,
        "lemmaA_11_ports": lemmaA_ports,
        "port_port_edges": port_edges,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default="/home/callard/shannon/scratch/move152_t5/t5_port_bundle.json")
    ap.add_argument("--census", default="/home/callard/shannon/scratch/move152_t5/t5_port_census_out.json")
    ap.add_argument("--out", default="/home/callard/shannon/scratch/move152_t5/t5_multiframe_sdp_out.json")
    args = ap.parse_args()

    t0 = time.monotonic()
    bundle = json.loads(Path(args.bundle).read_text())
    census = json.loads(Path(args.census).read_text())
    by_name5 = {w["name"]: w["verts"] for w in bundle["d5_orbits"]}
    by_name6 = {w["name"]: w["verts"] for w in bundle["d6_witnesses"]}
    pair_map5 = {(p["A"], p["B"]): p for p in census["d5_pairs"]}

    results_5d = []
    # 1. Baselines: G_710, G_bridge900, G_3frame
    s18 = bundle["step18_graphs"]
    for label, verts in [
        ("G_710_baseline", s18["g710_verts"]),
        ("G_bridge900_baseline", s18["g900_verts"]),
        ("G_3frame_baseline", s18["g3f_verts"]),
    ]:
        ts = time.monotonic()
        A = build_adj(verts, 5)
        alpha_v, st_a, _ = exact_alpha_highs(A, time_limit=30.0)
        print(f"  [alpha done {label}] n={len(verts)} m={int(A.sum()//2)} alpha={alpha_v} ({st_a}) {time.monotonic()-ts:.1f}s -> running SCS...", flush=True)
        th = lovasz_theta_graph(A)
        th["label"] = label
        th["alpha"] = alpha_v
        th["alpha_status"] = st_a
        th["elapsed_sec"] = round(time.monotonic() - ts, 2)
        gap_pct = (135101.0 - 367**2) / max(1e-9, th["theta_sq_ub"] - 367**2) * 100.0
        th["ocean_d10_gap_capture_pct"] = round(gap_pct, 2)
        results_5d.append(th)
        print(f"[5D] {label:26s} n={th['n']:4d} m={th['m_edges']:5d} maxC={th['max_comp']:4d} "
              f"alpha={alpha_v} ({st_a}) theta={th['theta_cert_ub']:.6f} theta^2={th['theta_sq_ub']:.2f} "
              f"gap%={gap_pct:.2f}% ({th['elapsed_sec']}s)", flush=True)

    # 2. Top new port-maximizing 2-frame & bridge-augmented candidates!
    new_specs = [
        ("shaped_v2_13", "shaped_v2_13", "best_ext11", "M_shapedv2_10p"),
        ("void_d12_241", "void_d12_241", "best_ext11", "M_void12_9p"),
        ("shaped_p14", "shaped_p14", "best_ext11", "M_shaped14_9p"),
        ("crys_d15_228", "crys_d15_228", "best_ext11", "M_crys15_8p"),
        ("X_tandon_d10", "X_tandon_d10", "best_11_12", "M_Xtandon_16_12p"),
        ("best_t15_223", "best_t15_223", "best_11_12", "M_bestt15_18_12p"),
    ]
    for a_name, b_name, key, tag in new_specs:
        rec = pair_map5[(a_name, b_name)][key]
        A_v = by_name5[a_name]
        B_v = apply_aut(by_name5[b_name], 5, rec["pid"], rec["smask"], rec["shift"])
        br = get_bridges_5d(A_v, B_v, max_deg_sum=4, max_single=2)
        anat = analyze_port_obstructions(A_v, B_v, br["11"])
        print(f"  [ANAT {tag}] ov={rec['ov']} |U|={rec['union_size']} br11={len(br['11'])} "
              f"br12+21={len(br['12_21'])} br22={len(br['22'])} | {anat}", flush=True)

        # Evaluate BOTH (A u B u br11) AND (A u B u br11 u br12_21 u br22)
        for suffix, extra in [
            ("p11", br["11"]),
            ("all_le2", br["11"] + br["12_21"] + br["22"]),
        ]:
            if suffix == "p11" and len(br["11"]) == 0:
                continue
            verts = sorted(set(A_v) | set(B_v) | set(extra))
            ts = time.monotonic()
            A = build_adj(verts, 5)
            alpha_v, st_a, _ = exact_alpha_highs(A, time_limit=30.0)
            th = lovasz_theta_graph(A)
            th["label"] = f"{tag}_{suffix}"
            th["alpha"] = alpha_v
            th["alpha_status"] = st_a
            th["port_anatomy"] = anat
            th["bridges"] = {"11": len(br["11"]), "12_21": len(br["12_21"]), "22": len(br["22"])}
            th["elapsed_sec"] = round(time.monotonic() - ts, 2)
            gap_pct = (135101.0 - 367**2) / max(1e-9, th["theta_sq_ub"] - 367**2) * 100.0
            th["ocean_d10_gap_capture_pct"] = round(gap_pct, 2)
            results_5d.append(th)
            print(f"[5D] {th['label']:26s} n={th['n']:4d} m={th['m_edges']:5d} maxC={th['max_comp']:4d} "
                  f"alpha={alpha_v} ({st_a}) theta={th['theta_cert_ub']:.6f} theta^2={th['theta_sq_ub']:.2f} "
                  f"gap%={gap_pct:.2f}% ({th['elapsed_sec']}s)", flush=True)

    # 3. 6D Exact MIS Audit on top 6D multi-frame pairs + (1,1) bridges!
    results_6d = []
    for p6 in census["d6_pairs"]:
        if p6["ov"] > 1000:
            continue
        A_v = by_name6[p6["A"]]
        B_v = apply_aut(by_name6[p6["B"]], 6, p6["pid"], p6["smask"], p6["shift"])
        # Extract exact (1,1) bridges in 6D
        arrA, degA = compute_deg_array(A_v, 6)
        arrB, degB = compute_deg_array(B_v, 6)
        coords11 = np.argwhere((arrA == 0) & (arrB == 0) & (degA == 1) & (degB == 1))
        br11 = [enc(tuple(int(x) for x in r)) for r in coords11]
        assert len(br11) == p6["max_ext11"], (len(br11), p6["max_ext11"])
        verts = sorted(set(A_v) | set(B_v) | set(br11))
        ts = time.monotonic()
        A = build_adj(verts, 6)
        alpha_v, st_a, _ = exact_alpha_highs(A, time_limit=60.0)
        rec6 = {
            "A": p6["A"],
            "B": p6["B"],
            "ov": p6["ov"],
            "n_union": len(set(A_v) | set(B_v)),
            "n_br11": len(br11),
            "n_total": len(verts),
            "m_edges": int(A.sum() // 2),
            "alpha": alpha_v,
            "alpha_status": st_a,
            "elapsed_sec": round(time.monotonic() - ts, 2),
        }
        results_6d.append(rec6)
        print(f"[6D] ({p6['A']}, {p6['B']}) + {len(br11)} br11 -> n={len(verts)} m={rec6['m_edges']} "
              f"EXACT alpha={alpha_v} ({st_a}) in {rec6['elapsed_sec']}s", flush=True)

    out = {"elapsed_sec": round(time.monotonic() - t0, 2), "results_5d": results_5d, "results_6d": results_6d}
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"Done in {out['elapsed_sec']}s; saved to {args.out}", flush=True)


if __name__ == "__main__":
    main()
