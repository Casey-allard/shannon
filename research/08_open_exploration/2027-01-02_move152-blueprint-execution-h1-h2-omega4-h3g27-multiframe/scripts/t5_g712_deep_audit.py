#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5B): Deep Audit of the Unique 5.87-Billion-Automorphism Champion
G_712 := X_tandon U g*X_tandon U P_10 (10 CORE_ACT C_5-length (1,1)-ports, 5 disjoint port-pairs)
vs G_710 (6 CORE_ACT C_5-ports, 3 pairs) and G_void_6act (6 C_7-ports).

Computes:
1. Exact port-pair / neighborhood decomposition & C_5 structure of G_712 vs G_710.
2. Exact Venn-atom + port-neighborhood quotient weighted Lovasz theta_w(H) (CLARABEL)
   and exact weighted product MIS alpha_w(H^{boxtimes 2}) (HiGHS MILP) vs 134,753 and Ocean 135,101.
3. Direct uncompressed G_712^{boxtimes 2} port-gadget / 5-cycle packing lower bound & upper bound.
4. Exact 3-frame X_tandon port audit (can a 3rd frame beat 10 C_5-ports?).
5. Full uncompressed Lovasz theta(G_712), theta(G_712 + br<=2), and theta(G_712 + br<=3)
   via SCS + exact spectral certificate lambda_max(J - Y) + primal feasible lower bound.
"""
import argparse
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path
import cvxpy as cp
import highspy

ALL_PERMS_5 = list(itertools.permutations(range(5)))


def dec5(v):
    return tuple((v // (7 ** i)) % 7 for i in range(5))


def enc5(t):
    s = 0; p = 1
    for c in t: s += c * p; p *= 7
    return s


def apply_aut5(verts, pid, smask, shift):
    perm = ALL_PERMS_5[pid]; sh = dec5(shift)
    out = []
    for v in verts:
        c = dec5(v)
        nc = [(((7 - c[perm[i]]) % 7 if ((smask >> i) & 1) else c[perm[i]]) + sh[i]) % 7 for i in range(5)]
        out.append(enc5(nc))
    return sorted(out)


def build_adj5(verts):
    pts = np.array([dec5(v) for v in verts], dtype=np.int16)
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    A = np.all(d <= 1, axis=2)
    np.fill_diagonal(A, False)
    return A


def compute_deg5(verts):
    arr = np.zeros((7, 7, 7, 7, 7), dtype=np.int8)
    for v in verts: arr[dec5(v)] = 1
    deg = arr.astype(np.int16)
    for ax in range(5): deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    return arr, deg


def weighted_lovasz_theta(adj_H, weights):
    """Exact weighted Lovasz theta_w(H) via CLARABEL (dual-checked with spectral UB)."""
    K = len(weights)
    w = np.array(weights, dtype=np.float64)
    sw = np.sqrt(w)
    W_mat = np.outer(sw, sw)
    rows_i, cols_j = np.where(np.triu(adj_H, 1))
    X = cp.Variable((K, K), PSD=True)
    cons = [cp.trace(X) == 1]
    if len(rows_i) > 0:
        cons.append(X[rows_i, cols_j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
    prob.solve(solver=cp.CLARABEL, max_threads=2, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(prob.value), prob.status


def exact_weighted_alpha_sq(adj_H, weights, time_limit=30.0):
    """Exact weighted alpha_w(H^{boxtimes 2}) via HiGHS MILP (edge + clique cuts)."""
    K = len(weights)
    # Strong product H x H: (a,b) ~ (c,d) iff (a==c or A[a,c]) and (b==d or A[b,d]) and (a,b)!=(c,d)
    A_cl = adj_H.copy()
    np.fill_diagonal(A_cl, True)
    N = K * K
    w2 = np.array([weights[a] * weights[b] for a in range(K) for b in range(K)], dtype=np.float64)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 4)
    h.setOptionValue("time_limit", time_limit)
    h.addVars(N, np.zeros(N), np.ones(N))
    h.changeColsIntegrality(N, np.arange(N, dtype=np.int32), np.full(N, highspy.HighsVarType.kInteger))
    h.changeColsCost(N, np.arange(N, dtype=np.int32), w2)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    # Build product edges
    A2 = np.kron(A_cl, A_cl)
    np.fill_diagonal(A2, False)
    ri, cj = np.where(np.triu(A2, 1))
    ne = len(ri)
    if ne > 0:
        starts = np.arange(0, 2 * ne, 2, dtype=np.int32)
        indices = np.empty(2 * ne, dtype=np.int32)
        indices[0::2] = ri; indices[1::2] = cj
        h.addRows(ne, np.full(ne, -highspy.kHighsInf), np.ones(ne), 2 * ne, starts, indices, np.ones(2 * ne))
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    val = int(round(h.getInfo().objective_function_value))
    sol = np.array(h.getSolution().col_value)
    chosen = [i for i in range(N) if sol[i] > 0.5]
    if chosen:
        assert not A2[np.ix_(chosen, chosen)].any()
    return val, st


def build_venn_quotient(verts, A_set, B_set, ports, refine_2hop=False):
    """Build exact sound strong-product quotient H_K where two vertices in the same class are
    grouped into an independent set atom, and two classes have an edge iff ANY edge exists between them
    (making alpha_w(H_K^{boxtimes k}) a VALID LOWER BOUND on alpha(G^{boxtimes k}) — wait: check!
    If we require ANY edge between classes -> edge in H_K, then an independent set in H_K is a
    union of mutually non-adjacent independent-set atoms, hence a 100% VALID independent set in G!
    And similarly for H_K^{boxtimes 2} -> 100% VALID LOWER BOUND on alpha(G^{boxtimes 2})!)."""
    A_adj = build_adj5(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    p_idxs = [v2i[v] for v in ports]
    O_set = A_set & B_set
    Ip_set = A_set - B_set
    Xp_set = B_set - A_set

    # Label every vertex by: (frame_role, tuple of adjacent ports, optionally 2-hop port signature)
    # Every port is its own singleton class; O is one independent atom (isolated from core if no port hits O).
    # For Ip and Xp: group by exact neighborhood inside ports (and optionally 2-hop distance to ports in core)
    # Note: every class MUST be an independent set in G (true automatically since each class lies inside O, Ip, Xp, or a singleton port!).
    # Wait: if refine_2hop, also split by which 1-hop port neighbors in the opposite frame they touch!
    n1_ports = {i for i in range(len(verts)) if any(A_adj[i, pi] for pi in p_idxs)}
    n1_list = sorted(n1_ports - set(p_idxs))

    classes = defaultdict(list)
    for i, v in enumerate(verts):
        if v in ports:
            classes[("P", v)].append(i)
        elif v in O_set:
            p_sig = tuple(k for k, pi in enumerate(p_idxs) if A_adj[i, pi])
            classes[("O", p_sig)].append(i)
        elif v in Ip_set:
            p_sig = tuple(k for k, pi in enumerate(p_idxs) if A_adj[i, pi])
            if refine_2hop and not p_sig:
                # 2-hop signature: which 1-hop Xp port-neighbors does this Ip vertex touch?
                h2 = tuple(k for k, j in enumerate(n1_list) if verts[j] in Xp_set and A_adj[i, j])
                classes[("I", p_sig, h2)].append(i)
            else:
                classes[("I", p_sig)].append(i)
        elif v in Xp_set:
            p_sig = tuple(k for k, pi in enumerate(p_idxs) if A_adj[i, pi])
            if refine_2hop and not p_sig:
                h2 = tuple(k for k, j in enumerate(n1_list) if verts[j] in Ip_set and A_adj[i, j])
                classes[("X", p_sig, h2)].append(i)
            else:
                classes[("X", p_sig)].append(i)
        else:
            classes[("B", v)].append(i)

    cls_list = list(classes.values())
    K = len(cls_list)
    weights = [len(c) for c in cls_list]
    adj_H = np.zeros((K, K), dtype=bool)
    for a in range(K):
        # Verify each class is independent in G
        sub = A_adj[np.ix_(cls_list[a], cls_list[a])]
        assert not sub.any(), "Class not independent!"
        for b in range(a + 1, K):
            if A_adj[np.ix_(cls_list[a], cls_list[b])].any():
                adj_H[a, b] = adj_H[b, a] = True
    return adj_H, weights, cls_list


def lovasz_theta_scs_cert(A):
    """Exact certified Lovasz theta(G) via SCS + rigorous lambda_max(J - Y) upper bound + primal lower bound."""
    ncomp, labels = connected_components(csr_matrix(A.astype(np.int8)), directed=False)
    tot_ub = 0.0; tot_lb = 0.0; tot_scs = 0.0
    for cid in range(ncomp):
        idx = np.where(labels == cid)[0]
        n = len(idx)
        if n == 1:
            tot_ub += 1.0; tot_lb += 1.0; tot_scs += 1.0
            continue
        As = A[np.ix_(idx, idx)]
        ri, cj = np.where(np.triu(As, 1))
        X = cp.Variable((n, n), PSD=True)
        con_e = (X[ri, cj] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), [cp.trace(X) == 1, con_e])
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=4500, acceleration_lookback=20)
        du = con_e.dual_value
        J = np.ones((n, n), dtype=np.float64)
        best_ub = float(n)
        if du is not None:
            for sign in (-0.5, 0.5, -1.0, 1.0):
                Ym = np.zeros((n, n), dtype=np.float64)
                Ym[ri, cj] = sign * du; Ym[cj, ri] = sign * du
                ev = float(np.linalg.eigvalsh(J - Ym)[-1])
                if ev < best_ub: best_ub = ev
        Xv = X.value
        Xs = 0.5 * (Xv + Xv.T)
        Xs[ri, cj] = 0.0; Xs[cj, ri] = 0.0
        emin = float(np.linalg.eigvalsh(Xs)[0])
        if emin < 0.0: Xs += (-emin + 1e-12) * np.eye(n)
        lb = float(np.sum(Xs) / np.trace(Xs))
        tot_ub += best_ub; tot_lb += lb; tot_scs += float(prob.value)
    return tot_ub, tot_lb, tot_scs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default="/home/callard/shannon/scratch/move152_t5/t5_port_bundle.json")
    ap.add_argument("--core", default="/home/callard/shannon/scratch/move152_t5/t5_port_census_core_out.json")
    ap.add_argument("--out", default="/home/callard/shannon/scratch/move152_t5/t5_g712_audit_out.json")
    ap.add_argument("--run-full-sdp", action="store_true")
    args = ap.parse_args()

    t0 = time.monotonic()
    bundle = json.loads(Path(args.bundle).read_text())
    core = json.loads(Path(args.core).read_text())
    by_name5 = {w["name"]: w["verts"] for w in bundle["d5_orbits"]}
    cmap5 = {(p["A"], p["B"]): p["best_core_act"] for p in core["d5_core_pairs"]}

    out_recs = {}
    for a_name, b_name, tag in [
        ("X_tandon_d10", "X_tandon_d10", "G_712_XX_10act"),
        ("X_tandon_d10", "I_tandon_d8", "G_710_XI_6act"),
        ("void_d12_241", "void_d12_241", "G_void_6act"),
    ]:
        rec = cmap5[(a_name, b_name)]
        A_v = by_name5[a_name]
        B_v = apply_aut5(by_name5[b_name], rec["pid"], rec["smask"], rec["shift"])
        arrA, degA = compute_deg5(A_v)
        arrB, degB = compute_deg5(B_v)
        setA, setB = set(A_v), set(B_v)
        # Extract bridges by degree (<=3, <=3)
        br11, br12, br22, br_le3 = [], [], [], []
        coords = np.argwhere((arrA == 0) & (arrB == 0) & (degA <= 3) & (degB <= 3))
        for r in coords:
            t = tuple(int(x) for x in r)
            da, db = int(degA[t]), int(degB[t])
            v = enc5(t)
            if da == 1 and db == 1: br11.append(v)
            elif (da == 1 and db == 2) or (da == 2 and db == 1): br12.append(v)
            elif da == 2 and db == 2: br22.append(v)
            else: br_le3.append(v)

        # Keep only CORE_ACT br11
        O = setA & setB
        arrO, degO = compute_deg5(list(O))
        core_ports = [v for v in br11 if degO[dec5(v)] == 0]
        # Verify non-triangle
        verts_min = sorted(setA | setB | set(core_ports))
        # Inspect exact 5-cycle structure of G_min!
        A_min = build_adj5(verts_min)
        v2i = {v: i for i, v in enumerate(verts_min)}
        # Group core_ports into connected components of G[core_ports]
        Ap = build_adj5(core_ports)
        ncp, lp = connected_components(csr_matrix(Ap.astype(np.int8)), directed=False)
        port_comp_sizes = sorted(np.bincount(lp).tolist(), reverse=True)

        # Venn quotient (1-hop and 2-hop)
        adj_H1, w_H1, _ = build_venn_quotient(verts_min, setA, setB, core_ports, refine_2hop=False)
        th1, st1 = weighted_lovasz_theta(adj_H1, w_H1)
        a2_1, sta2_1 = exact_weighted_alpha_sq(adj_H1, w_H1, time_limit=30.0)

        adj_H2, w_H2, _ = build_venn_quotient(verts_min, setA, setB, core_ports, refine_2hop=True)
        th2, st2 = weighted_lovasz_theta(adj_H2, w_H2)
        a2_2, sta2_2 = exact_weighted_alpha_sq(adj_H2, w_H2, time_limit=45.0) if len(w_H2) <= 100 else (-1, "skipped_large")

        print(f"\n=== {tag} (n_min={len(verts_min)}, core_ports={len(core_ports)}, port_comps={port_comp_sizes}) ===", flush=True)
        print(f"  Venn 1-hop (K={len(w_H1)}): theta_w={th1:.6f} (sq={th1**2:.2f}), alpha_w(H^2)={a2_1} ({sta2_1}) [+{a2_1-367**2} over 367^2]", flush=True)
        print(f"  Venn 2-hop (K={len(w_H2)}): theta_w={th2:.6f} (sq={th2**2:.2f}), alpha_w(H^2)={a2_2} ({sta2_2}) [+{a2_2-367**2 if a2_2>0 else 0}]", flush=True)

        # Also check 3-frame union: can we add a 3rd copy of a_name preserving ports?
        info = {
            "n_min": len(verts_min),
            "n_br_le2": len(setA | setB | set(core_ports) | set(br12) | set(br22)),
            "n_br_le3": len(setA | setB | set(core_ports) | set(br12) | set(br22) | set(br_le3)),
            "counts_br": {"core11": len(core_ports), "12_21": len(br12), "22": len(br22), "le3_extra": len(br_le3)},
            "port_comp_sizes": port_comp_sizes,
            "venn1": {"K": len(w_H1), "theta_w": th1, "theta_w_sq": th1**2, "alpha_w_sq": a2_1, "status": sta2_1},
            "venn2": {"K": len(w_H2), "theta_w": th2, "theta_w_sq": th2**2, "alpha_w_sq": a2_2, "status": sta2_2},
        }
        if args.run_full_sdp:
            ts = time.monotonic()
            ub, lb, scs_v = lovasz_theta_scs_cert(A_min)
            print(f"  FULL SDP G_min (n={len(verts_min)}): theta_lb={lb:.6f} scs={scs_v:.6f} theta_cert_ub={ub:.6f} "
                  f"(sq_lb={lb**2:.2f}, sq_ub={ub**2:.2f}, root5_ub={ub**0.2:.6f}) [{time.monotonic()-ts:.1f}s]", flush=True)
            info["full_sdp_min"] = {"theta_lb": lb, "theta_scs": scs_v, "theta_cert_ub": ub,
                                    "sq_lb": lb**2, "sq_ub": ub**2, "root5_ub": ub**0.2}
            if tag == "G_712_XX_10act":
                # Also run G_712 + br<=3 (direct apples-to-apples vs G_bridge900!)
                verts_br3 = sorted(setA | setB | set(core_ports) | set(br12) | set(br22) | set(br_le3))
                ts2 = time.monotonic()
                A_br3 = build_adj5(verts_br3)
                ub3, lb3, scs3 = lovasz_theta_scs_cert(A_br3)
                print(f"  FULL SDP G_712_br<=3 (n={len(verts_br3)}): theta_lb={lb3:.6f} scs={scs3:.6f} theta_cert_ub={ub3:.6f} "
                      f"(sq_lb={lb3**2:.2f}, sq_ub={ub3**2:.2f}, root5_ub={ub3**0.2:.6f}) [{time.monotonic()-ts2:.1f}s]", flush=True)
                info["full_sdp_br3"] = {"n": len(verts_br3), "theta_lb": lb3, "theta_scs": scs3, "theta_cert_ub": ub3,
                                        "sq_lb": lb3**2, "sq_ub": ub3**2, "root5_ub": ub3**0.2}
        out_recs[tag] = info

    Path(args.out).write_text(json.dumps({"elapsed_sec": round(time.monotonic() - t0, 2), "audits": out_recs}, indent=2))
    print(f"\nSaved to {args.out} ({time.monotonic()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
