#!/usr/bin/env python3
"""Support-projection / rank / trace / orthogonality inventory of the prior
round-2 near-candidates on C7 strong C7, m=11.  Read-only inputs, write only
in this agent directory.  No candidate is a code; see README for status."""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common_struct as cs

from common_struct import c7sq, NV, M, CLIQUES, VERT, clean, qstats, rank_count

OUT = cs.OUT
LOG = []
t_start = time.time()

def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)

def analyze(name, rho, betas):
    rec = {"name": name}
    t0 = time.time()
    rho_h = cs.herm(rho)
    b = cs.herm(betas)
    m, nv, r, _ = b.shape
    rec["m"] = m; rec["r"] = r; rec["matrix_dim_r"] = r
    rec["local_dim_d"] = float(np.sqrt(r))

    # --- independent verifier residual (frozen prior c7sq.verify_ensemble) ---
    ver = c7sq.verify_ensemble(rho, betas)
    rec["verify_ensemble"] = clean(ver)

    # --- rho spectrum ---
    ev_rho = np.linalg.eigvalsh(rho_h)
    rec["rho"] = {
        "eigs_asc": [float(x) for x in ev_rho],
        "min_eig": float(ev_rho.min()), "max_eig": float(ev_rho.max()),
        "trace": float(np.trace(rho_h).real),
        "rank_rel1e-6": rank_count(ev_rho, 1e-6), "rank_rel1e-9": rank_count(ev_rho, 1e-9),
        "rank_rel1e-12": rank_count(ev_rho, 1e-12),
        "rank_abs1e-9": rank_count(ev_rho, 1e-9, relative=False),
    }

    # --- per-block spectra, ranks, traces ---
    ev = np.linalg.eigvalsh(b)  # (m, nv, r), ascending
    rec["min_eig_beta"] = float(ev[:, :, 0].min())
    rec["max_eig_beta"] = float(ev[:, :, -1].max())
    traces = np.trace(b, axis1=2, axis2=3).real  # (m,nv)
    rec["trace_sums_per_message_max_dev"] = float(np.max(np.abs(traces.sum(axis=1) - np.trace(rho_h).real)))
    rec["trace_per_message"] = {str(i): [float(x) for x in traces[i]] for i in range(m)}
    rec["trace_global"] = qstats(traces)

    rank_defs = {
        "rel1e-6": dict(tol=1e-6, relative=True),
        "rel1e-9": dict(tol=1e-9, relative=True),
        "rel1e-12": dict(tol=1e-12, relative=True),
        "abs1e-6": dict(tol=1e-6, relative=False),
        "abs1e-9": dict(tol=1e-9, relative=False),
        "abs1e-12": dict(tol=1e-12, relative=False),
    }
    ranks = {}
    for dname, kw in rank_defs.items():
        rr = np.zeros((m, nv), dtype=int)
        for i in range(m):
            for u in range(nv):
                rr[i, u] = rank_count(ev[i, u], kw["tol"], relative=kw["relative"])
        ranks[dname] = rr
    rank_summary = {}
    for dname, rr in ranks.items():
        vs = rr.sum(axis=0)  # per vertex sum over messages
        ms = rr.sum(axis=1)  # per message sum over vertices
        hist = {str(int(k)): int(np.sum(rr == k)) for k in sorted(set(rr.ravel().tolist()))}
        rank_summary[dname] = {
            "total_rank_sum": int(rr.sum()),
            "rank_histogram": hist,
            "per_vertex_rank_sum": {"min": int(vs.min()), "max": int(vs.max()),
                                    "mean": float(vs.mean()),
                                    "overfull_count_gt_r": int(np.sum(vs > r)),
                                    "tight_count_eq_r": int(np.sum(vs == r)),
                                    "slack_count_lt_r": int(np.sum(vs < r)),
                                    "sum_overfull_excess": int(np.sum(np.maximum(vs - r, 0))),
                                    "values": [int(x) for x in vs]},
            "per_message_rank_sum": {"min": int(ms.min()), "max": int(ms.max()),
                                     "mean": float(ms.mean()),
                                     "below_r_count": int(np.sum(ms < r)),
                                     "values": [int(x) for x in ms]},
        }
    rec["rank_summary"] = rank_summary

    # effective ranks and trace concentration
    tr2 = np.einsum('iuab,iuba->iu', b, b).real  # Tr(beta^2)
    eff = np.where(tr2 > 0, traces ** 2 / np.maximum(tr2, 1e-300), 0.0)
    rec["effective_rank_per_block"] = qstats(eff)
    # per-message trace entropy / effective number of sites
    ent = []
    for i in range(m):
        p = np.maximum(traces[i], 0.0)
        s = p.sum()
        if s > 0:
            p = p / s
            nz = p[p > 0]
            H = float(-np.sum(nz * np.log(nz)))
        else:
            H = 0.0
        ent.append({"entropy_nats": H, "effective_sites": float(np.exp(H)),
                    "max_trace": float(traces[i].max()),
                    "min_trace": float(traces[i].min()),
                    "count_gt_1e-6": int(np.sum(traces[i] > 1e-6)),
                    "count_gt_1e-3": int(np.sum(traces[i] > 1e-3))})
    rec["message_trace_concentration"] = ent

    # --- a_i^u = Tr(rho^{-1} beta_i^u) on support(rho) ---
    evr, Ur = np.linalg.eigh(rho_h)
    supp = evr > 1e-12 * max(evr.max(), 1e-300)
    rec["rho_support_dim_at1e-12rel"] = int(supp.sum())
    if supp.any():
        invsqrt = (Ur[:, supp] * (1.0 / np.sqrt(evr[supp]))[None, :]) @ Ur[:, supp].conj().T
        a = np.einsum('ab,iubc,cd->iuad', invsqrt, b, invsqrt.conj())
        # actually A = rho^{-1/2} beta rho^{-1/2}; trace
        a_tr = np.einsum('iuad,da->iu', a, np.eye(r, dtype=complex)).real
        rec["rho_inv_weighted_trace"] = {
            "per_message_sum_min": float(a_tr.sum(axis=1).min()),
            "per_message_sum_max": float(a_tr.sum(axis=1).max()),
            "rank_rho": int(supp.sum()),
            "max_a": float(a_tr.max()), "min_a": float(a_tr.min()),
        }
    # leakage outside support(rho): trivial since sum=rho, measure numerically
    if supp.any() and (~supp).any():
        Pperp = Ur[:, ~supp] @ Ur[:, ~supp].conj().T
        leak = np.einsum('ab,iubc,cd->iuad', Pperp, b, Pperp)
        lk = np.sqrt(np.einsum('iuad,iuda->iu', leak, leak).real)
        rec["range_rho_leakage_fro"] = {"max": float(lk.max()), "mean": float(lk.mean())}
    else:
        rec["range_rho_leakage_fro"] = {"max": 0.0, "mean": 0.0}

    # --- clique rank / trace budget ---
    clique_rec = {}
    tr_rho = float(np.trace(rho_h).real)
    Rmin_list = []
    Rtr_list = []
    for dname in ("rel1e-9", "rel1e-6", "abs1e-10"):
        if dname == "abs1e-10":
            # compute ranks with abs tol 1e-10
            rr = np.zeros((m, nv), dtype=int)
            for i in range(m):
                for u in range(nv):
                    rr[i, u] = rank_count(ev[i, u], 1e-10, relative=False)
        else:
            rr = ranks[dname]
        sums = []
        Btr_sum = []
        for Q in CLIQUES:
            BQ = b[:, Q, :, :].sum(axis=1)  # (m,r,r)
            # rank of each B_i(Q)
            evq = np.linalg.eigvalsh(cs.herm(BQ))
            rk = np.array([rank_count(evq[i], 1e-9, relative=True) for i in range(m)])
            sums.append(int(rk.sum()))
            Btr_sum.append(float(np.trace(BQ.sum(axis=0)).real))
        sums = np.array(sums)
        clique_rec[dname] = {
            "rank_sum_min": int(sums.min()), "rank_sum_max": int(sums.max()),
            "rank_sum_mean": float(sums.mean()),
            "overfull_count_gt_r": int(np.sum(sums > r)),
            "tight_count_eq_r": int(np.sum(sums == r)),
            "histogram": {str(int(k)): int(np.sum(sums == k)) for k in sorted(set(sums.tolist()))},
        }
    # R_Q = rho - sum_i sum_{u in Q} beta_i^u  (PSD necessary; sum_Q Tr R_Q = 49-4m)
    for Q in CLIQUES:
        SQ = b[:, Q, :, :].sum(axis=(0, 1))
        RQ = rho_h - SQ
        evR = np.linalg.eigvalsh(cs.herm(RQ))
        Rmin_list.append(float(evR.min()))
        Rtr_list.append(float(np.trace(RQ).real))
    Rmin = np.array(Rmin_list); Rtr = np.array(Rtr_list)
    rec["clique_operator"] = {
        "n_cliques": len(CLIQUES),
        "R_Q_min_eig": qstats(Rmin),
        "R_Q_trace": qstats(Rtr),
        "R_Q_count_min_eig_below_-1e-10": int(np.sum(Rmin < -1e-10)),
        "R_Q_count_min_eig_below_-1e-12": int(np.sum(Rmin < -1e-12)),
        "sum_trace_R_Q": float(Rtr.sum()),
        "theoretical_sum_trace_49_minus_4m": 49 - 4 * m,
    }

    # --- support projections & orthogonality saturation ---
    evecs = np.linalg.eigh(b)[1]  # (m,nv,r,r)
    bnorm2 = np.einsum('iuab,iuba->iu', b, b).real
    bnorm = np.sqrt(np.maximum(bnorm2, 0.0))

    def projection_metrics(dname, abs_tol=None, rel_tol=1e-9):
        # build support projection per block
        if abs_tol is not None:
            mask = ev > abs_tol
        else:
            mask = ev > rel_tol * np.maximum(ev[:, :, -1:], 1e-300)
        P = np.einsum('iuab,iubc->iuac', evecs * mask[:, :, None, :], np.swapaxes(evecs.conj(), -1, -2))
        # verify P hermitian projector approx
        proj_err = float(np.max(np.abs(P @ P - P))) if False else None
        # loop over i<j, confusable ordered pairs
        overlaps = []
        proddiff = []
        prod_rel = []
        same_site_ov = []
        adj_ov = []
        worst = []
        for i in range(m):
            for j in range(i + 1, m):
                mx_pair = 0.0
                mx_info = None
                for u in range(nv):
                    vs = np.nonzero(M[u] > 0)[0]
                    # projector overlaps for all confusable v
                    Pi = P[i, u]
                    Pj = P[j, vs]
                    ov = np.einsum('ab,kba->k', Pi, Pj).real
                    overlaps.extend(ov.tolist())
                    # product residual norms
                    Pr = b[i, u] @ b[j, vs]
                    n2 = np.einsum('kab,kab->k', np.swapaxes(Pr.conj(), -1, -2), Pr).real
                    nr = np.sqrt(np.maximum(n2, 0.0))
                    prod_abs = nr
                    denom = np.maximum(bnorm[i, u] * bnorm[j, vs], 1e-300)
                    rel = np.where(bnorm[i, u] * bnorm[j, vs] > 0, nr / denom, 0.0)
                    prod_rel.extend(rel.tolist())
                    for k, v in enumerate(vs):
                        if v == u:
                            same_site_ov.append(float(ov[k]))
                        else:
                            adj_ov.append(float(ov[k]))
                    if nr.max() > mx_pair:
                        kbest = int(np.argmax(nr))
                        mx_pair = float(nr[kbest])
                        mx_info = [i, j, int(u), int(vs[kbest]), mx_pair, float(ov[kbest]), float(rel[kbest])]
                worst.append(mx_info)
        ov = np.array(overlaps); rel = np.array(prod_rel)
        worst_sorted = sorted(worst, key=lambda x: -x[4])
        res = {
            "support_rank_rule": dname,
            "n_blocks_nonzero_support": int((mask.any(axis=2)).sum()),
            "n_confusable_pairs_i_lt_j": int(len(overlaps)),
            "overlap_Tr_PiPj": {
                "max": float(ov.max()), "mean": float(ov.mean()), "median": float(np.median(ov)),
                "count_gt_1e-8": int(np.sum(ov > 1e-8)),
                "count_gt_1e-4": int(np.sum(ov > 1e-4)),
                "count_saturated_le_1e-8": int(np.sum(ov <= 1e-8)),
                "count_saturated_le_1e-10": int(np.sum(ov <= 1e-10)),
            },
            "overlap_same_site_u_eq_v": {"max": float(np.max(same_site_ov)) if same_site_ov else 0.0,
                                          "count_gt_1e-8": int(np.sum(np.array(same_site_ov) > 1e-8)),
                                          "n": len(same_site_ov)},
            "overlap_adjacent_u_neq_v": {"max": float(np.max(adj_ov)) if adj_ov else 0.0,
                                          "count_gt_1e-8": int(np.sum(np.array(adj_ov) > 1e-8)),
                                          "n": len(adj_ov)},
            "relative_product_norm_among_confusable": {
                "max": float(rel.max()), "median": float(np.median(rel)),
                "count_le_1e-8": int(np.sum(rel <= 1e-8)),
                "count_gt_1e-4": int(np.sum(rel > 1e-4)),
                "count_gt_1e-2": int(np.sum(rel > 1e-2)),
            },
            "top10_offenders_by_abs_product": [
                {"i": int(i), "j": int(j), "u": int(u), "v": int(v),
                 "prod_fro": float(pr), "proj_overlap": float(ovv), "prod_rel": float(rr)}
                for (i, j, u, v, pr, ovv, rr) in worst_sorted[:10]
            ],
        }
        return res

    rec["clique_rank_budget"] = clique_rec

    rec["support_orthogonality"] = {
        "rel1e-9": projection_metrics("rel1e-9"),
        "rel1e-6": projection_metrics("rel1e-6"),
        "abs1e-10": projection_metrics("abs1e-10", abs_tol=1e-10),
    }

    # --- block product statistics over all ordered confusable pairs i<j ---
    abs_vals = []
    rel_vals = []
    same_vals = []
    adj_vals = []
    for i in range(m):
        for j in range(i + 1, m):
            Pr = np.einsum('uab,uvbc->uvac', b[i], M[:, :, None, None] * b[j]) if False else None
            # loop u over 9 vs
            for u in range(nv):
                vs = np.nonzero(M[u] > 0)[0]
                P = b[i, u] @ b[j, vs]
                n2 = np.einsum('kab,kab->k', np.swapaxes(P.conj(), -1, -2), P).real
                nr = np.sqrt(np.maximum(n2, 0.0))
                abs_vals.extend(nr.tolist())
                denom = bnorm[i, u] * bnorm[j, vs]
                rel = np.where(denom > 0, nr / np.maximum(denom, 1e-300), 0.0)
                rel_vals.extend(rel.tolist())
                for k, v in enumerate(vs):
                    (same_vals if v == u else adj_vals).append(float(nr[k]))
    abs_vals = np.array(abs_vals); rel_vals = np.array(rel_vals)
    rec["cross_product_all_confusable"] = {
        "n_constraints": int(len(abs_vals)),
        "abs_fro": {"max": float(abs_vals.max()), "median": float(np.median(abs_vals)),
                    "mean": float(abs_vals.mean()),
                    "count_le_1e-12": int(np.sum(abs_vals <= 1e-12)),
                    "count_le_1e-9": int(np.sum(abs_vals <= 1e-9)),
                    "count_le_1e-6": int(np.sum(abs_vals <= 1e-6)),
                    "min": float(abs_vals.min())},
        "relative_fro": {"max": float(rel_vals.max()), "median": float(np.median(rel_vals)),
                         "count_le_1e-12": int(np.sum(rel_vals <= 1e-12)),
                         "count_le_1e-8": int(np.sum(rel_vals <= 1e-8)),
                         "count_gt_1e-4": int(np.sum(rel_vals > 1e-4)),
                         "count_gt_1e-2": int(np.sum(rel_vals > 1e-2))},
        "same_site_u_eq_v": {"max": float(np.max(same_vals)), "median": float(np.median(same_vals)),
                             "n": len(same_vals),
                             "count_le_1e-12": int(np.sum(np.array(same_vals) <= 1e-12))},
        "adjacent_u_neq_v": {"max": float(np.max(adj_vals)), "median": float(np.median(adj_vals)),
                             "n": len(adj_vals),
                             "count_le_1e-12": int(np.sum(np.array(adj_vals) <= 1e-12))},
        "sum_squared_products_2x": float(2.0 * np.sum(abs_vals ** 2)),
    }
    # non-confusable control (unconstrained pairs): product magnitudes
    nonconf = []
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(nv):
                vs = np.nonzero(M[u] == 0)[0]
                P = b[i, u] @ b[j, vs]
                n2 = np.einsum('kab,kab->k', np.swapaxes(P.conj(), -1, -2), P).real
                nonconf.extend(np.sqrt(np.maximum(n2, 0.0)).tolist())
    nonconf = np.array(nonconf)
    rec["cross_product_nonconfusable_control"] = {
        "n": int(len(nonconf)), "max": float(nonconf.max()),
        "median": float(np.median(nonconf)), "mean": float(nonconf.mean()),
    }

    # --- Hilbert-Schmidt Gram matrix of the 539 effects (raw, un-averaged) ---
    V = b.reshape(m * nv, r * r)
    G = V @ V.conj().T
    G = 0.5 * (G + G.conj().T)
    evg = np.linalg.eigvalsh(G)
    evg = np.sort(evg)[::-1]
    rec["hs_gram_raw"] = {
        "dim": int(m * nv),
        "trace": float(evg.sum()),
        "trace_G2": float(np.sum(evg ** 2)),
        "max_eig": float(evg[0]),
        "min_eig": float(evg[-1]),
        "rank_rel1e-6": int(np.sum(evg > 1e-6 * evg[0])),
        "rank_rel1e-9": int(np.sum(evg > 1e-9 * evg[0])),
        "rank_rel1e-12": int(np.sum(evg > 1e-12 * evg[0])),
        "rank_abs1e-12": int(np.sum(evg > 1e-12)),
        "top10_eigs": [float(x) for x in evg[:10]],
        "eigenvalues_full": [float(x) for x in evg],
    }
    rec["elapsed_sec"] = round(time.time() - t0, 3)
    return rec

def main():
    out = {"script": "01_support_inventory.py", "agent": "qd-p2-w16",
           "status": "numerical_diagnostics_not_code", "candidates": {}}
    path = os.path.join(OUT, "support_inventory.json")
    only = os.environ.get("ONLY")
    for name, rel, grp in cs.CANDIDATES:
        if only and only != name:
            continue
        rho, betas, rel2, grp2 = cs.load_cand(name)
        P(f"=== {name}  r={rho.shape[0]}  group={grp} ===")
        rec = analyze(name, rho, betas)
        rec["source_relpath"] = rel2
        rec["group"] = grp2
        out["candidates"][name] = rec
        P("  residual_metric=%.6e  sum=%.5e  min_eig_beta=%.3e" % (
            rec["verify_ensemble"]["residual_metric"],
            rec["verify_ensemble"]["sum_residual"],
            rec["verify_ensemble"]["min_eig_beta"]))
        for dn in ("rel1e-9", "abs1e-12"):
            rs = rec["rank_summary"][dn]
            P("  rank[%s]: hist=%s  vertex_sum=%d..%d overfull=%d/%d" % (
                dn, rs["rank_histogram"],
                rs["per_vertex_rank_sum"]["min"], rs["per_vertex_rank_sum"]["max"],
                rs["per_vertex_rank_sum"]["overfull_count_gt_r"], NV))
        so = rec["support_orthogonality"]["rel1e-9"]
        P("  support(rel1e-9): overlap max=%.3e gt1e-8=%d/%d ; rel prod max=%.3e gt1e-4=%d" % (
            so["overlap_Tr_PiPj"]["max"], so["overlap_Tr_PiPj"]["count_gt_1e-8"],
            so["n_confusable_pairs_i_lt_j"], so["relative_product_norm_among_confusable"]["max"],
            so["relative_product_norm_among_confusable"]["count_gt_1e-4"]))
        cq = rec["clique_operator"]
        P("  cliques: rank rel1e-9 max=%d overfull=%d/49 ; R_Q min eig=%.3e trace sum=%.3f (theory 5)" % (
            rec["clique_rank_budget"]["rel1e-9"]["rank_sum_max"],
            rec["clique_rank_budget"]["rel1e-9"]["overfull_count_gt_r"],
            cq["R_Q_min_eig"]["min"], cq["sum_trace_R_Q"]))
        with open(path, "w") as f:
            json.dump(clean(out), f, indent=1)
    with open(os.path.join(OUT, "support_inventory.log"), "w") as f:
        f.write("\n".join(LOG) + "\n")
    P("wrote", path, "elapsed", round(time.time() - t_start, 1))

if __name__ == "__main__":
    main()
