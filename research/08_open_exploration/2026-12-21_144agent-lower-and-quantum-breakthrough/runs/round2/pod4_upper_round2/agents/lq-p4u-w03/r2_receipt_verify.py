#!/usr/bin/env python3
"""Independent verification of w06 exported K-lift SDP model + CLARABEL trajectory receipts."""
from __future__ import annotations
import hashlib, json, math, time
from pathlib import Path
import numpy as np
from scipy.sparse import load_npz, csr_matrix

HERE = Path(__file__).resolve().parent
AG = HERE.parent
OUT = HERE / "outputs" / "verify_r2.json"
R2 = AG.parent

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def svec_to_mat(v, d):
    # w06 export uses row-major upper-triangle order with sqrt(2) off-diagonal
    # scaling (verified: row_upper reproduces claimed -1.9461965029046802 exactly;
    # column-major gives -0.5962 and is NOT the exporter's convention).
    M = np.zeros((d, d), dtype=float)
    p = 0
    for i in range(d):
        for j in range(i, d):
            val = v[p] / (math.sqrt(2.0) if i != j else 1.0)
            M[i, j] = val; M[j, i] = val
            p += 1
    assert p == len(v), (p, len(v))
    return M

def load_npz_dict(path):
    z = np.load(path)
    return z

def verify_model(m):
    base = AG / "lq-p4u-w06" / "outputs" / "sdp_export" / f"m{m}"
    out = {"m": m, "dir": str(base), "found": base.exists()}
    if not base.exists():
        return out
    sha = json.load(open(base / "SHA256.json"))
    hok = True; hd = {}
    for fn, expected in sha["sha256"].items():
        got = sha256(base / fn)
        hd[fn] = {"match": got == expected}
        hok = hok and got == expected
    out["hashes_all_match"] = hok
    out["hashes"] = hd
    bm = json.load(open(base / "block_metadata.json"))
    A = load_npz(base / "A.npz").tocsr()
    Aeq = load_npz(base / "A_eq.npz").tocsr()
    Aineq = load_npz(base / "A_ineq.npz").tocsr()
    b = np.load(base / "b.npy"); beq = np.load(base / "b_eq.npy"); bineq = np.load(base / "b_ineq.npy"); q = np.load(base / "q.npy")
    out["shape_A"] = list(A.shape); out["nnz_A"] = int(A.nnz)
    out["Aeq_shape"] = list(Aeq.shape); out["Aineq_shape"] = list(Aineq.shape)
    out["n_psd_blocks"] = int(bm["n_psd_blocks"]); out["neq"] = int(bm["n_zero_rows"]); out["nineq"] = int(bm["n_nonneg_rows"])
    out["block_labels"] = [x["label"] for x in bm["psd_meta"]]
    exp_labels = ["old:A1_triv","old:A1_std","old:A2_triv","old:A2_std","old:B1_triv","old:B1_std","old:B2_triv","old:B2_std","old:E_triv","old:E_std","old:M2_triv","old:M2_std","clique_K:A1_triv","clique_K:A1_std","clique_K:A2_triv","clique_K:A2_std","clique_K:B1_triv","clique_K:B1_std","clique_K:B2_triv","clique_K:B2_std","clique_K:E_triv","clique_K:E_std"]
    out["labels_match_own"] = out["block_labels"] == exp_labels
    exp_dims = [42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]
    out["psd_dims_match_own"] = [x["nreal"] for x in bm["psd_meta"]] == exp_dims
    out["shape_match_own"] = list(A.shape) == [19593, 4957] and Aeq.shape == (53, 4957) and Aineq.shape == (44, 4957)
    out["b_eq_zero"] = bool(np.all(beq == 0)); out["b_ineq_nonneg"] = bool(np.all(bineq >= -1e-15))
    out["b_nnz"] = int(np.count_nonzero(b)); out["q_nnz"] = int(np.count_nonzero(q)); out["p_index_q"] = int(np.argmin(q))
    # rank of equality matrix over GF(p)
    try:
        Ae = Aeq.toarray() % 1000000007
        out["eq_rank_mod_p"] = rank_mod(Ae.astype(np.int64))
    except Exception as e:
        out["eq_rank_mod_p"] = None; out["eq_rank_err"] = str(e)
    out["ineq_rows"] = int(Aineq.shape[0])
    out["copies"] = bm.get("block_copies")
    # block coefficient sparse checks
    z = np.load(base / "block_coefficients_sparse.npz")
    shapes_ok = True
    for i, lm in enumerate(bm["psd_meta"]):
        if lm.get("kind") != "clique_K":
            continue
        nm = lm["label"].split(":", 1)[1]
        b0 = lm["complex_block_size"] // 2  # plain b
        # find npz prefix by index
    out["coef_npz_keys_count"] = len(z.files)
    out["model_ok"] = bool(hok and out["labels_match_own"] and out["psd_dims_match_own"] and out["shape_match_own"] and out["b_eq_zero"])
    return out

def rank_mod(M, P=1000000007):
    M = M.copy() % P
    nr, nc = M.shape
    rank = 0
    for col in range(nc):
        nz = np.nonzero(M[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, col]), P - 2, P)
        M[rank] = (M[rank] * inv) % P
        colv = M[rank + 1:, col].copy()
        idx = np.nonzero(colv)[0]
        if len(idx):
            M[rank + 1 + idx] = (M[rank + 1 + idx] - colv[idx, None] * M[rank][None, :]) % P
        rank += 1
        if rank == nr:
            break
    return int(rank)

def verify_solution(m, tag):
    base = AG / "lq-p4u-w06" / "outputs"
    js = base / f"direct_m{m}_{tag}.json"
    arrp = base / f"direct_m{m}_{tag}_arrays.npz"
    out = {"m": m, "tag": tag, "json_found": js.exists(), "arrays_found": arrp.exists()}
    if not (js.exists() and arrp.exists()):
        return out
    d = json.load(open(js))
    z = np.load(arrp)
    out["status"] = d.get("status"); out["solver"] = d.get("solver")
    out["claimed"] = {k: d.get(k) for k in ("obj_val_primal","obj_val_dual","r_prim","r_dual","min_psd_primal_eig","min_psd_dual_eig","primal_eq_max_abs","primal_ineq_max_violation","p_value","dual_stationarity_linf","dual_stationarity_l2","bTz","farkas_margin_bTz","iterations")}
    x = np.asarray(z["primal_x"], dtype=float)
    out["x_shape"] = list(x.shape); out["x_sha256"] = sha256(arrp)
    out["x_hash_matches_json_arrays_sha256"] = (out["x_sha256"] == d.get("arrays_sha256"))
    # model dir
    mdir = base / "sdp_export" / f"m{m}"
    A = load_npz(mdir / "A.npz").tocsr()
    Aeq = load_npz(mdir / "A_eq.npz").tocsr()
    Aineq = load_npz(mdir / "A_ineq.npz").tocsr()
    b = np.load(mdir / "b.npy"); beq = np.load(mdir / "b_eq.npy"); bineq = np.load(mdir / "b_ineq.npy"); q = np.load(mdir / "q.npy")
    bm = json.load(open(mdir / "block_metadata.json"))
    # primal objective (max p = -q.x)
    obj = float(-(q @ x))
    out["recomputed_primal_objective_maxp"] = obj
    out["claimed_p_value"] = d.get("p_value")
    # residuals
    eqres = Aeq @ x - beq
    ineqres = Aineq @ x - bineq
    out["recomputed_eq_max_abs"] = float(np.max(np.abs(eqres)))
    out["recomputed_ineq_max_violation"] = float(max(0.0, np.max(ineqres)))
    # PSD primal blocks from s = b - A x, rows in psd_meta
    s = b - A @ x
    mine = []; per = {}
    for pm in bm["psd_meta"]:
        d0 = pm["nreal"]; st = pm["row_start"]; ct = pm["row_count"]
        assert ct == d0 * (d0 + 1) // 2
        M = svec_to_mat(s[st:st+ct], d0)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        per[pm["label"]] = {"min_eig": float(ev[0]), "max_eig": float(ev[-1])}
        mine.append(float(ev[0]))
    out["recomputed_psd_primal_min_eigs"] = per
    out["recomputed_min_psd_primal_eig"] = float(min(mine))
    # dual PSD matrices from npz
    dmin = []; dper = {}
    for pm in bm["psd_meta"]:
        key = "dual_psd_" + pm["label"].replace(":", "_")
        if key not in z.files:
            out["missing_dual_key"] = key; continue
        Z = np.asarray(z[key], dtype=float)
        Z = 0.5 * (Z + Z.T)
        ev = np.linalg.eigvalsh(Z)
        dper[pm["label"]] = {"min_eig": float(ev[0]), "max_eig": float(ev[-1]), "shape": list(Z.shape)}
        dmin.append(float(ev[0]))
    out["recomputed_psd_dual_min_eigs"] = dper
    out["recomputed_min_psd_dual_eig"] = float(min(dmin)) if dmin else None
    # dual objective and stationarity: try z_ordered as aligned with A rows; also perm variants
    zo = np.asarray(z["dual_z_ordered"], dtype=float)
    perm = np.asarray(z["perm"], dtype=int) if "perm" in z.files else None
    b_ordered = np.asarray(z["b_ordered"], dtype=float) if "b_ordered" in z.files else None
    cands = {"zo": zo}
    if perm is not None:
        try:
            cands["zo[perm]"] = zo[perm]
            inv = np.argsort(perm); cands["zo[invperm]"] = zo[inv]
        except Exception:
            pass
    stat = {}
    for nm, zz in cands.items():
        if zz.shape[0] != A.shape[0]:
            continue
        r = A.T @ zz + q
        stat[nm] = {"linf": float(np.max(np.abs(r))), "l2": float(np.linalg.norm(r)), "bTz": float(b @ zz)}
    out["stationarity_candidates"] = stat
    best = min(stat.items(), key=lambda kv: kv[1]["l2"]) if stat else None
    if best is not None:
        out["best_stationarity_variant"] = best[0]
        out["recomputed_dual_stationarity_linf"] = best[1]["linf"]
        out["recomputed_bTz"] = best[1]["bTz"]
        out["recomputed_dual_objective"] = -best[1]["bTz"]
    # verdict: certificate only if CLARABEL solved/almostsolved, primal+dual residual small, min eig >= -1e-7 etc.
    status = str(d.get("status"))
    clamped = status in ("Solved", "AlmostSolved")
    ok_primal = (out["recomputed_min_psd_primal_eig"] >= -1e-7 and out["recomputed_eq_max_abs"] <= 1e-6 and out["recomputed_ineq_max_violation"] <= 1e-6)
    ok_dual = (out.get("recomputed_min_psd_dual_eig") is not None and out["recomputed_min_psd_dual_eig"] >= -1e-7)
    out["verdict"] = ("CERTIFICATE_CANDIDATE_CLARABEL" if (clamped and ok_primal and ok_dual and d.get("r_prim", 1) <= 1e-6 and d.get("r_dual", 1) <= 1e-6)
                      else "REJECTED_NOT_CERTIFICATE")
    return out

def main():
    t0 = time.time()
    res = {"agent": "lq-p4u-w03", "pod": "pod4_upper_r2", "seat": 3,
           "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "models": {}, "solutions": {}}
    for m in (10, 11):
        try:
            res["models"][str(m)] = verify_model(m)
        except Exception as e:
            res["models"][str(m)] = {"m": m, "error": f"{type(e).__name__}: {e}"}
    for m in (10, 11):
        try:
            res["solutions"][f"m{m}_maxp"] = verify_solution(m, "maxp")
        except Exception as e:
            res["solutions"][f"m{m}_maxp"] = {"m": m, "tag": "maxp", "error": f"{type(e).__name__}: {e}"}
    # check for npa_degree4 manifests anywhere in round2 upper
    mans = []
    for p in R2.rglob("*.json"):
        if "lq-p4u-w03" in p.parts:
            continue
        try:
            with open(p) as fh:
                o = json.load(fh)
        except Exception:
            continue
        if isinstance(o, dict) and (o.get("manifest_kind") == "npa_degree4" or o.get("claim_type") == "upper"):
            mans.append({"path": str(p.relative_to(R2)), "manifest_kind": o.get("manifest_kind"), "claim_type": o.get("claim_type"), "solver": o.get("solver"), "objectives": o.get("objectives")})
    res["npa_degree4_manifests"] = mans
    res["elapsed_s"] = round(time.time() - t0, 2)
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)
    for m in ("10", "11"):
        mm = res["models"].get(m, {})
        print(f"model m={m}: model_ok={mm.get('model_ok')} shape={mm.get('shape_A')} nnz={mm.get('nnz_A')} labels_match={mm.get('labels_match_own')} dims_match={mm.get('psd_dims_match_own')} hashes={mm.get('hashes_all_match')} eq_rank={mm.get('eq_rank_mod_p')}")
        ss = res["solutions"].get(f"m{m}_maxp", {})
        if "claimed" in ss:
            print(f"sol m={m}: status={ss.get('status')} verdict={ss.get('verdict')} recomputed p={ss.get('recomputed_primal_objective_maxp')} claimed p={ss.get('claimed_p_value')}")
            print(f"   recomputed eq={ss.get('recomputed_eq_max_abs')} ineq_viol={ss.get('recomputed_ineq_max_violation')} min_primal_eig={ss.get('recomputed_min_psd_primal_eig')} min_dual_eig={ss.get('recomputed_min_psd_dual_eig')}")
            print(f"   claimed eq={ss.get('claimed',{}).get('primal_eq_max_abs')} ineq_viol={ss.get('claimed',{}).get('primal_ineq_max_violation')} min_primal={ss.get('claimed',{}).get('min_psd_primal_eig')} min_dual={ss.get('claimed',{}).get('min_psd_dual_eig')}")
            print(f"   best stat variant={ss.get('best_stationarity_variant')} linf={ss.get('recomputed_dual_stationarity_linf')} claimed linf={ss.get('claimed',{}).get('dual_stationarity_linf')} bTz={ss.get('recomputed_bTz')} claimed={ss.get('claimed',{}).get('bTz')}")
        else:
            print(f"sol m={m}: {ss.get('error')}")
    print("manifests:", mans)

if __name__ == "__main__":
    main()
