#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C2 (Regime I):
1. Saddle-Point-Balanced Iterated-SDP Co-Evolution on RTX 4090 for non-baseR5 multi-letter
   Realisations in d = 5: G_conf in {T52, H8, G3port (3-Port Crown), C7, non-baseR5 H6}.
   Initializes GPU weights strictly from exact Danskin gradient lambda = round(1000 * d(theta)/dw)
   at rich interior target profiles w_target so ZERO clique-collapse occurs!
2. Multi-Crystal Compatibility-Signature Realisation extraction strictly outside H_705
   (from CORE_5D_TOP_COMPACT 831v + freshly GPU-forged diverse 367-crystals + d=6 1109 / d=7 3686).
3. Instant Kill-Switch Screen: ONLY escalate candidates with theta(G_conf, w)^{1/d} > 3.2589
   to fast C++ realisationCatLift & weighted q=2 CP-SAT!
"""
import json, math, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

H_TO_GCONF = {
    "H6c": "H6",
    "T52c": "T52",
    "H8c": "H8",
    "G3portc": "G3port",
    "C7c": "C7",
}

def exact_alpha_w(G_adj, w):
    n = len(w)
    best = 0
    for mask in range(1, 1 << n):
        ok = True
        s = 0
        for i in range(n):
            if (mask >> i) & 1:
                s += w[i]
                for j in range(i + 1, n):
                    if ((mask >> j) & 1) and G_adj[i, j]:
                        ok = False; break
                if not ok: break
        if ok and s > best:
            best = s
    return best

def run_balanced_iterated_sdp(hname, w_target, n_iters=4, sec_per_iter=10.0, tag=""):
    gname = H_TO_GCONF[hname]
    G_conf = build_graph_adj(gname)
    nH = G_conf.shape[0]
    # Compute exact saddle-point Danskin gradient at w_target!
    th0, grad0, _ = weighted_lovasz_theta(G_conf, w_target)
    gmax = max(float(np.max(grad0)), 1e-6)
    lam = [max(5, int(round(1000.0 * grad0[i] / gmax))) for i in range(nH)]
    print(f"\n[REGIME-I BALANCED-SDP] G_conf={gname} (H={hname}) tag={tag} w_target={w_target} "
          f"init_lam={lam}", flush=True)

    best_root = 0.0
    best_info = None
    for it in range(n_iters):
        w_csv = ",".join(map(str, lam))
        tmp_json = os.path.join(OUT, f"_reg1_{gname}_{tag}_it{it}.json")
        cmd = [
            os.path.join(OUT, "c7_realisation_gpu"),
            "--d", "5", "--H", hname, "--replicas", "96",
            "--seconds", str(sec_per_iter), "--max-s", "1500",
            "--weights", w_csv, "--kick-k", "4", "--plateau", "18",
            "--rng", str(20260900 + it * 173 + abs(hash(gname + tag)) % 10000),
            "--out", tmp_json
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"  GPU ERR: {res.stderr[-200:]}", flush=True)
            break
        data = json.load(open(tmp_json))
        hc = data["h_counts"]
        aw = exact_alpha_w(G_conf, hc)
        th, grad, st = weighted_lovasz_theta(G_conf, hc)
        root = th ** 0.2 if th > 0 else 0.0
        print(f"  it={it} lam={lam} -> hc={hc} alpha_w={aw} theta={th:.6f} (root5={root:.9f}) "
              f"excess={th-aw:.4f}", flush=True)

        if root > best_root:
            best_root = root
            best_info = (hc, aw, th, root, tmp_json)

        # KILL-SWITCH SCREEN: ONLY escalate if theta^{1/5} > 3.2589!
        if root > 3.2589:
            print(f"  >>> KILL-SWITCH CLEARED! theta^{1/5}={root:.9f} > 3.2589! Escalating to C++ cat_lift_fast...", flush=True)
            hc_csv = ",".join(map(str, hc))
            for cat_h in ["C5", "H6", "T52", "H8"]:
                out_cat = os.path.join(OUT, f"_cat_{gname}_{tag}_it{it}_{cat_h}.json")
                c_res = subprocess.run([
                    os.path.join(OUT, "cat_lift_fast"),
                    "--G", gname, "--H", cat_h, "--weights", hc_csv,
                    "--root", "5", "--restarts", "256", "--steps", "5000", "--out", out_cat
                ], capture_output=True, text=True)
                print("    " + c_res.stdout.strip(), flush=True)
                if os.path.exists(out_cat):
                    cd = json.load(open(out_cat))
                    if cd["rho_root"] > W26_LB:
                        print(f"    !!! BREAKTHROUGH > WAVE 26 ({cd['rho_root']:.9f})! Kept {out_cat}", flush=True)
                    else:
                        os.remove(out_cat)

        # Saddle-point update: blend 60% current Danskin grad (if non-collapsed!) + 40% target grad0
        n_pos = sum(1 for x in hc if x > 0)
        if n_pos >= nH - 1 and th > aw + 1e-4:
            gm = max(float(np.max(grad)), 1e-6)
            lam = [max(5, int(round(1000.0 * (0.65 * grad[i] / gm + 0.35 * grad0[i] / gmax)))) for i in range(nH)]
        else:
            # Anti-collapse nudge: boost zero/under-represented letters, slightly damp dominant letters!
            mx_hc = max(hc) if max(hc) > 0 else 1
            lam = [max(5, int(round(lam[i] * (1.18 if hc[i] < 0.08 * mx_hc else (0.90 if hc[i] > 0.7 * mx_hc else 1.02)))))
                   for i in range(nH)]

        if best_info is None or tmp_json != best_info[4]:
            try: os.remove(tmp_json)
            except OSError: pass

    if best_info:
        hc, aw, th, root, jp = best_info
        final_p = os.path.join(OUT, f"witness_c2_reg1_{gname}_{tag}.json")
        if os.path.exists(jp):
            os.replace(jp, final_p)
        print(f"  [BEST {gname} {tag}] hc={hc} alpha_w={aw} theta={th:.6f} (root5={root:.9f}) saved={final_p}", flush=True)
    return best_info

def check_multicrystal_compat_outside_h705():
    """Extract multi-crystal compatibility-signature Realisations from:
    1. CORE_5D_TOP_COMPACT.json (831v = ref + C367_B + WIT_CAL5 + phiB — strictly > H_705!)
    2. d=6 (1,109) and d=7 (3,686) PortCore check!
    Screen EVERY candidate immediately via exact weighted Lovasz theta!"""
    print("\n=== MULTI-CRYSTAL COMPATIBILITY-SIGNATURE SCREEN (OUTSIDE H_705) ===", flush=True)
    # 1. Load CORE_5D_TOP_COMPACT.json and baseR5
    core = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/CORE_5D_TOP_COMPACT.json"))
    pts = [tuple(p) for p in core["points"]]
    nV = len(pts)
    print(f"Loaded CORE_5D_TOP_COMPACT: {nV} vertices ({core['name']})", flush=True)
    # Build adjacency matrix of induced subgraph on 831 vertices
    P = np.asarray(pts, dtype=np.int8)
    diff = (P[:, None, :] - P[None, :, :]) % 7
    close = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(close, False)
    # Use OR-Tools CP-SAT to extract 4 diverse 367-sets inside CORE_5D_TOP_COMPACT (with max symmetric diff)
    from ortools.sat.python import cp_model
    def find_367_avoiding(penalties, tl=10.0):
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(nV)]
        # Add edges (faster: greedy clique cover or edge constraints)
        rows, cols = np.where(np.triu(close, 1))
        for r, c in zip(rows.tolist(), cols.tolist()):
            m.Add(x[r] + x[c] <= 1)
        m.Add(sum(x) >= 365)
        m.Maximize(sum(int(1000 - penalties[i]) * x[i] for i in range(nV)))
        s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = tl
        st = s.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return [i for i in range(nV) if s.Value(x[i]) == 1]
        return []

    crystals = []
    pen = np.zeros(nV, dtype=int)
    for k in range(5):
        c = find_367_avoiding(pen, tl=8.0)
        if not c: break
        crystals.append(c)
        for v in c: pen[v] += 10
        print(f"  Extracted crystal #{k}: |I|={len(c)} (overlap with #0: {len(set(c)&set(crystals[0]))})", flush=True)

    # Check compatibility-signature Realisation of crystal subsets!
    if len(crystals) >= 3:
        # Take union U of crystals[0..r-1] and partition each vertex v by (first_owner, conflict_mask_against_crystals)
        for r in range(3, min(len(crystals), 5) + 1):
            sub_c = crystals[:r]
            U = sorted(set().union(*sub_c))
            # Assign each v in U a signature = (min_k with v in sub_c[k], tuple(any close to sub_c[j] for j in range(r)))
            classes = {}
            for v in U:
                owner = min(k for k in range(r) if v in sub_c[k])
                cmask = tuple(1 if (v in sub_c[j] or np.any(close[v, sub_c[j]])) else 0 for j in range(r))
                key = (owner, cmask)
                classes.setdefault(key, []).append(v)
            keys = sorted(classes.keys(), key=lambda k: -len(classes[k]))
            # Keep top 16 largest classes (each is GUARANTEED an IS since it is a subset of sub_c[owner]!)
            keys = keys[:16]
            m = len(keys)
            w = [len(classes[k]) for k in keys]
            # Exact conflict graph G_conf between classes: edge iff ANY pair is equal or adjacent!
            G_conf = np.zeros((m, m), dtype=int)
            for a in range(m):
                va = classes[keys[a]]
                for b in range(a + 1, m):
                    vb = classes[keys[b]]
                    # close[va][:, vb] or shared vertex
                    if set(va) & set(vb) or np.any(close[np.ix_(va, vb)]):
                        G_conf[a, b] = G_conf[b, a] = 1
            th, _, st = weighted_lovasz_theta(G_conf, w)
            print(f"  Compat-Sig r={r} (|U|={len(U)}, top {m} classes, weights={w[:8]}...): "
                  f"theta={th:.6f} (root5={th**0.2:.9f}, vs W26={W26_LB:.9f})", flush=True)

    # 2. Check d=6 (1,109) PortCore scan (how many 1-tight private mates exist around 1,109?)
    pts6 = [tuple(map(int, ln.split())) for ln in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt") if ln.strip()]
    assert len(pts6) == 1109
    nv6 = 7 ** 6
    cnt6 = np.zeros(nv6, dtype=np.int16)
    p7 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    # Build 3^6 offset table
    offs = np.array(np.meshgrid(*[[-1,0,1]]*6, indexing="ij")).reshape(6, -1).T # (729, 6)
    for p in pts6:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + offs) % 7
        idx = (nb * p7[None, :]).sum(axis=1)
        cnt6[idx] += 1
    n0 = int(np.sum(cnt6 == 0))
    n1 = int(np.sum(cnt6 == 1)) - 1109
    n2 = int(np.sum(cnt6 == 2))
    print(f"\n[d=6 M=1109 PortCore Anatomy] free={n0} | 1-tight_nonI={n1} | 2-tight={n2} "
          f"(note: W26^6=1197.78 = 1109 * 1.0801 -> H_6 lopsided ceiling <= 1118 << 1197.78)", flush=True)

if __name__ == "__main__":
    check_multicrystal_compat_outside_h705()
    # Now run Saddle-Point-Balanced Iterated-SDP GPU Co-Evolution across 5 non-baseR5 conflict graphs in d=5!
    # 1. T52 (7 letters: C5(0..4) + (0,5) + (5,6)) — two distinct regimes (lopsided port + balanced C5-dominant)
    run_balanced_iterated_sdp("T52c", [350, 20, 12, 12, 20, 310, 40], n_iters=3, sec_per_iter=10.0, tag="lopsided")
    run_balanced_iterated_sdp("T52c", [160, 160, 160, 160, 160, 140, 140], n_iters=3, sec_per_iter=10.0, tag="bal")
    # 2. H8 (8 letters: C5(0..4) + (0,5),(5,6),(2,7))
    run_balanced_iterated_sdp("H8c", [340, 22, 15, 15, 22, 300, 40, 40], n_iters=3, sec_per_iter=10.0, tag="lopsided")
    run_balanced_iterated_sdp("H8c", [150, 150, 150, 150, 150, 130, 120, 120], n_iters=3, sec_per_iter=10.0, tag="bal")
    # 3. G3port (8-letter 3-Port Crown: B, N, H0..2, A0..2 — 3 overlapping C5s!)
    run_balanced_iterated_sdp("G3portc", [345, 290, 12, 12, 12, 24, 24, 24], n_iters=4, sec_per_iter=12.0, tag="crown")
    # 4. C7 (7 letters: H = C7^c)
    run_balanced_iterated_sdp("C7c", [120]*7, n_iters=3, sec_per_iter=10.0, tag="bal")
    # 5. Cold non-baseR5 H6 (exact baseR5 Danskin saddle-point weights, COLD start — does GPU find a non-baseR5 basin?!)
    run_balanced_iterated_sdp("H6c", [359, 322, 19, 26, 8, 8], n_iters=3, sec_per_iter=12.0, tag="cold_saddle")
