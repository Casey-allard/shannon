#!/usr/bin/env python3
"""Step 14 Track 2A — Direct 6-Way Spawn Parallel HiGHS 1.16.0 (1T, max_clq, heur=0.0, cost=-1)
Assault on ALL 5 Remaining Orbits (k4_u81, k3_u233, k2_u226, k1_u234, k0_u225) Simultaneously!
Why: verbose diagnostic showed HiGHS 1.16.0 (1T, max_clq, heur=0.0) learns 41x more conflict clauses
than SCIP (3,912 vs 94) and reached 73.95% explored (35 open nodes) in 25s on k4_u81.v41 (rem=371),
where SCIP only reached 23.17% and timed out at 60s!
Checkpoints EVERY closed orbit immediately to z4_scip_master_cert.json!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import highspy
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
CERT_JSON = f"{OUT_DIR}/z4_scip_master_cert.json"


def highs_direct_worker(args):
    okey, k_idx, u0, rem, forced, target_rem, max_clqs, geom, tlim, verbose_tag = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", bool(verbose_tag))
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", tlim)
    h.setOptionValue("mip_heuristic_effort", 0.0)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    for sub in max_clqs:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in geom:
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return {"okey": okey, "k": k_idx, "u0": u0, "n_rem": nr, "forced": forced, "target_rem": target_rem,
                    "status": "Infeasible", "nodes": 0, "sec": 0.0, "sol": []}
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                h.changeColBounds(ix, 0.0, 0.0)
        elif sum(c for _, c in sub) > be:
            h.addRow(-highspy.kHighsInf, float(be), len(sub),
                     np.array([p[0] for p in sub], dtype=np.int32),
                     np.array([float(p[1]) for p in sub], dtype=np.float64))
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    sol = []
    if st in ("Optimal", "Feasible") or info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        vals = h.getSolution().col_value
        chosen = [rem[i] for i in range(nr) if vals[i] > 0.5]
        if len(chosen) >= target_rem:
            sol = sorted(list(forced) + chosen)
    return {
        "okey": okey, "k": k_idx, "u0": u0, "n_rem": nr, "forced": forced, "target_rem": target_rem,
        "status": st, "nodes": int(info.mip_node_count), "sec": round(time.time() - t0, 2), "sol": sol,
    }


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts

    # Soundness check on wit26[:6]
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    f6 = wit26[:6]
    rem6 = [v for v in range(n) if v not in f6 and all(v not in adj[u] for u in f6)]
    r_snd = highs_direct_worker(("snd", -1, -1, rem6, f6, 20, prune_cliques_for_rem(cliques, rem6), base_g, 15.0, False))
    assert len(r_snd["sol"]) == 26
    for i in range(26):
        for j in range(i + 1, 26):
            assert r_snd["sol"][j] not in adj[r_snd["sol"][i]]
    print(f"[SOUNDNESS PASS] HiGHS 1T (max_clq, heur=0.0) found 0-conflict 26-IS in {r_snd['sec']:.2f}s (nodes={r_snd['nodes']})", flush=True)

    with open(CERT_JSON) as f:
        master = json.load(f)

    jobs = []
    for k_idx in (4, 3, 2, 1, 0):
        forb = set()
        for j in range(k_idx):
            forb |= set(orbits[j])
        u0 = orbits[k_idx][0]
        okey = f"k{k_idx}_u{u0}"
        if okey in master["orbit_trees"] and master["orbit_trees"][okey].get("closed"):
            continue
        rem_k = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        mc = prune_cliques_for_rem(cliques, rem_k)
        # Turn on verbose output ONLY on k4_u81 (smallest of the 5!) so we see live Expl.%!
        jobs.append((okey, k_idx, u0, rem_k, [u0], 26, mc, base_g, 600.0, (k_idx == 4)))
        print(f"  Queued UN-SPLIT {okey}: rem={len(rem_k)}, max_clqs={len(mc)}", flush=True)

    print(f"\nLaunching ALL {len(jobs)} remaining orbits (k4..k0) in parallel via spawn 1T HiGHS (tlim=600s each)...", flush=True)
    ctx = mp.get_context("spawn")
    found_27 = None
    with ctx.Pool(processes=len(jobs)) as pool:
        for res in pool.imap_unordered(highs_direct_worker, jobs):
            okey = res["okey"]
            print(f"\n  >>> [DONE {okey}] rem={res['n_rem']} -> {res['status']} nodes={res['nodes']:,} ({res['sec']:.2f}s) <<<", flush=True)
            if res["sol"]:
                sol = res["sol"]
                for i in range(len(sol)):
                    for j in range(i + 1, len(sol)):
                        assert sol[j] not in adj[sol[i]]
                found_27 = sol
                print(f"  *** JACKPOT!! FOUND VERIFIED {len(sol)}-IS IN {okey}!! ***", flush=True)
            elif res["status"] == "Infeasible":
                master["orbit_trees"][okey] = {
                    "k": res["k"], "u0": res["u0"], "closed": True,
                    "solver": "HiGHS_1.16.0_direct_1T",
                    "n_leaves": 1, "n_lp_pruned": 0, "n_splits": 0,
                    "wall_sec": res["sec"],
                    "tree": {
                        "id": okey, "n_rem": res["n_rem"], "forced": res["forced"], "target_rem": res["target_rem"],
                        "status": "INFEASIBLE", "depth": 0, "nodes": res["nodes"], "sec": res["sec"],
                    },
                }
                closed_here = sorted([k for k, v in master["orbit_trees"].items() if v["closed"]])
                master["orbits_closed_here"] = closed_here
                master["total_closed_of_52"] = 45 + len(closed_here)
                master["found_ge_27"] = found_27
                master["all_52_closed_proved_26"] = (found_27 is None and master["total_closed_of_52"] == 52)
                master["total_elapsed_sec"] = round(time.time() - t0, 2)
                with open(CERT_JSON, "w") as f:
                    json.dump(master, f, indent=2)
                print(f"  [CHECKPOINT SAVED] TOTAL CLOSED: {master['total_closed_of_52']} / 52!!", flush=True)

    print(f"\n=== DIRECT 5-ORBIT HiGHS ASSAULT DONE ({time.time()-t0:.2f}s) | CLOSED: {master['total_closed_of_52']}/52 ===", flush=True)


if __name__ == "__main__":
    main()
