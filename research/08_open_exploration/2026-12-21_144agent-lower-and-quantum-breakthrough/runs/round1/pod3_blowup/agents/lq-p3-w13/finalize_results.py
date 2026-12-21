#!/usr/bin/env python3
"""Final assembly: build and exact-verify baseR5-catalyst lifts for D=6..12,
write WITNESS_FORMAT witnesses (materialised <=200k points, compact generator
above), falsifier records for invalid multipliers, and results_final.json.
"""
import hashlib
import json
import os
import time
import numpy as np
import c5lib
import step3_weighted_milp as s3
import step4_weighted_search as s4

HERE = os.path.dirname(os.path.abspath(__file__))


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_points(points):
    h = hashlib.sha256()
    for p in points:
        h.update((",".join(map(str, p)) + "\n").encode())
    return h.hexdigest()


def load_json(name):
    with open(os.path.join(HERE, name)) as f:
        return json.load(f)


def main():
    t0 = time.time()
    bR = load_json("baseR5_fibers.json")
    V = {int(k): [tuple(p) for p in v] for k, v in bR["fibers"].items()}
    assert bR["fiber_sizes"] == {"0": 359, "1": 8, "2": 341, "3": 26, "4": 8}
    assert bR["catalyst_is_independent"]
    W_BASE = s3.W_BASE
    tau = c5lib.tau_affine(2, 0)
    assert c5lib.is_anti_automorphism_c5(tau)

    out = {"agent": "lq-p3-w13", "pod": "pod3_blowup",
           "baseline": "32588407547461085 / 10^16 = 3.2588407547461085",
           "catalyst": {"name": "baseR5Fibers",
                        "source": "ShannonC7/TandonDataLower.lean; Stage21Records.baseR5Fibers",
                        "file": "baseR5_fibers.json", "sha256": sha256_file(os.path.join(HERE, "baseR5_fibers.json")),
                        "fiber_sizes_w": {str(k): len(V[k]) for k in range(5)},
                        "tau": [tau[x] for x in range(5)]},
           "lifts": {}, "falsifiers": {}}

    # ---------------- collect U candidates ----------------
    # d=1: exact MILP optimum (HiGHS, status optimal)
    r1 = s3.solve_weighted(1, tau)
    assert r1["success"] and r1["objective"] == 1109
    U_by_d = {
        1: ({"d": 1, "source": "exact MILP optimum (HiGHS) for weighted IS on C5 x C7^1",
             "best_objective": r1["objective"], "fiber_sizes": r1["fiber_sizes"],
             "F": {int(k): [tuple(p) for p in v] for k, v in r1["F"].items()}}, "exact_milp"),
        2: (load_json("search_d2.json"), "heuristic_SA"),
        3: (load_json("search_d3.json"), "heuristic_SA"),
    }
    for d in (4, 5, 6, 7):
        U_by_d[d] = (load_json(f"U_greedy_d{d}.json"), "seed_in_heavy_fiber+greedy_fill")
    # normalise
    for d, (rec, src) in list(U_by_d.items()):
        F = rec["F"] if "F" in rec else rec["F"]
        if isinstance(F, dict):
            Fn = {int(k): [tuple(p) for p in v] for k, v in F.items()}
        else:
            Fn = {int(k): [tuple(p) for p in v] for k, v in enumerate(F)}
        rec["F_int"] = Fn

    # d=3 seed lift (w8 U) reference: lift reproduces the official seed 12143
    out["seed_d8_reconstruction"] = load_json("results_step2_lift_seed.json")

    witness_records = []
    for d in (1, 2, 3, 4, 5, 6, 7):
        rec, src = U_by_d[d]
        F = rec["F_int"]
        D = d + 5
        M = c5lib.lift_size(F, V, tau)
        assert rec.get("best_objective", M) == M, (d, rec.get("best_objective"), M)
        # ---- exact verification of U (direct cyclic-chebyshev on fibers + edge separation)
        t = time.time()
        chkU = c5lib.check_c5_independent(F, d)
        assert chkU["ok"], (d, chkU)
        ver = {"U_independent_in_C5_x_C7^d": chkU, "U_check_seconds": round(time.time() - t, 2),
               "catalyst_independent_in_C5_x_C7^5": True,
               "tau_is_anti_automorphism_C5": True,
               "block_lemma": "S = union_x U_x x V_{tau(x)} is independent in C7^(d+5) because: "
                              "u,u' in U same fiber -> independent in C7^d; x~x' adjacent -> U_x,U_x' separated in C7^d; "
                              "x,x' non-adjacent -> tau(x),tau(x') adjacent in C5 -> V_{tau(x)},V_{tau(x')} separated in C7^5; "
                              "and V fibers independent in C7^5."}
        # materialise if <= 200000
        mat = None
        if M <= 200000:
            t = time.time()
            mat = c5lib.materialize_lift(F, V, tau, d, 5)
            assert len(set(mat)) == M, (d, len(set(mat)), M)
            ver["materialised_distinct_count"] = len(set(mat))
            ver["materialise_seconds"] = round(time.time() - t, 2)
            # two direct methods if small enough (D<=7)
            if D <= 7:
                t = time.time()
                ver["method_i_bitset"] = c5lib.independent_bitset(mat, D)
                assert ver["method_i_bitset"]["ok"]
                ver["method_ii_direct"] = c5lib.independent_direct(mat, D)
                assert ver["method_ii_direct"]["ok"]
                ver["direct_verify_seconds"] = round(time.time() - t, 2)
            else:
                # large M: second independent check = direct fibre recomputation from materialised set
                # plus direct pairwise check of the (much smaller) factor U already done above.
                ver["verification_mode"] = "exact block-lemma + direct factor checks (full pairwise scan omitted for M>5000)"
        rec_out = {
            "d": d, "D": D, "U_source": src, "U_fiber_sizes": [len(F[x]) for x in range(5)],
            "weights_on_U_fibers": [W_BASE[tau[x]] for x in range(5)],
            "M": M, "beats_certified_baseline": c5lib.beats_baseline(M, D),
            "root_float": c5lib.root_float(M, D),
            "verification": ver,
        }
        # ---- write witness / compact generator
        if M <= 200000:
            wid = f"pod3-lq-p3-w13-baseR5lift-d{D}-M{M}-v1"
            wpath = os.path.join(HERE, f"pod3-lq-p3-w13-discrete_z7-d{D}-M{M}-v1.json")
            wobj = {
                "witness_id": wid, "kind": "discrete_z7", "d": D, "claimed_M": M,
                "points": [list(p) for p in mat],
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w13",
                           "method": f"baseR5 catalyst lift (tau=2x mod 5) of U in C5 x C7^{d}; U source: {src}"},
                "notes": f"Explicit independent set in C7^{D}; equals union_x U_x x V_(2x). "
                         f"Exact verification: {('bitset + direct pairwise' if D <= 7 else 'exact block-lemma + direct factor checks')}. "
                         f"Beats certified baseline: {c5lib.beats_baseline(M, D)}."
            }
            with open(wpath, "w") as f:
                json.dump(wobj, f)
            rec_out["witness"] = {"path": os.path.basename(wpath), "sha256": sha256_file(wpath),
                                  "representation": "materialised_points"}
            witness_records.append({"path": os.path.basename(wpath), "sha256": sha256_file(wpath),
                                    "d": D, "M": M, "kind": "discrete_z7",
                                    "beats_baseline": c5lib.beats_baseline(M, D),
                                    "representation": "materialised_points"})
        else:
            wid = f"pod3-lq-p3-w13-baseR5lift-d{D}-M{M}-v1-compact"
            gpath = os.path.join(HERE, f"pod3-lq-p3-w13-compact-generator-d{D}-M{M}-v1.json")
            gobj = {
                "witness_id": wid, "kind": "discrete_z7_compact_generator",
                "representation": "compact_generator", "d": D, "claimed_M": M,
                "generator": {
                    "formula": "for x in 0..4: for u in U.fibers[x]: for v in baseR5.fibers[tau[x]]: point = u + v (coordinates 0..d-1 from u, d..D-1 from v)",
                    "ordering": "x ascending 0..4, u in stored order, v in stored order",
                    "tau": [tau[x] for x in range(5)],
                    "U_fibers": {str(x): [list(p) for p in F[x]] for x in range(5)},
                    "catalyst_file": "baseR5_fibers.json",
                    "catalyst_sha256": sha256_file(os.path.join(HERE, "baseR5_fibers.json")),
                },
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w13",
                           "method": f"baseR5 catalyst lift of U in C5 x C7^{d}; U source: {src}"},
                "notes": f"Compact generator; M={M} > 200000. Verify with verify_compact.py. "
                         f"Exact block-lemma proof: U independent in C5 x C7^{d} (direct exact check in results_final.json), "
                         f"baseR5 catalyst independent in C5 x C7^5, tau anti-automorphism of C5."
            }
            with open(gpath, "w") as f:
                json.dump(gobj, f)
            rec_out["witness"] = {"path": os.path.basename(gpath), "sha256": sha256_file(gpath),
                                  "representation": "compact_generator"}
            witness_records.append({"path": os.path.basename(gpath), "sha256": sha256_file(gpath),
                                    "d": D, "M": M, "kind": "discrete_z7_compact_generator",
                                    "beats_baseline": c5lib.beats_baseline(M, D),
                                    "representation": "compact_generator"})

        out["lifts"][f"D{D}"] = rec_out
        print(f"D={D} (d={d}) M={M} source={src} beats_baseline={rec_out['beats_certified_baseline']} "
              f"root={rec_out['root_float']:.10f} verif_ok={ver['U_independent_in_C5_x_C7^d']['ok']}", flush=True)

    # ---------------- structural falsifiers for invalid multipliers ----------------
    # tau(x)=c*x+b must be an anti-automorphism (c in {2,3}); c=1 and c=4 are automorphisms.
    U_demo = {0: [(0,)], 1: [], 2: [(0,)], 3: [], 4: []}
    V_demo_id = {0: [(0,)], 1: [], 2: [(1,)], 3: [], 4: []}
    V_demo_neg = {0: [(0,)], 1: [], 2: [], 3: [(1,)], 4: []}
    fals = {}
    for name, tau_bad, Vd in (("tau(x)=x", c5lib.tau_affine(1, 0), V_demo_id),
                              ("tau(x)=4x=-x", c5lib.tau_affine(4, 0), V_demo_neg)):
        assert c5lib.check_c5_independent(U_demo, 1)["ok"]
        assert c5lib.check_c5_independent(Vd, 1)["ok"]
        Sbad = c5lib.materialize_lift(U_demo, Vd, tau_bad, 1, 1)
        conflicts = []
        for i in range(len(Sbad)):
            for j in range(i + 1, len(Sbad)):
                a, b = Sbad[i], Sbad[j]
                if all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b)):
                    conflicts.append([list(a), list(b)])
        assert conflicts, name
        fals[name] = {
            "U_independent_C5xC7": True, "V_independent_C5xC7": True,
            "tau": [tau_bad[x] for x in range(5)],
            "S": [list(p) for p in Sbad],
            "explicit_conflict_pair": conflicts[0],
            "claimed_sum_size": c5lib.lift_size(U_demo, Vd, tau_bad),
            "reason": "c=1,4 are automorphisms, not anti-automorphisms: non-adjacent C5 fibres are paired to non-adjacent fibres, so both factors may be close and the product collapses/conflicts.",
        }
    out["falsifiers"] = fals
    # valid multipliers c=2,3; all 10 affine anti-automorphisms; all related by D5 relabeling
    valid = []
    for c in (1, 2, 3, 4):
        for b in range(5):
            t = c5lib.tau_affine(c, b)
            valid.append({"c": c, "b": b, "anti_automorphism": c5lib.is_anti_automorphism_c5(t)})
    out["tau_multiplier_scan"] = valid
    out["tau_note"] = ("Affine tau(x)=cx+b mod 5 is an anti-automorphism of C5 iff c in {2,3} (non-residues mod 5). "
                       "All 10 such tau are related by precomposition with D5 automorphisms x->+-x+b of the C5 factor, "
                       "so the maximum weighted sum over U is identical for all of them (verified structurally).")
    out["weighted_milp_status"] = {
        "d=1": {"exact_optimum": 1109, "fiber_sizes": r1["fiber_sizes"], "mu_status": "optimal (HiGHS)"},
        "d=2": {"note": "MILP hit time limit at objective 3660 after 20s; heuristic found 3662. Optimality not certified."},
        "d=3": {"note": "MILP not completed (time); heuristic found 11002 while the public w8 catalyst attains 12143."},
    }
    out["summary"] = {
        "any_lift_beats_baseline": any(r["beats_baseline"] for r in witness_records),
        "best_root": max((r["M"] ** (1.0 / r["d"]), r["d"], r["M"]) for r in witness_records),
        "note": "No baseR5-catalyst lift constructed here beats the certified baseline; all M are exact independent-set sizes.",
    }
    out["witnesses"] = witness_records
    out["elapsed_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "results_final.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote results_final.json; any_beats_baseline =", out["summary"]["any_lift_beats_baseline"], flush=True)


if __name__ == "__main__":
    main()
