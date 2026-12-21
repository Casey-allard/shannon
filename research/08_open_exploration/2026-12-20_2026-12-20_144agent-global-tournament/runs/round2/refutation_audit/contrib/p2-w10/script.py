#!/usr/bin/env python3
"""P2-W10 Round-2 refutation audit.

1. Independently reruns the shared v7 verifier on bit-identical copies of both
   Round-1 provisional candidates (P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47).
2. Records every failed v7 check and its exact/machine margin.
3. Independently verifies the co-homomorphism P6 <= Kbar_3, i.e. the graph
   homomorphism bar(P6) -> bar(Kbar_3) = K3 given by the colour classes
   {0,1}, {2,3}, {4,5} (f = [0,0,1,1,2,2]).
4. Includes an exact-rational reproduction of the C7 x C7 tensor-closure
   counterexample for the PO-1 object (supporting note; from our Round-2 PO-1
   task, moved here because of the redirect).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this file (and refreshes copies/*/gate_result_v7.json).
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[5]
COPIES = HERE / "copies"
CANDIDATES = ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def run_verifier_on_copies():
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    out = {}
    for cid in CANDIDATES:
        cdir = COPIES / cid
        manifest = cdir / "manifest.json"
        gate_out = cdir / "gate_result_v7.json"
        cmd = [sys.executable, "-B", "-W", "error",
               str(CAMPAIGN / "checks" / "verify_candidate.py"),
               "--manifest", str(manifest), "--json-out", str(gate_out)]
        proc = subprocess.run(cmd, cwd=str(CAMPAIGN), env=env,
                              capture_output=True, text=True)
        (cdir / "verify_stdout_v7.txt").write_text(proc.stdout, encoding="utf-8")
        r = json.loads(gate_out.read_text(encoding="utf-8"))
        # margins of every monotonicity check
        mono = {}
        failed_details = []
        for ck in r.get("checks", []):
            if ck["id"].startswith("gate0.monotonicity."):
                obs = ck["observed"]
                lower_key = ck["id"].split(".")[-1].split("_le_")[0]
                upper_key = ck["id"].split(".")[-1].split("_le_")[1]
                margin = float(obs[lower_key]) - float(obs[upper_key])
                mono[ck["id"]] = {"passed": ck["passed"], "observed": obs,
                                  "lower_minus_upper": margin,
                                  "required": ck["required"]}
        for ck in r.get("checks", []):
            if not ck["passed"]:
                entry = {"id": ck["id"], "observed": ck["observed"],
                         "required": ck["required"]}
                if ck["id"] in mono:
                    entry["lower_minus_upper"] = mono[ck["id"]]["lower_minus_upper"]
                failed_details.append(entry)
        vals = r.get("raw_output", {}).get("values", {})
        out[cid] = {
            "gate_version": r.get("gate_version"),
            "passed": r.get("passed"),
            "exit_code": proc.returncode,
            "failed_checks": r.get("failed_checks"),
            "failed_details": failed_details,
            "monotonicity_checks": mono,
            "evaluator_exit_code": r.get("run", {}).get("exit_code"),
            "evaluator_runtime_seconds": r.get("run", {}).get("runtime_seconds"),
            "values": vals,
        }
    return out


def verify_hom_p6bar_to_k3():
    """Verify f: bar(P6) -> K3 for P6 vertices 0-1-2-3-4-5, f=[0,0,1,1,2,2]."""
    n = 6
    p6_edges = {(i, i + 1) for i in range(n - 1)} | {(i + 1, i) for i in range(n - 1)}
    bar_edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if (i, j) not in p6_edges]
    f = [0, 0, 1, 1, 2, 2]
    classes = {0: [0, 1], 1: [2, 3], 2: [4, 5]}
    # each colour class is a clique in P6 = independent set in bar(P6): the
    # class has no edge of bar(P6) (equivalently all its distinct pairs are
    # nonconsecutive in P6, i.e. consecutive pairs are edges of P6).
    class_checks = {}
    for col, vs in classes.items():
        bad = [(u, v) for i, u in enumerate(vs) for v in vs[i + 1:]
               if (u, v) in bar_edges]
        class_checks[col] = {
            "vertices": vs, "is_independent_in_barP6": len(bad) == 0,
            "p6_edges_inside": all((min(u, v), max(u, v)) in p6_edges
                                   for i, u in enumerate(vs) for v in vs[i + 1:]),
        }
    edge_images = []
    ok = True
    for (u, v) in bar_edges:
        image = (f[u], f[v])
        good = image[0] != image[1] and 0 <= image[0] < 3 and 0 <= image[1] < 3
        edge_images.append({"edge": [u, v], "image": list(image), "edge_in_K3": good})
        ok = ok and good
    return {
        "claim": "hom bar(P6) -> K3, i.e. co-hom P6 <= Kbar_3",
        "P6_edges": sorted(tuple(sorted(e)) for e in p6_edges if e[0] < e[1]),
        "barP6_edges": bar_edges,
        "map_f": f,
        "colour_classes": classes,
        "class_checks": class_checks,
        "mapped_edges": edge_images,
        "barP6_edge_count": len(bar_edges),
        "K3_edge_target_count_distinct_pairs_mapped": len({tuple(sorted(e["image"])) for e in edge_images}),
        "all_barP6_edges_map_to_K3_edges": ok,
    }


def run_po1_counterexample():
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run([sys.executable, "-B", "-W", "error",
                           str(HERE / "po1_tensor_counterexample.py")],
                          cwd=str(HERE), env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError("po1 counterexample script failed: " + proc.stderr)
    (HERE / "po1_tensor_counterexample_output.json").write_text(proc.stdout, encoding="utf-8")
    return json.loads(proc.stdout)


def main():
    # integrity: copied candidate files are bit-identical to the frozen Round-1 files
    integrity = {}
    for cid in CANDIDATES:
        orig_dir = CAMPAIGN / "runs" / "round1" / "pod2_vrana" / "candidates" / cid
        copy_dir = COPIES / cid
        files = {}
        for rel in ("manifest.json", "evaluate.py", "output.json", "gate_result.json",
                    "pod_classification.json"):
            op = orig_dir / rel
            cp = copy_dir / rel
            if op.is_file() and cp.is_file():
                files[rel] = {"original_sha256": sha256(op), "copy_sha256": sha256(cp),
                              "identical": sha256(op) == sha256(cp)}
        integrity[cid] = files

    verifier = run_verifier_on_copies()
    hom = verify_hom_p6bar_to_k3()
    po1 = run_po1_counterexample()

    # exact margins for the MS-QUAD rational failure
    ms = verifier["P2-W22-MS-QUAD-47"]["values"]
    exact_ms = {
        "P6_float": ms["P6"],
        "P6_rational": "201/61",
        "P6_exact_decimal": float(Fraction(201, 61)),
        "Kbar_3": 3.0,
        "margin_exact": str(Fraction(201, 61) - 3),
        "margin_decimal": float(Fraction(201, 61) - 3),
        "P6_le_Kbar3_holds": ms["P6"] <= ms["Kbar_3"],
    }

    out = {
        "agent": "p2-w10", "pod": "pod2_vrana",
        "workstream": "refutation_audit",
        "assigned_task": "copy both Round-1 candidates, rerun shared v7 verifier, record exact failed checks/margins, verify hom P6bar->K3",
        "verifier_path": "checks/verify_candidate.py",
        "copies_integrity": integrity,
        "v7_results": verifier,
        "p6bar_to_k3_hom": hom,
        "msquad_exact_rational_margin": exact_ms,
        "po1_tensor_closure_counterexample_note": {
            "source": "Round-2 PO-1 task (redirected); exact verifier po1_tensor_counterexample.py",
            "graph_pair": po1["graph_pair"],
            "b_decimal": po1["b_decimal"],
            "H_decimal": po1["H_decimal"],
            "L_decimal": po1["L_decimal"],
            "b_vector": po1["b_vector"],
            "product_weight_exact": po1["product_weight_exact"],
            "product_weight_decimal": po1["product_weight_decimal"],
            "product_independent_set": po1["product_independent_set"],
            "verdict": po1["verdict"],
        },
        "summary": {
            "P2-W04-CLOSEDWALK-FCC": {
                "passed_v7": verifier["P2-W04-CLOSEDWALK-FCC"]["passed"],
                "failed_checks": verifier["P2-W04-CLOSEDWALK-FCC"]["failed_checks"],
            },
            "P2-W22-MS-QUAD-47": {
                "passed_v7": verifier["P2-W22-MS-QUAD-47"]["passed"],
                "failed_checks": verifier["P2-W22-MS-QUAD-47"]["failed_checks"],
            },
            "hom_P6bar_to_K3_verified": hom["all_barP6_edges_map_to_K3_edges"] and all(
                c["is_independent_in_barP6"] for c in hom["class_checks"].values()),
        },
    }
    with open(HERE / "output.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print("P2-W04 v7:", verifier["P2-W04-CLOSEDWALK-FCC"]["passed"],
          verifier["P2-W04-CLOSEDWALK-FCC"]["failed_checks"])
    print("P2-W22 v7:", verifier["P2-W22-MS-QUAD-47"]["passed"],
          verifier["P2-W22-MS-QUAD-47"]["failed_checks"])
    print("hom bar(P6)->K3 verified:", out["summary"]["hom_P6bar_to_K3_verified"])
    print("MS-QUAD exact margin 201/61-3 =", exact_ms["margin_exact"],
          "=", exact_ms["margin_decimal"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
