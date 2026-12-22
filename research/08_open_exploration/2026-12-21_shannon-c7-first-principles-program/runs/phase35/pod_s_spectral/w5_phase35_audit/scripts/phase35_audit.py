#!/usr/bin/env python3
"""w5 Phase-35 baseline D39 trie node/support-type audit."""
import itertools, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); LN = math.log(1 / U1)
rows = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]


def main():
    D = []
    for d in itertools.product((0, 1, 6), repeat=9):
        if all(sum(row[j] * d[j] for j in range(9)) % 7 == 0 for row in rows):
            a = sum(1 for v in d if v != 0); D.append((d, U1 ** a))
    Z = sum(w for d, w in D); Ea = sum(w * sum(1 for v in d if v != 0) for d, w in D) / Z
    out = {"D_size": len(D), "Z": Z, "Ea": Ea, "target": Ea * LN, "levels": []}
    total_nodes = 0
    for i in range(9):
        groups = {}
        for d, w in D:
            groups.setdefault(d[:i], []).append((d[i], w))
        nodes = []
        by_support = {}
        EC = Elog = 0.0
        for pref, lst in sorted(groups.items()):
            children = {}
            for sym, w in lst:
                children[sym] = children.get(sym, 0.0) + w
            mass = sum(children.values()) / Z
            dist = sorted([(sym, w / sum(children.values())) for sym, w in children.items()])
            C = sum(v * v for _, v in dist); supp = len(dist)
            node = {"i": i, "prefix": list(pref), "mass": mass, "support_size": supp,
                    "support_symbols": [s for s, v in dist], "probabilities": [v for s, v in dist],
                    "C": C, "Y": -math.log(C), "gap": -math.log(C) + math.log(C)}
            nodes.append(node); EC += mass * C; Elog += mass * (-math.log(C))
            t = by_support.setdefault(supp, {"type": supp, "count": 0, "mass": 0.0, "nodes": []})
            t["count"] += 1; t["mass"] += mass; t["nodes"].append(len(nodes) - 1)
        row = {"i": i, "n_nodes": len(nodes), "mass_sum": sum(nd["mass"] for nd in nodes),
               "EC": EC, "Elog": Elog, "Jensen_gap": Elog + math.log(EC),
               "support_type_totals": list(by_support.values()), "nodes": nodes}
        total_nodes += len(nodes); out["levels"].append(row)
    out["total_nodes"] = total_nodes
    out["sum_Elog"] = sum(r["Elog"] for r in out["levels"])
    out["sum_gaps"] = sum(r["Jensen_gap"] for r in out["levels"])
    out["R2"] = out["sum_Elog"] - out["target"]
    out["R_J"] = -sum(math.log(r["EC"]) for r in out["levels"]) - out["target"]
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase35_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs: files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase35_files"] = sorted(files)
    with open(os.path.join(OUT_ROOT, "phase35_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for r in out["levels"]:
        print("i", r["i"], "nodes", r["n_nodes"], "masssum", r["mass_sum"], "EC", r["EC"], "Elog", r["Elog"], "gap", r["Jensen_gap"],
              "types", [(t["type"], t["count"], round(t["mass"], 12)) for t in r["support_type_totals"]])
    print("total_nodes", total_nodes, "Elog", out["sum_Elog"], "gaps", out["sum_gaps"], "R2", out["R2"], "RJ", out["R_J"])
    print("files", files[:30]); return 0


if __name__ == "__main__":
    raise SystemExit(main())
