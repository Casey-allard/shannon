"""Seat C builder step 3: 2-zone marked-skeleton codes on H6 = weighted independent sets of S_{m1} x S_{m2}
(strong product of the zone graphs).  Core = top-K skeletons per zone (by exact weight) + the 1-zone optimum;
CP-SAT with product-clique constraints, warm-started from S1 x S1; then greedy extension over the full
dominated-pruned zone graphs.  V-only all-B skeletons of level > L are isolated and added as tails.
usage: s3_twozone.py L m1 m2 K tl [workers] [hintfile]"""
import sys, time, math, pickle, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from sk_lib import *
from ortools.sat.python import cp_model

L, m1, m2, K, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
GREEDY_THR = 1e-9
workers = int(sys.argv[6]) if len(sys.argv) > 6 else 12
hintfile = sys.argv[7] if len(sys.argv) > 7 else None
Z = []
for m in (m1, m2):
    with open(f"zg_L{L}_m{m}.pkl", "rb") as fh:
        Z.append(pickle.load(fh))
t0 = time.time()
sel = []
import os, json
VSEL = os.environ.get("VSEL")
for z in Z:
    order = sorted(range(len(z["w"])), key=lambda i: -z["w"][i])
    s = set(order[:K]) | set(z["S1"])
    if VSEL:
        with open(VSEL) as fh_:
            sh = json.load(fh_)["share"]
        thr = float(os.environ.get("VTHR", "1e-4"))
        nmz = {name(*z["c"][i]): i for i in range(len(z["c"]))}
        s |= {nmz[k] for k, v in sh.items() if v >= thr and k in nmz}
    sel.append(sorted(s, key=lambda i: -z["w"][i]))
V1, V2 = sel
A1 = Z[0]["A"][np.ix_(V1, V1)]; A2 = Z[1]["A"][np.ix_(V2, V2)]
w1 = [Z[0]["w"][i] for i in V1]; w2 = [Z[1]["w"][i] for i in V2]
cl1 = clique_cover(A1); cl2 = clique_cover(A2) if (m1 != m2 or K == 0) else None
if cl2 is None:
    cl2 = cl1 if V1 == V2 else clique_cover(A2)
n1, n2 = len(V1), len(V2)
print(f"L={L} m=({m1},{m2}) K={K}: core sizes {n1},{n2}; cliques {len(cl1)},{len(cl2)}; {time.time()-t0:.1f}s", flush=True)
md = cp_model.CpModel()
X = [[md.NewBoolVar("") for j in range(n2)] for i in range(n1)]
# aux: Y[c][j] = sum_{i in C1_c} X[i][j]  (<= 1), then for every C2: sum_{j in C2} Y[c][j] <= 1
for C1 in cl1:
    if len(C1) == 1:
        Y = [X[C1[0]][j] for j in range(n2)]
    else:
        Y = []
        for j in range(n2):
            y = md.NewBoolVar(""); md.Add(sum(X[i][j] for i in C1) == y); Y.append(y)
    for C2 in cl2:
        if len(C2) > 1:
            md.AddAtMostOne([Y[j] for j in C2])
top = w1[0] * w2[0]
md.Maximize(sum((w1[i] * w2[j] * 10 ** 12 // top) * X[i][j] for i in range(n1) for j in range(n2)))
pos1 = {v: k for k, v in enumerate(V1)}; pos2 = {v: k for k, v in enumerate(V2)}
hint = set()
if hintfile:
    if hintfile.endswith(".txt"):
        with open(hintfile) as fh:
            H = {"pairs": [tuple(x.strip() for x in ln.split("||")) for ln in fh if ln.strip() and not ln.startswith("#")]}
    else:
        with open(hintfile, "rb") as fh:
            H = pickle.load(fh)
    nm1 = {name(*Z[0]["c"][v]): k for k, v in enumerate(V1)}; nm2 = {name(*Z[1]["c"][v]): k for k, v in enumerate(V2)}
    for a, b in H["pairs"]:
        if a in nm1 and b in nm2:
            hint.add((nm1[a], nm2[b]))
else:
    hint = {(pos1[a], pos2[b]) for a in Z[0]["S1"] for b in Z[1]["S1"]}
for i in range(n1):
    for j in range(n2):
        md.AddHint(X[i][j], 1 if (i, j) in hint else 0)
sv = cp_model.CpSolver(); sv.parameters.num_workers = workers; sv.parameters.max_time_in_seconds = tl
sv.parameters.log_search_progress = False
st = sv.Solve(md)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    ch = [(V1[i], V2[j]) for i in range(n1) for j in range(n2) if sv.Value(X[i][j])]
else:
    ch = [(V1[i], V2[j]) for i, j in sorted(hint)]
    print(" no CP-SAT solution: falling back to hint", flush=True)
core = sum(Z[0]["w"][a] * Z[1]["w"][b] for a, b in ch)
print(f" CP-SAT {sv.StatusName(st)} pairs={len(ch)} core={core} bound/obj={sv.BestObjectiveBound()/max(1,sv.ObjectiveValue()):.6f} {time.time()-t0:.1f}s", flush=True)
# greedy extension over full pruned graphs
F1 = Z[0]["A"] | np.eye(len(Z[0]["w"]), dtype=bool); F2 = Z[1]["A"] | np.eye(len(Z[1]["w"]), dtype=bool)
ca = np.array([a for a, b in ch]); cb = np.array([b for a, b in ch])
fw1 = np.array([float(x) for x in Z[0]["w"]]); fw2 = np.array([float(x) for x in Z[1]["w"]])
thr = float(top) * GREEDY_THR
o1 = np.argsort(-fw1); o2 = np.argsort(-fw2)
cands = []
for a in o1:
    if fw1[a] * fw2[o2[0]] < thr:
        break
    for b in o2:
        if fw1[a] * fw2[b] < thr:
            break
        cands.append((fw1[a] * fw2[b], int(a), int(b)))
cands.sort(reverse=True)
print(f" greedy candidates {len(cands)}", flush=True)
added = 0
for wt, a, b in cands:
    if np.any(F1[a, ca] & F2[b, cb]):
        continue
    ca = np.append(ca, a); cb = np.append(cb, b); ch.append((a, b)); added += 1
core = sum(Z[0]["w"][a] * Z[1]["w"][b] for a, b in ch)
t1, t2 = Z[0]["tail"], Z[1]["tail"]
a1 = sum(Z[0]["w"][i] for i in Z[0]["S1"]); a2 = sum(Z[1]["w"][i] for i in Z[1]["S1"])
tot = core + t1 * a2 + a1 * t2 + t1 * t2
rate = math.exp(math.log(tot) / (m1 + m2))
r1 = math.exp(math.log((a1 + t1) * (a2 + t2)) / (m1 + m2))
print(f" greedy added {added}; core={core}\n TOTAL W={tot}\n rate={rate:.6f} (product of 1-zone optima: {r1:.6f}; target {TARGET}) excess_vs_target={rate-TARGET:+.6f}", flush=True)
tag = f"L{L}_m{m1}x{m2}_K{K}" + ("_th" if VSEL else "")
with open(f"tz_{tag}.pkl", "wb") as fh:
    pickle.dump({"pairs": [(name(*Z[0]["c"][a]), name(*Z[1]["c"][b])) for a, b in ch], "W": tot, "status": sv.StatusName(st), "file": f"code2z_H6_{tag}.txt"}, fh)
with open(f"code2z_H6_{tag}.txt", "w") as fh:
    fh.write(f"# H6 2-zone marked-skeleton code, zones {m1}+{m2}, levels<={L}, builder W={tot}\n")
    tails1 = ["B" + "|V|B" * l for l in range(L + 1, m1 + 1)]
    tails2 = ["B" + "|V|B" * l for l in range(L + 1, m2 + 1)]
    for a, b in ch:
        fh.write(f"{name(*Z[0]['c'][a])} || {name(*Z[1]['c'][b])}\n")
    for t in tails1:
        for i in Z[1]["S1"]:
            fh.write(f"{t} || {name(*Z[1]['c'][i])}\n")
    for i in Z[0]["S1"]:
        for t in tails2:
            fh.write(f"{name(*Z[0]['c'][i])} || {t}\n")
    for t in tails1:
        for t2 in tails2:
            fh.write(f"{t} || {t2}\n")
