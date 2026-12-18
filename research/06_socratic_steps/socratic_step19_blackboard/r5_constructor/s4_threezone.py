"""Seat C builder step 4: 3-zone marked-skeleton codes on H6 = weighted independent sets of S_{m1}xS_{m2}xS_{m3}.
Candidates: pairs P = (pairs of a 2-zone solution on zones 1,2) U (top-K2 pairs by weight among top-K vertices),
third zone = top-K3 vertices U 1-zone optimum.  Constraints: clique cover of the pair graph G1xG2[P] times
clique cover of G3.  Warm start: (2-zone solution) x S1(z3).  Then greedy extension, then tails.
usage: s4_threezone.py L m1 m2 m3 twozone.pkl K2 K3 tl [workers]"""
import sys, time, math, pickle, itertools, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from sk_lib import *
from ortools.sat.python import cp_model

L, m1, m2, m3 = map(int, sys.argv[1:5]); tzf = sys.argv[5]; K2, K3 = int(sys.argv[6]), int(sys.argv[7]); tl = float(sys.argv[8])
workers = int(sys.argv[9]) if len(sys.argv) > 9 else 12
Z = []
for m in (m1, m2, m3):
    with open(f"zg_L{L}_m{m}.pkl", "rb") as fh:
        Z.append(pickle.load(fh))
nmidx = [{name(*z["c"][i]): i for i in range(len(z["c"]))} for z in Z]
with open(tzf, "rb") as fh:
    TZ = pickle.load(fh)
P0 = [(nmidx[0][a], nmidx[1][b]) for a, b in TZ["pairs"]]
t0 = time.time()
fw = [np.array([float(x) for x in z["w"]]) for z in Z]
o = [np.argsort(-f) for f in fw]
# candidate pairs: top-K2 by weight among products
cand = []
for a in o[0][:400]:
    for b in o[1][:400]:
        cand.append((fw[0][a] * fw[1][b], int(a), int(b)))
cand.sort(reverse=True)
P = list(dict.fromkeys(P0 + [(a, b) for _, a, b in cand[:K2]]))
V3 = list(dict.fromkeys(list(Z[2]["S1"]) + [int(c) for c in o[2][:K3]]))
F = [z["A"] | np.eye(len(z["w"]), dtype=bool) for z in Z]
pa = np.array([a for a, b in P]); pb = np.array([b for a, b in P])
AP = F[0][np.ix_(pa, pa)] & F[1][np.ix_(pb, pb)]
np.fill_diagonal(AP, False)
A3 = Z[2]["A"][np.ix_(V3, V3)]
clP = clique_cover(AP); cl3 = clique_cover(A3)
print(f"L={L} m=({m1},{m2},{m3}) |P|={len(P)} |V3|={len(V3)} cliques {len(clP)},{len(cl3)}  {time.time()-t0:.1f}s", flush=True)
md = cp_model.CpModel()
X = [[md.NewBoolVar("") for _ in V3] for _ in P]
for Q in clP:
    if len(Q) == 1:
        Y = [X[Q[0]][c] for c in range(len(V3))]
    else:
        Y = []
        for c in range(len(V3)):
            y = md.NewBoolVar(""); md.Add(sum(X[p][c] for p in Q) == y); Y.append(y)
    for C in cl3:
        if len(C) > 1:
            md.AddAtMostOne([Y[c] for c in C])
wP = [Z[0]["w"][a] * Z[1]["w"][b] for a, b in P]; w3 = [Z[2]["w"][c] for c in V3]
top = max(wP) * max(w3)
md.Maximize(sum((wP[p] * w3[c] * 10 ** 12 // top) * X[p][c] for p in range(len(P)) for c in range(len(V3))))
S3 = set(Z[2]["S1"]); P0s = set(P0)
for p in range(len(P)):
    for c in range(len(V3)):
        md.AddHint(X[p][c], 1 if (P[p] in P0s and V3[c] in S3) else 0)
print(f" model built {time.time()-t0:.1f}s", flush=True)
sv = cp_model.CpSolver(); sv.parameters.num_workers = workers; sv.parameters.max_time_in_seconds = tl
st = sv.Solve(md)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    ch = [(P[p][0], P[p][1], V3[c]) for p in range(len(P)) for c in range(len(V3)) if sv.Value(X[p][c])]
else:
    ch = [(a, b, c) for a, b in P0 for c in Z[2]["S1"]]
    print(" no CP-SAT solution: falling back to hint", flush=True)
core = sum(Z[0]["w"][a] * Z[1]["w"][b] * Z[2]["w"][c] for a, b, c in ch)
print(f" CP-SAT {sv.StatusName(st)} triples={len(ch)} core={core} {time.time()-t0:.1f}s", flush=True)
# greedy extension
ca = np.array([x[0] for x in ch]); cb = np.array([x[1] for x in ch]); cc = np.array([x[2] for x in ch])
thr = float(top) * 1e-9
cands = []
for a in o[0][:300]:
    for b in o[1][:300]:
        if fw[0][a] * fw[1][b] * fw[2][o[2][0]] < thr:
            break
        for c in o[2][:300]:
            v = fw[0][a] * fw[1][b] * fw[2][c]
            if v < thr:
                break
            cands.append((v, int(a), int(b), int(c)))
cands.sort(reverse=True)
added = 0
for v, a, b, c in cands:
    if np.any(F[0][a, ca] & F[1][b, cb] & F[2][c, cc]):
        continue
    ca = np.append(ca, a); cb = np.append(cb, b); cc = np.append(cc, c); ch.append((a, b, c)); added += 1
core = sum(Z[0]["w"][a] * Z[1]["w"][b] * Z[2]["w"][c] for a, b, c in ch)
print(f" greedy candidates {len(cands)} added {added}", flush=True)
# tails
T = [z["tail"] for z in Z]; S1 = [list(z["S1"]) for z in Z]; a1 = [sum(z["w"][i] for i in z["S1"]) for z in Z]
W2 = TZ["W"]
tot = core + W2 * T[2] + T[0] * (a1[1] + T[1]) * a1[2] + a1[0] * T[1] * a1[2]
rate = math.exp(math.log(tot) / (m1 + m2 + m3))
print(f" TOTAL W={tot}\n rate={rate:.6f} target {TARGET} diff {rate-TARGET:+.6f}", flush=True)
tag = f"L{L}_m{m1}x{m2}x{m3}_K{K2}_{K3}"
tl1 = ["B" + "|V|B" * l for l in range(L + 1, m1 + 1)]; tl2 = ["B" + "|V|B" * l for l in range(L + 1, m2 + 1)]
tl3 = ["B" + "|V|B" * l for l in range(L + 1, m3 + 1)]
nm = lambda z, i: name(*Z[z]["c"][i])
lines = [f"{nm(0,a)} || {nm(1,b)} || {nm(2,c)}" for a, b, c in ch]
# full 2-zone code (incl. its tails) x tail3
with open(TZ["file"]) as fh:
    two = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
for e in two:
    for t in tl3:
        lines.append(f"{e} || {t}")
for t in tl1:
    for y in [nm(1, i) for i in S1[1]] + tl2:
        for z in S1[2]:
            lines.append(f"{t} || {y} || {nm(2, z)}")
for x in S1[0]:
    for t in tl2:
        for z in S1[2]:
            lines.append(f"{nm(0, x)} || {t} || {nm(2, z)}")
with open(f"code3z_H6_{tag}.txt", "w") as fh:
    fh.write(f"# H6 3-zone marked-skeleton code, zones {m1}+{m2}+{m3}, levels<={L}, builder W={tot}\n")
    fh.write("\n".join(lines) + "\n")
with open(f"t3_{tag}.pkl", "wb") as fh:
    pickle.dump({"triples": [(nm(0, a), nm(1, b), nm(2, c)) for a, b, c in ch], "W": tot}, fh)
