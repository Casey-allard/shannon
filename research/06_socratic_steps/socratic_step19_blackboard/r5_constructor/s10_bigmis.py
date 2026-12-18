"""Seat C driver (continuation): large-K 2-zone codes on H6 via the C iterated local search mwis_prod.c.
usage: s10_bigmis.py L m1 m2 K secs seed start.txt [tag]   (K = vertices per side by weight, 0 = all;
start-file vertices are always included).  Writes big2_<tag>.txt (verified separately by v_c_zones.py)."""
import sys, os, time, math, subprocess, tempfile, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import level1, product, check_is, weight, rate, write_code

L, m1, m2, K = map(int, sys.argv[1:5]); secs = float(sys.argv[5]); seed = int(sys.argv[6]); start = sys.argv[7]
tag = sys.argv[8] if len(sys.argv) > 8 else f"L{L}_m{m1}x{m2}_K{K}_s{seed}"
G = [level1(L, m1), level1(L, m2) if m2 != m1 else None]; G[1] = G[1] or G[0]
st = []
with open(start) as fh:
    for ln in fh:
        if ln.startswith("#") or not ln.strip():
            continue
        st.append(tuple(x.strip() for x in ln.split("||")))
sel = []
for z in range(2):
    g = G[z]; fw = np.array([float(x) for x in g["w"]]); o = [int(i) for i in np.argsort(-fw)]
    idx = {g["labels"][i][0]: i for i in range(len(g["w"]))}
    s = list(dict.fromkeys((o[:K] if K else o) + [idx[e[z]] for e in st if e[z] in idx]))
    sel.append(s)
Gs = [{"labels": [G[z]["labels"][i] for i in sel[z]], "w": [G[z]["w"][i] for i in sel[z]],
       "F": G[z]["F"][np.ix_(sel[z], sel[z])], "ms": G[z]["ms"]} for z in range(2)]
pos = [{G[z]["labels"][i][0]: k for k, i in enumerate(sel[z])} for z in range(2)]
p0 = [(pos[0][a], pos[1][b]) for a, b in st if a in pos[0] and b in pos[1]]
W0 = sum(Gs[0]["w"][a] * Gs[1]["w"][b] for a, b in p0)
n1, n2 = len(sel[0]), len(sel[1])
print(f"L={L} m=({m1},{m2}) K={K}: sides {n1},{n2} -> {n1*n2} product vertices; start {len(p0)} tuples rate {rate(W0, m1+m2):.6f}", flush=True)
tmp = os.environ.get("TMPDIR", tempfile.gettempdir()); d = tempfile.mkdtemp(dir=tmp)
exe, inp = os.path.join(d, "mw"), os.path.join(d, "in.bin")
out = f"big2_{tag}.pairs"
try:
    subprocess.run(["gcc", "-O2", "-o", exe, "mwis_prod.c", "-lm"], check=True)
    with open(inp, "wb") as fh:
        np.array([n1, n2], np.int32).tofile(fh)
        Gs[0]["F"].astype(np.uint8).tofile(fh); Gs[1]["F"].astype(np.uint8).tofile(fh)
        top = [max(g["w"]) for g in Gs]
        np.array([float(x) / float(top[0]) for x in Gs[0]["w"]]).tofile(fh)
        np.array([float(x) / float(top[1]) for x in Gs[1]["w"]]).tofile(fh)
        np.array([len(p0)], np.int32).tofile(fh); np.array(p0, np.int32).reshape(-1).tofile(fh)
    t0 = time.time()
    subprocess.run([exe, inp, out, str(secs), str(seed)], check=True)
finally:
    for f in (exe, inp):
        if os.path.exists(f):
            os.remove(f)
    os.rmdir(d)
with open(out) as fh:
    X = [tuple(map(int, ln.split())) for ln in fh.read().splitlines() if ln.strip()]
os.remove(out)
P = product(Gs[0], Gs[1], X); check_is(P, range(len(X)))
W = weight(P, range(len(X)))
print(f" RESULT |X|={len(X)} W={W} rate={rate(W, m1+m2):.6f} (start {rate(W0, m1+m2):.6f}) {time.time()-t0:.0f}s", flush=True)
write_code(P, range(len(X)), f"big2_{tag}.txt", f"levels<={L} (ILS, K={K})")
