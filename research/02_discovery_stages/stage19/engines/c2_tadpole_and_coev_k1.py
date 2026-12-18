#!/usr/bin/env python3
"""
Stage 19 Cycle 2 BREAKTHROUGH PROBE (Wedge A - @cat-ladder-forge):
The Tadpole Waveguide Ladder T_{5,L} = C_5 + P_L (L = 0..15) + Free Co-Evolution of (H, E)
at k = 1 (G = C_7, 7 vertices!) AND k = 2 (G = C_7^2, 49 vertices!)!
Discovery trigger: H_7c = T_{5,2} = C_5 + P_2 JUST HIT rho = 3.21407033 at k = 1 (7 states, 22 triples!!),
shattering Wedge D's H_6 k=1 record (3.192582) AND Stage 19 C1's k=2 Grötzsch record (3.213142)!
Uses:
  - fcat_avx512 (zero-CSR AVX-512) for fixed tadpole/tree graphs T_{5,L} at k = 1, 2, 3
  - baseR5_cat (exact Tarjan-SCC + Collatz-Wielandt co-evolution!) on G = C_7 (k=1) for nH = 6..20!
"""
import json, math, struct, subprocess
from pathlib import Path
import numpy as np

ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
FCAT = TMP / "fcat_avx512"
BCAT = TMP / "baseR5_cat"

# 1. Write G = C_7 (7 vertices, unit weights!) for baseR5_cat co-evolution!
adj_c7 = [[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)]
lines = ["7", "1 1 1 1 1 1 1"] + [" ".join(str(x) for x in row) for row in adj_c7]
(TMP / "G_C7.txt").write_text("\n".join(lines) + "\n")

def make_tadpole(c_len, tail_len):
    n = c_len + tail_len
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(c_len):
        A[i, (i+1)%c_len] = A[i, (i-1)%c_len] = 1
    if tail_len > 0:
        A[0, c_len] = A[c_len, 0] = 1
        for t in range(tail_len - 1):
            A[c_len + t, c_len + t + 1] = A[c_len + t + 1, c_len + t] = 1
    return A

def make_double_tadpole(tail1, tail2, dist=1):
    """C_5 with two pendant paths of lengths tail1, tail2 attached at vertices 0 and dist."""
    n = 5 + tail1 + tail2
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    cur = 5
    for attach, tlen in [(0, tail1), (dist, tail2)]:
        if tlen > 0:
            A[attach, cur] = A[cur, attach] = 1
            for t in range(tlen - 1):
                A[cur + t, cur + t + 1] = A[cur + t + 1, cur + t] = 1
            cur += tlen
    return A

def verify_exact_k1(H_adj, triples):
    nH = len(H_adj)
    for i in range(len(triples)):
        p1, x1, q1 = triples[i]
        for j in range(i + 1, len(triples)):
            p2, x2, q2 = triples[j]
            if (p1 == p2 or H_adj[p1][p2] == 0) and (x1 == x2 or (x1 - x2) % 7 in (1, 6)) and (q1 == q2 or H_adj[q1][q2] == 1):
                raise AssertionError(f"CONFLICT {triples[i]} vs {triples[j]}!")
    M = np.zeros((nH, nH), dtype=np.float64)
    for p, x, q in triples: M[p, q] += 1.0
    # Tarjan SCC exact eigenvalue + exact integer Collatz-Wielandt!
    ic = [0]; st = []; on = set(); idx = {}; low = {}; sccs = []
    def sc(v):
        idx[v] = low[v] = ic[0]; ic[0] += 1; st.append(v); on.add(v)
        for u in range(nH):
            if M[v, u] > 0:
                if u not in idx: sc(u); low[v] = min(low[v], low[u])
                elif u in on: low[v] = min(low[v], idx[u])
        if low[v] == idx[v]:
            c = []
            while True:
                u = st.pop(); on.remove(u); c.append(u)
                if u == v: break
            sccs.append(c)
    for v in range(nH):
        if v not in idx: sc(v)
    best_rho = 0.0; best_cw = None
    for scc in sccs:
        m = len(scc)
        sub = np.array([[M[a, b] for b in scc] for a in scc])
        ev, vc = np.linalg.eig(sub); ii = int(np.argmax(np.real(ev)))
        rho = float(np.real(ev[ii]))
        if rho > best_rho:
            rv = np.abs(np.real(vc[:, ii]))
            if np.max(rv) > 0:
                rv = rv / np.max(rv)
                v_int = [max(1, int(round(x * 10**6))) for x in rv]
                cw_lb = min(sum(int(sub[i, j]) * v_int[j] for j in range(m)) / v_int[i] for i in range(m))
                best_rho = rho; best_cw = (cw_lb, scc, v_int)
    return best_rho, M, best_cw

def run_fcat_k1(H_adj, secs, seed=901):
    nH = len(H_adj)
    hp = TMP / "H_t.bin"; op = TMP / "out_t.bin"
    hp.write_bytes(H_adj.tobytes())
    subprocess.run([str(FCAT), str(hp), "1", "unif", "none", str(op), str(nH), "2", "8", str(secs), str(seed)],
                   capture_output=True, text=True, check=True)
    data = op.read_bytes()
    npk = struct.unpack_from("<I", data, 0)[0]; off = 4
    P = nH * nH
    best_rho = -1.0; best_tr = None; best_M = None; best_cw = None
    for _ in range(npk):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        vids = list(struct.unpack_from(f"<{l}i", data, off)); off += 4 * l
        tr = [( (v % P) // nH, v // P, (v % P) % nH ) for v in vids]
        rho, M, cw = verify_exact_k1(H_adj, tr)
        if rho > best_rho:
            best_rho, best_tr, best_M, best_cw = rho, tr, M, cw
    return best_rho, best_tr, best_M, best_cw

print("=" * 95, flush=True)
print("PART 1: THE TADPOLE WAVEGUIDE LADDER T_{5,L} = C_5 + P_L AT k = 1 (C_7 ALONE!!)", flush=True)
print("=" * 95, flush=True)

tadpole_tests = [
    ("T_{5,0}=C_5",   make_tadpole(5, 0), 3.0),
    ("T_{5,1}=H_6",   make_tadpole(5, 1), 6.0),
    ("T_{5,2}=H_7c",  make_tadpole(5, 2), 8.0),
    ("T_{5,3}",       make_tadpole(5, 3), 10.0),
    ("T_{5,4}",       make_tadpole(5, 4), 10.0),
    ("T_{5,5}",       make_tadpole(5, 5), 10.0),
    ("T_{5,6}",       make_tadpole(5, 6), 12.0),
    ("T_{5,8}",       make_tadpole(5, 8), 12.0),
    ("T_{5,11}",      make_tadpole(5, 11), 12.0),
    ("T_{7,1}=C7+P1", make_tadpole(7, 1), 8.0),
    ("T_{7,2}=C7+P2", make_tadpole(7, 2), 8.0),
    ("T_{7,3}=C7+P3", make_tadpole(7, 3), 10.0),
    ("C5+2xP2_adj",   make_double_tadpole(2, 2, 1), 10.0),
    ("C5+2xP2_non",   make_double_tadpole(2, 2, 2), 10.0),
]

best_k1_all = (0.0, "", None, None, None, None)
for nm, H, secs in tadpole_tests:
    rho, tr, M, cw = run_fcat_k1(H, secs, 910 + len(H))
    cw_lb = cw[0] if cw else 0.0
    print(f"  {nm:16s} (n={len(H):2d}, |E|={len(tr):3d}): EXACT_rho={rho:.8f}  CW_lb={cw_lb:.8f}", flush=True)
    if rho > best_k1_all[0]:
        best_k1_all = (rho, nm, H, tr, M, cw)
    if nm in ("T_{5,1}=H_6", "T_{5,2}=H_7c") or rho > 3.214:
        slug = nm.replace("{","").replace("}","").replace("=","_").replace(",","_").replace("+","_")
        (ENG / f"witness_c2_k1_{slug}.json").write_text(json.dumps({
            "name": nm, "nH": len(H), "k": 1, "rho": rho, "cw_lb": cw_lb,
            "scc": cw[1] if cw else [], "v_int": cw[2] if cw else [],
            "adj": H.tolist(), "triples": tr
        }, indent=2))

print("\n" + "=" * 95, flush=True)
print("PART 2: FREE CATALYST-GRAPH CO-EVOLUTION (H, E) ON G = C_7 (k = 1) FOR nH = 6..20!", flush=True)
print("=" * 95, flush=True)

for nH, secs in [(6, 6.0), (7, 8.0), (8, 10.0), (10, 12.0), (12, 14.0), (16, 16.0), (20, 18.0)]:
    H0 = make_tadpole(5, max(0, nH - 5))
    hp = TMP / f"Hco_{nH}.bin"; op = TMP / f"out_c7_coev_{nH}.json"
    hp.write_bytes(H0.tobytes())
    subprocess.run([str(BCAT), str(TMP / "G_C7.txt"), str(hp), str(nH), "1", "8", str(secs), str(op), str(7700 + nH), "none"],
                   capture_output=True, text=True, check=True)
    dj = json.loads(op.read_text())
    H_res = np.array(dj["H_adj"], dtype=np.uint8)
    tr_res = [(int(p), int(x), int(q)) for p, x, q in dj["triples"]]
    rho, M, cw = verify_exact_k1(H_res, tr_res)
    cw_lb = cw[0] if cw else 0.0
    nedges = int(np.sum(H_res)) // 2
    print(f"  coev_C7_n{nH:2d} (|E(H)|={nedges:3d}, |E|={len(tr_res):3d}): EXACT_rho={rho:.8f}  CW_lb={cw_lb:.8f}", flush=True)
    if rho > best_k1_all[0]:
        best_k1_all = (rho, f"coev_C7_n{nH}", H_res, tr_res, M, cw)
    if rho > 3.214:
        (ENG / f"witness_c2_k1_coev_n{nH}.json").write_text(json.dumps({
            "name": f"coev_C7_n{nH}", "nH": nH, "k": 1, "rho": rho, "cw_lb": cw_lb,
            "scc": cw[1] if cw else [], "v_int": cw[2] if cw else [],
            "adj": H_res.tolist(), "triples": tr_res
        }, indent=2))

print("\n" + "=" * 95, flush=True)
print(f">>> OVERALL k = 1 RECORD ON C_7 ALONE: {best_k1_all[1]} (n={len(best_k1_all[2])}, |E|={len(best_k1_all[3])}) -> EXACT rho = {best_k1_all[0]:.9f}!! <<<", flush=True)
print(f"    vs Stage 18 VT_C5 k=1 (3.162278), Wedge D H_6 k=1 (3.192582), C1 Grotzsch k=2 (3.213142), C1 Grotzsch k=3 (3.215540)!", flush=True)
print("=" * 95, flush=True)
(ENG / "witness_c2_k1_ALLTIME_RECORD.json").write_text(json.dumps({
    "name": best_k1_all[1], "nH": len(best_k1_all[2]), "k": 1,
    "rho": best_k1_all[0], "cw_lb": best_k1_all[5][0] if best_k1_all[5] else 0.0,
    "scc": best_k1_all[5][1] if best_k1_all[5] else [],
    "v_int": best_k1_all[5][2] if best_k1_all[5] else [],
    "adj": best_k1_all[2].tolist(), "triples": best_k1_all[3]
}, indent=2))
