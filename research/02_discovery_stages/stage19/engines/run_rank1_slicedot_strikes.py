#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A — Theorem 19A.3 Rank-1 Slice-Dot Capacity Strikes!):
Theorem 19A.3 (5-line Lean-4-ready proof via Stage18LB.vlCatJoin_roundTrip_automaton):
  Let S_1 in I(C_7^c x C_7^d) have C_7^c-slice profile a = (a_0, ..., a_6),
  and let S_2 in I(C_7^{k2+2}) have C_7-slice profile c = (c_0, ..., c_6) along one axis.
  Setting E_1 = {(u, (m', v), v) : (u, m') in S_1, v in Z_7} in I(C_7^c x C_7^{d+1} x C_7^c)
  gives M_1 = a * 1^T, so M_1 M_2 = a * c^T has exact spectral radius rho(M_1 M_2) = a^T c!
  Hence Theta(C_7)^{d + 1 + k2} >= a^T c (whenever a_u c_u > 0 for some u)!

We test d = 2 (k=6, > 1109), d = 3 (k=7, > 3686), d = 4 (k=8, > 12127) paired with the
maximum-spread 7-slice profile c across ALL 45 certified 367-crystals of C_7^5!
"""
import json, math, re, struct, subprocess, time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
WF_BIN = TMP / "weighted_fiber_avx512"
W26 = 3.258840066218353

def graph_c7():
    A = np.zeros((7, 7), dtype=np.uint8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def complement(A):
    C = 1 - A; np.fill_diagonal(C, 0); return C.astype(np.uint8)

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def write_seed(path, sol):
    Path(path).write_bytes(struct.pack("<I", len(sol)) + struct.pack(f"<{len(sol)}i", *sol))

def verify_fiber_c7c(d, sol):
    C7c = complement(graph_c7())
    N = len(sol)
    if len(set(sol)) != N: return False
    u = np.array([v % 7 for v in sol], dtype=np.int32)
    m = np.array([v // 7 for v in sol], dtype=np.int32)
    coords = np.empty((N, d), dtype=np.int8)
    tmp = m.copy()
    for j in range(d - 1, -1, -1): coords[:, j] = tmp % 7; tmp //= 7
    Hcl = C7c.copy(); np.fill_diagonal(Hcl, 1)
    for i in range(0, N, 256):
        ie = min(N, i + 256)
        ok = (Hcl[u[i:ie, None], u[None, :]] > 0) & (np.arange(N)[None, :] > np.arange(i, ie)[:, None])
        if not np.any(ok): continue
        ri, ci = np.nonzero(ok); ri += i
        diff = np.abs(coords[ri] - coords[ci])
        if np.any(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1)): return False
    return True

# Find the highest-max-slice and highest-adjacent-pair-slice c among ALL 367-crystals in stage16 + Lean!
def parse_lean_trie(def_name):
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+\d+\s*:=", txt)
    rest = txt[m.end():]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    for i in range(7):
        sn = f"ps367Slice{i}"
        if sn in body and def_name != sn:
            ms = re.search(rf"def\s+{sn}\s*:\s*Trie7\s+4\s*:=", txt)
            rs = txt[ms.end():]
            es = re.search(r"\n(?:def |theorem |private |/--)", rs)
            body = body.replace(sn, "(" + (rs[:es.start()] if es else rs) + ")")
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def p():
        while pos[0] < len(tokens) and tokens[pos[0]] == "(":
            pos[0] += 1; res = p(); assert tokens[pos[0]] == ")"; pos[0] += 1; return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == ".empty": return []
        if tok == ".leaf": return [()]
        if tok == ".node":
            pts = []
            for d in range(7):
                for t in p(): pts.append((d,) + t)
            return pts
    return p()

crystals = [("ps367", parse_lean_trie("polakSchrijver367Trie"))]
for bp in [Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"),
           Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin")]:
    if bp.exists():
        data = bp.read_bytes(); n_cr = struct.unpack_from("<i", data, 0)[0]; off = 4
        for idx in range(n_cr):
            l = struct.unpack_from("<i", data, off)[0]; off += 4
            arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
            if l == 367:
                pts = []
                for v in arr:
                    c = []; t = v
                    for _ in range(5): c.append(t % 7); t //= 7
                    pts.append(tuple(reversed(c)))
                crystals.append((f"{bp.stem}_{idx}", pts))

# Score every crystal axis by BOTH max(c) AND max(c[i] + c[i+1]) (adjacent non-conflicting pair in C_7^c!)
best_profiles = []
for cname, pts in crystals:
    for ax in range(5):
        prof = [0] * 7
        for p in pts: prof[p[ax]] += 1
        max_adj = max(prof[i] + prof[(i+1)%7] for i in range(7))
        max_tri = max(prof[i] + prof[(i+1)%7] + prof[(i+2)%7] for i in range(7))
        best_profiles.append((max(prof), max_adj, max_tri, cname, ax, prof, pts))
best_profiles.sort(key=lambda t: (-t[0], -t[1], -t[2]))
print(f"Scanned {len(crystals)} 367-crystals ({len(best_profiles)} axes). Top 4 profiles:", flush=True)
for mx, ma, mt, cn, ax, pr, _ in best_profiles[:4]:
    print(f"  {cn:18s} ax={ax}: c={pr} (max={mx}, max_adj2={ma}, max_run3={mt})", flush=True)

# Pick the top profile (also keep top max_adj2 profile!)
top_c = best_profiles[0]
top_adj = max(best_profiles, key=lambda t: (t[1], t[0]))
print(f"Selected c_A ({top_c[3]} ax={top_c[4]}): {top_c[5]}", flush=True)
print(f"Selected c_B ({top_adj[3]} ax={top_adj[4]}): {top_adj[5]}", flush=True)

C7c = complement(graph_c7())
p_h = TMP / "wf_c7c.bin"; p_h.write_bytes(C7c.tobytes())
p_w = TMP / "wf_w.bin"; p_s = TMP / "wf_s.bin"; p_o = TMP / "wf_o.bin"

# Build exact base seeds for C_7^c x C_7^d using (C_7^c x C_7) [7] x C_7^{d-1} [3, 10, 33]!
c7_1_3 = [(0,), (2,), (4,)]
c7_2_10 = [(0, 0), (2, 0), (4, 6), (6, 5), (1, 5), (3, 4), (5, 3), (0, 3), (2, 2), (4, 1)]
c7_3_33 = parse_lean_trie("c7Pow3Trie")

def make_base_seed(d, base_pts):
    # S_1 = {(u, (u, *p)) : u in Z_7, p in base_pts} -> exact size 7 * len(base_pts)!
    sol = []
    for u in range(7):
        for p in base_pts:
            m = u
            for c in p: m = m * 7 + c
            sol.append(m * 7 + u)
    assert verify_fiber_c7c(d, sol)
    return sol

seeds_d = {
    2: make_base_seed(2, c7_1_3),   # 21
    3: make_base_seed(3, c7_2_10),  # 70
    4: make_base_seed(4, c7_3_33),  # 231
}

benchmarks = {6: (1109, W26**6), 7: (3686, W26**7), 8: (12127, W26**8)}

print("\n=== RUNNING THEOREM 19A.3 RANK-1 SLICE-DOT STRIKES (d = 2, 3, 4 -> k = 6, 7, 8!) ===", flush=True)
for d, secs in [(2, 5.0), (3, 10.0), (4, 16.0)]:
    k_tot = d + 4
    alpha_ref, w26_k = benchmarks[k_tot]
    best_dot = 0; best_sol = None; best_prof = None; best_a = None; max_card = 0
    for tag, prof_tuple in [("c_A", top_c), ("c_B", top_adj)]:
        c_vec = np.array(prof_tuple[5], dtype=np.float64)
        p_w.write_bytes(c_vec.tobytes())
        write_seed(p_s, seeds_d[d])
        subprocess.run([str(WF_BIN), str(p_h), str(d), str(p_w), str(p_s), str(p_o), "7", "8", f"{secs:.1f}", str(9500 + d*10 + (0 if tag=="c_A" else 1))],
                       check=True)
        for s in read_pack(p_o):
            a_vec = [0] * 7
            for vid in s: a_vec[vid % 7] += 1
            dot = sum(a_vec[i] * prof_tuple[5][i] for i in range(7))
            if len(s) > max_card: max_card = len(s)
            if dot > best_dot:
                assert verify_fiber_c7c(d, s), f"CONFLICT in d={d}!"
                best_dot, best_sol, best_prof, best_a = dot, list(s), prof_tuple, a_vec
    rt = best_dot ** (1.0 / k_tot)
    beat_alpha = "BEAT alpha!" if best_dot > alpha_ref else "below alpha"
    beat_w26 = ">>> WORLD RECORD > WAVE 26!! <<<" if best_dot > w26_k else ""
    print(f"  [d={d} -> k={k_tot}] max|S_1|={max_card:3d} (base={len(seeds_d[d]):3d}) | "
          f"BEST a^T c = {best_dot:6d} vs alpha(C_7^{k_tot})={alpha_ref:5d} (W26^{k_tot}={w26_k:8.2f}) | "
          f"rate={rt:.6f} [{beat_alpha}] {beat_w26}", flush=True)
    print(f"     a={best_a} (sum={sum(best_a)}), c={best_prof[5]} ({best_prof[3]} ax={best_prof[4]})", flush=True)
    if best_dot > alpha_ref:
        # Export exact 0-conflict witness JSON!
        s1_pairs = [[vid % 7, vid // 7] for vid in best_sol]
        (OUT / f"witness_thm19a3_k{k_tot}_dot{best_dot}.json").write_text(json.dumps({
            "theorem": "Theorem 19A.3 (Rank-1 Slice-Dot VL-CAT-JOIN)",
            "d_S1": d, "k_tot": k_tot, "a_T_c": int(best_dot), "rate": float(rt),
            "alpha_ref": alpha_ref, "a_profile": best_a, "c_profile": best_prof[5],
            "c_crystal": best_prof[3], "c_axis": best_prof[4],
            "S1_len": len(best_sol), "S1_u_m": s1_pairs,
            "S2_pts": [list(p) for p in best_prof[6]],
        }))
        print(f"     >>> Exported verified 0-conflict witness_thm19a3_k{k_tot}_dot{best_dot}.json!", flush=True)
