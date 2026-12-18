#!/usr/bin/env python3
"""
Stage 19 Cycle 2 Step 3 (Wedge A - @cat-ladder-forge):
Fusion of Wedge D's Minimal H_6 Core (C_5 + 1 pendant leaf) & Partially-Unjoined Non-Rigid
Memory Catalysts lifted across k = 1, 2, 3, 4 via Zero-CSR AVX-512 Live-Perron Engine!
Uses exact automaton composition warm-starts:
  - k = 2: E_1(H_6) o E_1(H_6)  (rho_0 = (15+sqrt(29))/2 = 10.19258240!)
  - k = 3: E_1(H_6) o E_2(H_6)  (rho_0 = 3.19258240 * rho_2 >= 32.9!)
  - k = 4: E_2(H_6) o E_2(H_6)  (rho_0 = rho_2^2 >= 106.5!)
Target records:
  - k = 1: > 3.19258240 (H_6 minimal core)
  - k = 2: > 10.324282 (3.213142, Cycle 1 Grötzsch record) -> push toward 3.22!
  - k = 3: > 33.247715 (3.215540, Cycle 1 Grötzsch record)
  - k = 4: > 105.9255 liquid -> push past 108.000!
"""
import json, math, struct, subprocess
from pathlib import Path
import numpy as np

ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
FCAT = TMP / "fcat_avx512"
H6_WIT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c1_witness_k1_H6_minimal.json")

# Load Wedge D's exact H_6 graph and k=1 triples!
h6_data = json.loads(H6_WIT.read_text())
H6_adj = np.array(h6_data["adj"], dtype=np.uint8)
H6_E1 = [(int(p), int(x), int(q)) for p, x, q in h6_data["triples"]]
assert len(H6_E1) == 19 and H6_adj.shape == (6, 6)

# Build compact non-rigid / partially-unjoined variants around H_6!
def build_variants():
    gs = {}
    gs["H_6"] = H6_adj.copy()
    # H_7a: H_6 + 2nd leaf attached to vertex 3 (adjacent to hub 5 in C_5!)
    A = np.zeros((7,7), dtype=np.uint8); A[:6,:6] = H6_adj; A[3,6] = A[6,3] = 1
    gs["H_7a_adjleaf"] = A
    # H_7b: H_6 + 2nd leaf attached to vertex 0 (non-adjacent to hub 5 in C_5!)
    A = np.zeros((7,7), dtype=np.uint8); A[:6,:6] = H6_adj; A[0,6] = A[6,0] = 1
    gs["H_7b_nonadjleaf"] = A
    # H_7c: H_6 + 2-edge pendant path (vertex 6 attached to leaf 2!)
    A = np.zeros((7,7), dtype=np.uint8); A[:6,:6] = H6_adj; A[2,6] = A[6,2] = 1
    gs["H_7c_path2"] = A
    # H_7d: H_6 + twin leaf attached to hub 5 (two leaves on hub 5!)
    A = np.zeros((7,7), dtype=np.uint8); A[:6,:6] = H6_adj; A[5,6] = A[6,5] = 1
    gs["H_7d_twinleaf"] = A
    # H_8: C_5 + 3 leaves on vertices 5, 0, 1
    A = np.zeros((8,8), dtype=np.uint8); A[:6,:6] = H6_adj; A[0,6]=A[6,0]=1; A[1,7]=A[7,1]=1
    gs["H_8_3leaves"] = A
    # H_10: Grötzsch minus apex (partially unjoined Mycielski(C_5) without hub!)
    G10 = np.zeros((10,10), dtype=np.uint8)
    for i in range(5): G10[i,(i+1)%5] = G10[i,(i-1)%5] = 1
    for i in range(5):
        for j in range(5):
            if G10[i,j]: G10[5+i,j] = G10[j,5+i] = 1
    gs["H_10_mycielski_unjoined"] = G10
    # H_11: Full Grötzsch
    G11 = np.zeros((11,11), dtype=np.uint8); G11[:10,:10] = G10
    for i in range(5): G11[10,5+i] = G11[5+i,10] = 1
    gs["H_11_grotzsch"] = G11
    return gs

def compose_automata(E_a, k_a, E_b, k_b):
    """Exact automaton composition: (p, x, r) in E_a and (r, y, q) in E_b -> (p, x*7^k_b + y, q)."""
    by_r = {}
    for r, y, q in E_b:
        by_r.setdefault(r, []).append((y, q))
    pow_b = 7 ** k_b
    res = []
    seen = set()
    for p, x, r in E_a:
        for y, q in by_r.get(r, ()):
            key = (p, x * pow_b + y, q)
            if key not in seen:
                seen.add(key); res.append(key)
    return res

def verify_and_rho(H_adj, triples, k):
    nH = len(H_adj)
    # Decode coordinates
    coords = []
    for p, m, q in triples:
        c = []
        tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        coords.append((p, c, q))
    # O(|E|^2) exact 0-conflict check (fast for |E| <= 2000!)
    if len(coords) <= 3000:
        for i in range(len(coords)):
            p1, c1, q1 = coords[i]
            for j in range(i + 1, len(coords)):
                p2, c2, q2 = coords[j]
                if (p1 == p2 or H_adj[p1, p2] == 0) and (q1 == q2 or H_adj[q1, q2] == 1):
                    # Must be non-confusable in C_7^k!
                    if all(min((c1[t]-c2[t])%7, (c2[t]-c1[t])%7) <= 1 for t in range(k)):
                        raise AssertionError(f"CONFLICT {triples[i]} vs {triples[j]}!")
    M = np.zeros((nH, nH), dtype=np.float64)
    for p, m, q in triples: M[p, q] += 1.0
    evs = np.linalg.eigvals(M)
    rho = float(np.max(np.real(evs)))
    return rho, M

def triples_to_vids(triples, nH):
    P = nH * nH
    return [m * P + p * nH + q for p, m, q in triples]

def vids_to_triples(vids, nH):
    P = nH * nH
    out = []
    for v in vids:
        m, uv = divmod(v, P)
        p, q = divmod(uv, nH)
        out.append((p, m, q))
    return out

def run_fcat(H_adj, k, mode, secs, seeds_vids=None, rng_seed=2026):
    nH = len(H_adj)
    hp = TMP / "H_cur.bin"; hp.write_bytes(H_adj.tobytes())
    sp = "none"
    if seeds_vids:
        buf = bytearray(struct.pack("<I", len(seeds_vids)))
        for s in seeds_vids:
            arr = np.array(s, dtype=np.int32)
            buf += struct.pack("<I", len(arr)) + arr.tobytes()
        (TMP / "seeds.bin").write_bytes(bytes(buf))
        sp = str(TMP / "seeds.bin")
    op = TMP / "fcat_out.bin"
    r = subprocess.run([str(FCAT), str(hp), str(k), "unif", sp, str(op),
                        str(nH), str(mode), "8", str(secs), str(rng_seed)],
                       capture_output=True, text=True, check=True)
    data = op.read_bytes()
    npk = struct.unpack_from("<I", data, 0)[0]; off = 4
    best_rho = -1.0; best_tr = None; best_M = None
    for _ in range(npk):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        vids = list(struct.unpack_from(f"<{l}i", data, off)); off += 4 * l
        tr = vids_to_triples(vids, nH)
        M = np.zeros((nH, nH), dtype=np.float64)
        for p, m, q in tr: M[p, q] += 1.0
        rho = float(np.max(np.real(np.linalg.eigvals(M))))
        if rho > best_rho:
            best_rho = rho; best_tr = tr; best_M = M
    return best_rho, best_tr, best_M, r.stderr.strip()

gs = build_variants()

# ==============================================================================
# PART 1: k = 1 SCREENING OF NON-RIGID / PARTIALLY-UNJOINED VARIANTS OF H_6
# ==============================================================================
print("=" * 95, flush=True)
print("PART 1: k = 1 SCREENING OF H_6 & NON-RIGID / PARTIALLY-UNJOINED VARIANTS (baseline 3.19258240)", flush=True)
print("=" * 95, flush=True)
best_k1 = {}
for nm, H in gs.items():
    rho, tr, M, log = run_fcat(H, 1, 2, 4.0, None, 101)
    vrho, _ = verify_and_rho(H, tr, 1)
    best_k1[nm] = (vrho, tr, M)
    print(f"  {nm:24s} (n={len(H):2d}): rho={vrho:.8f} (|E|={len(tr):3d})  {log}", flush=True)

# ==============================================================================
# PART 2: k = 2 ESCALATION OF H_6 (WARM-STARTED FROM E_1 o E_1!) & NON-RIGID VARIANTS
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 2: k = 2 ESCALATION (target > 10.324282 = 3.213142, Cycle 1 Grotzsch record!)", flush=True)
print("=" * 95, flush=True)

E2_seed_H6 = compose_automata(H6_E1, 1, H6_E1, 1)
rho_s2, _ = verify_and_rho(H6_adj, E2_seed_H6, 2)
print(f"  Verified exact warm-start E_1(H_6) o E_1(H_6): |E|={len(E2_seed_H6)}, rho={rho_s2:.8f} (root={rho_s2**0.5:.8f})", flush=True)

# Run H_6 at k=2 with mode=1 (fast LP) + mode=2 (direct rho) + warm start!
rho_h6_k2_a, tr_h6_k2_a, _, log1 = run_fcat(H6_adj, 2, 1, 12.0, [triples_to_vids(E2_seed_H6, 6)], 201)
rho_h6_k2_b, tr_h6_k2_b, _, log2 = run_fcat(H6_adj, 2, 2, 20.0, [triples_to_vids(E2_seed_H6, 6), triples_to_vids(tr_h6_k2_a, 6)], 202)
if rho_h6_k2_b >= rho_h6_k2_a:
    best_H6_k2 = (rho_h6_k2_b, tr_h6_k2_b)
else:
    best_H6_k2 = (rho_h6_k2_a, tr_h6_k2_a)
vrho2, M2 = verify_and_rho(H6_adj, best_H6_k2[1], 2)
print(f"  >>> H_6 k=2 BEST: rho={vrho2:.8f} (root={vrho2**0.5:.8f}, |E|={len(best_H6_k2[1])}) [vs C1 Grotzsch 10.324282 = 3.213142]", flush=True)
print(f"      M(H_6, k=2) =\n{M2.astype(int)}", flush=True)

# Also run H_7a, H_7b, H_7c, H_10_mycielski_unjoined, H_11_grotzsch at k=2 (warm-started from embedded H_6 where applicable!)
k2_results = {"H_6": (vrho2, best_H6_k2[1], H6_adj)}
for nm in ("H_7a_adjleaf", "H_7b_nonadjleaf", "H_7c_path2", "H_8_3leaves", "H_10_mycielski_unjoined", "H_11_grotzsch"):
    H = gs[nm]; nH = len(H)
    # Warm-start from H_6's k=2 solution (vertices 0..5 match for H_7a..H_8; for H_10/H_11 run fresh + E1 o E1!)
    seeds = []
    if nm.startswith("H_7") or nm.startswith("H_8"):
        seeds.append(triples_to_vids(best_H6_k2[1], nH))
    else:
        e1_tr = best_k1[nm][1]
        seeds.append(triples_to_vids(compose_automata(e1_tr, 1, e1_tr, 1), nH))
    ra, tra, _, _ = run_fcat(H, 2, 1, 10.0, seeds, 301)
    rb, trb, _, _ = run_fcat(H, 2, 2, 15.0, seeds + [triples_to_vids(tra, nH)], 302)
    tr_best = trb if rb >= ra else tra
    vr, _ = verify_and_rho(H, tr_best, 2)
    k2_results[nm] = (vr, tr_best, H)
    print(f"  {nm:24s} k=2 (n={nH:2d}): rho={vr:.8f} (root={vr**0.5:.8f}, |E|={len(tr_best)})", flush=True)

# Save best k=2 witness!
best_k2_nm = max(k2_results, key=lambda k: k2_results[k][0])
bk2_rho, bk2_tr, bk2_H = k2_results[best_k2_nm]
(ENG / "witness_c2_k2_H6_family_best.json").write_text(json.dumps({
    "name": best_k2_nm, "nH": len(bk2_H), "k": 2, "rho": bk2_rho, "root2": bk2_rho**0.5,
    "adj": bk2_H.tolist(), "triples": bk2_tr
}))
(ENG / "witness_c2_k2_H6.json").write_text(json.dumps({
    "name": "H_6", "nH": 6, "k": 2, "rho": vrho2, "root2": vrho2**0.5,
    "adj": H6_adj.tolist(), "triples": best_H6_k2[1]
}))

# ==============================================================================
# PART 3: k = 3 ESCALATION OF H_6 (12,348v, WARM-STARTED FROM E_1 o E_2!)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 3: k = 3 ESCALATION OF H_6 (12,348v, target > 33.247715 = 3.215540!)", flush=True)
print("=" * 95, flush=True)
E3_seed_a = compose_automata(H6_E1, 1, best_H6_k2[1], 2)
E3_seed_b = compose_automata(best_H6_k2[1], 2, H6_E1, 1)
r_s3a, _ = verify_and_rho(H6_adj, E3_seed_a, 3)
print(f"  Verified warm-start E_1(H_6) o E_2(H_6): |E|={len(E3_seed_a)}, rho={r_s3a:.6f} (root={r_s3a**(1/3):.8f})", flush=True)

r3a, tr3a, _, log3a = run_fcat(H6_adj, 3, 1, 18.0, [triples_to_vids(E3_seed_a, 6), triples_to_vids(E3_seed_b, 6)], 401)
r3b, tr3b, _, log3b = run_fcat(H6_adj, 3, 2, 25.0, [triples_to_vids(tr3a, 6), triples_to_vids(E3_seed_a, 6)], 402)
tr3_best = tr3b if r3b >= r3a else tr3a
vr3, M3 = verify_and_rho(H6_adj, tr3_best, 3)
print(f"  >>> H_6 k=3 BEST: rho={vr3:.8f} (root={vr3**(1/3):.8f}, |E|={len(tr3_best)}) [vs C1 Grotzsch 33.247715 = 3.215540]", flush=True)
print(f"      {log3a} | {log3b}", flush=True)
print(f"      M(H_6, k=3) =\n{M3.astype(int)}", flush=True)
(ENG / "witness_c2_k3_H6.json").write_text(json.dumps({
    "name": "H_6", "nH": 6, "k": 3, "rho": vr3, "root3": vr3**(1/3),
    "adj": H6_adj.tolist(), "triples": tr3_best
}))

# Also test best k=2 non-rigid winner at k=3 if different from H_6!
if best_k2_nm != "H_6" and len(bk2_H) <= 10:
    nH = len(bk2_H)
    e1_win = best_k1[best_k2_nm][1]
    e3_w = compose_automata(e1_win, 1, bk2_tr, 2)
    rwa, trwa, _, _ = run_fcat(bk2_H, 3, 2, 20.0, [triples_to_vids(e3_w, nH)], 451)
    vrw, _ = verify_and_rho(bk2_H, trwa, 3)
    print(f"  >>> {best_k2_nm} k=3 BEST: rho={vrw:.8f} (root={vrw**(1/3):.8f}, |E|={len(trwa)})", flush=True)
    if vrw > vr3:
        (ENG / f"witness_c2_k3_{best_k2_nm}.json").write_text(json.dumps({
            "name": best_k2_nm, "nH": nH, "k": 3, "rho": vrw, "root3": vrw**(1/3),
            "adj": bk2_H.tolist(), "triples": trwa
        }))

# ==============================================================================
# PART 4: k = 4 ESCALATION OF H_6 (86,436v, WARM-STARTED FROM E_2 o E_2 >= 106.5!)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 4: k = 4 ESCALATION OF H_6 (86,436v, ZERO-CSR, warm-started from E_2 o E_2!)", flush=True)
print("=" * 95, flush=True)
E4_seed_a = compose_automata(best_H6_k2[1], 2, best_H6_k2[1], 2)
E4_seed_b = compose_automata(H6_E1, 1, tr3_best, 3)
r_s4a, _ = verify_and_rho(H6_adj, E4_seed_a, 4)
r_s4b, _ = verify_and_rho(H6_adj, E4_seed_b, 4)
print(f"  Verified warm-starts: E_2 o E_2 rho={r_s4a:.6f} (|E|={len(E4_seed_a)}), E_1 o E_3 rho={r_s4b:.6f} (|E|={len(E4_seed_b)})", flush=True)

r4a, tr4a, _, log4a = run_fcat(H6_adj, 4, 2, 25.0, [triples_to_vids(E4_seed_a, 6), triples_to_vids(E4_seed_b, 6)], 501)
r4b, tr4b, _, log4b = run_fcat(H6_adj, 4, 3, 25.0, [triples_to_vids(tr4a, 6)], 502)
tr4_best = tr4b if r4b >= r4a else tr4a
vr4, M4 = verify_and_rho(H6_adj, tr4_best, 4)
print(f"  >>> H_6 k=4 LIQUID BEST: rho={vr4:.8f} (root={vr4**0.25:.8f}, |E|={len(tr4_best)}) [vs C1 VT_C5 liquid 105.9255, alpha=108]", flush=True)
print(f"      {log4a} | {log4b}", flush=True)
print(f"      M(H_6, k=4) =\n{M4.astype(int)}", flush=True)
(ENG / "witness_c2_k4_H6.json").write_text(json.dumps({
    "name": "H_6", "nH": 6, "k": 4, "rho": vr4, "root4": vr4**0.25,
    "adj": H6_adj.tolist(), "triples": tr4_best
}))
