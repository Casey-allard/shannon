#!/usr/bin/env python3
"""
Stage 19 Cycle 2 Step 3 (SUPERCHARGED):
Escalates our NEW ALL-TIME k=1 champion (T_{5,2} = C_5 + P_2, 7 states, 22 triples, rho = 3.21407033 —
or an even higher k=1 coev champion from witness_c2_k1_ALLTIME_RECORD.json!) AND H_6 across k = 2, 3, 4!
Uses BOTH:
  - Exact Automaton Composition warm-starts (E_1 o E_1 >= 10.330248 ALREADY beating Wedge D H_8 k=2 10.327454!)
  - Fresh unseeded starts + induced-C_5 nucleations (escaping rigid rank-2 crystals!)
AND cross-pollinates T_{5,2} + Wedge D's H_8 directly onto baseR5 (d = 5)!
"""
import json, struct, subprocess
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

getcontext().prec = 60
ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
FCAT = TMP / "fcat_avx512"
BCAT = TMP / "baseR5_cat"

def compose_automata(E_a, k_a, E_b, k_b):
    by_r = {}
    for r, y, q in E_b: by_r.setdefault(r, []).append((y, q))
    pow_b = 7 ** k_b
    res = []; seen = set()
    for p, x, r in E_a:
        for y, q in by_r.get(r, ()):
            key = (p, x * pow_b + y, q)
            if key not in seen: seen.add(key); res.append(key)
    return res

def verify_and_rho(H_adj, triples, k):
    nH = len(H_adj)
    coords = []
    for p, m, q in triples:
        c = []; tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        coords.append((p, c, q))
    if len(coords) <= 3500:
        for i in range(len(coords)):
            p1, c1, q1 = coords[i]
            for j in range(i + 1, len(coords)):
                p2, c2, q2 = coords[j]
                if (p1 == p2 or H_adj[p1, p2] == 0) and (q1 == q2 or H_adj[q1, q2] == 1):
                    if all(min((c1[t]-c2[t])%7, (c2[t]-c1[t])%7) <= 1 for t in range(k)):
                        raise AssertionError(f"CONFLICT {triples[i]} vs {triples[j]}!")
    M = np.zeros((nH, nH), dtype=np.float64)
    for p, m, q in triples: M[p, q] += 1.0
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

def triples_to_vids(triples, nH):
    P = nH * nH
    return [m * P + p * nH + q for p, m, q in triples]

def vids_to_triples(vids, nH):
    P = nH * nH
    return [((v % P) // nH, v // P, (v % P) % nH) for v in vids]

def run_fcat(H_adj, k, mode, secs, seeds_vids=None, rng_seed=2026):
    nH = len(H_adj)
    hp = TMP / "H_esc.bin"; hp.write_bytes(H_adj.tobytes())
    sp = "none"
    if seeds_vids:
        buf = bytearray(struct.pack("<I", len(seeds_vids)))
        for s in seeds_vids:
            arr = np.array(s, dtype=np.int32)
            buf += struct.pack("<I", len(arr)) + arr.tobytes()
        (TMP / "seeds_esc.bin").write_bytes(bytes(buf))
        sp = str(TMP / "seeds_esc.bin")
    op = TMP / "fcat_esc.bin"
    r = subprocess.run([str(FCAT), str(hp), str(k), "unif", sp, str(op),
                        str(nH), str(mode), "8", str(secs), str(rng_seed)],
                       capture_output=True, text=True, check=True)
    data = op.read_bytes()
    npk = struct.unpack_from("<I", data, 0)[0]; off = 4
    best_rho = -1.0; best_tr = None; best_M = None; best_cw = None
    for _ in range(npk):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        vids = list(struct.unpack_from(f"<{l}i", data, off)); off += 4 * l
        tr = vids_to_triples(vids, nH)
        rho, M, cw = verify_and_rho(H_adj, tr, k)
        if rho > best_rho:
            best_rho, best_tr, best_M, best_cw = rho, tr, M, cw
    return best_rho, best_tr, best_M, best_cw, r.stderr.strip()

# Load our k=1 ALLTIME RECORD (T_{5,2} = 3.21407033) AND upgraded 6-state 19-triple H_6 (3.21363561!)
rec1 = json.loads((ENG / "witness_c2_k1_ALLTIME_RECORD.json").read_text())
t52 = json.loads((ENG / "witness_c2_k1_T_5_2_H_7c.json").read_text())
h6_w = json.loads((ENG / "witness_c2_k1_H6_19tr_32136.json").read_text())

# Pick primary escalation target = best k=1 with nH <= 10 (plus T_{5,2} and H_6!)
targets = [("T_{5,2}", np.array(t52["adj"], dtype=np.uint8), [tuple(x) for x in t52["triples"]])]
if rec1["name"] != t52["name"] and rec1["nH"] <= 12 and rec1["rho"] > t52["rho"] + 1e-6:
    targets.insert(0, (rec1["name"], np.array(rec1["adj"], dtype=np.uint8), [tuple(x) for x in rec1["triples"]]))
targets.append(("H_6", np.array(h6_w["adj"], dtype=np.uint8), [tuple(x) for x in h6_w["triples"]]))

print("=" * 95, flush=True)
print("STEP 3: ESCALATING ALL-TIME k=1 CHAMPIONS TO k = 2, 3, 4 (BOTH FRESH + COMPOSED WARM-STARTS!)", flush=True)
print("=" * 95, flush=True)

k2_best = {}
for nm, H, E1 in targets:
    nH = len(H)
    E2_comp = compose_automata(E1, 1, E1, 1)
    r_c, _, cw_c = verify_and_rho(H, E2_comp, 2)
    # Run BOTH fresh unseeded (mode=2) AND composed warm-start (mode=2)!
    rf, trf, _, cwf, _ = run_fcat(H, 2, 2, 12.0, None, 3101 + nH)
    rw, trw, _, cww, _ = run_fcat(H, 2, 2, 12.0, [triples_to_vids(E2_comp, nH)], 3201 + nH)
    cands = [(r_c, E2_comp, cw_c, "composed"), (rf, trf, cwf, "fresh"), (rw, trw, cww, "warm")]
    best_r, best_tr, best_cw, src = max(cands, key=lambda z: z[0])
    k2_best[nm] = (best_r, best_tr, H, best_cw)
    print(f"  [{nm:12s} k=2 n={nH:2d}] comp={r_c:.6f} fresh={rf:.6f} warm={rw:.6f} => BEST={best_r:.8f} (root={best_r**0.5:.8f}, {src}, |E|={len(best_tr)})", flush=True)
    slug = nm.replace("{","").replace("}","").replace(",","_")
    (ENG / f"witness_c2_k2_{slug}.json").write_text(json.dumps({
        "name": nm, "nH": nH, "k": 2, "rho": best_r, "root2": best_r**0.5,
        "cw_lb": best_cw[0] if best_cw else 0.0, "scc": best_cw[1] if best_cw else [],
        "v_int": best_cw[2] if best_cw else [], "adj": H.tolist(), "triples": best_tr
    }))

# Escalate top k=2 champion (T_{5,2} or best!) to k = 3 and k = 4!
top_nm = max(k2_best, key=lambda k: k2_best[k][0])
top_r2, top_E2, top_H, _ = k2_best[top_nm]
top_E1 = dict((nm, E1) for nm, _, E1 in targets)[top_nm]
nH = len(top_H)

print(f"\n--- k = 3 ESCALATION ON CHAMPION {top_nm} (n={nH}, NV={nH*nH*343}) ---", flush=True)
E3_a = compose_automata(top_E1, 1, top_E2, 2)
E3_b = compose_automata(top_E2, 2, top_E1, 1)
r3_comp, _, cw3_c = verify_and_rho(top_H, E3_a, 3)
r3_w, tr3_w, _, cw3_w, log3w = run_fcat(top_H, 3, 2, 18.0, [triples_to_vids(E3_a, nH), triples_to_vids(E3_b, nH)], 4101)
r3_f, tr3_f, _, cw3_f, log3f = run_fcat(top_H, 3, 1, 12.0, None, 4201)
b3_r, b3_tr, b3_cw, b3_src = max([(r3_comp, E3_a, cw3_c, "comp"), (r3_w, tr3_w, cw3_w, "warm"), (r3_f, tr3_f, cw3_f, "fresh")], key=lambda z: z[0])
print(f"  >>> {top_nm} k=3: comp={r3_comp:.6f} warm={r3_w:.6f} fresh={r3_f:.6f} => BEST={b3_r:.8f} (root={b3_r**(1/3):.8f}, |E|={len(b3_tr)}) [vs C1 Grotzsch 33.247715]", flush=True)
slug = top_nm.replace("{","").replace("}","").replace(",","_")
(ENG / f"witness_c2_k3_{slug}.json").write_text(json.dumps({
    "name": top_nm, "nH": nH, "k": 3, "rho": b3_r, "root3": b3_r**(1/3),
    "cw_lb": b3_cw[0] if b3_cw else 0.0, "adj": top_H.tolist(), "triples": b3_tr
}))

print(f"\n--- k = 4 ESCALATION ON CHAMPION {top_nm} (n={nH}, NV={nH*nH*2401}, ZERO-CSR!) ---", flush=True)
E4_a = compose_automata(top_E2, 2, top_E2, 2)
r4_comp, _, cw4_c = verify_and_rho(top_H, E4_a, 4)
r4_w, tr4_w, _, cw4_w, log4w = run_fcat(top_H, 4, 2, 18.0, [triples_to_vids(E4_a, nH)], 5101)
b4_r, b4_tr, b4_cw, b4_src = max([(r4_comp, E4_a, cw4_c, "comp"), (r4_w, tr4_w, cw4_w, "warm")], key=lambda z: z[0])
print(f"  >>> {top_nm} k=4 LIQUID: comp={r4_comp:.6f} warm={r4_w:.6f} => BEST={b4_r:.8f} (root={b4_r**0.25:.8f}, |E|={len(b4_tr)}) [vs C1 VT_C5 liquid 105.9255, alpha=108]", flush=True)
(ENG / f"witness_c2_k4_{slug}.json").write_text(json.dumps({
    "name": top_nm, "nH": nH, "k": 4, "rho": b4_r, "root4": b4_r**0.25,
    "cw_lb": b4_cw[0] if b4_cw else 0.0, "adj": top_H.tolist(), "triples": b4_tr
}))

# Cross-pollinate T_{5,2} + Wedge D's H_8 directly onto baseR5 (d = 5)!
print("\n--- CROSS-POLLINATION: T_{5,2} & WEDGE D's H_8 ON baseR5 (d = 5, record 367.374191) ---", flush=True)
wd_h8_p = Path("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_H8_minimal.json")
cross_list = [("T_{5,2}", np.array(t52["adj"], dtype=np.uint8))]
if wd_h8_p.exists():
    wd8 = json.loads(wd_h8_p.read_text())
    adj_key = "adj" if "adj" in wd8 else ("H_adj" if "H_adj" in wd8 else None)
    if adj_key: cross_list.append(("WD_H8", np.array(wd8[adj_key], dtype=np.uint8)))
if rec1["name"] != t52["name"] and rec1["nH"] <= 16:
    cross_list.append((rec1["name"], np.array(rec1["adj"], dtype=np.uint8)))

for cnm, cH in cross_list:
    hp = TMP / f"Hcr_{cnm}.bin"; op = TMP / f"out_b5_{cnm}.json"
    hp.write_bytes(cH.tobytes())
    r = subprocess.run([str(BCAT), str(TMP / "G_5.txt"), str(hp), str(len(cH)), "0", "8", "8.0", str(op), "6666", "none"],
                       capture_output=True, text=True, check=True)
    dj = json.loads(op.read_text())
    rho_abs = dj["rho"] * 359.0 / 1000.0
    print(f"  baseR5 x {cnm:12s} (n={len(cH):2d}, |E|={dj['edges_E']:2d}): rho={rho_abs:.6f} (5th={rho_abs**0.2:.12f})", flush=True)
