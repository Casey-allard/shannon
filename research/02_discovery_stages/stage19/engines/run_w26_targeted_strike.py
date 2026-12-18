#!/usr/bin/env python3
"""
TARGETED WAVE 26 BREAKTHROUGH STRIKE (warm-started + properly scaled temperature):
1. Recompile upgraded c2_baseR5_cat_cpp.cpp (relative T_start, {B, N+A+D} seeding, warm-start!).
2. Strike R170_w26 (d=170, already sitting at EXACT Wave 26 = 1.060774306134 via out_R55_w26_coev_n8.json!)
   padded to nH = 8, 10, 12, 14, 16 + fresh H_6, C_5, Grötzsch — target: rho/B > 1.060774306134 (WORLD RECORD!)!
3. Strike baseR5 (d=5, warm-started from exact 367.374191 H_6!) padded to nH = 6, 8, 10, 12, 16 — push toward 367.55+!
4. Strike R75_w26 (d=75) and R40_w26 (d=40) with proper temperature!
"""
import json, os, subprocess
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

getcontext().prec = 80
ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
comp_env = dict(os.environ, TMPDIR=str(TMP))

subprocess.run(["g++", "-pipe", "-O3", "-march=native", "-pthread", "-std=c++17",
                str(ENG / "c2_baseR5_cat_cpp.cpp"), "-o", str(TMP / "baseR5_cat")],
               check=True, env=comp_env)
print("[OK] Compiled upgraded baseR5_cat v2 (relative T + {B,N+A+D} seeding + warm-start)!", flush=True)

names = ["B","N","A","D","O","H","V"]
sep = {("B","O"),("B","H"),("B","V"),("N","A"),("N","D"),("N","O"),("N","H"),("N","V"),
       ("A","D"),("A","H"),("D","V")}
sep |= {(b,a) for a,b in sep}
adjG = np.array([[1 if (i!=j and (names[i],names[j]) not in sep) else 0 for j in range(7)] for i in range(7)], dtype=int)
W26 = Decimal("3.258840066218353")

w170 = [
    1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473,
    318731932543456034936053075258510337065917412290364705017392671847041774715142750281308,
    657418583407783571910633204287150048714526123696596664302592029838505369616188140575545,
    650524887809819680029679216443283897764977084799933891001791289486854373167784364657996,
    0,
    94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
    94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
]
w5 = [359, 322, 19, 26, 8, 8, 8]
w75 = [275393380062379167515397396275745368759, 134268205017348437979723829051990313366,
       68260236504875820949185434962533571071, 94373154584569393168771671947248531226,
       25509179255762471292038591454462328344, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344]

def verify_exact_cw(dj, w_int, d_pow):
    nH = dj["nH"]; H = dj["H_adj"]; tr = dj["triples"]
    for i in range(len(tr)):
        p1, L1, q1 = tr[i]
        for j in range(i+1, len(tr)):
            p2, L2, q2 = tr[j]
            if (p1==p2 or H[p1][p2]==0) and (L1==L2 or adjG[L1,L2]==1) and (q1==q2 or H[q1][q2]==1):
                raise AssertionError(f"CONFLICT {tr[i]} vs {tr[j]}")
    scale = Decimal(w_int[0])
    w_f = [float(Decimal(x) / scale) for x in w_int]
    M_f = np.zeros((nH, nH)); M_int = [[0]*nH for _ in range(nH)]
    for p, L, q in tr: M_f[p, q] += w_f[L]; M_int[p][q] += w_int[L]
    # Tarjan SCC
    ic = [0]; st = []; on = set(); idx = {}; low = {}; sccs = []
    def sc(v):
        idx[v] = low[v] = ic[0]; ic[0] += 1; st.append(v); on.add(v)
        for u in range(nH):
            if M_int[v][u] > 0:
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
    best_root = Decimal(0); best_ratio = Decimal(0); best_cert = None
    for scc in sccs:
        m = len(scc)
        sub = np.array([[M_f[a, b] for b in scc] for a in scc])
        ev, vc = np.linalg.eig(sub); ii = int(np.argmax(np.real(ev)))
        rv = np.abs(np.real(vc[:, ii]))
        if np.max(rv) <= 0: continue
        rv = rv / np.max(rv)
        # Refine eigenvector via 50 power iterations on sub + 0.25*max_rs*I for 15-digit accuracy!
        sh = 0.25 * float(np.max(np.sum(sub, axis=1)))
        if sh <= 1e-15: continue
        for _ in range(150):
            rv = sub @ rv + sh * rv
            mx = float(np.max(rv))
            if mx <= 1e-15: break
            rv = rv / mx
        v_int = [max(1, int(round(x * 10**12))) for x in rv]
        min_q = min(Decimal(sum(M_int[scc[i]][scc[j]] * v_int[j] for j in range(m))) / Decimal(v_int[i]) for i in range(m))
        root = min_q ** (Decimal(1) / Decimal(d_pow))
        if root > best_root:
            best_root = root; best_ratio = min_q / scale
            best_cert = {"scc": scc, "v_int": v_int, "min_q": str(min_q)}
    return best_ratio, best_root, best_cert

def write_G(path, w_int):
    scale = float(w_int[0])
    w_dbl = [1000.0 * float(x) / scale for x in w_int]
    lines = ["7", " ".join(f"{x:.15f}" for x in w_dbl)]
    for i in range(7): lines.append(" ".join(str(int(adjG[i,j])) for j in range(7)))
    path.write_text("\n".join(lines) + "\n")

def pad_seed(seed_json_path, target_nH):
    d = json.loads(seed_json_path.read_text())
    old_n = d["nH"]
    H = np.zeros((target_nH, target_nH), dtype=np.uint8)
    H[:old_n, :old_n] = np.array(d["H_adj"], dtype=np.uint8)
    # Connect padded vertices lightly to old vertices (random/cyc)
    for i in range(old_n, target_nH):
        H[i, i % old_n] = H[i % old_n, i] = 1
        H[i, (i + 1) % target_nH] = H[(i + 1) % target_nH, i] = 1
    tr_lines = [f"{p} {L} {q}" for p, L, q in d["triples"]]
    return H, "\n".join(tr_lines) + "\n"

# 1. STRIKE R170_w26 (warm-started from EXACT Wave 26 = 1.060774306134!)
print("="*95, flush=True)
print("STRIKE 1: R170_w26 (d=170, W26=1.060774306134 -> 3.258840066218353, theta=1.060996869!)", flush=True)
print("="*95, flush=True)
write_G(TMP / "G_170.txt", w170)
seed_w26 = TMP / "out_R55_w26_coev_n8.json"
for nH, secs in [(8, 8.0), (10, 10.0), (12, 12.0), (16, 15.0)]:
    H_init, s_txt = pad_seed(seed_w26, nH)
    hp = TMP / f"H170_{nH}.bin"; sp = TMP / f"S170_{nH}.txt"; op = TMP / f"out170_v2_{nH}.json"
    hp.write_bytes(H_init.tobytes()); sp.write_text(s_txt)
    subprocess.run([str(TMP / "baseR5_cat"), str(TMP / "G_170.txt"), str(hp),
                    str(nH), "1", "8", str(secs), str(op), str(3000 + nH), str(sp)],
                   capture_output=True, text=True, check=True)
    dj = json.loads(op.read_text())
    rat, root, cert = verify_exact_cw(dj, w170, 170)
    delta = root - W26
    mark = "  *** SHATTERED WAVE 26 WORLD RECORD!! ***" if delta > Decimal("1e-12") else ""
    print(f"  R170 coev n={nH:2d} (|E|={dj['edges_E']:2d}): rho/B={str(rat)[:15]}  EXACT_CW={str(root)[:21]} (delta={delta:+.16f}){mark}", flush=True)
    if delta > Decimal("1e-12"):
        (ENG / f"witness_WORLD_RECORD_R170_n{nH}.json").write_text(json.dumps({
            "realisation": "R170_w26", "d": 170, "nH": nH, "H_adj": dj["H_adj"], "triples": dj["triples"],
            "exact_cw_root": str(root), "rho_over_B": str(rat), "cw_cert": cert, "delta_vs_w26": str(delta)
        }, indent=2))

# Also cold-start H_6 and C_5 and coev_n6 on R170 with proper temperature!
H6 = np.zeros((6,6), dtype=np.uint8)
for i in range(5): H6[i,(i+1)%5] = H6[i,(i-1)%5] = 1
H6[0,5] = H6[5,0] = 1
for nm, H, mode, secs in [("H_6_cold", H6, 0, 8.0), ("coev_n6_cold", H6, 1, 10.0), ("coev_n10_cold", np.zeros((10,10),dtype=np.uint8), 1, 12.0)]:
    hp = TMP / f"H170_{nm}.bin"; op = TMP / f"out170_v2_{nm}.json"
    hp.write_bytes(H.tobytes())
    subprocess.run([str(TMP / "baseR5_cat"), str(TMP / "G_170.txt"), str(hp),
                    str(len(H)), str(mode), "8", str(secs), str(op), "4444", "none"],
                   capture_output=True, text=True, check=True)
    dj = json.loads(op.read_text())
    rat, root, cert = verify_exact_cw(dj, w170, 170)
    delta = root - W26
    mark = "  *** SHATTERED WAVE 26 WORLD RECORD!! ***" if delta > Decimal("1e-12") else ""
    print(f"  R170 {nm:14s} (|E|={dj['edges_E']:2d}): rho/B={str(rat)[:15]}  EXACT_CW={str(root)[:21]} (delta={delta:+.16f}){mark}", flush=True)

# 2. STRIKE baseR5 (d=5, warm-started from exact 367.374191 H_6!)
print("\n" + "="*95, flush=True)
print("STRIKE 2: baseR5 (d=5, warm-started from exact 367.374191 H_6! target > 367.549 = W26!)", flush=True)
print("="*95, flush=True)
write_G(TMP / "G_5.txt", w5)
seed_h6 = TMP / "out_H_6.json"
best_b5 = (Decimal(0), "", None, None)
for nH, secs in [(6, 6.0), (8, 8.0), (10, 10.0), (12, 12.0), (16, 15.0)]:
    H_init, s_txt = pad_seed(seed_h6, nH)
    hp = TMP / f"H5_{nH}.bin"; sp = TMP / f"S5_{nH}.txt"; op = TMP / f"out5_v2_{nH}.json"
    hp.write_bytes(H_init.tobytes()); sp.write_text(s_txt)
    subprocess.run([str(TMP / "baseR5_cat"), str(TMP / "G_5.txt"), str(hp),
                    str(nH), "1", "8", str(secs), str(op), str(5000 + nH), str(sp)],
                   capture_output=True, text=True, check=True)
    dj = json.loads(op.read_text())
    rat, root, cert = verify_exact_cw(dj, w5, 5)
    rho_abs = rat * Decimal(359)
    delta = root - W26
    mark = "  *** SHATTERED WAVE 26 ON PURE d=5 baseR5!! ***" if delta > Decimal("1e-12") else ""
    print(f"  baseR5 coev n={nH:2d} (|E|={dj['edges_E']:2d}): rho={str(rho_abs)[:14]}  EXACT_CW={str(root)[:20]} (delta={delta:+.12f}){mark}", flush=True)
    if root > best_b5[0]: best_b5 = (root, f"coev_n{nH}", dj, cert)

# Save best baseR5 (d=5) exact witness!
(ENG / "witness_c2_baseR5_cat_record.json").write_text(json.dumps({
    "realisation": "baseR5", "d": 5, "w_int": w5, "letters": names,
    "catalyst": best_b5[1], "nH": best_b5[2]["nH"], "H_adj": best_b5[2]["H_adj"], "triples": best_b5[2]["triples"],
    "exact_cw_root": str(best_b5[0]), "exact_rho": str(Decimal(best_b5[3]["min_q"])), "cw_cert": best_b5[3]
}, indent=2))
# Also save the exact 6-state H_6 367.374191 witness cleanly!
dj_h6 = json.loads(seed_h6.read_text())
rat_h6, root_h6, cert_h6 = verify_exact_cw(dj_h6, w5, 5)
(ENG / "witness_c2_baseR5_H6_exact.json").write_text(json.dumps({
    "realisation": "baseR5", "d": 5, "w_int": w5, "letters": names,
    "catalyst": "H_6", "nH": 6, "H_adj": dj_h6["H_adj"], "triples": dj_h6["triples"],
    "exact_cw_root": str(root_h6), "exact_rho": str(Decimal(cert_h6["min_q"])), "cw_cert": cert_h6
}, indent=2))
print(f"\n>>> SAVED VERIFIED baseR5 RECORD: {best_b5[1]} -> rho={str(Decimal(best_b5[3]['min_q']))[:14]}, 5th-root={str(best_b5[0])[:18]} <<<", flush=True)
