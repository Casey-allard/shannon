#!/usr/bin/env python3
"""
Stage 5 Track 1B — Calibration, Exact baseR5 Extractor, and Standalone
LB-S3-1 (q=2 asym + S3b/C2) & LB-AC4 (q=3 3-regime decoupled) Scorer/Verifier.
"""
import json
import math
import os
import re
import sys
import time
from itertools import permutations

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3"
LOG_PATH = os.path.join(OUT_DIR, "track1b.log")
TANDON_DATA = "/home/callard/shannon/ShannonC7/TandonDataLower.lean"
WITNESS_367 = "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json"

WAVE25_RATE = 3.258839180620259
TARGET_D10 = 135092       # ceil(WAVE25_RATE**10) = 135092 (3.25883918**10 = 135091.89)
TARGET_D15 = 49652960     # > WAVE25_RATE**15 = 49652959.65

def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()

def v_to_id(v):
    return (((v[0]*7 + v[1])*7 + v[2])*7 + v[3])*7 + v[4]

def id_to_v(idx):
    v = [0]*5
    for i in range(4, -1, -1):
        v[i] = idx % 7
        idx //= 7
    return tuple(v)

def c7_close_coord(a, b):
    d = (a - b) % 7
    return d == 0 or d == 1 or d == 6

def is_close_5d(u, v):
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d > 1 and d < 6:
            return False
    return True

def hamming_c7(u, v):
    return sum(1 for a, b in zip(u, v) if a != b)

def closed_nbrs_5d(idx):
    v = id_to_v(idx)
    res = []
    for d0 in (-1, 0, 1):
        c0 = (v[0] + d0) % 7
        for d1 in (-1, 0, 1):
            c1 = (v[1] + d1) % 7
            for d2 in (-1, 0, 1):
                c2 = (v[2] + d2) % 7
                for d3 in (-1, 0, 1):
                    c3 = (v[3] + d3) % 7
                    for d4 in (-1, 0, 1):
                        c4 = (v[4] + d4) % 7
                        res.append((((c0*7 + c1)*7 + c2)*7 + c3)*7 + c4)
    return res

def parse_trie7_expr(s):
    """Iterative recursive-descent parser for Lean Trie7 5 literal."""
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', s)
    pos = 0
    def parse_node(depth, prefix, out):
        nonlocal pos
        while pos < len(tokens) and tokens[pos] == '(':
            pos += 1
        tok = tokens[pos]
        pos += 1
        if tok == '.empty':
            pass
        elif tok == '.leaf':
            out.append(tuple(prefix))
        elif tok == '.node':
            for digit in range(7):
                parse_node(depth + 1, prefix + [digit], out)
        else:
            raise ValueError(f"Unexpected token {tok} at {pos}")
        while pos < len(tokens) and tokens[pos] == ')':
            pos += 1
    # Clean token stream: actually track parens carefully
    pos = 0
    def parse_expr(prefix, out):
        nonlocal pos
        if tokens[pos] == '(':
            pos += 1
            parse_expr(prefix, out)
            assert tokens[pos] == ')', f"Expected ), got {tokens[pos]} at {pos}"
            pos += 1
            return
        tok = tokens[pos]
        pos += 1
        if tok == '.empty':
            return
        elif tok == '.leaf':
            out.append(tuple(prefix))
            return
        elif tok == '.node':
            for digit in range(7):
                parse_expr(prefix + [digit], out)
            return
        else:
            raise ValueError(f"Unexpected token {tok} at {pos}")
    out = []
    parse_expr([], out)
    return out

def extract_baseR5():
    with open(TANDON_DATA, "r") as f:
        text = f.read()
    names = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    res = {}
    for name in names:
        m = re.search(rf'^def {name} : Trie7 5 := (.+)$', text, re.MULTILINE)
        assert m, f"Could not find {name}"
        pts = parse_trie7_expr(m.group(1))
        res[name] = sorted([v_to_id(p) for p in pts])
    return res

def verify_indep_5d(ids):
    pts = [id_to_v(i) for i in ids]
    n = len(pts)
    for i in range(n):
        u = pts[i]
        for j in range(i + 1, n):
            if is_close_5d(u, pts[j]):
                return False, (ids[i], ids[j])
    return True, None

def verify_sep_5d(idsA, idsB):
    nbrA = set()
    for a in idsA:
        nbrA.update(closed_nbrs_5d(a))
    for b in idsB:
        if b in nbrA:
            return False, b
    return True, None

def get_nbr_mask(ids):
    mask = bytearray(16807)
    for x in ids:
        for y in closed_nbrs_5d(x):
            mask[y] = 1
    return mask

# BPZTables S2a, S3b, C2List_s3b exact weight evaluator (from LayeredSubstLower.lean & S3bJ45Lower.lean)
LETTERS = ['B', 'N', 'A', 'D', 'O', 'H', 'V']
T2A = {
    'B': [('B','B'), ('H','D'), ('V','A'), ('D','V'), ('A','H')],
    'N': [('N','N'), ('A','A'), ('A','D'), ('D','A'), ('D','D')],
    'A': [('A','N'), ('N','D')],
    'D': [('D','N'), ('N','A')],
    'O': [('O','N'), ('N','O')],
    'H': [('H','N'), ('N','V')],
    'V': [('V','N'), ('N','H')],
}
T3B = {
    'B': [('B','B','B'), ('B','H','A'), ('N','A','V'), ('N','D','H'), ('N','V','D'),
          ('A','B','H'), ('A','H','N'), ('A','H','D'), ('D','B','V'), ('D','V','N'),
          ('D','V','D'), ('H','N','D'), ('H','D','N'), ('H','D','D'), ('V','N','A'),
          ('V','A','B'), ('V','D','A')],
    'N': [('B','V','D'), ('N','N','N'), ('N','V','A'), ('A','N','H'), ('A','D','H'),
          ('A','H','N'), ('D','N','V'), ('D','D','H'), ('D','H','N'), ('H','V','D')],
    'A': [('N','B','A'), ('N','A','N'), ('A','B','B'), ('A','A','V'), ('A','H','A')],
    'D': [('N','B','D'), ('N','D','N'), ('D','B','B'), ('D','A','V'), ('D','H','A')],
    'O': [],
    'H': [('N','N','H'), ('N','H','N'), ('H','N','N'), ('H','V','V')],
    'V': [('N','N','V'), ('N','V','N'), ('V','N','N'), ('V','V','V')],
}
C2_S3B = [('B','B'), ('N','V'), ('A','H'), ('D','V'), ('H','D'), ('V','N'), ('V','A')]
C4A = [
    ('B','B','B','B'), ('B','N','V','B'), ('B','A','H','B'), ('B','D','V','B'), ('B','H','N','B'), ('B','H','D','B'),
    ('B','V','A','B'), ('N','B','B','V'), ('N','N','V','H'), ('N','A','V','H'), ('N','D','H','H'), ('N','H','N','H'),
    ('N','H','A','H'), ('N','V','D','V'), ('A','B','B','V'), ('A','N','H','H'), ('A','A','V','H'), ('A','D','H','H'),
    ('A','H','A','H'), ('A','V','N','H'), ('A','V','D','H'), ('D','B','B','H'), ('D','N','V','V'), ('D','A','V','V'),
    ('D','D','H','V'), ('D','H','N','V'), ('D','H','A','V'), ('D','V','D','V'), ('H','B','B','A'), ('H','N','V','D'),
    ('H','A','H','D'), ('H','A','V','N'), ('H','D','H','N'), ('H','D','V','D'), ('H','H','N','N'), ('H','H','N','D'),
    ('H','H','A','N'), ('H','H','D','D'), ('H','V','A','D'), ('H','V','D','N'), ('V','B','B','N'), ('V','B','B','D'),
    ('V','N','V','N'), ('V','N','V','A'), ('V','A','H','A'), ('V','D','V','A'), ('V','H','D','A'), ('V','V','N','A'),
    ('V','V','A','A'),
]

def sigma_w(w):
    return {'B': w['B'], 'N': w['N'], 'A': w['D'], 'D': w['A'], 'O': w['O'], 'H': w['V'], 'V': w['H']}

def apply_s2a(wL, wR):
    return {a: sum(wL[x]*wR[y] for x, y in T2A[a]) for a in LETTERS}

def apply_s3b(w0, w1, w2):
    return {a: sum(w0[x]*w1[y]*w2[z] for x, y, z in T3B[a]) for a in LETTERS}

def eval_c2(w0, w1):
    return sum(w0[x]*w1[y] for x, y in C2_S3B)

def eval_c4a(w0, w1, w2, w3):
    return sum(w0[a]*w1[b]*w2[c]*w3[d] for a, b, c, d in C4A)

def eval_bpz_tower_rate(w5):
    """Exact pure-BPZ multi-scale rate (S2a + S3b + C2/C4a, zero HetGao) for any valid 7-letter Realisation."""
    best_rate = 0.0
    best_info = ""
    # Try both orientations of w5
    for orient, r5 in [("id", w5), ("sig", sigma_w(w5))]:
        r10 = apply_s2a(r5, r5)
        r10A = apply_s2a(sigma_w(r5), r5)
        r15 = apply_s2a(r10A, r5)
        r20 = apply_s2a(r10A, sigma_w(r10A))
        r30 = apply_s2a(r15, sigma_w(r15))
        r35 = apply_s2a(r20, r15)
        r45 = apply_s2a(r30, r15)
        r60 = apply_s2a(r45, sigma_w(r15))
        r70 = apply_s2a(r45, apply_s2a(r15, r10A))
        # S3b combinations + C2
        for name, d_tot, card in [
            ("d10_C2", 10, eval_c2(r5, r5)),
            ("d20_C4a", 20, eval_c4a(r5, r5, r5, r5)),
            ("d40_C4a", 40, eval_c4a(r10A, r10A, r10A, r10A)),
            ("d60_C4a", 60, eval_c4a(r15, r15, r15, r15)),
            ("d120_C4a", 120, eval_c4a(r30, r30, r30, r30)),
        ]:
            if card > 0:
                rate = card ** (1.0 / d_tot)
                if rate > best_rate:
                    best_rate = rate
                    best_info = f"{orient}:{name}={rate:.10f}"
        # S3b(35,70,60) -> d=165 -> C2 -> d=330, and S3b(r,r,r) -> C2
        for name, (d0, a0), (d1, a1), (d2, a2) in [
            ("S3b_35_70_60", (35, r35), (70, r70), (60, r60)),
            ("S3b_15_30_30", (15, r15), (30, r30), (30, r30)),
            ("S3b_20_45_30", (20, r20), (45, r45), (30, r30)),
            ("S3b_30_60_45", (30, r30), (60, r60), (45, r45)),
        ]:
            rS = apply_s3b(a0, a1, a2)
            dS = d0 + d1 + d2
            for tag, card, dt in [
                ("C2_id", eval_c2(rS, rS), 2*dS),
                ("C2_sig", eval_c2(rS, sigma_w(rS)), 2*dS),
                ("C4a", eval_c4a(rS, rS, rS, rS), 4*dS),
            ]:
                if card > 0:
                    rate = math.exp(math.log(card) / dt)
                    if rate > best_rate:
                        best_rate = rate
                        best_info = f"{orient}:{name}_{tag}(d={dt})={rate:.10f}"
    return best_rate, best_info

def score_q2_asym(B, P0, P1, X):
    """Exact q=2 asymmetric 10D score (LB-S3-1 + C_2^asym) + BPZ Realisation weights."""
    m0 = get_nbr_mask(P0)
    m1 = get_nbr_mask(P1)
    nN = nX0 = nX1 = nBoth = 0
    for x in X:
        h0 = m0[x]
        h1 = m1[x]
        if h0 and h1:
            nBoth += 1
        elif h0:
            nX0 += 1
        elif h1:
            nX1 += 1
        else:
            nN += 1
    b0, b1 = len(P0), len(P1)
    if b1 > b0:
        b0, b1 = b1, b0
        nX0, nX1 = nX1, nX0
    card10 = len(B)**2 + b0*(2*nN + nX0 + nX1) + b1*(nX0 + nX1)
    # Valid 7-letter Realisation (Theorem LB-S3-1): A = X1 (hits V=P1, avoids H=P0), D = X0 (hits H=P0, avoids V=P1)
    # P(O) := P0 (sep from B, N; hits A/D/H/V ok since sep(O, A/D/H/V)=false!)
    w5 = {'B': len(B), 'N': nN, 'A': nX1, 'D': nX0, 'O': b0, 'H': b0, 'V': b1}
    return {
        "card10": card10,
        "rate10": card10 ** 0.1,
        "B": len(B), "b0": b0, "b1": b1,
        "c_clean": nN + nX0 + nX1, "N": nN, "X0": nX0, "X1": nX1, "dropped_both": nBoth,
        "w5": w5,
    }

def score_q3_lb_ac4(B, P0, P1, P2, X):
    """Exact 3-regime decoupled LB-AC4 15D score over all 6 port permutations."""
    ports = [P0, P1, P2]
    masks = [get_nbr_mask(P) for P in ports]
    counts = [0]*8
    for x in X:
        code = (masks[0][x]) | (masks[1][x] << 1) | (masks[2][x] << 2)
        counts[code] += 1
    bs = [len(P) for P in ports]
    nB = len(B)
    nN = counts[0]
    best_card = -1
    best_perm = None
    best_breakdown = None
    for perm in permutations((0, 1, 2)):
        b0, b1, b2 = bs[perm[0]], bs[perm[1]], bs[perm[2]]
        # Remap hit bits to new indices (0, 1, 2)
        cX0 = counts[1 << perm[0]]
        cX1 = counts[1 << perm[1]]
        cX2 = counts[1 << perm[2]]
        cX01 = counts[(1 << perm[0]) | (1 << perm[1])]
        cX02 = counts[(1 << perm[0]) | (1 << perm[2])]
        cX12 = counts[(1 << perm[1]) | (1 << perm[2])]
        nD1 = cX0 + cX1 + cX2
        nD2 = cX01 + cX02 + cX12
        # Exact LB-AC4 3-regime formula:
        # Bulk: |B|^3
        # Regime 0 (N x N): 3 * b0 * |N|^2
        # Regime 1 (one N + one D): 3 * |N| * [b0*(|D1| + |X12|) + b1*(|X0| + |X1| + |X02|) + b2*(|X2| + |X01|)]
        # Wait: verify X0,X1,X2 placement in S_r when b0>=b1>=b2:
        # T0=X0 (b0), T1=X1 (b1), T2=X2 (b2)
        # S0 avoids P0 -> X1, X2, X12 (b0)
        # S1 avoids P1 -> X0, X02 (b1)
        # S2 avoids P2 -> X01 (b2)
        # Total Regime 1 factor = b0*(X0+X1+X2+X12) + b1*(X1+X0+X02) + b2*(X2+X01)
        reg0 = 3 * b0 * (nN ** 2)
        reg1 = 3 * nN * (b0*(nD1 + cX12) + b1*(cX0 + cX1 + cX02) + b2*(cX2 + cX01))
        reg2 = (b0 + b1 + b2) * nD1 * (nD1 + nD2)
        card15 = (nB ** 3) + reg0 + reg1 + reg2
        if card15 > best_card:
            best_card = card15
            best_perm = perm
            best_breakdown = {
                "b": [b0, b1, b2], "N": nN, "D1": nD1, "D2": nD2,
                "X0": cX0, "X1": cX1, "X2": cX2, "X01": cX01, "X02": cX02, "X12": cX12,
                "dropped_triple": counts[7], "c_clean": nN + nD1 + nD2,
                "reg0": reg0, "reg1": reg1, "reg2": reg2,
            }
    return {
        "card15": best_card,
        "rate15": best_card ** (1.0 / 15.0),
        "B": nB,
        "perm": best_perm,
        **best_breakdown,
    }

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    log("=== Stage 5 Track 1B Calibration & Exact baseR5 X-Ray ===")
    t0 = time.time()
    base = extract_baseR5()
    for k, v in base.items():
        ok, bad = verify_indep_5d(v)
        assert ok, f"{k} not indep: {bad}"
        log(f"  Parsed {k}: |{k}| = {len(v)} (indep=OK)")

    I_tandon = sorted(set(base["tB5"]) | set(base["tS5"]))
    X_tandon = sorted(set(base["tX05"]) | set(base["tXH5"]) | set(base["tXV5"]))
    assert len(I_tandon) == 367 and len(X_tandon) == 367
    assert verify_indep_5d(I_tandon)[0] and verify_indep_5d(X_tandon)[0]
    assert verify_sep_5d(base["tB5"], base["tPH5"])[0]
    assert verify_sep_5d(base["tB5"], base["tPV5"])[0]

    with open(WITNESS_367, "r") as f:
        w367_json = json.load(f)
    I_wit = sorted([v_to_id(w) for w in w367_json["words"]])
    assert len(I_wit) == 367 and verify_indep_5d(I_wit)[0]
    log(f"  Loaded witness_k5_367.json: |I_wit| = {len(I_wit)}, equal to tB5 U tS5? {I_wit == I_tandon}")

    # Inspect baseR5's 8 ports
    S_set = set(base["tS5"])
    PH_set = set(base["tPH5"])
    PV_set = set(base["tPV5"])
    log(f"  baseR5 port overlap: |S∩PH|={len(S_set & PH_set)}, |S∩PV|={len(S_set & PV_set)}, |PH∩PV|={len(PH_set & PV_set)}")
    # Check Hamming distances between matched port vertices
    dists = []
    for p0 in base["tPH5"]:
        u = id_to_v(p0)
        nbrs_p1 = [hamming_c7(u, id_to_v(p1)) for p1 in base["tPV5"] if is_close_5d(u, id_to_v(p1))]
        dists.append(nbrs_p1)
    log(f"  baseR5 port Hamming distances (PH vs PV): {dists}")

    # Calibrate q=2 scorer + BPZ tower on baseR5
    q2 = score_q2_asym(base["tB5"], base["tPH5"], base["tPV5"], X_tandon)
    bpz_rate, bpz_info = eval_bpz_tower_rate(q2["w5"])
    log(f"  CALIB q=2 baseR5: card10={q2['card10']} (expected 134753), rate10={q2['rate10']:.10f}, w5={q2['w5']}")
    log(f"  CALIB pure-BPZ baseR5 best: {bpz_info} (note Wave25 w/ HetGao = {WAVE25_RATE:.15f})")
    assert q2["card10"] == 134753

    # Calibrate q=3 LB-AC4 with P2 = S5 (or P2 = PH5) just to check zero-edge & score sanity
    q3_check = score_q3_lb_ac4(base["tB5"], base["tPH5"], base["tPV5"], base["tS5"], X_tandon)
    log(f"  CALIB q=3 (B5, PH5, PV5, S5, X5): card15={q3_check['card15']}, rate15={q3_check['rate15']:.10f}, "
        f"dropped_triple={q3_check['dropped_triple']}, N={q3_check['N']}, D1={q3_check['D1']}, D2={q3_check['D2']}")

    # Quick cavity anatomy of ref367: how many vertices in C_7^5 have closedNbrCount(I_tandon, v) == 0, 1, 2?
    cnt = [0]*16807
    for x in I_tandon:
        for y in closed_nbrs_5d(x):
            cnt[y] += 1
    hist = {}
    for c in cnt:
        hist[c] = hist.get(c, 0) + 1
    log(f"  ref367 (tB5 U tS5) covering multiplicity histogram over 16,807 verts: {sorted(hist.items())}")
    # How many vertices in I_tandon have >=1 private neighbor (cnt==1 outside I)?
    priv_per_x = {}
    for x in I_tandon:
        p = [y for y in closed_nbrs_5d(x) if y != x and cnt[y] == 1]
        if p:
            priv_per_x[x] = p
    log(f"  ref367 vertices with >=1 single-site private move: {len(priv_per_x)} (total moves={sum(len(v) for v in priv_per_x.values())})")
    # Check witness_k5_367.json too!
    cnt_w = [0]*16807
    for x in I_wit:
        for y in closed_nbrs_5d(x):
            cnt_w[y] += 1
    priv_w = sum(1 for x in I_wit if any(y != x and cnt_w[y] == 1 for y in closed_nbrs_5d(x)))
    log(f"  witness_k5_367.json vertices with >=1 single-site private move: {priv_w}")

    # Save clean data file for C++ engines
    save_path = os.path.join(OUT_DIR, "baseR5_data.json")
    with open(save_path, "w") as f:
        json.dump({
            "I_tandon": I_tandon,
            "X_tandon": X_tandon,
            "I_wit": I_wit,
            **base,
        }, f)
    log(f"  Saved {save_path} in {time.time()-t0:.2f}s. Calibration PASSED 100%!")

if __name__ == "__main__":
    main()
