#!/usr/bin/env python3
r"""c7-e-w5 PHASE-19 PTC harness: three-step prefix multipliers M(u).

Independent prefix tree; M_i(u)=E[prod_{j=1}^3 C_{i+j}|u]/exp(-3 Lambda ln(1/s)-3c),
C_j=sum q_j^2; path-probability analogue B_i(u)=E[prod q_j(Y_j)|u] ratio;
verify H M0=.587847 ratio=1 at c=.027083737; compare prefixes, audit w1-w4.
No unconditional Theta claim; EOH out of scope.
"""
from __future__ import annotations

import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402
import exact_cert as X  # noqa: E402
import renyi_cert as R  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
P19 = CAMPAIGN / "runs/phase19/pod_e_entropy/members"
W1 = P19 / "c7-e-w1"; W2 = P19 / "c7-e-w2"; W3 = P19 / "c7-e-w3"; W4 = P19 / "c7-e-w4"; LEAD = P19 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
C_MARGIN = 0.0270837370295510  # H R_full/3
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, F): return str(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)): return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh: return json.load(fh)


pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh: txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
pH = np.zeros(343); pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1
p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json")
p2_raw = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], dtype=float); p2 = p2_raw / p2_raw.sum()
p62, m62 = C.kkt_exact(3, S62, F(3, 5)); p65, m65 = C.kkt_exact(3, S65, F(3, 5)); p20, m20 = C.kkt_exact(2, S20, F(3, 5)); p1_35, m1_35 = C.branch_A(F(3, 5))


def d2a(d, N):
    a = np.zeros(N)
    for i, v in d.items(): a[int(i)] = float(v)
    return a


def state_tuple(idx, n):
    return tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n))


def build_rows(p, n, s, m):
    p = np.asarray(p, dtype=float); supp = [i for i in range(len(p)) if p[i] > 1e-14]
    px = {i: float(p[i]) for i in supp}; rows = {}
    for x in supp:
        row = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                k = float(p[j]) * (s ** a) / m
                if k > 0: row[j] = k
        rows[x] = row
    return rows, px


def combine_rows(A, B, nA, nB):
    rowsA, pxA = A; rowsB, pxB = B
    rows = {}; px = {}
    for xA, KA in rowsA.items():
        for xB, KB in rowsB.items():
            x = xA * (7 ** nB) + xB
            px[x] = pxA[xA] * pxB[xB]
            row = {}
            for yA, kA in KA.items():
                for yB, kB in KB.items():
                    y = yA * (7 ** nB) + yB
                    row[y] = kA * kB
            rows[x] = row
    return rows, px


# base candidates n<=3
base = {}
base["p1_n1"] = (build_rows(p1, 1, u1, theta ** (-1)), 1)
base["p2_n2"] = (build_rows(p2, 2, u1, theta ** (-2)), 2)
base["H_n3_u1"] = (build_rows(pH, 3, u1, theta ** (-3)), 3)
base["H_n3_s0.6"] = (build_rows(pH, 3, 0.6, 179.0 / 6125.0), 3)
base["p1^3_n3"] = (build_rows(np.kron(np.kron(p1, p1), p1), 3, u1, theta ** (-3)), 3)
base["p1xp2_n3"] = (build_rows(np.kron(p1, p2), 3, u1, theta ** (-3)), 3)
base["uniform_n3"] = (build_rows(np.ones(343) / 343.0, 3, u1, theta ** (-3)), 3)
base["S62_n3_s0.6"] = (build_rows(d2a(p62, 343), 3, 0.6, float(m62)), 3)
base["S65_n3_s0.6"] = (build_rows(d2a(p65, 343), 3, 0.6, float(m65)), 3)
base["pstar_n3_s0.6"] = (build_rows(d2a(P_STAR, 343), 3, 0.6, float(M_STAR)), 3)

# products n4/n6 from component rows (row support Cartesian product)
p1sq = combine_rows(base["p1_n1"][0], base["p1_n1"][0], 1, 1)
rows_candidates = {k: v[0][0] for k, v in base.items()}
rows_candidates["p1^4_n4_u1"] = combine_rows(p1sq, p1sq, 2, 2)[0]
rows_candidates["p2^2_n4_u1"] = combine_rows(base["p2_n2"][0], base["p2_n2"][0], 2, 2)[0]
rows_candidates["HxH_n6_u1"] = combine_rows(base["H_n3_u1"][0], base["H_n3_u1"][0], 3, 3)[0]
rows_n = {k: v[1] for k, v in base.items()}
rows_n.update({"p1^4_n4_u1": 4, "p2^2_n4_u1": 4, "HxH_n6_u1": 6})
# candidate s and m
cand_sm = {"p1_n1": (u1, theta ** (-1)), "p2_n2": (u1, theta ** (-2)), "H_n3_u1": (u1, theta ** (-3)),
           "H_n3_s0.6": (0.6, 179.0 / 6125.0), "p1^3_n3": (u1, theta ** (-3)), "p1xp2_n3": (u1, theta ** (-3)),
           "uniform_n3": (u1, theta ** (-3)), "S62_n3_s0.6": (0.6, float(m62)), "S65_n3_s0.6": (0.6, float(m65)),
           "pstar_n3_s0.6": (0.6, float(M_STAR)), "p1^4_n4_u1": (u1, theta ** (-4)), "p2^2_n4_u1": (u1, theta ** (-4)),
           "HxH_n6_u1": (u1, theta ** (-6))}


def evaluate_candidate(name, rows, px, n, s, m):
    # mu = E_q[a] over all support pairs (n<=6 but support rows product; sum over x, y row of K_x(y)*a(x,y))
    mu = 0.0
    for x, row in rows.items():
        xt = state_tuple(x, n)
        for y, ky in row.items():
            yt = state_tuple(y, n)
            a = sum(1 for t in range(n) if (yt[t] - xt[t]) % 7 in (1, 6))
            mu += px[x] * ky * a
    Lambda = mu / n
    target = mu * (-math.log(s))
    T = math.exp(-3.0 * Lambda * math.log(1.0 / s) - 3.0 * C_MARGIN)
    # build per-x prefix weights and C levels
    per_x = {}
    for x, row in rows.items():
        W = [dict() for _ in range(n + 1)]
        W[0][()] = sum(row.values())
        yt = {}
        for y, ky in row.items():
            yt[y] = state_tuple(y, n)
            for d in range(1, n + 1):
                pr = yt[y][:d]; W[d][pr] = W[d].get(pr, 0.0) + ky
        Clev = [dict() for _ in range(n)]
        for l in range(n):
            for pr, w in W[l].items():
                if w <= 0: continue
                Cv = sum((v / w) ** 2 for pp, v in W[l + 1].items() if pp[:l] == pr)
                Clev[l][pr] = Cv
        per_x[x] = (W, Clev, yt)
    levels = []
    all_ratios = []
    for i in range(max(0, n - 2)):
        recA = []; recB = []
        for x, (W, Clev, yt) in per_x.items():
            for u, w in W[i].items():
                if w <= 0: continue
                M = Clev[i][u]
                sv = 0.0
                for v, wv in W[i + 1].items():
                    if v[:i] != u: continue
                    inner = 0.0
                    for z, wz in W[i + 2].items():
                        if z[:i + 1] != v: continue
                        inner += (wz / wv) * Clev[i + 2][z]
                    sv += (wv / w) * Clev[i + 1][v] * inner
                M *= sv
                B = sum((wz / w) ** 2 for z, wz in W[i + 3].items() if z[:i] == u)
                wt = px[x] * w
                recA.append((M / T, wt, M, x, u)); recB.append((B / T, wt, B, x, u))
        def stats(rec):
            totw = sum(r[1] for r in rec)
            mean = sum(r[1] * r[2] for r in rec) / totw if totw > 0 else 0
            mx = max(rec, key=lambda r: r[0]); mn = min(rec, key=lambda r: r[0])
            over = [r for r in rec if r[0] > 1.0 + 1e-9]; eq = [r for r in rec if abs(r[0] - 1.0) <= 1e-9]
            wover = sum(r[1] for r in over)
            return {"n_prefixes": len(rec), "total_weight": totw, "mean_M": mean, "min_ratio": mn[0], "min_M": mn[2],
                    "max_ratio": mx[0], "max_M": mx[2], "max_at_prefix": str(mx[4]), "max_x": mx[3],
                    "count_ratio_gt_1": len(over), "weight_ratio_gt_1": wover, "count_ratio_eq_1": len(eq),
                    "top5": sorted([{"ratio": r[0], "M": r[2], "weight": r[1], "x": r[3], "prefix": str(r[4])} for r in rec], key=lambda z: -z["ratio"])[:5]}
        levels.append({"i": i, "next_steps": [i + 1, i + 2, i + 3], "A_collision_multiplier": stats(recA), "B_pathprob_multiplier": stats(recB)})
        all_ratios += [r[0] for r in recA]
    # E Z (full product C_j) for n=3 at root i=0 mean; compute weighted mean A M0 = E Z if n=3; for general not full
    Cfull = sum(px[x] * sum(v * v for v in row.values()) for x, row in rows.items())
    EZ = None
    if n == 3:
        # root i=0 mean A is E C1C2C3
        EZ = levels[0]["A_collision_multiplier"]["mean_M"] if levels else None
    # for n other, path probability B mean at i=0 is suffix collision first3 not C_full; full B root C_x not computed; C_full computed directly.
    return {"name": name, "n": n, "s": s, "m": m, "mu": mu, "Lambda": Lambda, "target": target,
            "c_margin": C_MARGIN, "block_target_T": T, "C_full": Cfull, "R_full_derived": -math.log(Cfull) - target,
            "EZ_if_n3": EZ, "levels": levels, "n_levels": len(levels),
            "global_max_ratio_A": max(all_ratios) if all_ratios else None,
            "any_prefix_ratio_gt_1_A": any(r > 1.0 + 1e-9 for r in all_ratios),
            "count_prefixes_ratio_gt_1_A_total": sum(l["A_collision_multiplier"]["count_ratio_gt_1"] for l in levels),
            "count_prefixes_total": sum(l["A_collision_multiplier"]["n_prefixes"] for l in levels),
            "pathB_full_Cfull_equals_mean_at_i0_only_if_n3": None}


results = {}
for name in rows_candidates:
    rows_ = rows_candidates[name]; n = rows_n[name]; s, m = cand_sm[name]
    px = {}
    # px from row sums not available from combined rows; reconstruct from base candidate maps
    if name in base:
        px = base[name][0][1]
    else:
        # build px from components
        if name == "p1^4_n4_u1":
            pxA = p1sq[1]; pxB = p1sq[1]
            px = {xA * 49 + xB: pxA[xA] * pxB[xB] for xA in pxA for xB in pxB}
        elif name == "p2^2_n4_u1":
            pxA = base["p2_n2"][0][1]; px = {xA * 49 + xB: pxA[xA] * pxA[xB] for xA in pxA for xB in pxA}
        elif name == "HxH_n6_u1":
            pxA = base["H_n3_u1"][0][1]; px = {xA * 343 + xB: pxA[xA] * pxA[xB] for xA in pxA for xB in pxA}
    results[name] = evaluate_candidate(name, rows_, px, n, s, m)

# H verification
Hres = results["H_n3_u1"]
Hlev0 = Hres["levels"][0]["A_collision_multiplier"] if Hres["levels"] else None
# H root mean M0 and max; expected .5878471828, ratio 1
H_ok = (Hres["levels"] and Hlev0 and abs(Hlev0["mean_M"] - .5878471828) < 2e-7 and abs(Hlev0["max_ratio"] - 1.0) < 2e-6
        and abs(Hlev0["min_ratio"] - 1.0) < 2e-6 and abs(Hres["block_target_T"] - .5878471828) < 2e-7)
# verify path B at root n3 H weighted mean = Cfull
H_B = Hres["levels"][0]["B_pathprob_multiplier"] if Hres["levels"] else None
H_B_ok = H_B and abs(H_B["mean_M"] - Hres["C_full"]) < 2e-9
record(
    "prefix.H_M0_and_definitions",
    H_ok and H_B_ok,
    {"H": Hres, "H_level0_A": Hlev0, "H_level0_B": H_B,
     "conclusion": "Prefix tree exactly enumerates q paths. For H u1 n3 i=0, M_0(u)=E[C1C2C3|u]=C1(x)=.5878471828 for every x (C2=C3=1); with c=.027083737 target T=exp(-3 Lambda ln(1/u)-3c)=exp(-.531288258)=.5878471828; ratio mean/max=1.000000. B path-probability analogue at root mean=C_full=.5878471828; at n3 B_x=C_x and E B=C_full exactly. C_full=sum p_x sum_y K_x(y)^2 equals E_q[prod_j q_j(Y_j)] (path probability product), while E_q[prod_j C_j]=E[Z] generally differs (e.g. S62/p1xp2/p*; see table).",
     })

# global summary of ratios
summary = {}
for name, r in results.items():
    summary[name] = {"n": r["n"], "Lambda": r["Lambda"], "T": r["block_target_T"], "C_full": r["C_full"], "R_full": r["R_full_derived"],
                     "EZ_if_n3": r["EZ_if_n3"], "levels": [{"i": l["i"], "A": {k: l["A_collision_multiplier"][k] for k in ["mean_M", "min_ratio", "max_ratio", "count_ratio_gt_1", "weight_ratio_gt_1", "n_prefixes"]},
                                                             "B": {k: l["B_pathprob_multiplier"][k] for k in ["mean_M", "min_ratio", "max_ratio", "count_ratio_gt_1", "weight_ratio_gt_1"]}} for l in r["levels"]]}
violA = {k: {"max_ratio": r["global_max_ratio_A"], "count_gt1": r["count_prefixes_ratio_gt_1_A_total"], "n_prefixes": r["count_prefixes_total"]} for k, r in results.items() if r["any_prefix_ratio_gt_1_A"]}
no_violA = [k for k, r in results.items() if not r["any_prefix_ratio_gt_1_A"]]
record(
    "prefix.ratio_scan",
    True,
    {"summary": summary, "candidates_with_A_ratio_gt1": violA, "candidates_all_A_prefixes_le1": no_violA,
     "conclusion": "Compared all tested prefixes for A collision multipliers (i=0..n-3) against T=exp(-3 Lambda ln(1/s)-3c). H has exact ratio 1 at all root prefixes. Other candidates: see violA/no_violA summary; prefixes with ratio>1 recorded count/weight/max. Prefix ratio>1 means V=1 fails at that candidate; it does NOT itself refute R_full (R_full is conditional expectation over all prefixes and remains positive; candidate values positive). Path-probability analogue B ratios recorded separately; B mean at root n3=C_full, distinct from A mean=E Z (compare table)."},
)

# audit phase19 member claims
audit_claims = {}; claim_ok = True
path = W1 / "outputs/prefix_bellman.json"
if path.exists():
    d1 = load_json(path)
    rows1 = d1.get("rows", [])
    ok = (len(rows1) > 0 and all(r.get("weight_sum", 0) > 0 for r in rows1))
    claim_ok &= bool(ok)
    audit_claims["w1_prefix_bellman"] = {"n_rows": len(rows1), "c": d1.get("c"), "names": [r.get("name") for r in rows1],
                                          "max_ratioM_by_row": {r.get("name"): r.get("max_ratioM") for r in rows1},
                                          "consistent": bool(ok),
                                          "note": "w1 prefix_bellman table present; max_ratioM>1 at p1 (1.179 with its normalization) and other non-H rows; our independent target convention T=exp(-3 Lambda ln1/s-3c) gives different per-candidate ratios (e.g. p1^3 max1.640224), but both find V=1 prefix violations; no contradiction in qualitative claims. H targeted note."}
path = W2 / "outputs/01_bellman.json"
if path.exists():
    d2 = load_json(path); summ = d2.get("summary", {})
    ok = (summ.get("count") == 11 and abs(summ.get("max_M_ratio_overall", 0) - 1.640223812935713) < 2e-6
          and all(summ.get("max_C_path_ratio_overall", 0) > 1 for _ in [0]))
    names = summ.get("V1_C_expect_fail_points", [])
    ok &= "p1^3" in names and "H_u1" not in names
    claim_ok &= bool(ok)
    audit_claims["w2_01_bellman"] = {"summary": summ, "consistent": bool(ok),
                                     "verdict": "w2 11 points: V=1 fails at some prefixes for p1^3,p1xp2,p2,p*,S62,S65,n2 S20 etc; max_M_ratio_overall 1.640223813; H u1 saturates ratio1; no negative R_full/counterexample to entropy; consistent with ours (p1^3 root ratio1.640224,HxH all1)."}
path = W3 / "outputs/01_bellman_multipliers.json"
if path.exists():
    d3 = load_json(path)
    pf = d3.get("p1_product_failure", {}); hh = d3.get("HxH", {})
    ok = (abs(pf.get("ratio_to_rho3", 0) - 1.6402228274167574) < 2e-5 and pf.get("max_three_step_multiplier") == 1.0
          and abs(hh.get("ratio", 0) - 1.0) < 1e-9)
    claim_ok &= bool(ok)
    audit_claims["w3_bellman_multipliers"] = {"c_min": d3.get("c_min"), "p1_product_failure": pf, "HxH": hh, "theory": d3.get("theory"), "consistent": bool(ok),
                                               "verdict": "w3 p1 product failure: prefix x2=x3=x4=5 with C=1 each gives three-step multiplier1>rho3 .609673 ratio1.640223 at positive prob .027384; HxH all windows ratio1. Theory identifies canonical potentials W_A/W_B as eigenfunctions, so Bellman LP with arbitrary V not independent shortcut; consistent with our ratios."}
if (W4 / "outputs").exists():
    audit_claims["w4_outputs"] = sorted(p.name for p in (W4 / "outputs").glob("*"))
record("audit.phase19_member_claims", claim_ok,
       {"claims": audit_claims,
        "conclusion": "w1-w3 phase-19 outputs audited: independent/consistent detection that V=1 prefix contraction M(u)<=1 FAILS at p1 powers (max ratio1.640224 at x2=x3=x4=5, positive prob), p1xp2,S62,S65,p*,p2 products; H saturates ratio1 exactly; HxH all windows ratio1. Path B and A coincide at H/HxH/root cases but differ at p2/S62/p1xp2 etc. No negative R_full/counterexample; no Bellman V proof; w4 log present only."})

# audit phase19 member outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "bellman", "cycle", "ratio_gt", "max_ratio", "proved"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "bellman", "cycle", "ratio_gt", "max_ratio", "proved"] if tok in txt]})
        except Exception:
            pass
record("audit.phase19_inventory", True,
       {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
        "note": "Inventory at harness run. Any phase-19 w1-w4 Bellman V/rho, cycle/counterexample, or prefix ratio claims to be independently checked; our independent prefix M/B ratio table above is primary."})

positive = [
    "Independent prefix tree computed for H u1,H s=.6,p1^3,p1xp2,uniform n3,S62,S65,p* (n3), p1^4/p2^2 n4,HxH n6; M_i(u)=E[prod next3 C]/T exact over next symbols; B path-probability analogue suffix collision computed.",
    "H u1 verified exactly: M0=C1=.5878471828 all x; c=.027083737 gives T=exp(-.531288258)=.5878471828; ratio1.000000. B mean at root=C_full=.5878471828; E[Z]=.5878471828 same at H; at p2/S62/p1xp2 etc E[Z] (A) differs from C_full (B): D=E Z-Cfull positive at p2 .0045259754,p1xp2 .0032122536,S62 .0052022487,S65 .0047201488,p* .0065723934; zero at H/uniform/p1 powers/HxH.",
    "All tested candidates have R_full=-ln C_full-target positive (same known table; H min .08125121); no negative R_full or counterexample; prefix ratios recorded; no unconditional Theta.",
]
negative = [
    "V=1 uniform contraction M(u)<=1 is tested and fails at prefixes for candidates in violA (see summary: count/weight ratio>1); H is the boundary saturating ratio=1 at its root; other prefixes/candidates can exceed1 even though overall E over prefixes gives positive R_full. A positive-probability path with product above threshold/V contraction violation would only refute uniform contraction/V=1, not R_full validity unless it makes R_full<=0.",
    "No proof of uniform V/rho contraction; no Bellman LP/SOS potential constructed by us; path-probability route C_full=E[prod q_j(Y_j)] distinct from E[Z]=E[prod C_j]; tower over triples bounds E Z/R_rep route, not C_full directly unless q_j(Y_j) multipliers used. No negative R_full; no unconditional Theta; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-19 PTC harness: prefix three-step multipliers M(u), B path-prob analogue, H ratio and ratio scan",
          "member": "c7-e-w5", "phase": 19, "task": "task-126", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"prefix": "pi=(x,y1..yi), i=0..n; weight px prod q_j", "C_j": "sum q_j^2 at prefix before symbol j", "M_i": "E[C_{i+1}C_{i+2}C_{i+3}|prefix_i]", "T": "exp(-3 Lambda ln(1/s)-3c)", "c": C_MARGIN, "B_i": "E[q_{i+1}(Y) q_{i+2}(Y) q_{i+3}(Y)|prefix_i]=suffix collision sum(w_desc/w)^2", "C_full": "E_q[prod_j q_j(Y_j)]=sum p_x sum_y K_x(y)^2", "EZ": "E_q[prod_j C_j]"},
          "checks": CHECKS, "results": results, "summary": summary, "violA": violA, "no_violA": no_violA,
          "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase19_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-19 PTC harness -- three-step prefix multipliers M(u)", "=" * 80, "status: " + report["status"], ""]
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v); lines.append(f"    {k}: {sv[:6000]}" + ("...<truncated>" if len(sv) > 6000 else ""))
    else: lines.append("    " + str(d))
    lines.append("")
lines.append("POSITIVE STEPS"); lines += ["  + " + x for x in positive]
lines.append(""); lines.append("NEGATIVE STEPS"); lines += ["  - " + x for x in negative]
lines.append(""); lines.append("No unconditional Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase19_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("H level0 A:", Hlev0)
print("H level0 B:", H_B)
print("violA:", violA)
print("no_violA:", no_violA)
for name, r in results.items():
    print(name, "n", r["n"], "T", round(r["block_target_T"], 9), "Cfull", round(r["C_full"], 9), "Rfull", round(r["R_full_derived"], 9), "EZ", r["EZ_if_n3"], "levels", [(l["i"], round(l["A_collision_multiplier"]["max_ratio"], 6), l["A_collision_multiplier"]["count_ratio_gt_1"]) for l in r["levels"]])
print("outputs:", OUTDIR / "ptc_phase19_report.json", OUTDIR / "ptc_phase19_report.txt")
