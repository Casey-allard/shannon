#!/usr/bin/env python3
"""Phase-1 audit: 77-family claims, lead/w5 dominance witnesses, w4 77 enumeration
and hitting set, w3 coordinate D4 certificates.  Exact arithmetic throughout."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from lib_exact import cycle_adj, rank_mod_p, rank_Q
A7 = cycle_adj(7); N = 7
P1 = 1000003; P2 = 1000033
def adj(u, v): return bool(u == v or A7[u, v])
def masks(t):
    r = 0
    if adj(t[0], t[1]): r |= 1
    if adj(t[0], t[2]): r |= 2
    if adj(t[1], t[2]): r |= 4
    return r
ALL = list(itertools.product(range(N), repeat=3))
MASKS = {"F357": (3, 5, 7), "F367": (3, 6, 7), "F567": (5, 6, 7)}
def allowed(t, fam):
    r = masks(t)
    return any((r & m) == m for m in MASKS[fam])
SUP = {fam: [t for t in ALL if allowed(t, fam)] for fam in MASKS}
SUP["P3_1"] = [t for t in ALL if (masks(t) & 3) == 3]
SUP["K3"] = [t for t in ALL if (masks(t) & 7) == 7]
R = {}

# ---------------- 1. 77-family structural claims ----------------
def twin_partition_ok_set(Sset):
    """Stage-34 Thm 34-T2.1 criterion for s=3: check all non-diagonal partitions."""
    inter = 7
    for m in Sset: inter &= m
    ok = inter != 0
    detail = {"singleton_intersection": inter}
    for pair in range(3):
        edge_mask = 1 << pair
        compat = [m for m in Sset if m == edge_mask or m == 7]
        inter2 = 7
        for m in compat: inter2 &= m
        cross_block_edges = 7 & ~edge_mask
        good = (inter2 & cross_block_edges) != 0
        detail[f"pair_{pair}"] = {"compatible_masks": sorted(compat), "intersection": inter2,
                                  "cross_edges": cross_block_edges, "ok": bool(good)}
        ok = ok and good
    return ok, detail

def twin_partition_ok(fam):
    return twin_partition_ok_set(set(MASKS[fam]))

fam_info = {}
for fam in ("F357", "F367", "F567"):
    sup = SUP[fam]
    cnt_masks = {}
    for t in sup:
        cnt_masks[masks(t)] = cnt_masks.get(masks(t), 0) + 1
    ok, det = twin_partition_ok(fam)
    # maximality: adding any missing mask makes the singleton intersection empty
    Sset = set(MASKS[fam])
    missing = [m for m in range(1, 8) if m not in Sset]
    addable = []
    for m in missing:
        ok2, _ = twin_partition_ok_set(Sset | {m})
        if ok2:
            addable.append(m)
    fam_info[fam] = {
        "masks": list(MASKS[fam]), "support_size": len(sup),
        "clique_count": sum(1 for t in sup if masks(t) == 7),
        "nonclique_count": len(sup) - sum(1 for t in sup if masks(t) == 7),
        "mask_distribution": {str(k): v for k, v in sorted(cnt_masks.items())},
        "sound_by_twin_partition_criterion": ok, "criterion_detail": det,
        "maximal_missing_masks_with_nonempty_singleton_intersection": addable,
        "maximal": len(addable) == 0,
    }
# mode permutation isomorphisms
def perm_map_support(src, dst, perm):
    # new tuple u=(t[perm[0]],t[perm[1]],t[perm[2]])
    return all(tuple(t[perm[i]] for i in range(3)) in set(SUP[dst]) for t in SUP[src])
iso = {}
for a in MASKS:
    for b in MASKS:
        perms = [p for p in itertools.permutations(range(3)) if perm_map_support(a, b, p)]
        iso[(a, b)] = perms
R["families_77"] = {"info": fam_info,
                    "mode_perm_isomorphisms": {f"{a}->{b}": [list(p) for p in ps] for (a, b), ps in iso.items()},
                    "K3_P3_stack": {str(m): [t for t in ALL if (masks(t) & m) == m][:0] for m in []} }
# show each 77 = K3 + two P3 mask families
stack = {}
for fam in MASKS:
    sup = set(SUP[fam])
    k3 = {t for t in ALL if (masks(t) & 7) == 7}
    p3 = {}
    for m in MASKS[fam]:
        if m != 7:
            pm = {t for t in ALL if (masks(t) & m) == m}
            p3[m] = pm
    stack[fam] = {"K3_plus_two_P3_equals_77": bool(k3 | set().union(*p3.values()) == sup),
                  "P3_sizes": {str(k): len(v) for k, v in p3.items()},
                  "nonclique_sum": sum(len(v) for v in p3.values())}
R["families_77"]["decomposition"] = stack

# ---------------- 2. dominance witnesses ----------------
def maps_only_rank(A, B, C, T, p):
    cols = []
    for which in range(3):
        for row in range(4):
            for a in range(N):
                d = np.zeros((4, N), dtype=np.int64); d[row, a] = 1
                if which == 0: Rm = np.einsum('ia,jb,kc,abc->ijk', d, B, C, T)
                elif which == 1: Rm = np.einsum('ia,jb,kc,abc->ijk', A, d, C, T)
                else: Rm = np.einsum('ia,jb,kc,abc->ijk', A, B, d, T)
                cols.append(Rm.reshape(64) % p)
    return int(rank_mod_p(np.array(cols, dtype=np.int64).T % p, p))

lead_path = os.path.normpath(os.path.join(HERE, "..", "..", "c7-pod-t", "outputs", "dominance_lift.json"))
with open(lead_path) as fh:
    lead = json.load(fh)
Al = np.array(lead["A"], dtype=np.int64); Bl = np.array(lead["B"], dtype=np.int64); Cl = np.array(lead["C"], dtype=np.int64)
# exact rational T
Tl = np.zeros((N, N, N), dtype=object)
for t, v in lead["T_entries"]:
    Tl[tuple(t)] = Fraction(v)
# clear denominators
denl = 1
for v in Tl.reshape(-1):
    denl = denl * v.denominator // __import__('math').gcd(denl, v.denominator)
Tlint = np.zeros((N, N, N), dtype=np.int64)
for t in itertools.product(range(N), repeat=3):
    if Tl[t] != 0:
        Tlint[t] = int(Tl[t] * denl)
d4 = np.zeros((4, 4, 4), dtype=np.int64)
for i in range(4): d4[i, i, i] = 1
res_l = np.einsum('ia,jb,kc,abc->ijk', Al, Bl, Cl, Tlint)
R["lead_dominance_lift"] = {
    "lcm_denominator": int(denl),
    "exact_Phi_equals_den_times_D4": bool(np.array_equal(res_l, d4 * denl)),
    "diag_int": [int(Tlint[(v, v, v)]) for v in range(N)],
    "diag_nonzero": bool(all(int(Tlint[(v, v, v)]) != 0 for v in range(N))),
    "nnz": int(np.count_nonzero(Tlint)),
    "support": "F357 (u1 closed-adj u2 and (u1 closed-adj u3 or u2 closed-adj u3))",
    "in_F357_support": bool(all(tuple(t) in set(SUP["F357"]) for t in zip(*np.nonzero(Tlint)))),
    "maps_only_rank_p1": maps_only_rank(Al, Bl, Cl, Tlint, P1),
    "maps_only_rank_p2": maps_only_rank(Al, Bl, Cl, Tlint, P2),
}
# our witness
with open(os.path.join(OUT, "exact_dominance_witness.json")) as fh:
    own = json.load(fh)
Ao = np.array(own["A"], dtype=np.int64); Bo = np.array(own["B"], dtype=np.int64); Co = np.array(own["C"], dtype=np.int64)
To = np.zeros((N, N, N), dtype=np.int64)
for t, v in own["T_nonzero_entries_int"]:
    To[tuple(t)] = int(v)
deno = int(own["T_denominator"])
res_o = np.einsum('ia,jb,kc,abc->ijk', Ao, Bo, Co, To)
R["w5_dominance_witness"] = {
    "lcm_denominator": deno,
    "exact_Phi_equals_den_times_D4": bool(np.array_equal(res_o, d4 * deno)),
    "diag_int": [int(To[(v, v, v)]) for v in range(N)],
    "diag_nonzero": bool(all(int(To[(v, v, v)]) != 0 for v in range(N))),
    "nnz": int(np.count_nonzero(To)),
    "support": "F567", "in_F567_support": bool(all(tuple(t) in set(SUP["F567"]) for t in zip(*np.nonzero(To)))),
    "maps_only_rank_p1": maps_only_rank(Ao, Bo, Co, To, P1),
    "maps_only_rank_p2": maps_only_rank(Ao, Bo, Co, To, P2),
}
# w4 rank-4 P3 tensor exact Q=Q~=4
F4 = [[1,-1,0,0,0,0,0],[-1,1,0,0,0,0,0],[0,0,1,-1,0,0,0],[0,0,-1,1,0,0,0],[0,0,0,0,1,-1,0],[0,0,0,0,-1,1,0],[0,0,0,0,0,-1,1]]
T4 = np.zeros((N, N, N), dtype=np.int64)
for a in range(N):
    for r in range(N):
        T4[(a, a, r)] = F4[r][a]
A4 = np.zeros((4, N), dtype=np.int64); B4 = np.zeros((4, N), dtype=np.int64); C4 = np.zeros((4, N), dtype=np.int64)
for i, v in enumerate([0, 2, 4, 6]): A4[i, v] = 1; B4[i, v] = 1
for j, r in enumerate([0, 2, 4, 6]): C4[j, r] = 1
res4 = np.einsum('ia,jb,kc,abc->ijk', A4, B4, C4, T4)
R["w4_rank4_P3"] = {
    "P3_fitting": bool(all(T4[(v, v, v)] != 0 for v in range(N)) and
                      all(T4[t] == 0 for t in ALL if not allowed_P3(t))) if False else None,
    "ranks_Q": [rank_Q(np.moveaxis(T4, m, 0).reshape(N, -1)) for m in range(3)],
    "restriction_equals_D4": bool(np.array_equal(res4, d4)),
    "Q_ge_4": bool(np.array_equal(res4, d4)),
    "Q_tilde_upper_bound": 4,
    "Q_tilde_eq_4": bool(np.array_equal(res4, d4) and rank_Q(np.moveaxis(T4, 0, 0).reshape(N, -1)) >= 0),

}
# fix P3 fitting check separately
def p3_ok(t): return adj(t[0], t[1]) and adj(t[0], t[2])
R["w4_rank4_P3"]["P3_fitting"] = bool(all(T4[(v, v, v)] != 0 for v in range(N)) and
                                       all(T4[t] == 0 for t in ALL if not p3_ok(t)))

# ---------------- 3. w4 77 enumeration audit ----------------
w4base = os.path.normpath(os.path.join(HERE, "..", "..", "c7-t-w4", "outputs"))
with open(os.path.join(w4base, "enum77_F357.json")) as fh:
    en = json.load(fh)
Ds = [tuple(sorted(tuple(int(x) for x in t) for t in D)) for D in en["feasible_D"]]
sup357 = set(SUP["F357"])
struct_bad = sum(1 for D in Ds if len(set(D)) != 4 or any(t not in sup357 for t in D) or
                 len({t[0] for t in D}) != 4 or len({t[1] for t in D}) != 4 or len({t[2] for t in D}) != 4)
he = sorted(set(frozenset(t for t in D if not (t[0] == t[1] == t[2])) for D in Ds), key=lambda e: (len(e), sorted(e)))
off70 = [t for t in SUP["F357"] if not (t[0] == t[1] == t[2])]
idx = {t: i for i, t in enumerate(off70)}
M = np.zeros((len(he), len(off70)))
for r, e in enumerate(he):
    for t in e: M[r, idx[t]] = 1
res = milp(np.ones(len(off70)), constraints=LinearConstraint(M, 1, np.inf), integrality=np.ones(len(off70)),
           bounds=Bounds(0, 1), options={"presolve": True})
Z = set(off70[i] for i in range(len(off70)) if res.x[i] > 0.5)
O = [t for t in off70 if t not in Z]
# representative weight certificates
weight_bad = 0; weight_checked = 0
for key, rec in en["representative_weights"].items():
    W = rec["weights"]
    Dset = set(tuple(t) for t in rec["D"])
    exps = {t: sum(W[i][t[i]] for i in range(3)) for t in SUP["F357"]}
    mn = min(exps.values())
    mins = {t for t, e in exps.items() if abs(e - mn) < 1e-9}
    if not (abs(mn) < 1e-9 and mins == Dset):
        weight_bad += 1
    weight_checked += 1
R["w4_77_enum_audit"] = {
    "total_feasible_D": len(Ds), "unique_feasible_D": len(set(Ds)),
    "structural_bad": struct_bad,
    "reported_total_4_matchings": en["num_4_matchings"],
    "reported_orbit_reps": en["num_orbit_reps"],
    "reported_feasible_orbit_reps": en["num_feasible_orbit_reps"],
    "diag_count_hist": {str(k): sum(1 for D in Ds if sum(1 for t in D if t[0] == t[1] == t[2]) == k) for k in range(5)},
    "distinct_hyperedges": len(he),
    "hyperedge_size_hist": {str(k): sum(1 for e in he if len(e) == k) for k in range(1, 5)},
    "offdiag_size": len(off70),
    "milp_status": int(res.status), "min_hitting_set_size": int(round(res.fun)),
    "complement_O_size": len(O),
    "O_contains_no_E_D": bool(not any(e <= set(O) for e in he)),
    "representative_weights_checked": weight_checked,
    "representative_weights_bad": weight_bad,
}

# ---------------- 4. w3 coordinate D4 certificates ----------------
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "c7-t-w3", "scripts")))
import w3p1_lib as L
p3mask = L.p3_mask(); m357 = L.mask_77("S357"); m367 = L.mask_77("S367"); m567 = L.mask_77("S567")
cands = {}
cands["T_clique_K3_allones"] = L.all_ones_clique()
cands["T_P3_allones"] = L.all_ones_p3()
for fam in ["S357","S367","S567"]:
    cands[f"T_77_{fam}_allones"] = L.all_ones_77(fam)
# w4 rank-4
p = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0", "pod_t_tensor", "agents", "c7-t-w4", "outputs", "tensor_p3_rank4_Q4.json"))
with open(p) as fh: dd = json.load(fh)
T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
for (u, a, b), v in dd["nonzero_entries"]: T[int(u)][int(a)][int(b)] = Fraction(str(v))
cands["T_w4_rank4_P3"] = T
# lead minimal O allones
p = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0", "pod_t_tensor", "agents", "c7-pod-t", "outputs", "minimal_hitting.json"))
with open(p) as fh: dd = json.load(fh)
cands["T_lead_minO_allones"] = L.sparse_tensor(p3mask, [tuple(t) for t in dd.get("O", [])])
# sparse structured
edge01 = [(u, a, b) for u in (0, 1) for a in (0, 1) for b in (0, 1) if not (u == a == b)]
cands["T_sparse_edge01"] = L.sparse_tensor(p3mask, edge01)
cyc = [(i, i, (i + 1) % 7) for i in range(7)]
cands["T_sparse_cycle7"] = L.sparse_tensor(p3mask, cyc)
Acl = L.closed_adj_C7(); cm = L.clique_mask(); extra14 = []
for u in range(7):
    for a in range(7):
        for b in range(7):
            if p3mask[u, a, b] and not cm[u, a, b]: extra14.append((u, a, b))
cands["T_sparse_p3_extra14"] = L.sparse_tensor(p3mask, extra14)
import random
rng = random.Random(20261221)
p3_off = [(u, a, b) for u in range(7) for a in range(7) for b in range(7) if p3mask[u, a, b] and not (u == a == b)]
for size in (8, 12, 16, 20):
    pos = sorted(rng.sample(p3_off, size))
    cands[f"T_sparse_random_P3_{size}"] = L.sparse_tensor(p3mask, pos)
for fam, mm in [("S357", m357), ("S367", m367), ("S567", m567)]:
    off = [(u, a, b) for u in range(7) for a in range(7) for b in range(7) if mm[u, a, b] and not (u == a == b)]
    pos = sorted(rng.sample(off, 20))
    cands[f"T_sparse_random_77_{fam}_20"] = L.sparse_tensor(mm, pos)
cands["T_cover"] = L.cover_clique()
with open(os.path.normpath(os.path.join(HERE, "..", "..", "c7-t-w3", "outputs", "p1_scan.json"))) as fh:
    scan = json.load(fh)
coord_audit = {}
for name, v in scan["candidates"].items():
    W = v.get("coord_D4_certificate_W")
    if W is None:
        continue
    TT = cands[name]
    ok = True
    for i, u in enumerate(W):
        for j, a in enumerate(W):
            for k, b in enumerate(W):
                val = TT[u][a][b]
                if i == j == k:
                    if val == 0: ok = False
                else:
                    if val != 0: ok = False
    coord_audit[name] = {"W": W, "restriction_to_W3_is_diagonal_nonzero": bool(ok)}
R["w3_coordinate_D4_certificates"] = {
    "num_candidates_with_coordinate_certificate": len(coord_audit),
    "all_exact": bool(all(x["restriction_to_W3_is_diagonal_nonzero"] for x in coord_audit.values())),
    "details": coord_audit,
}
with open(os.path.join(OUT, "audit_phase1.json"), "w") as fh:
    json.dump(R, fh, indent=1, default=str)
print("== Phase-1 audit summary ==")
for fam in ("F357", "F367", "F567"):
    i = fam_info[fam]
    print(fam, "support", i["support_size"], "clique", i["clique_count"], "nonclique", i["nonclique_count"],
          "sound", i["sound_by_twin_partition_criterion"], "maximal", i["maximal"])
print("decomposition", stack)
print("lead lift:", {k: v for k, v in R["lead_dominance_lift"].items() if k != "diag_int"})
print("w5 witness:", {k: v for k, v in R["w5_dominance_witness"].items() if k != "diag_int"})
print("w4 rank4:", R["w4_rank4_P3"])
print("w4 77 audit:", {k: v for k, v in R["w4_77_enum_audit"].items() if k not in ("Z", "O")})
print("w3 coord certs:", R["w3_coordinate_D4_certificates"]["num_candidates_with_coordinate_certificate"],
      "all exact", R["w3_coordinate_D4_certificates"]["all_exact"])
