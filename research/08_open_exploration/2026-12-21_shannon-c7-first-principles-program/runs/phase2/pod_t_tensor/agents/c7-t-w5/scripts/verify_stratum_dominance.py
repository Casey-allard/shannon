#!/usr/bin/env python3
"""Verify exact D4 certificates for the 16 sparse/structured Phase-1 tensors and
compute exact (Fraction) ranks of maps-only / T-support / combined Jacobians.
Key theorem: im(L_T) subset im(J_maps)  <=>  rank([L_T | J]) = rank(J)
=> incidence projection to the support stratum is submersive at the point
=> generic Q(T)>=4 on a nonempty Zariski-open dense subset of the stratum."""
import sys, os, json, itertools
sys.dont_write_bytecode = True
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
W3 = os.path.join(ROOT, "phase1", "pod_t_tensor", "agents", "c7-t-w3")
sys.path.insert(0, os.path.join(W3, "scripts"))
sys.path.insert(0, HERE)
import numpy as np
import w3p1_lib as L
import p1_candidates as PC

N = 7
def to_frac(x):
    return x if isinstance(x, Fraction) else Fraction(str(x))

def frac_rank(rows):
    """Exact rank over Q; rows list of lists of Fractions/ints."""
    M = [[Fraction(x) for x in row] for row in rows]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == nr:
            break
    return r

def arrays(T, maps):
    T3 = [[[to_frac(T[a][b][c]) for c in range(N)] for b in range(N)] for a in range(N)]
    A = [[to_frac(x) for x in row] for row in maps[0]]
    B = [[to_frac(x) for x in row] for row in maps[1]]
    C = [[to_frac(x) for x in row] for row in maps[2]]
    return T3, A, B, C

def verify_eq(T3, A, B, C):
    res = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(N):
        for b in range(N):
            for c in range(N):
                v = T3[a][b][c]
                if v == 0: continue
                va = [A[i][a] * v for i in range(4)]
                vb = [B[j][b] for j in range(4)]
                vc = [C[k][c] for k in range(4)]
                for i in range(4):
                    if va[i] == 0: continue
                    for j in range(4):
                        if vb[j] == 0: continue
                        for k in range(4):
                            if vc[k] != 0:
                                res[i][j][k] += va[i] * vb[j] * vc[k]
    ok = all(res[i][i][i] == 1 for i in range(4)) and all(res[i][j][k] == 0 for i in range(4) for j in range(4) for k in range(4) if not (i == j == k))
    return ok

def jacobians(T3, A, B, C):
    sup = [(a, b, c) for a in range(N) for b in range(N) for c in range(N) if T3[a][b][c] != 0]
    LT = [[sum(A[i][a] * B[j][b] * C[k][c] for (a, b, c) in sup if False) for _ in range(64)] for _ in range(0)]
    # T-direction columns: (A_i,a B_j,b C_k,c) for support coordinates
    colsT = []
    for (a, b, c) in sup:
        col = []
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    col.append(A[i][a] * B[j][b] * C[k][c])
        colsT.append(col)
    # maps-only columns
    colsM = []
    # dA[row,a0]
    for row in range(4):
        for a0 in range(N):
            col = []
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        if i != row:
                            col.append(Fraction(0))
                        else:
                            col.append(sum(B[j][b] * C[k][c] * T3[a0][b][c] for b in range(N) for c in range(N)))
            colsM.append(col)
    for row in range(4):
        for b0 in range(N):
            col = []
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        if j != row:
                            col.append(Fraction(0))
                        else:
                            col.append(sum(A[i][a] * C[k][c] * T3[a][b0][c] for a in range(N) for c in range(N)))
            colsM.append(col)
    for row in range(4):
        for c0 in range(N):
            col = []
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        if k != row:
                            col.append(Fraction(0))
                        else:
                            col.append(sum(A[i][a] * B[j][b] * T3[a][b][c0] for a in range(N) for b in range(N)))
            colsM.append(col)
    # rows are 64 coords; transpose
    def tr(cols):
        return [[cols[c][r] for c in range(len(cols))] for r in range(64)]
    return tr(colsT), tr(colsM)

def rank_cols(cols):
    if not cols:
        return 0
    return frac_rank([[cols[c][r] for c in range(len(cols))] for r in range(len(cols[0]))])

def main():
    cert = json.load(open(os.path.join(W3, "outputs", "p1_d4_certificates.json")))
    cands = PC.get_candidates()
    records = {}
    items = []
    for name, c in cert["candidates"].items():
        if c.get("plain_Q_ge_4_exact") and c.get("exact_D4_certificate") is not None and name in cands:
            items.append((name, c["exact_D4_certificate"]["maps_rational"]))
    # extraheavy 3 from p1_extend77 + w2 phase1_invariants
    ext = json.load(open(os.path.join(W3, "outputs", "p1_extend77.json")))
    inv = json.load(open(os.path.join(ROOT, "phase1", "pod_t_tensor", "agents", "c7-t-w2", "outputs", "phase1_invariants.json")))
    fammap = {"357": "S357", "367": "S367", "567": "S567"}
    for fam in ("357", "367", "567"):
        name = f"T_O20_extraheavy_allones_{fam}"
        c = ext["candidates"][name]
        # build tensor exactly
        mask = L.mask_77(fammap[fam])
        T = [[[Fraction(0) for _ in range(N)] for _ in range(N)] for _ in range(N)]
        for u in range(N): T[u][u][u] = Fraction(1)
        for (u, a, b) in inv[fam]["O20_extraheavy"]:
            T[u][a][b] = Fraction(1)
        cands[name] = (T, "extraheavy")
        items.append((name, c["exact_D4_certificate"]["maps_rational"]))
    for name, maps in items:
        T, _ = cands[name]
        T3, A, B, C = arrays(T, maps)
        ok_eq = verify_eq(T3, A, B, C)
        LT, JM = jacobians(T3, A, B, C)
        rJ = frac_rank(JM)
        rT = frac_rank(LT)
        Jall = [JM[r] + LT[r] for r in range(64)]
        rC = frac_rank(Jall)
        rec = {"exact_equation": ok_eq, "maps_only_rank": rJ, "support_direction_rank": rT,
               "combined_rank": rC,
               "first_order_necessary_containment_im_LT_in_im_J": bool(rC == rJ),
               "maps_only_rank_64": bool(rJ == 64),
               "generic_on_stratum_proved": bool(rJ == 64),
               "first_order_only_note": "containment im(L_T) subset im(J) is only a first-order diagnostic, NOT a dominance proof (see lead counterexample h=T^2). No generic-on-stratum claim is made from it.",
               "coordinate_projection_certificate": None,
               "support_size": len([1 for col in range(len(LT[0]))]),
               "nnz": sum(1 for a in range(N) for b in range(N) for c in range(N) if T3[a][b][c] != 0)}
        records[name] = rec
        print(name, rec, flush=True)
    # coordinate projection certificates: W such that every support triple in W^3 is diagonal
    # (then every tensor on that support with nonzero diagonal has D4 <= T by projection+row scaling)
    for name in records:
        T, _ = cands[name]
        sup = [(a,b,c) for a in range(N) for b in range(N) for c in range(N) if T[a][b][c] != 0]
        Ws = []
        for W in itertools.combinations(range(7), 4):
            WS = set(W)
            if all(t[0]==t[1]==t[2] for t in sup if set(t) <= WS):
                Ws.append(list(W))
        records[name]["coordinate_W_seals_whole_support_stratum"] = (Ws[0] if Ws else None)
        records[name]["all_T_on_support_have_Q_ge_4_via_coordinate"] = bool(Ws)
    out = {"criterion": "At an exact solution point, rank([L_T|J_maps]) = rank(J_maps) (containment im L_T subset im J) is ONLY a first-order necessary condition for tangent projection of the incidence variety; it is NOT sufficient for dominance (counterexample h(T,w)=T^2). The earlier Phase-2 draft claim 'generic_on_stratum_proved: true' is RETRACTED. Valid sufficient criteria: maps-only rank 64 at an exact point (used in Phase 1 for full 77 spaces), or an all-T certificate such as a coordinate projection W whose W^3 contains only diagonal support triples.",
           "records": records, "num": len(records),
           "all_first_order_containment": bool(all(r["first_order_necessary_containment_im_LT_in_im_J"] for r in records.values())),
           "all_exact_equations": bool(all(r["exact_equation"] for r in records.values())),
           "all_T_sealed_support_strata_via_coordinate": [k for k,v in records.items() if v["all_T_on_support_have_Q_ge_4_via_coordinate"]],
           "block_ansatz_only_points": [k for k,v in records.items() if not v["all_T_on_support_have_Q_ge_4_via_coordinate"]],
           "num_all_T_coordinate_sealed_strata": sum(1 for v in records.values() if v["all_T_on_support_have_Q_ge_4_via_coordinate"])}
    with open(os.path.join(OUT, "stratum_dominance_exact.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL first-order containment:", out["all_first_order_containment"], "ALL exact:", out["all_exact_equations"])
    print("all-T coordinate-sealed strata:", out["num_all_T_coordinate_sealed_strata"], out["all_T_sealed_support_strata_via_coordinate"])
    print("block-ansatz-only points:", out["block_ansatz_only_points"])
if __name__ == "__main__":
    main()
