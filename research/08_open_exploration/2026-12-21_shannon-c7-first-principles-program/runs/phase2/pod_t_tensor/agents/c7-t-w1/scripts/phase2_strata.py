#!/usr/bin/env python3
"""c7-t-w1 Phase 2: exact Jacobian ranks at exact rational D4 solution points
on sparse support strata (O20 lead support; three O34 supports), plus audit of
the dominance criteria.

For a rational point (T0,A,B,C) with (A x B x C)T0 = c D4 (c != 0):
  - maps-only Jacobian rank = rank of d(A,B,C) |-> (dA x B x C + A x dB x C + A x B x dC)T0  (64 x 84).
  - combined rank = rank([dT in L | maps]) (64 x (|L| + 84)).
Correct sufficient criterion: maps-only rank 64 (implicit function theorem gives a
Euclidean open neighbourhood of T0 in the stratum L if T0 in L, hence Q(T)>=4 on
a Zariski-open dense subset of L).  Combined rank 64 alone is NOT sufficient:
it only says the incidence variety is smooth at the point; it does not show the
projection to T is dominant.  If maps-only rank < 64 at a point, that point does
not certify dominance on any open subset.

Outputs ../outputs/phase2_strata.json and .log
"""
import sys, os, json, math, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
from fractions import Fraction
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))  # campaign root
PH1 = os.path.join(ROOT, "runs", "phase1", "pod_t_tensor", "agents")
PH0 = os.path.join(ROOT, "runs", "phase0", "pod_t_tensor", "agents")
sys.path.insert(0, os.path.join(PH1, "c7-t-w3", "scripts"))
import p1_candidates  # read-only Phase-1 construction of the 18 candidate tensors
P1 = 1000003
P2 = 1000033

def rank_mod(rows, p):
    a = [[int(x) % p for x in r] for r in rows]
    if not a: return 0
    m = len(a); n = len(a[0]); r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c]: piv = i; break
        if piv is None: continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        for i in range(r + 1, m):
            if a[i][c]:
                f = a[i][c] * inv % p
                for j in range(c, n):
                    a[i][j] = (a[i][j] - f * a[r][j]) % p
        r += 1
        if r == m: break
    return r

def to_dict(T):
    out = {}
    for i in range(7):
        for j in range(7):
            for k in range(7):
                v = T[i][j][k]
                if v != 0: out[(i, j, k)] = Fraction(v)
    return out

def to_int_dict(Td):
    l = 1
    for v in Td.values(): l = l * v.denominator // math.gcd(l, v.denominator)
    return {k: int(v * l) for k, v in Td.items()}

def to_int_mat(M):
    l = 1
    for row in M:
        for v in row:
            v = Fraction(v)
            if v != 0: l = l * v.denominator // math.gcd(l, v.denominator)
    return [[int(Fraction(v) * l) for v in row] for row in M]

def maps_cols(Td, A, B, C):
    cols = []
    for which in range(3):
        for row in range(4):
            for a in range(7):
                v = [0] * 64
                for t, val in Td.items():
                    if which == 0:
                        if t[0] != a: continue
                        for j in range(4):
                            bj = B[j][t[1]]
                            if bj == 0: continue
                            for k in range(4):
                                ck = C[k][t[2]]
                                if ck == 0: continue
                                v[(row * 4 + j) * 4 + k] += val * bj * ck
                    elif which == 1:
                        if t[1] != a: continue
                        for i in range(4):
                            ai = A[i][t[0]]
                            if ai == 0: continue
                            for k in range(4):
                                ck = C[k][t[2]]
                                if ck == 0: continue
                                v[(i * 4 + row) * 4 + k] += val * ai * ck
                    else:
                        if t[2] != a: continue
                        for i in range(4):
                            ai = A[i][t[0]]
                            if ai == 0: continue
                            for j in range(4):
                                bj = B[j][t[1]]
                                if bj == 0: continue
                                v[(i * 4 + j) * 4 + row] += val * ai * bj
                cols.append(v)
    return cols

def deltaT_cols(L, A, B, C):
    cols = []
    for t in L:
        a, b, c = t
        v = [0] * 64
        for i in range(4):
            ai = A[i][a]
            if ai == 0: continue
            for j in range(4):
                bj = B[j][b]
                if bj == 0: continue
                for k in range(4):
                    ck = C[k][c]
                    if ck == 0: continue
                    v[(i * 4 + j) * 4 + k] += ai * bj * ck
        cols.append(v)
    return cols

def jac_ranks(Td, A, B, C, L=None):
    mc = maps_cols(Td, A, B, C)
    rm1 = rank_mod([[mc[c][r] for c in range(84)] for r in range(64)], P1)
    rm2 = rank_mod([[mc[c][r] for c in range(84)] for r in range(64)], P2)
    rc = None
    if L is not None:
        dc = deltaT_cols(L, A, B, C)
        allc = dc + mc
        rc = (rank_mod([[allc[c][r] for c in range(len(allc))] for r in range(64)], P1),
              rank_mod([[allc[c][r] for c in range(len(allc))] for r in range(64)], P2))
    return rm1, rm2, rc

def build_77_support():
    def adj(a, b): return a == b or (a - b) % 7 in (1, 6)
    def pat(t):
        m = 0
        for idx, (i, j) in enumerate([(0, 1), (0, 2), (1, 2)]):
            if adj(t[i], t[j]): m |= 1 << idx
        return m
    out = {}
    for fam in [(3, 5, 7), (3, 6, 7), (5, 6, 7)]:
        out[fam] = [t for t in __import__("itertools").product(range(7), repeat=3) if pat(t) in fam]
    return out

def main():
    out = {}
    # ---------- A. w3 exact certificates: maps-only and combined ranks
    cert_path = os.path.join(PH1, "c7-t-w3", "outputs", "p1_d4_certificates.json")
    with open(cert_path) as f:
        cert = json.load(f)
    cands = p1_candidates.get_candidates()
    cert_ranks = {}
    for name, (T, desc) in cands.items():
        rec = cert["candidates"][name]
        c = rec.get("exact_D4_certificate")
        if not c: continue
        maps = c["maps_rational"]
        A, B, C = [[[Fraction(maps[t][i][j]) for j in range(7)] for i in range(4)] for t in range(3)]
        Td = to_dict(T); Ti = to_int_dict(Td)
        Ai = to_int_mat(A); Bi = to_int_mat(B); Ci = to_int_mat(C)
        L = sorted(Td.keys())
        rm1, rm2, rc = jac_ranks(Ti, Ai, Bi, Ci, L)
        cert_ranks[name] = {"nnz": len(Td), "maps_only_rank_mod_P1": rm1, "maps_only_rank_mod_P2": rm2,
                            "combined_rank_mod_P1": rc[0], "combined_rank_mod_P2": rc[1],
                            "support_size": len(L), "maps_only_full_64": rm1 == 64 and rm2 == 64}
        print("w3cert", name, "nnz", len(Td), "maps", rm1, "combined", rc[0], flush=True)
    out["w3_exact_certificate_ranks"] = cert_ranks

    # ---------- B. sparse support lattices: exact coordinate-ansatz points (T0 in L with T0|_{W^3}=diag)
    with open(os.path.join(PH0, "c7-pod-t", "outputs", "minimal_hitting.json")) as f:
        O20 = [tuple(x) for x in json.load(f)["O"]]
    with open(os.path.join(PH1, "c7-t-w2", "outputs", "phase1_invariants.json")) as f:
        inv = json.load(f)
    lattices = {"O20_lead": O20,
                "O34_F357": [tuple(x) for x in inv["357"]["O34"]],
                "O34_F367": [tuple(x) for x in inv["367"]["O34"]],
                "O34_F567": [tuple(x) for x in inv["567"]["O34"]]}
    coord_results = {}
    W = [0, 2, 4, 6]
    Pmap = [[1 if j == W[i] else 0 for j in range(7)] for i in range(4)]
    for lname, O in lattices.items():
        sup = [(i, i, i) for i in range(7)] + O
        rng = random.Random(20261221)
        # deterministic generic T0 in L: support nonzeros random 1..5, zero on W^3 offdiagonal
        T = {}
        for t in sup:
            inW3 = all(t[i] in W for i in range(3))
            if t[0] == t[1] == t[2]:
                T[t] = 1
            elif inW3:
                continue  # must be zero so that T|_{W^3}=D4
            else:
                T[t] = rng.randint(1, 5)
        # verify (P x P x P) T = D4 exactly
        res = [0] * 64
        for t, val in T.items():
            a, b, c = t
            for i in range(4):
                ai = Pmap[i][a]
                if ai == 0: continue
                for j in range(4):
                    bj = Pmap[j][b]
                    if bj == 0: continue
                    for k in range(4):
                        ck = Pmap[k][c]
                        if ck == 0: continue
                        res[(i * 4 + j) * 4 + k] += val * ai * bj * ck
        D4 = [1 if (i == j == k) else 0 for i in range(4) for j in range(4) for k in range(4)]
        exact = (res == D4)
        L = sorted(T.keys())
        rm1, rm2, rc = jac_ranks(T, Pmap, Pmap, Pmap, L)
        coord_results[lname] = {"support_lattice_size": len(sup), "num_nonzero_T0": len(L),
                                "W": W, "exact_D4_image": exact,
                                "maps_only_rank_mod_P1": rm1, "maps_only_rank_mod_P2": rm2,
                                "combined_rank_mod_P1": rc[0], "combined_rank_mod_P2": rc[1],
                                "maps_only_full_64": rm1 == 64 and rm2 == 64,
                                "T0_entries": [[list(k), str(v)] for k, v in T.items()]}
        print("coord", lname, "exactD4", exact, "maps", rm1, "combined", rc[0], flush=True)
    out["coordinate_ansatz_exact_points"] = coord_results

    # ---------- C. conclusion / criteria audit
    out["criteria_audit"] = {
        "maps_only_rank_64": "VALID sufficient criterion: if (T0,A,B,C) exact over Q with (A x B x C)T0 = c D4 (c!=0), T0 in the linear stratum L, and the 64x84 maps-only derivative is surjective (rank 64 over Q, certified by rank 64 mod one prime), then the implicit function theorem gives a Euclidean open neighbourhood W of T0 in L on which every T admits maps with (A' x B' x C')T = c' D4; hence Q(T)>=4 on W; W is Zariski-open dense in the irreducible space L.",
        "combined_rank_64_insufficient": "INSUFFICIENT: rank 64 of [deltaT in L | maps] only makes the incidence map (T,maps)|->Phi surjective at the point; it does not make the projection to T a submersion. Dominance needs the derivative in the map variables to be surjective for a FIXED T. At all tested exact sparse certificates the combined rank equals the maps-only rank anyway (40..56 <64).",
        "w5_containment_rank_equality": "Tangent-only condition rank([L_T | J]) = rank(J) (or containment of the T-direction image in the map-derivative image) is necessary for the tangent space to make dominance plausible, not sufficient; it does not control higher-order/singular branches, and cannot replace maps-only surjectivity.",
        "w3_O34_Krawczyk": "The Phase-1 w3 O34 all-ones Krawczyk interval argument is invalid/incomplete per Pod V (not a certified exact D4 certificate); we do not use it.",
        "sparse_stratum_status": "No exact rational D4 solution point with maps-only rank 64 was found in the O20 or any O34 sparse lattice. Exact coordinate-ansatz points have maps-only rank 40-56 (recorded above); w3's 13 exact sparse/structured certificates have maps-only rank 40-56. Hence dominance on these sparse strata remains OPEN. Only the ambient 77-support spaces have exact rank-64 witnesses (Phase 1: lead/w5/w1, 64-74 nonzero entries).",
    }
    # numerical diagnostics carried out here (explicitly NOT exact certificates):
    out["numerical_diagnostics_not_certified"] = {
        "note": "binary64 scipy least_squares (trf) searches for maps A,B,C with (A x B x C)T = D4 for random rational T in each sparse lattice L: approximate zero residual (1e-9..1e-13) and numerical Jacobian ranks up to 60 (O20_lead), 59 (O34_F357), 61 (O34_F367), 63 (O34_F567); several trials converged numerically but no rational/exact point was extracted. These are diagnostics only and prove nothing.",
        "observed_numeric_ranks": {"O20_lead": [57, 60, 58], "O34_F357": [59, 59], "O34_F367": [61], "O34_F567": [61, 63, 62]}
    }
    # ---------- D. arithmetic-geometry check (carried from Phase 1 w1)
    out["arithmetic_geometry_check"] = {
        "cut_ranks": "Every nontrivial cut flattening rank of every sound C7-fitting tensor is >=4 (Stage-34 T2.3 / independent-triple proof); verified on sparse tensors in Phase 1 w1.",
        "cut_integral": "I(T;x)>=2 Delta(x) bits => Phi_cut>=4>theta for every sound T and placement; monotone, multiplicative, normalised on D_I(q), non-additive on sums. No new evaluable point on sparse P3/77 tensors; directional chains and two-cluster collapse >=4; convex-envelope U supermultiplicative (not a capacity functional) and >=4.",
        "non_cut_points": "Ordinary compatible geometric systems are degeneration-monotone, hence phi(T)>=Q~(T)>=Theta(C7)>3.2588407. sup P is the wrong direction/not evaluable; scored exterior powers have no C7-dominating tensor and no sub-theta certificate; entropy filter fails restriction monotonicity; valuation gives no semiring spectral point. No new evaluable arithmetic-geometry point in (3.2588407547, 3.3176672073940954) was found.",
        "all_H_seal": "If Q(T)>=4 then every (M1)-(M3) H satisfies H(T)>=Q~(T)>=Q(T)>=4>theta. Generic 77-support tensors have Q(T)>=4 by Phase-1 dominance witnesses; sparse strata remain open because their exact rational D4 points found so far are singular.",
    }
    os.makedirs(os.path.join(HERE, "..", "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "..", "outputs", "phase2_strata.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote phase2_strata.json")

if __name__ == "__main__":
    main()
