"""Phase-1 w2: invariants of sparse escape supports in 77-support families and P3."""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
PHASE0 = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0",
                                      "pod_t_tensor", "agents"))
sys.path.insert(0, os.path.join(PHASE0, "c7-t-w2", "scripts"))
import numpy as np
import lib_exact as L
from fractions import Fraction

N = 7
PRIMES = L.PRIMES
DIAG = set((v, v, v) for v in range(N))

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def mask(t):
    return sum((1 << i) for i, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)])
               if adj(t[a], t[b]))

FAMILIES = {"357": {3, 5, 7}, "367": {3, 6, 7}, "567": {5, 6, 7}}

def support(fam):
    return sorted(t for t in itertools.product(range(N), repeat=3) if mask(t) in FAMILIES[fam])

def tensor_from_dict(entries):
    T = np.zeros((N, N, N), dtype=object)
    for t, v in entries.items():
        T[t] = v
    return T

def tensor_ones_diag(O, coeff=None):
    entries = {(v, v, v): 1 for v in range(N)}
    for t in O:
        entries[t] = 1 if coeff is None else coeff(t)
    return entries

def rank_fields(T):
    out = {}
    for S in [(0,), (1,), (2,)]:
        M = L.flatten(T, S, 3)
        out[L.cut_name(S, 3)] = L.rank_all_fields(M, PRIMES)
    return out

def entropy(T):
    out = {}
    Tf = np.asarray(T, dtype=float)
    for S in [(0,), (1,), (2,)]:
        M = np.array(L.flatten(Tf, S, 3), dtype=float)
        rho = M @ M.T
        tr = np.trace(rho)
        w = np.linalg.eigvalsh((rho + rho.T) / (2 * tr))
        w = np.maximum(w, 0.0)
        w = w[w > 1e-14]
        w = w / w.sum()
        out[L.cut_name(S, 3)] = float(-np.sum(w * np.log2(w)))
    return out

def tensor_rank_bounds(T):
    """Koszul border-rank lower bound and slice-sum upper bound over Q."""
    kd = L.koszul_data(T, primes=(2, 3), exact_Q=True)
    # slice-sum upper bound: for each mode sum ranks of slices over Q
    Tnp = np.asarray(T, dtype=object)
    ub = []
    for mode in range(3):
        M = np.moveaxis(Tnp, mode, 0)
        s = 0
        for i in range(N):
            A = M[i].tolist()
            if any(x != 0 for row in A for x in row):
                s += L.rank_int_bareiss(A)
        ub.append(s)
    return {"koszul_lower_bound": kd["lower_bound"],
            "koszul_ranks_by_p": {p: v["ranks"] for p, v in kd["by_p"].items()},
            "slice_sum_upper_Q_by_mode": ub,
            "tensor_rank_upper_Q": min(ub),
            "flattening_rank_lower_Q": max(L.rank_int_bareiss(L.flatten(T, (i,), 3)) for i in range(3))}

def numeric_subrank4(entries, tries=4):
    from scipy.optimize import least_squares
    Tf = np.zeros((N, N, N), dtype=float)
    for t, v in entries.items():
        Tf[t] = float(v)
    def resid(x):
        A = x[:28].reshape(4, 7); B = x[28:56].reshape(4, 7); C = x[56:].reshape(4, 7)
        Tp = np.einsum('ijk,ai,bj,ck->abc', Tf, A, B, C, optimize=True)
        return np.array([Tp[a, b, c] - (1.0 if a == b == c else 0.0)
                         for a in range(4) for b in range(4) for c in range(4)])
    best = 1e9
    rng = np.random.default_rng(5)
    for _ in range(tries):
        sol = least_squares(resid, rng.normal(size=84), method='trf', max_nfev=1500,
                            xtol=1e-13, ftol=1e-13, gtol=1e-13)
        best = min(best, float(np.max(np.abs(sol.fun))))
    return best

def verify_q4_certificate(fam, entries):
    """Verify w4 exact rational D4<=T maps on the embedded tensor of family fam."""
    # reconstruct maps A=B coords {0,2,4,6}; C rows f0,f2,f4,f6 -> e1..e4
    # C is 4x7: row0 = e0-e1, row1=e2-e3, row2=e4-e5, row3=-e5+e6
    A = [[1 if j == i else 0 for j in range(N)] for i in (0, 2, 4, 6)]
    B = A
    C = A
    # only for tensors supported on a=b (w4 tensor); compute exact contraction
    R = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for (a, b, c), v in entries.items():
        for i in range(4):
            if A[i][a] == 0: continue
            for j in range(4):
                if B[j][b] == 0: continue
                for l in range(4):
                    if C[l][c] == 0: continue
                    R[i][j][l] += Fraction(A[i][a]) * Fraction(B[j][b]) * Fraction(C[l][c]) * Fraction(v)
    diag_nonzero = all(R[i][i][i] != 0 for i in range(4))
    offdiag_zero = all(R[i][j][l] == 0 for i in range(4) for j in range(4) for l in range(4)
                       if not (i == j == l))
    ok_unit = all(R[i][j][l] == (1 if i == j == l else 0)
                  for i in range(4) for j in range(4) for l in range(4))
    return {"diag_values": [str(R[i][i][i]) for i in range(4)],
            "offdiag_zero": bool(offdiag_zero),
            "diag_nonzero": bool(diag_nonzero),
            "exact_unit_ok": bool(ok_unit),
            "ok_as_scaled_unit": bool(offdiag_zero and diag_nonzero),
            "A_rows": A, "B_rows": B, "C_rows": C}

def main():
    t0 = time.time()
    out = {}
    # --- load w4 enumeration for cross-check
    with open(os.path.join(OUT, "enum77_results.json")) as f:
        enumres = json.load(f)
    # load w4 rank4 Q4 tensor
    withenteries = {}
    with open(os.path.join(PHASE0, "c7-t-w4", "outputs", "tensor_p3_rank4_Q4.json")) as f:
        q4 = json.load(f)
    q4_entries = {tuple(t): Fraction(v) for t, v in q4["nonzero_entries"]}
    # --- P3 lead O20 entries
    with open(os.path.join(PHASE0, "c7-pod-t", "outputs", "minimal_hitting.json")) as f:
        mh = json.load(f)
    P3_O20 = [tuple(t) for t in mh["O"]]
    # --- for each family
    for fam in ["357", "367", "567"]:
        S = set(support(fam))
        O34 = [tuple(t) for t in enumres[fam]["O_example"]]
        # check escape for all feasible D of family
        with open(os.path.join(OUT, f"matchings77_{fam}.json")) as f:
            md = json.load(f)
        E = [frozenset(tuple(t) for t in D if tuple(t) not in DIAG) for D in
             ([tuple(t) for t in D] for D in md["D"])]
        Oset = set(O34)
        escape = not any(e <= Oset for e in E)
        # extra-heavy 20-subset: all 12 non-mask7 triples + 8 mask7 triples from O34
        extras = sorted(t for t in O34 if mask(t) != 7)
        clique = sorted(t for t in O34 if mask(t) == 7)
        O20 = extras + clique[:max(0, 20 - len(extras))]
        assert len(O20) == 20 and set(O20) <= Oset
        famrec = {"O34": [list(t) for t in O34], "O34_escape_verified": escape,
                  "O34_mask_counts": {str(k): sum(1 for t in O34 if mask(t) == k)
                                      for k in sorted(set(mask(t) for t in O34))},
                  "O20_extraheavy": [list(t) for t in O20],
                  "O20_mask_counts": {str(k): sum(1 for t in O20 if mask(t) == k)
                                      for k in sorted(set(mask(t) for t in O20))},
                  "O20_escape_verified": not any(e <= set(O20) for e in E)}
        for label, O in [("O34_allones", O34), ("O20_extraheavy_allones", O20)]:
            entries = tensor_ones_diag(O)
            T = tensor_from_dict(entries)
            rec = {"offdiag_nnz": len(O), "nnz": len(entries),
                   "ranks": rank_fields(T), "entropy": entropy(T),
                   "rank_bounds": tensor_rank_bounds(T),
                   "subrank4_numeric_best_residual": numeric_subrank4(entries, tries=2)}
            famrec[label] = rec
        # embedded w4 Q4 tensor and lead O20
        for label, entries in [("w4_rank4_Q4_embedded", q4_entries),
                               ("lead_O20_embedded", tensor_ones_diag(P3_O20))]:
            T = tensor_from_dict(entries)
            famrec[label] = {"nnz": len(entries), "offdiag_nnz": sum(1 for t in entries if t not in DIAG),
                             "ranks": rank_fields(T), "entropy": entropy(T)}
            if label == "w4_rank4_Q4_embedded":
                famrec[label]["exact_subrank4_certificate"] = verify_q4_certificate(fam, entries)
        out[fam] = famrec
        print(fam, "O34 escape", escape, "O34 ranks", {k: v["Q"] for k, v in famrec["O34_allones"]["ranks"].items()},
              "O20 ranks", {k: v["Q"] for k, v in famrec["O20_extraheavy_allones"]["ranks"].items()},
              "Q4 cert", famrec["w4_rank4_Q4_embedded"]["exact_subrank4_certificate"],
              flush=True)
    # --- P3 candidates
    p3 = {}
    candidates = {"lead_O20_allones": P3_O20,
                  "w4_Q4_support_allones": [t for t in q4_entries if t not in DIAG]}
    # add w5 circulant escape supports if available
    for label, O in candidates.items():
        entries = tensor_ones_diag(O)
        T = tensor_from_dict(entries)
        p3[label] = {"offdiag_nnz": len(O), "nnz": len(entries), "ranks": rank_fields(T),
                     "entropy": entropy(T), "rank_bounds": tensor_rank_bounds(T),
                     "subrank4_numeric_best_residual": numeric_subrank4(entries, tries=2)}
        print("P3", label, "ranks", {k: v["Q"] for k, v in p3[label]["ranks"].items()},
              "entropy", {k: round(v, 6) for k, v in p3[label]["entropy"].items()}, flush=True)
    # w4 Q4 tensor exact invariants
    Tq = tensor_from_dict(q4_entries)
    p3["w4_rank4_Q4_tensor"] = {
        "entries": [[list(t), str(v)] for t, v in q4_entries.items()],
        "ranks": rank_fields(Tq), "entropy": entropy(Tq),
        "rank_bounds": tensor_rank_bounds(Tq),
        "exact_subrank4_certificate": verify_q4_certificate("357", q4_entries),
    }
    print("P3 w4 Q4 exact ranks", {k: v["Q"] for k, v in p3["w4_rank4_Q4_tensor"]["ranks"].items()},
          "cert", p3["w4_rank4_Q4_tensor"]["exact_subrank4_certificate"], flush=True)
    out["P3"] = p3
    out["timing_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "phase1_invariants.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase1_invariants.json", out["timing_sec"])

if __name__ == "__main__":
    main()
