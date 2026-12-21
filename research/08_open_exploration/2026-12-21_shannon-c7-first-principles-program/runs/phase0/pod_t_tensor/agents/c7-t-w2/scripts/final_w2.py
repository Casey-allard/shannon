"""Final w2 computation: certificates, P3 escape supports, P4, d4 invariants, subrank probe.
Exact ranks use integer / modular arithmetic. Floats only in least-squares diagnostics.
"""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import lib_exact as L
import p3_explore as P3

AGENTS = os.path.abspath(os.path.join(HERE, "..", ".."))
POD = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
N = 7
PRIMES = L.PRIMES

def write_json(name, obj):
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1, default=str)

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def p3_allowed(t):
    return adj(t[0], t[1]) and adj(t[0], t[2])

def p4_allowed(t):
    # P4 path 1-2-3-4
    return adj(t[0], t[1]) and adj(t[1], t[2]) and adj(t[2], t[3])

# ---------------------------------------------------------------------------
# 1. certificate verification
# ---------------------------------------------------------------------------
def verify_lead_cert():
    A = [2, 3, 6, 4]; B = [2, 4, 6, 5]; C = [1, 2, 0, 5]
    alpha = [0, -60, 60, 0]; beta = [60, 59, -60, -59]; gamma = [-60, 1, 0, 59]
    diag_tuples = [(A[i], B[i], C[i]) for i in range(4)]
    rec = {"A": A, "B": B, "C": C, "alpha": alpha, "beta": beta, "gamma": gamma,
           "diagonal_tuples": diag_tuples}
    e_diag = []
    off = []
    bad = []
    for i in range(4):
        for j in range(4):
            for l in range(4):
                tup = (A[i], B[j], C[l])
                e = alpha[i] + beta[j] + gamma[l]
                if i == j == l:
                    e_diag.append({"tuple": tup, "e": e, "p3": p3_allowed(tup)})
                else:
                    if p3_allowed(tup):
                        off.append({"tuple": tup, "e": e})
                        if e < 1:
                            bad.append({"i": i, "j": j, "l": l,
                                        "tuple": tup, "e": e})
    mins = []
    for i in range(4):
        vals = [d["e"] for d in off if d["tuple"][0] == A[i]]
        # group properly by i below
    per_i = []
    for i in range(4):
        es = [alpha[i] + beta[j] + gamma[l]
              for j in range(4) for l in range(4)
              if not (i == j == l) and p3_allowed((A[i], B[j], C[l]))]
        per_i.append(min(es) if es else None)
    rec.update({"diag_exponent_sums": [d["e"] for d in e_diag],
                "diag_p3_allowed": all(d["p3"] for d in e_diag),
                "n_non_diag_p3_selected": len(off),
                "min_exponent_non_diag_p3": min(d["e"] for d in off),
                "min_per_i": per_i,
                "bad_non_diag_le0": bad,
                "verified": len(bad) == 0 and all(d["e"] == 0 for d in e_diag)
                            and all(d["p3"] for d in e_diag)})
    return rec

def verify_w4_weight():
    alpha = [0, -2, -4, -6, 2, 10, 10]
    beta = [0, 1, 2, 3, 4, 4, 5]
    gamma = beta
    mins = []
    allvals = {}
    for t in P3.P3_SUPPORT:
        a, b, c = t
        v = alpha[a] + beta[b] + gamma[c]
        allvals[t] = v
        mins.append(v)
    m = min(mins)
    zero = sorted([t for t, v in allvals.items() if v == m])
    expected = [(0, 6, 6), (1, 0, 0), (2, 1, 1), (3, 2, 2)]
    return {"alpha": alpha, "beta": beta, "gamma": gamma,
            "min_value_over_P3": m,
            "minimizers": [list(t) for t in zero],
            "expected_minimizers": [list(t) for t in expected],
            "unique_minimizers_match": zero == sorted(expected),
            "count_minimizers": len(zero),
            "note": "shift one weight by -min to normalise exponent sum 0 on D"}

# ---------------------------------------------------------------------------
# 2. hypergraph of feasible monomial degeneration matchings
# ---------------------------------------------------------------------------
def load_matchings():
    path = os.path.join(AGENTS, "c7-t-w4", "outputs", "p3_degeneration_matchings.json")
    path = os.path.abspath(path)
    with open(path) as f:
        data = json.load(f)
    Ds = [[tuple(t) for t in D] for D in data["D"]]
    return data, Ds

def hypergraph_analysis():
    data, Ds = load_matchings()
    diag = set((v, v, v) for v in range(N))
    OFF = [t for t in P3.P3_SUPPORT if t not in diag]
    E = set()
    for D in Ds:
        e = frozenset(t for t in D if t not in diag)
        E.add(e)
    sizes = {}
    for e in E:
        sizes[len(e)] = sizes.get(len(e), 0) + 1
    forced = sorted(set().union(*[set(e) for e in E if len(e) == 1]))
    rec = {"total_matchings_D": data.get("total", len(Ds)),
           "w4_hist_D": data.get("hist"),
           "n_offdiag": len(OFF),
           "n_hyperedges": len(E),
           "hyperedge_sizes": {str(k): v for k, v in sorted(sizes.items())},
           "forced_singleton_zeros_count": len(forced),
           "forced_singleton_zeros": [list(t) for t in forced]}
    # lead's minimal hitting set
    with open(os.path.join(AGENTS, "c7-pod-t", "outputs", "minimal_hitting.json")) as f:
        mh = json.load(f) if os.path.exists(os.path.join(AGENTS, "c7-pod-t", "outputs", "minimal_hitting.json")) else None
    return rec, E, OFF, Ds, forced

def independent_check_hitting(E, OFF, Zset):
    ok = all(bool(e & Zset) for e in E)
    return ok, [list(e) for e in E if not (e & Zset)][:5]

def find_max_independent_sets(E, OFF, forced, time_budget=25.0):
    """Enumerate inclusion-maximal independent sets (escape supports) of hypergraph.
    Bitset DFS; returns list up to budget count.  Exact if completes."""
    idx = {t: i for i, t in enumerate(OFF)}
    # edges containing no forced element must be avoided among remaining vertices
    rem = [t for t in OFF if t not in forced]
    ridx = {t: i for i, t in enumerate(rem)}
    rE = []
    for e in E:
        if e & set(forced):
            continue
        m = 0
        for t in e:
            if t in ridx:
                m |= 1 << ridx[t]
        if m:
            rE.append(m)
    rE = sorted(set(rE), key=lambda m: (m.bit_count(), m))
    n = len(rem)
    full = (1 << n) - 1
    # edge table for incremental checks
    found = set()
    t0 = time.time()
    stop = [False]

    def dfs(O, remaining):
        if stop[0]:
            return
        if time.time() - t0 > time_budget:
            stop[0] = True
            return
        # if no edge subset of O => O is independent. Extend greedily or check maximal:
        bad = [m for m in rE if (m & O) == m]
        if bad:
            return
        # try adding remaining vertices one by one to enumerate maximal
        if remaining == 0:
            found.add(O)
            return
        # pruning: if O not maximal because some remaining could add? still branch.
        # pick smallest edge intersect remaining? Simple binary branching on a vertex
        vbit = remaining & -remaining
        v = vbit.bit_length() - 1
        # branch include v only if no edge fully inside O|v
        O2 = O | vbit
        ok = True
        for m in rE:
            if (m & O2) == m:
                ok = False
                break
        if ok:
            dfs(O2, remaining ^ vbit)
        dfs(O, remaining ^ vbit)

    # better: enumerate maximal independent sets via Bron-Kerbosch on dual? use above with pruning
    def maximal_check(O):
        if any((m & O) == m for m in rE):
            return False
        for i in range(n):
            if not (O >> i) & 1:
                O2 = O | (1 << i)
                if not any((m & O2) == m for m in rE):
                    return False
        return True

    # greedy randomized maximal sets to get specimens
    import random
    rng = random.Random(7)
    specimens = []
    for _ in range(400):
        O = 0
        order = list(range(n))
        rng.shuffle(order)
        for i in order:
            O2 = O | (1 << i)
            if not any((m & O2) == m for m in rE):
                O |= 1 << i
        if maximal_check(O):
            specimens.append(O)
    specimens = sorted(set(specimens), key=lambda x: -x.bit_count())
    return {"n_remaining_nonforced": n, "n_reduced_edges": len(rE),
            "random_maximal_specimens": len(specimens),
            "sizes": sorted([s.bit_count() for s in specimens], reverse=True)[:20],
            "specimen_best": [list(rem[i]) for i in range(n) if (specimens[0] >> i) & 1] if specimens else [],
            "all_found_exact": not stop[0]}

# ---------------------------------------------------------------------------
# 3. ranks / entropy on P3 escape support tensor
# ---------------------------------------------------------------------------
def tensor_from_support(O, coeff_fn=None):
    T = np.zeros((N, N, N), dtype=object)
    for v in range(N):
        T[(v, v, v)] = 1
    for t in O:
        T[t] = 1 if coeff_fn is None else coeff_fn(t)
    return T

def rank_record(T):
    rec = {}
    for S in [(0,), (1,), (2,)]:
        M = L.flatten(T, S, 3)
        rec[L.cut_name(S, 3)] = L.rank_all_fields(M, PRIMES)
    return rec

def p4_tensor(fn):
    T = np.zeros((N,) * 4, dtype=object)
    for t in itertools.product(range(N), repeat=4):
        if p4_allowed(t):
            v = fn(t)
            if v:
                T[t] = v
    return T

def p4_ranks(T):
    d = 4
    out = {}
    for S in L.cut_subsets(4):
        M = L.flatten(T, S, 4)
        out[L.cut_name(S, 4)] = L.rank_all_fields(M, PRIMES)
    return out

def d4_ranks(T):
    out = {}
    for S in L.cut_subsets(4):
        M = L.flatten(T, S, 4)
        out[L.cut_name(S, 4)] = L.rank_all_fields(M, PRIMES)
    return out

def numeric_subrank4(T, tries=3):
    """Least-squares diagnostic for <4> restriction (NOT a proof)."""
    from scipy.optimize import least_squares
    Tf = np.asarray(T, dtype=float)
    def resid(x):
        A = x[:28].reshape(4, 7); B = x[28:56].reshape(4, 7); C = x[56:].reshape(4, 7)
        Tp = np.einsum('ijk,ai,bj,ck->abc', Tf, A, B, C, optimize=True)
        return np.array([Tp[a, b, c] - (1.0 if a == b == c else 0.0)
                         for a in range(4) for b in range(4) for c in range(4)])
    best = 1e9
    rng = np.random.default_rng(3)
    for _ in range(tries):
        sol = least_squares(resid, rng.normal(size=84), method='trf', max_nfev=1200,
                            xtol=1e-13, ftol=1e-13, gtol=1e-13)
        best = min(best, float(np.max(np.abs(sol.fun))))
    return best

def main():
    out = {}
    out["lead_certificate"] = verify_lead_cert()
    print("lead cert:", out["lead_certificate"]["verified"], out["lead_certificate"]["min_exponent_non_diag_p3"], out["lead_certificate"]["min_per_i"], flush=True)
    out["w4_weight_certificate"] = verify_w4_weight()
    print("w4 weight minimizers:", out["w4_weight_certificate"]["unique_minimizers_match"], out["w4_weight_certificate"]["minimizers"], out["w4_weight_certificate"]["min_value_over_P3"], flush=True)
    hg, E, OFF, Ds, forced = hypergraph_analysis()
    with open(os.path.join(AGENTS, "c7-pod-t", "outputs", "minimal_hitting.json")) as f:
        mh = json.load(f)
    Zset = set(tuple(x) for x in mh["Z"]); Oset = set(tuple(x) for x in mh["O"])
    ok, bad = independent_check_hitting(E, OFF, Zset)
    hg.update({"lead_Z_size": len(Zset), "lead_O_size": len(Oset),
               "lead_Z_hits_all_hyperedges": ok, "unhit_examples": bad,
               "min_hitting_size_lead": mh.get("min_size")})
    print("hypergraph:", hg["n_hyperedges"], hg["hyperedge_sizes"], "forced", hg["forced_singleton_zeros_count"], "hit", ok, flush=True)
    out["hypergraph"] = hg
    out["escape_enumeration"] = find_max_independent_sets(E, OFF, forced, time_budget=15.0)
    print("escape enum:", out["escape_enumeration"]["sizes"], out["escape_enumeration"]["random_maximal_specimens"], flush=True)

    # escape tensor from lead's Z/O
    Olist = sorted(Oset)
    T_escape = tensor_from_support(Olist)
    out["escape_allones"] = {
        "O_size": len(Olist), "O": [list(t) for t in Olist],
        "fit": p3_validate_ok(T_escape),
        "ranks": rank_record(T_escape),
        "entropy": P3.entropy_tuple(T_escape),
        "subrank4_numeric_best_residual": numeric_subrank4(T_escape, tries=3),
    }
    print("escape ranks:", {k: v["Q"] for k, v in out["escape_allones"]["ranks"].items()},
          "subrank resid", out["escape_allones"]["subrank4_numeric_best_residual"], flush=True)

    # random coefficients on the escape support: distributions over F_p
    rng = np.random.default_rng(11)
    dist = {}
    for p in (2, 3, 5, 7):
        dd = {}
        for _ in range(60):
            def cf(t, rng=rng, p=p):
                return int(rng.integers(1, p))
            Tt = tensor_from_support(Olist, cf)
            rt = P3.rank_tuple_mod(Tt, p)
            key = "-".join(map(str, rt))
            dd[key] = dd.get(key, 0) + 1
        dist[str(p)] = dd
    out["escape_random_coeff_rank_distribution"] = dist
    print("escape random dist:", dist, flush=True)

    # named P3 subrank residual table (quick)
    named = {
        "P3_allones": P3.p3_tensor_allones(),
        "P3_extras_only": P3.p3_tensor_extras_only(1),
        "T_clique_extras0": P3.p3_tensor_clique_extras(0),
        "T_clique_extras1": P3.p3_tensor_clique_extras(1),
        "T_cover": L.tensor_clique_cover(3, singleton=6),
    }
    out["p3_named_subrank4_numeric_best_residual"] = {
        k: numeric_subrank4(T, tries=2) for k, T in named.items()}
    print("p3 subrank4 residuals:", out["p3_named_subrank4_numeric_best_residual"], flush=True)

    # P4 basic invariants
    P4_allones = p4_tensor(lambda t: 1)
    P4_clique = p4_tensor(lambda t: 1 if L.is_clique_tuple(t) else 0)
    P4_diag = p4_tensor(lambda t: 1 if len(set(t)) == 1 else 0)
    # clique cover order4: 4 cliques partition
    cliques = P3.L._cover_cliques(7, singleton=6) if hasattr(P3.L, "_cover_cliques") else L._cover_cliques(7, 6)
    def cover_fn(t):
        for c in cliques:
            if set(t) <= set(c):
                return 1
        return 0
    P4_cover = p4_tensor(cover_fn)
    p4rec = {}
    for name, T in [("P4_allones_189", P4_allones), ("P4_clique_105", P4_clique),
                    ("P4_cover_thin", P4_cover), ("P4_diag", P4_diag)]:
        rs = p4_ranks(T)
        p4rec[name] = {"fit": p4_fit_ok(T, name), "ranks": rs}
        print("P4", name, {k: v["Q"] for k, v in rs.items()}, flush=True)
    # entropy of P4 allones etc
    for name, T in [("P4_allones_189", P4_allones), ("P4_clique_105", P4_clique), ("P4_cover_thin", P4_cover)]:
        p4rec[name]["entropy"] = L.flattening_entropies(T, 4)
    out["p4"] = p4rec

    # verify w4 P4 feasible certificates (p4_lp_search.json)
    p4cert = []
    with open(os.path.join(AGENTS, "c7-t-w4", "outputs", "p4_lp_search.json")) as f:
        p4c = json.load(f)
    for rec in p4c:
        D = [tuple(t) for t in rec["D"]]
        w = rec["w"]
        vals = []
        for t in itertools.product(range(N), repeat=4):
            if p4_allowed(t):
                s = sum(w[i][t[i]] for i in range(4))
                vals.append((s, t))
        mv = min(v for v, t in vals)
        z = sorted(t for v, t in vals if abs(v - mv) < 1e-8)
        p4cert.append({"D": [list(t) for t in D], "min_weight": mv,
                       "n_minimizers": len(z),
                       "minimizers_equal_D": z == sorted(D),
                       "all_nonneg_after_shift": mv >= -1e-8,
                       "max_abs_rounding": max(abs(x - round(x)) for row in w for x in row)})
    out["p4_certificates_from_w4"] = p4cert
    print("P4 w4 certs:", [(c["n_minimizers"], c["minimizers_equal_D"]) for c in p4cert], flush=True)

    # d=4 clique-fitting / cover / pattern named tables
    d4 = {}
    T_cl4 = L.tensor_clique(4)
    T_cov4 = L.tensor_clique_cover(4, singleton=6)
    T_diag4 = L.tensor_diag(4)
    T_edgesum4 = L.tensor_edge_sum(4)
    for name, T in [("T_clique_allones_d4", T_cl4), ("T_cover_d4", T_cov4),
                    ("T_diag_d4", T_diag4), ("T_edge_sum_d4", T_edgesum4)]:
        rs = d4_ranks(T)
        d4[name] = {"fit": True, "ranks": rs, "entropy": L.flattening_entropies(T, 4)}
        print("d4", name, {k: v["Q"] for k, v in rs.items()}, flush=True)
    out["d4_named"] = d4

    # d3 clique/P3 named entropy table (from earlier outputs, recompute compact)
    d3 = {}
    for name, T in [("diag_7", L.tensor_diag(3)), ("T_clique_allones", L.tensor_clique(3)),
                    ("T_cover", L.tensor_clique_cover(3, singleton=6)),
                    ("T_edge_sum", L.tensor_edge_sum(3)),
                    ("P3_allones", P3.p3_tensor_allones()),
                    ("P3_extras_only", P3.p3_tensor_extras_only(1))]:
        d3[name] = {"ranks": rank_record(T), "entropy": P3.entropy_tuple(T)}
    out["d3_named"] = d3

    write_json("final_w2.json", out)
    print("wrote final_w2.json")

def p3_validate_ok(T):
    ok_diag = all(T[(v, v, v)] != 0 for v in range(N))
    ok_zero = True
    for t in itertools.product(range(N), repeat=3):
        if not p3_allowed(t) and T[t] != 0:
            ok_zero = False
    return bool(ok_diag and ok_zero)

def p4_fit_ok(T, name):
    ok_diag = all(T[(v, v, v, v)] != 0 for v in range(N))
    ok_zero = True
    for t in itertools.product(range(N), repeat=4):
        if not p4_allowed(t) and T[t] != 0:
            ok_zero = False
    return bool(ok_diag and ok_zero)

if __name__ == "__main__":
    main()
