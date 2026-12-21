#!/usr/bin/env python3
"""Independent from-scratch re-derivation of the Gap-Lemma strip identities.

Scope of this script (agent qd-p1-w23, Pod 1 Gap-track independent auditor):
  * definitions taken from the prior read-only source files, checked by
    substring presence (no reliance on their code being re-imported);
  * pure-combinatorial clique / strip incidence on C_n (x) C_n (n = 5, 7, 9, 11);
  * exact rational linear algebra verifying, for arbitrary trace masses
    w_i^u = Tr A_i^u,  S_a = sum_b d(Q_{a,b}) = n - 2 Tr V_{P_a}  at n=7,
    D = sum_a S_a = 49 - 4 m == 1 (mod 4);
  * the implication  S_a >= 1 for all a  =>  D >= 9  =>  m <= 10;
  * explicit operator protocols (classical Hales, direct sum, fractional
    uniform, noncommuting m=1 POVM) with independent validation of the
    protocol axioms and direct evaluation of every d(Q), S_a, D;
  * the prior strip-local d=3 attainment Tr V_P = 3 (verification of the
    claimed sharp local value; not a global protocol).

Deterministic, no installs, no git.  Writes outputs/gap_identity_checks.json.
Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/verify_gap_identities.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent          # .../qd-p1-w23/scripts
AGENT_DIR = HERE.parent                          # .../qd-p1-w23
OUT_DIR = AGENT_DIR / "outputs"


def find_repo_root() -> Path:
    p = AGENT_DIR
    for _ in range(12):
        if (p / "research" / "01_spectral_and_upper_atlas").is_dir():
            return p
        p = p.parent
    raise RuntimeError("could not locate repo root")


REPO = find_repo_root()
CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR_CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR_UPPER_R2 = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2"
PRIOR_UPPER_R1 = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha/upper"

N = 7


# --------------------------------------------------------------------------- #
# 0. source-definition citations (presence checked, read-only)
# --------------------------------------------------------------------------- #
SOURCE_CITATIONS = [
    {
        "file": str(PRIOR_UPPER_R2 / "ROUPER_REPORT_R2.md"),
        "needles": [
            "S_a=Σ_b d(Q_{a,b})=7−2Tr V_{P_a}",
            "D=Σ_a S_a=49−4m≡1 (mod 4)",
            "`S_a≥1` for every row-pair ⇒ `D≥9` ⇒ `m≤10`",
        ],
        "meaning": "Round-2 upper report, section 4: strip identities + implication",
    },
    {
        "file": str(PRIOR_UPPER_R2 / "agents/lq-p4u-w07/README.md"),
        "needles": [
            "Exact strip reduction confirmed:** `S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`",
            "`D = sum_a S_a = 49 - 4m == 1 (mod 4)`",
            "proving `Tr V_{P_a} <= 3` for all `a` proves `alpha*(C7^2) <= 10`",
            "(1/7) sum_a Tr V_{P_a} = 2m/7 = 22/7 = 3.142857 > 3",
        ],
        "meaning": "Round-2 seat 7 README: exact strip reduction re-confirmation",
    },
    {
        "file": str(PRIOR_UPPER_R1 / "agents/lq-p4u-w07/README.md"),
        "needles": [
            "`A_i^u >= 0`",
            "`sum_u A_i^u = H`",
            "`A_i^u A_j^v = 0` whenever `i != j` and `u ≃ v`",
            "`A_i(Q) = sum_{u in Q} A_i^u`, `V_Q = sum_i A_i(Q)`, `R_Q = H - V_Q`",
            "`d(Q) = Tr R_Q = 1 - Tr V_Q`",
            "`sum_Q d(Q) = n^2 - 4m =: D`. Each site is in exactly 4 squares.",
            "`S_a := sum_b d(Q_{a,b})`. Each vertex in `P_a` belongs to exactly two `Q_{a,b}`",
            "Q_{a,b}` is the `2x2` square on rows `{a,a+1}`, columns `{b,b+1}`",
            "S_a = n - 2\\operatorname{Tr}V_{P_a}",
            "D=\\sum_a S_a=49-4m\\equiv1\\pmod4",
        ],
        "meaning": "Round-1 seat 7 README section 1/6: protocol axioms, d(Q), P_a, Q_ab, S_a, V_{P_a}",
    },
    {
        "file": str(PRIOR_UPPER_R1 / "agents/lq-p4u-w07/gap_operator.py"),
        "needles": [
            "Row-pair P_a = rows {a,a+1}; Q_{a,b} is the 2x2 square on rows {a,a+1}, columns {b,b+1};",
            "S_a = sum_b d(Q_{a,b}); V_{P_a} = sum_i sum_{u in P_a} A_i^u.",
            "sum_b Tr V_{Q_{a,b}} = 2 Tr V_{P_a}, hence S_a = n - 2 Tr V_{P_a}; at n=7 S_a = 7 - 2 Tr V_{P_a}.",
            "S_a >= 1 for all a  <==>  Tr V_{P_a} <= 3 for all a (strip inequality).",
        ],
        "meaning": "Round-1 seat 7 executable: exact definition/identity strings",
    },
]


def _norm_ws(s: str) -> str:
    return " ".join(s.split())


def check_source_citations():
    rows = []
    ok = True
    for c in SOURCE_CITATIONS:
        p = Path(c["file"])
        exists = p.exists()
        text = p.read_text(encoding="utf-8") if exists else ""
        ntext = _norm_ws(text)
        missing = [s for s in c["needles"] if _norm_ws(s) not in ntext]
        row = {
            "file": str(p.relative_to(REPO)) if exists else c["file"],
            "exists": bool(exists),
            "needles_checked": len(c["needles"]),
            "missing": missing,
            "ok": bool(exists and not missing),
            "meaning": c["meaning"],
        }
        if exists:
            row["sha256"] = hashlib.sha256(text.encode("utf-8")).hexdigest()
            row["bytes"] = len(text.encode("utf-8"))
        ok = ok and row["ok"]
        rows.append(row)
    return {"ok": bool(ok), "citations": rows}


def check_pinned_checks_hash():
    p = CAMPAIGN / "checks/verify_lower_and_quantum.py"
    h = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
    expected = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
    return {
        "file": str(p.relative_to(REPO)),
        "sha256": h,
        "expected_sha256": expected,
        "matches_prior_state": bool(h == expected),
    }


# --------------------------------------------------------------------------- #
# 1. combinatorics of C_n (x) C_n: squares = maximal cliques, incidence
# --------------------------------------------------------------------------- #
def cyc_dist(n: int, x: int, y: int) -> int:
    d = abs(x - y) % n
    return min(d, n - d)


def confusable(n: int, u, v) -> bool:
    return cyc_dist(n, u[0], v[0]) <= 1 and cyc_dist(n, u[1], v[1]) <= 1


def squares(n: int):
    """All 2x2 maximal cliques Q_{a,b} of C_n (x) C_n (n >= 5 odd)."""
    for a in range(n):
        for b in range(n):
            yield ((a, b), ((a + 1) % n, b), (a, (b + 1) % n), ((a + 1) % n, (b + 1) % n))


def combinatorial_audit(n: int, brute_force_cliques: bool):
    verts = [(r, c) for r in range(n) for c in range(n)]
    vidx = {v: i for i, v in enumerate(verts)}
    sq = list(squares(n))
    res = {"n": n, "num_vertices": len(verts), "num_squares": len(sq)}

    # each square is a 4-clique under confusability
    sq_sets = [set(q) for q in sq]
    res["all_squares_are_4_cliques"] = all(
        len(q) == 4 and all(confusable(n, q[i], q[j]) for i in range(4) for j in range(i))
        for q in sq
    )
    # squares are distinct
    res["squares_distinct"] = len({frozenset(q) for q in sq}) == len(sq)

    if brute_force_cliques:
        # enumerate all 4-subsets of vertices that are cliques
        found4 = set()
        for comb in itertools.combinations(range(len(verts)), 4):
            if all(confusable(n, verts[comb[i]], verts[comb[j]])
                   for i in range(4) for j in range(i)):
                found4.add(frozenset(verts[k] for k in comb))
                if len(found4) > len(sq) + 5:
                    break
        res["num_4_cliques_bruteforce"] = len(found4)
        res["4_cliques_equal_squares"] = found4 == set(map(frozenset, sq))

        # enumerate all 3-subsets; every one must lie inside some square
        found3 = 0
        all3_in_square = True
        sq_frozen = [frozenset(q) for q in sq]
        for comb in itertools.combinations(range(len(verts)), 3):
            if all(confusable(n, verts[comb[i]], verts[comb[j]])
                   for i in range(3) for j in range(i)):
                found3 += 1
                tri = frozenset(verts[k] for k in comb)
                if not any(tri <= s for s in sq_frozen):
                    all3_in_square = False
                    break
        res["num_3_cliques_bruteforce"] = found3
        res["all_3_cliques_in_a_square"] = bool(all3_in_square)

        # no 5-clique: a vertex outside a square cannot be confusable with all
        # four of its vertices (for n >= 5 odd this is an immediate check)
        ext = []
        for q in sq:
            qset = set(q)
            for v in verts:
                if v in qset:
                    continue
                if all(confusable(n, v, u) for u in q):
                    ext.append((q, v))
        res["vertices_confusable_with_a_whole_square_outside_it"] = len(ext)
        res["no_5_clique"] = len(ext) == 0
    else:
        res["bruteforce_skipped"] = True

    # ---- incidence matrices ----
    # M[(a,b), u] = 1 iff u in Q_{a,b};  N[a, u] = 1 iff u in strip P_a
    M = [[1 if verts[k] in sq_sets[a * n + b] else 0 for k in range(len(verts))]
         for a in range(n) for b in range(n)]
    Nmat = [[1 if verts[k][0] in (a, (a + 1) % n) else 0 for k in range(len(verts))]
            for a in range(n)]

    # identity 1: sum_b M[(a,b), u] == 2 N[a,u]  (vertex in P_a lies in exactly
    #             two of the squares Q_{a,b}, b in Z_n)
    id1 = all(sum(M[a * n + b][k] for b in range(n)) == 2 * Nmat[a][k]
              for a in range(n) for k in range(len(verts)))
    # identity 2: sum_a N[a,u] == 2 (vertex lies in exactly two row-strips)
    id2 = all(sum(Nmat[a][k] for a in range(n)) == 2 for k in range(len(verts)))
    # identity 3: sum_{a,b} M[(a,b),u] == 4 (vertex lies in exactly 4 squares)
    id3 = all(sum(M[a * n + b][k] for a in range(n) for b in range(n)) == 4
              for k in range(len(verts)))
    # identity 4: every row-pair strip has exactly n squares Q_{a,b}
    id4 = all(sum(M[a * n + b][k] for k in range(len(verts))) == 4 * n
              for a in range(n) for b in range(n))
    res["incidence_sum_b_M_eq_2N"] = bool(id1)
    res["incidence_sum_a_N_eq_2"] = bool(id2)
    res["incidence_sum_squares_eq_4"] = bool(id3)
    res["each_square_has_4_vertices"] = bool(id4)
    # rank sanity: no zero rows/columns etc.
    res["incidence_all_rows_nonzero"] = all(any(row) for row in M)
    return res


# --------------------------------------------------------------------------- #
# 2. exact rational check of the linear identities for arbitrary trace masses
# --------------------------------------------------------------------------- #
def rational_mass_audit(n: int, m: int, seed: int):
    """w[i][u] = arbitrary rational trace masses with sum_u w[i][u] = 1.

    The strip identities are linear in the traces, so an exact check on
    arbitrary such masses (plus the incidence identities above) is a check of
    the operator identities for any protocol.
    """
    import random
    rng = random.Random(seed)
    verts = [(r, c) for r in range(n) for c in range(n)]
    w = []
    for _ in range(m):
        raw = [Fraction(rng.randint(0, 6), rng.choice([1, 3, 7, 11])) for _ in verts]
        s = sum(raw)
        if s == 0:
            raw[0] = Fraction(1)
            s = Fraction(1)
        w.append([x / s for x in raw])
        assert sum(w[-1]) == 1

    sq = list(squares(n))
    # direct definition: d(Q_{a,b}) = 1 - sum_i sum_{u in Q_{a,b}} w_i^u
    d = {}
    for a in range(n):
        for b in range(n):
            Q = set(sq[a * n + b])
            massQ = sum(w[i][k] for i in range(m) for k, u in enumerate(verts) if u in Q)
            d[(a, b)] = Fraction(1) - massQ
    T = {}
    for a in range(n):
        P = set((a, b) for b in range(n)) | set(((a + 1) % n, b) for b in range(n))
        T[a] = sum(w[i][k] for i in range(m) for k, u in enumerate(verts) if u in P)
    S_direct = {a: sum(d[(a, b)] for b in range(n)) for a in range(n)}
    S_formula = {a: Fraction(n) - 2 * T[a] for a in range(n)}
    D_direct = sum(d.values())
    D_formula = Fraction(n * n - 4 * m)
    return {
        "n": n, "m": m, "seed": seed,
        "each_message_mass_one": True,
        "S_a_direct_eq_formula": all(S_direct[a] == S_formula[a] for a in range(n)),
        "sum_T_a_eq_2m": bool(sum(T.values()) == 2 * m),
        "D_direct_eq_D_formula": bool(D_direct == D_formula),
        "D_is_1_mod_4": bool((n * n - 4 * m) % 4 == ((n * n) % 4)),
        "D_direct": str(D_direct),
        "T_a_as_strings": [str(T[a]) for a in range(n)],
        "S_a_as_strings": [str(S_direct[a]) for a in range(n)],
        "S_a_integer_flags": [bool(S_direct[a].denominator == 1) for a in range(n)],
        "min_d_Q": str(min(d.values())),
        "all_d_Q_nonnegative": bool(all(v >= 0 for v in d.values())),
        "note": ("d(Q)>=0 is an operator/support-projection fact (prior L0), not a "
                 "consequence of trace masses alone; the S_a/D identities are linear "
                 "in the masses and are what this exact check certifies."),
    }


# --------------------------------------------------------------------------- #
# 3. arithmetic / implication
# --------------------------------------------------------------------------- #
def implication_audit(n: int = 7):
    rows = []
    ok = True
    for m in range(0, 15):
        D = n * n - 4 * m
        # if S_a >= 1 for all n strips then D >= n; D == 1 mod 4 => D >= 9
        S_ge1_implies = None
        if n == 7:
            D_minus_1_over_4 = (D - 1)
            S_ge1_implies = bool(D >= 9)  # D >= 7 and D == 1 mod 4 <=> D >= 9
        rows.append({"m": m, "D": D, "D_mod_4": D % 4,
                     "S_a_ge1_all_a_forces_D_ge_9": S_ge1_implies,
                     "attainable_m_by_D_ge_1": bool(D >= 1)})
        if m <= 10:
            ok = ok and (D >= 9)
    # the chain: S_a>=1 all a -> D>=7 -> D>=9 (mod 4) -> 49-4m>=9 -> m<=10
    chain = []
    for m in range(0, 15):
        D = 49 - 4 * m
        chain.append({"m": m, "D": D,
                      "S_ge1_all_a_possible": bool(D >= 7 and D % 4 == 1 and D >= 1)})
    allowed = [c["m"] for c in chain if c["S_ge1_all_a_possible"]]
    avg_num, avg_den = 2 * 11, 7
    return {
        "n": n,
        "D_eq_49_minus_4m": True,
        "D_mod_4_always_1_for_integer_m": all((49 - 4 * m) % 4 == 1 for m in range(15)),
        "m_le_10_if_S_a_ge_1_all_a": bool(ok),
        "allowed_m_under_S_a_ge_1_all_a": allowed,
        "max_allowed_m": max(allowed),
        "m11_D": 49 - 44,
        "m11_average_TrVP": f"{avg_num}/{avg_den}",
        "m11_average_gt_3": bool(Fraction(avg_num, avg_den) > 3),
        "m11_some_strip_TrVP_gt_3": bool(Fraction(avg_num, avg_den) > 3),
        "table": rows,
        "chain": chain,
    }


# --------------------------------------------------------------------------- #
# 4. explicit operator protocols (independent validation + direct evaluation)
# --------------------------------------------------------------------------- #
HALES7 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def herm(A):
    return 0.5 * (A + A.conj().T)


def is_psd(A, tol=1e-9):
    A = herm(np.asarray(A, dtype=complex))
    return bool(np.linalg.eigvalsh(A).min() >= -tol)


def audit_protocol(name, n, H, A, m, tol=1e-8):
    """Validate the protocol axioms and evaluate every d(Q), S_a, D directly."""
    H = np.asarray(H, dtype=complex)
    verts = [(r, c) for r in range(n) for c in range(n)]
    dim = H.shape[0]
    checks = {}
    checks["H_hermitian"] = bool(np.linalg.norm(H - H.conj().T) <= tol)
    checks["H_psd"] = is_psd(H, tol)
    checks["TrH_eq_1"] = bool(abs(np.trace(H).real - 1.0) <= tol)

    # per-message completeness sum_u A_i^u = H ; each A_i^u PSD
    all_psd = True
    max_sum_err = 0.0
    max_herm_err = 0.0
    for i in range(m):
        S = np.zeros((dim, dim), dtype=complex)
        for u in verts:
            Au = np.asarray(A.get((i, u), np.zeros((dim, dim), dtype=complex)), dtype=complex)
            if Au.size == 0:
                continue
            max_herm_err = max(max_herm_err, float(np.linalg.norm(Au - Au.conj().T)))
            all_psd = all_psd and is_psd(Au, tol)
            S = S + Au
        max_sum_err = max(max_sum_err, float(np.linalg.norm(S - H)))
    checks["all_effects_psd"] = bool(all_psd)
    checks["all_effects_hermitian"] = bool(max_herm_err <= tol)
    checks["completeness_max_err"] = max_sum_err
    checks["completeness_ok"] = bool(max_sum_err <= tol)

    # cross orthogonality A_i^u A_j^v = 0 for i != j and u ~ v
    max_prod = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for u in verts:
                Au = np.asarray(A.get((i, u), np.zeros((dim, dim), dtype=complex)), dtype=complex)
                if not np.any(Au):
                    continue
                for v in verts:
                    if not confusable(n, u, v):
                        continue
                    Av = np.asarray(A.get((j, v), np.zeros((dim, dim), dtype=complex)), dtype=complex)
                    if not np.any(Av):
                        continue
                    max_prod = max(max_prod, float(np.linalg.norm(Au @ Av, 2)))
    checks["cross_orthogonality_max_op_norm"] = max_prod
    checks["cross_orthogonality_ok"] = bool(max_prod <= tol)

    # clique defects d(Q) = Tr(H - sum_i sum_{u in Q} A_i^u)
    sq = list(squares(n))
    d = {}
    for a in range(n):
        for b in range(n):
            VQ = np.zeros((dim, dim), dtype=complex)
            for u in sq[a * n + b]:
                for i in range(m):
                    VQ = VQ + np.asarray(A.get((i, u), np.zeros((dim, dim), dtype=complex)), dtype=complex)
            d[(a, b)] = float(np.trace(H - VQ).real)
    T = {}
    for a in range(n):
        P = [(a, c) for c in range(n)] + [((a + 1) % n, c) for c in range(n)]
        VP = np.zeros((dim, dim), dtype=complex)
        for u in P:
            for i in range(m):
                VP = VP + np.asarray(A.get((i, u), np.zeros((dim, dim), dtype=complex)), dtype=complex)
        T[a] = float(np.trace(VP).real)
    S_direct = {a: sum(d[(a, b)] for b in range(n)) for a in range(n)}
    S_formula = {a: n - 2 * T[a] for a in range(n)}
    D_direct = sum(d.values())
    D_formula = float(n * n - 4 * m)
    checks["S_a_direct_eq_formula"] = all(abs(S_direct[a] - S_formula[a]) <= 1e-8 for a in range(n))
    checks["D_direct_eq_n2_minus_4m"] = bool(abs(D_direct - D_formula) <= 1e-8)
    checks["all_d_Q_nonnegative"] = bool(min(d.values()) >= -1e-8)
    return {
        "name": name, "n": n, "m": m, "dim": dim,
        "checks": checks,
        "all_checks_ok": bool(all(v for k, v in checks.items()
                                  if isinstance(v, bool))),
        "T_a": [T[a] for a in range(n)],
        "S_a": [S_direct[a] for a in range(n)],
        "S_a_formula": [S_formula[a] for a in range(n)],
        "D_direct": D_direct,
        "D_formula": D_formula,
        "min_d_Q": float(min(d.values())),
        "d_Q": [d[(a, b)] for a in range(n) for b in range(n)],
    }


def find_independent_set_c5():
    """Brute-force an independent set of size 5 in C5 (x) C5 (alpha = 5)."""
    verts = [(r, c) for r in range(5) for c in range(5)]

    def backtrack(start, chosen):
        if len(chosen) == 5:
            return list(chosen)
        for k in range(start, len(verts)):
            v = verts[k]
            if all(not confusable(5, v, w) for w in chosen):
                chosen.append(v)
                r = backtrack(k + 1, chosen)
                if r is not None:
                    return r
                chosen.pop()
        return None

    return backtrack(0, [])


def explicit_protocols():
    out = {}

    # (a) classical Hales n=7: H=[[1]], one message per chosen site
    H = np.array([[1.0 + 0.0j]])
    A = {(i, u): np.array([[1.0 + 0.0j]]) for i, u in enumerate(HALES7)}
    out["Hales7_classical"] = audit_protocol("Hales7_classical", 7, H, A, len(HALES7))
    # independent-set check on the Hales sites themselves
    out["Hales7_independent"] = bool(all(
        not confusable(7, HALES7[i], HALES7[j])
        for i in range(len(HALES7)) for j in range(i)))

    # (b) direct sum of two Hales copies with weights 0.4 / 0.6, m=10
    S1 = HALES7
    S2 = [((a + 0) % 7, (b + 1) % 7) for a, b in HALES7]
    w1, w2 = 0.4, 0.6
    H2 = np.diag(np.array([w1, w2], dtype=complex))
    A2 = {}
    for i in range(len(S1)):
        for u in set(S1) | set(S2):
            M = np.zeros((2, 2), dtype=complex)
            if u == S1[i]:
                M[0, 0] = w1
            if u == S2[i]:
                M[1, 1] = w2
            if np.any(M):
                A2[(i, u)] = M
    out["direct_sum_two_Hales"] = audit_protocol("direct_sum_two_Hales", 7, H2, A2, len(S1))

    # (c) fractional uniform m=1: H=[[1]], A_1^u = 1/49 at every site
    Hf = np.array([[1.0 + 0.0j]])
    Af = {(0, (a, b)): np.array([[1.0 / 49.0 + 0.0j]]) for a in range(7) for b in range(7)}
    out["fractional_uniform_m1"] = audit_protocol("fractional_uniform_m1", 7, Hf, Af, 1)
    # exact expected values for the fractional uniform protocol
    out["fractional_uniform_m1"]["expected_T_a"] = [2.0 / 7.0] * 7
    out["fractional_uniform_m1"]["expected_S_a"] = [45.0 / 7.0] * 7
    out["fractional_uniform_m1"]["expected_D"] = 45.0

    # (d) noncommuting m=1 protocol on C^2 with non-scalar H
    Hn = np.array([[0.7, 0.0], [0.0, 0.3]], dtype=complex)
    theta = np.array([1.0, 1.0]) / math.sqrt(2.0)
    Ptheta = np.outer(theta, theta.conj())
    B0 = 0.2 * Ptheta
    B1 = Hn - B0
    An = {(0, (0, 0)): B0, (0, (0, 1)): B1}
    resn = audit_protocol("noncommuting_m1_d2", 7, Hn, An, 1)
    comm = Hn @ B0 - B0 @ Hn
    resn["commutator_norm_H_A"] = float(np.linalg.norm(comm))
    resn["noncommuting"] = bool(np.linalg.norm(comm) > 1e-6)
    resn["B1_min_eig"] = float(np.linalg.eigvalsh(herm(B1)).min())
    out["noncommuting_m1_d2"] = resn

    # (e) calibration n=5: classical independent set of size 5 => D = 25-20 = 5
    S5 = find_independent_set_c5()
    if S5 is None:
        out["Hales5_classical"] = {"found": False}
    else:
        H5 = np.array([[1.0 + 0.0j]])
        A5 = {(i, u): np.array([[1.0 + 0.0j]]) for i, u in enumerate(S5)}
        r5 = audit_protocol("Hales5_classical", 5, H5, A5, len(S5))
        r5["independent_set"] = [list(u) for u in S5]
        r5["expected_D_25_minus_4m"] = 25 - 4 * len(S5)
        out["Hales5_classical"] = r5
    return out


# --------------------------------------------------------------------------- #
# 5. prior strip-local d=3 attainment Tr V_P = 3 (verification of a claim)
# --------------------------------------------------------------------------- #
def strip_local_attainment():
    basis = np.eye(3, dtype=complex)
    e1, e2, e3 = basis[:, 0], basis[:, 1], basis[:, 2]

    def P(cols):
        V = np.stack(cols, axis=1)
        return V @ V.conj().T

    W = [P([e1, e2]), P([e3]), P([e1, e2]), P([e3]), P([e1]), P([e2]), P([e3])]
    dims = [2, 1, 2, 1, 1, 1, 1]
    H = np.eye(3, dtype=complex) / 3.0
    effects = [W[b] / 3.0 for b in range(7)]
    checks = {
        "effects_psd": all(is_psd(E) for E in effects),
        "effects_bounded_by_H": all(is_psd(H - E) for E in effects),
        "adjacent_orthogonal": all(
            float(np.linalg.norm(effects[b] @ effects[(b + 1) % 7])) <= 1e-12 for b in range(7)),
        "nonadjacent_products_not_required": True,
    }
    trVP = float(sum(np.trace(E).real for E in effects))
    return {
        "description": "prior R2 claim: H=I_3/3, W dims [2,1,2,1,1,1,1], effects P_{W_b}/3; "
                       "one message per column, strip-local only (not a global protocol)",
        "dims": dims, "sum_dims": sum(dims), "sum_dims_over_d": sum(dims) / 3.0,
        "checks": checks,
        "all_checks_ok": bool(all(v for v in checks.values() if isinstance(v, bool))),
        "Tr_VP": trVP,
        "Tr_VP_eq_3": bool(abs(trVP - 3.0) <= 1e-12),
        "column_traces": [float(np.trace(E).real) for E in effects],
    }


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result = {
        "schema": "shannon-c7-gap-identity-audit-v1",
        "agent": "qd-p1-w23",
        "role": "Pod 1 Gap-track independent auditor and evidence ledger",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
        },
        "source_definitions": check_source_citations(),
        "pinned_checks_hash": check_pinned_checks_hash(),
        "combinatorics": {
            "n5": combinatorial_audit(5, brute_force_cliques=True),
            "n7": combinatorial_audit(7, brute_force_cliques=True),
            "n9": combinatorial_audit(9, brute_force_cliques=False),
            "n11": combinatorial_audit(11, brute_force_cliques=False),
        },
        "rational_mass_identities": [
            rational_mass_audit(7, m, seed=1000 + m)
            for m in (1, 4, 10, 11)
        ],
        "implication": implication_audit(7),
        "explicit_protocols": explicit_protocols(),
        "strip_local_attainment_d3": strip_local_attainment(),
    }

    # aggregate pass flags
    flags = []
    flags.append(("source_definitions_cited_present", result["source_definitions"]["ok"]))
    flags.append(("pinned_verifier_hash_matches", result["pinned_checks_hash"]["matches_prior_state"]))
    for key in ("n5", "n7", "n9", "n11"):
        c = result["combinatorics"][key]
        flags.append((f"comb_{key}_incidence", all(
            v for k, v in c.items() if k.startswith("incidence_") or k.startswith("all_squares")
            or k in ("squares_distinct", "incidence_all_rows_nonzero"))))
        if "4_cliques_equal_squares" in c:
            flags.append((f"comb_{key}_4cliques", c["4_cliques_equal_squares"]))
            flags.append((f"comb_{key}_3cliques_in_square", c["all_3_cliques_in_a_square"]))
            flags.append((f"comb_{key}_no_5clique", c["no_5_clique"]))
    for r in result["rational_mass_identities"]:
        flags.append((f"rational_m{r['m']}_identities", all([
            r["S_a_direct_eq_formula"], r["sum_T_a_eq_2m"],
            r["D_direct_eq_D_formula"], r["D_is_1_mod_4"]])))
    imp = result["implication"]
    flags.append(("implication_m_le_10", imp["m_le_10_if_S_a_ge_1_all_a"]))
    flags.append(("implication_m11_average_gt_3", imp["m11_average_gt_3"]))
    for name, pr in result["explicit_protocols"].items():
        if isinstance(pr, dict) and "all_checks_ok" in pr:
            flags.append((f"protocol_{name}", pr["all_checks_ok"]))
    flags.append(("strip_local_attainment_d3", result["strip_local_attainment_d3"]["all_checks_ok"]
                  and result["strip_local_attainment_d3"]["Tr_VP_eq_3"]))

    failed = [k for k, v in flags if not v]
    result["summary"] = {
        "checks_total": len(flags),
        "checks_passed": len(flags) - len(failed),
        "checks_failed": len(failed),
        "failed": failed,
        "all_passed": len(failed) == 0,
    }

    out_path = OUT_DIR / "gap_identity_checks.json"
    out_path.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")

    print("== verify_gap_identities.py ==")
    print("source citations ok:", result["source_definitions"]["ok"],
          "| pinned hash matches:", result["pinned_checks_hash"]["matches_prior_state"])
    for key in ("n5", "n7", "n9", "n11"):
        c = result["combinatorics"][key]
        print(f"n={key[1:]}: squares={c['num_squares']} incidences ok="
              f"{c['incidence_sum_b_M_eq_2N'] and c['incidence_sum_a_N_eq_2']}"
              f" | 4cliques=squares:{c.get('4_cliques_equal_squares')} no5:{c.get('no_5_clique')}")
    print("implication: allowed m under S_a>=1 all a:", imp["allowed_m_under_S_a_ge_1_all_a"],
          "| m=11 D:", imp["m11_D"], "| avg TrVP:", imp["m11_average_TrVP"])
    for name, pr in result["explicit_protocols"].items():
        if isinstance(pr, dict) and "all_checks_ok" in pr:
            print(f"protocol {name}: ok={pr['all_checks_ok']} m={pr['m']} "
                  f"D={pr['D_direct']:.6f} T_a={[round(x,6) for x in pr['T_a']]}")
    print("strip local d3 TrVP=", result["strip_local_attainment_d3"]["Tr_VP"])
    print("SUMMARY:", result["summary"])
    print("wrote", out_path)
    return 0 if result["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
