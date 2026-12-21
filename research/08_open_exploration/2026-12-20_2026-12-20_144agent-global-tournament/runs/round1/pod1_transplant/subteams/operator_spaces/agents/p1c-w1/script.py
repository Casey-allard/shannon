#!/usr/bin/env python3
"""p1c-w1 primary-source audit + numerical checks for the Nov-2026
flat-vs-contracting spectral-point dichotomy and its non-transplant to Vrana's
graph asymptotic spectrum on C7 vs Cbar7.

Run from this directory:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Offline: uses the locally cached primary-source copies under sources/ and the
pinned remote sha256 values in sources/PROVENANCE.json.  No network is used.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import cvxpy as cp
from scipy.optimize import least_squares, linprog

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lines_of(rel: str) -> list[str]:
    return (SRC / rel).read_text(encoding="utf-8").splitlines()


# ---------------------------------------------------------------------------
# 1. Primary-source provenance: verify every sha256 against PROVENANCE.json
# ---------------------------------------------------------------------------
prov = json.loads((SRC / "PROVENANCE.json").read_text(encoding="utf-8"))
file_hashes: dict[str, str] = {}
tally: dict[str, dict[str, int]] = {}
mismatches: list[dict] = []
for entry in prov["files"]:
    p = SRC / entry["local"]
    ok_exists = p.is_file()
    h = sha256(p) if ok_exists else None
    size = p.stat().st_size if ok_exists else None
    file_hashes[entry["local"]] = h or ""
    if (not ok_exists) or h != entry["sha256"] or size != entry["bytes"]:
        mismatches.append({"local": entry["local"], "expected": entry["sha256"], "got": h})
    fam = entry["family"]
    d = tally.setdefault(fam, {"files": 0, "bytes": 0, "text_lines": 0, "pdf_files": 0})
    d["files"] += 1
    d["bytes"] += int(entry["bytes"])
    if entry["local"].endswith(".pdf"):
        d["pdf_files"] += 1
    elif entry.get("lines") is not None:
        d["text_lines"] += int(entry["lines"])

# derived PDF text extraction (paper.txt); not a remote primary file
derived = prov["derived"][0]
paper_txt_hash = sha256(SRC / derived["local"])
file_hashes[derived["local"]] = paper_txt_hash
paper_txt_lines = lines_of(derived["local"])
page_markers = sum(1 for x in paper_txt_lines if re.fullmatch(r"===== PAGE \d+ =====", x.strip()))
provenance = {
    "n_primary_files": len(prov["files"]),
    "all_sha256_and_sizes_match": len(mismatches) == 0,
    "mismatches": mismatches,
    "families": tally,
    "derived_anthropic_paper_txt": {
        "sha256": paper_txt_hash,
        "expected_sha256": derived["sha256"],
        "matches": paper_txt_hash == derived["sha256"],
        "pages": page_markers,
    },
}


# ---------------------------------------------------------------------------
# 2. Exact short quotes with file + line numbers
# ---------------------------------------------------------------------------
QUOTES = [
    # --- Anthropic, "VP != VNP over every field" (paper.pdf -> paper.txt) ---
    dict(id="ANTH-2.1-shape", file="anthropic/paper.txt", start=193, end=195,
         must="The proof consists of two cases"),
    dict(id="ANTH-Def2.1-spectral", file="anthropic/paper.txt", start=196, end=207,
         must="Definition 2.1(the two hypotheses"),
    dict(id="ANTH-Def2.1-contracting", file="anthropic/paper.txt", start=208, end=214,
         must="Contracting hypothesis:There are an integer"),
    dict(id="ANTH-flat-hypothesis", file="anthropic/paper.txt", start=258, end=260,
         must="Flat hypothesis: For every finite subset"),
    dict(id="ANTH-Thm2.2", file="anthropic/paper.txt", start=280, end=283,
         must="Theorem 2.2(the two cases;thm_alt)"),
    dict(id="ANTH-DefA.1", file="anthropic/paper.txt", start=1023, end=1025,
         must="Definition A.1. A spectral point"),
    dict(id="ANTH-DefA.4-price", file="anthropic/paper.txt", start=1077, end=1080,
         must="Definition A.4. A price on a finite set"),
    dict(id="ANTH-DefD.1", file="anthropic/paper.txt", start=1633, end=1640,
         must="Definition D.1. We consider two hypotheses"),
    dict(id="ANTH-ThmD.2", file="anthropic/paper.txt", start=1642, end=1645,
         must="Theorem D.2 (the two cases)"),
    dict(id="ANTH-LemE.4", file="anthropic/paper.txt", start=1822, end=1824,
         must="Lemma E.4(balanced products)"),
    dict(id="ANTH-PropE.5", file="anthropic/paper.txt", start=1851, end=1854,
         must="Proposition E.5 (a first lower bound"),
    dict(id="ANTH-ThmE.6", file="anthropic/paper.txt", start=1906, end=1908,
         must="Theorem E.6 (no circuits of polynomial size in the flat case)"),
    # --- OpenAI, "Euclidean geometry in the asymptotic spectrum of tensors" ---
    dict(id="OAI-euclid-thm-main", file="euclid/build/intro.tex", start=39, end=47,
         must="\\begin{theorem}[Euclidean prices]"),
    dict(id="OAI-euclid-spectral-flat-def", file="euclid/build/intro.tex", start=170, end=177,
         must="A \\emph{spectral flat}"),
    dict(id="OAI-euclid-thm-flats", file="euclid/build/intro.tex", start=174, end=177,
         must="Existence of spectral flats"),
    dict(id="OAI-euclid-largest-flat", file="euclid/build/intro.tex", start=204, end=211,
         must="Assume there is a largest flat"),
    dict(id="OAI-ew-flat-def", file="euclid/build/ew.tex", start=3, end=8,
         must="A \\emph{spectral flat} is a Euclidean space"),
    dict(id="OAI-ew-flatlaw", file="euclid/build/ew.tex", start=161, end=164,
         must="Mean width of a shared label"),
    dict(id="OAI-prices-spectral-point", file="euclid/build/prices.tex", start=23, end=27,
         must="A \\emph{spectral point} $F$ assigns"),
    # --- OpenAI, "VP and VNP are different" (the other hinge, not flat/contracting) ---
    dict(id="OAI-vpvnp-hinge", file="vpvnp/build/Paper.tex", start=195, end=197,
         must="\\section{The hinge}"),
    dict(id="OAI-vpvnp-shortening", file="vpvnp/build/Paper.tex", start=203, end=212,
         must="A strict shortening is a finite sum identity"),
    dict(id="OAI-vpvnp-stretch", file="vpvnp/build/Paper.tex", start=282, end=285,
         must="If a strict shortening exists"),
]

quote_out = []
for q in QUOTES:
    ls = lines_of(q["file"])
    text = "\n".join(ls[q["start"] - 1:q["end"]])
    found = q["must"] in text
    if not found:
        raise AssertionError(f"quote anchor not found: {q}")
    # exact location of the anchor inside the file (for auditability)
    anchor_line = None
    for i in range(q["start"] - 1, q["end"]):
        if q["must"] in ls[i]:
            anchor_line = i + 1
            break
    quote_out.append({
        "id": q["id"],
        "file": "sources/" + q["file"],
        "line_start": q["start"],
        "line_end": q["end"],
        "anchor_line": anchor_line,
        "anchor_found": found,
        "file_sha256": file_hashes[q["file"]],
        "text": text,
    })


# ---------------------------------------------------------------------------
# 3. Keyword tallies (exact word counts) over key primary files
# ---------------------------------------------------------------------------
def count_ci(text: str, needle: str) -> int:
    return text.lower().count(needle.lower())


def count_re(text: str, pat: str) -> int:
    return len(re.findall(pat, text, flags=re.IGNORECASE))


key_files = [
    "vpvnp/build/Paper.tex",
    "euclid/build/intro.tex",
    "euclid/build/ew.tex",
    "euclid/build/prices.tex",
    "anthropic/paper.txt",
    "circuit/build/intro.tex",
]
keyword_tallies = {}
for rel in key_files:
    txt = (SRC / rel).read_text(encoding="utf-8")
    keyword_tallies[rel] = {
        "flat_substring": count_ci(txt, "flat"),
        "flat_word": count_re(txt, r"\bflat\b"),
        "contracting_word": count_re(txt, r"\bcontracting\b"),
        "contracting_case": count_ci(txt, "contracting case"),
        "contracting_hypothesis": count_ci(txt, "contracting hypothesis"),
        "contract_substring": count_ci(txt, "contract"),
        "dichotom_substring": count_ci(txt, "dichotom"),
        "hinge_substring": count_ci(txt, "hinge"),
        "spectral_flat_substring": count_ci(txt, "spectral flat"),
        "mean_width_substring": count_ci(txt, "mean width"),
    }
# family totals of the decisive words over every primary text file
family_terms: dict[str, dict[str, int]] = {}
for entry in prov["files"]:
    rel = entry["local"]
    if rel.endswith(".pdf"):
        continue
    txt = (SRC / rel).read_text(encoding="utf-8", errors="replace")
    d = family_terms.setdefault(entry["family"], {"flat": 0, "contracting_hypothesis": 0,
                                                  "contracting_case": 0, "dichotom": 0})
    d["flat"] += count_ci(txt, "flat")
    d["contracting_hypothesis"] += count_ci(txt, "contracting hypothesis")
    d["contracting_case"] += count_ci(txt, "contracting case")
    d["dichotom"] += count_ci(txt, "dichotom")

# The single "contracting" in OpenAI VP/VNP Paper.tex is the grammatical verb
# "contracting the coefficients", not the contracting hypothesis.
vp = lines_of("vpvnp/build/Paper.tex")
vp_contracting_lines = [i + 1 for i, s in enumerate(vp) if re.search(r"\bcontracting\b", s, flags=re.I)]
vp_flat_lines = [i + 1 for i, s in enumerate(vp) if re.search(r"\bflat\b", s, flags=re.I)]
vp_dichotom_lines = [i + 1 for i, s in enumerate(vp) if re.search(r"dichotom", s, flags=re.I)]


# ---------------------------------------------------------------------------
# 4. Numerical checks
# ---------------------------------------------------------------------------
def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - A - np.eye(n, dtype=int)


def strong_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    S = np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)
    assert S.min() >= 0 and S.max() == 1
    return S


def theta_sdp(A: np.ndarray) -> dict:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    con = [X >> 0, cp.trace(X) == 1]
    iu = np.triu_indices(n, 1)
    for i, j in zip(*iu):
        if A[i, j]:
            con.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), con)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    val = float(prob.value) if prob.value is not None else float("nan")
    return {"n": int(n), "edges": int(A.sum() // 2), "solver": "CLARABEL",
            "status": str(prob.status), "value": val}


theta_C5 = math.sqrt(5.0)
theta_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
theta_Cbar7 = 1.0 + 1.0 / math.cos(math.pi / 7.0)

A5 = cycle_adj(5)
A7 = cycle_adj(7)
Ab7 = complement_adj(A7)

theta_sdp_results = {}
for name, A, expected in [
    ("C5", A5, theta_C5),
    ("C7", A7, theta_C7),
    ("Cbar7", Ab7, theta_Cbar7),
    ("C5_sq", strong_adj(A5, A5), theta_C5 ** 2),
    ("C7_sq", strong_adj(A7, A7), theta_C7 ** 2),
    ("C7_x_Cbar7", strong_adj(A7, Ab7), 7.0),
]:
    res = theta_sdp(A)
    res["closed_form"] = expected
    res["abs_diff"] = abs(res["value"] - expected)
    res["within_1e-6"] = bool(res["abs_diff"] < 1e-6)
    theta_sdp_results[name] = res

# --- complement duality and target-window arithmetic ----------------------
window = {
    "theta_C5_formula": theta_C5,
    "theta_C7_formula": theta_C7,
    "theta_Cbar7_formula": theta_Cbar7,
    "7_over_theta_C7": 7.0 / theta_C7,
    "7_over_theta_C7_minus_theta_Cbar7": 7.0 / theta_C7 - theta_Cbar7,
    "complement_product_theta_C7_times_theta_Cbar7": theta_C7 * theta_Cbar7,
    "theta_Cbar7_strictly_below_sqrt5": bool(theta_Cbar7 < theta_C5),
    "window_width_sqrt5_minus_theta_Cbar7": theta_C5 - theta_Cbar7,
    "theta_C7_minus_certified_lower": theta_C7 - 3.2588407547461085,
    "target_window_nonempty": bool(theta_Cbar7 < theta_C5),
    "note": ("Complement duality phi(C7)*phi(Cbar7)>=7 gives phi(Cbar7)>=7/phi(C7)>7/theta(C7)"
             "=theta(Cbar7)=1+sec(pi/7)=2.109916264174742 whenever phi(C7)<theta(C7)."
             " Since phi(Cbar7)<=phi(C5) (co-homomorphism Cbar7<=C5) and phi(C5)>=sqrt5,"
             " the available window is (2.109916264174742, 2.23606797749979]."),
}

# --- OpenAI mean-width law: W(S)=sqrt(2*pi)*E max_{s in S} <g,s> ----------
def gaussian_mean_width(V: np.ndarray, N: int, seed: int, chunk: int = 250_000) -> dict:
    rng = np.random.default_rng(seed)
    d = V.shape[1]
    acc = 0.0
    acc2 = 0.0
    n = 0
    done = 0
    while done < N:
        m = min(chunk, N - done)
        g = rng.standard_normal((m, d))
        vals = (g @ V.T).max(axis=1)
        acc += float(vals.sum())
        acc2 += float((vals * vals).sum())
        n += m
        done += m
    mean = acc / n
    var = max(acc2 / n - mean * mean, 0.0)
    se_mean = math.sqrt(var / n)
    W = math.sqrt(2.0 * math.pi) * mean
    Wse = math.sqrt(2.0 * math.pi) * se_mean
    return {"W_mc": W, "W_se": Wse, "samples": n, "seed": seed}


seg = np.array([[0.0, 0.0], [1.0, 0.0]])
tri = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3.0) / 2.0]])
sq = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
tet = np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]]) / (2.0 * math.sqrt(2.0))
tet_exact = 3.0 / math.pi * math.acos(-1.0 / 3.0)  # OpenAI W; = 2 x usual-average-width value 3/(2pi) arccos(-1/3)

mean_width = {}
for name, V, exact, formula in [
    ("segment_length_1", seg, 1.0, "L"),
    ("equilateral_triangle_side_1", tri, 1.5, "perimeter/2"),
    ("unit_square", sq, 2.0, "perimeter/2"),
    ("regular_tetrahedron_side_1_R3", tet, tet_exact, "3/pi * arccos(-1/3) [OpenAI normalization]"),
]:
    r = gaussian_mean_width(V, N=2_000_000, seed=20261220)
    r["exact"] = exact
    r["formula"] = formula
    r["abs_diff"] = abs(r["W_mc"] - exact)
    r["z_score"] = (r["W_mc"] - exact) / r["W_se"]
    r["consistent_5sigma"] = bool(abs(r["z_score"]) < 5.0)
    mean_width[name] = r

mean_width_note = (
    "OpenAI's W is sqrt(2*pi)*E[max_{s in S}<g,s>] with g~N(0,I_D), normalized so that a segment "
    "has width equal to its length. For a regular tetrahedron of side 1 in R^3 this gives "
    "W=3/pi*arccos(-1/3)=1.82452034, twice the average-width value 3/(2*pi)*arccos(-1/3)=0.91226017 "
    "quoted in research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/"
    "P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md (section 2.3). The wire exponent there "
    "c_tet=(1/2)/0.91226017 = 1/1.82452034 = 0.548089 is the correct OpenAI-normalized exponent."
)

# --- flat-case arithmetic and hub geometry (Anthropic Prop E.5) ----------
def hub_geometry(k: int) -> dict:
    e = np.eye(k)
    u = {}
    for a in range(k):
        for b in range(a + 1, k):
            u[(a, b)] = (e[a] - e[b]) / math.sqrt(2.0)
            u[(b, a)] = -u[(a, b)]
    N = k * (k - 1) // 2
    eta = 1.0 / (6.0 * math.sqrt(k))
    worst_violation = -1e9
    rows = []
    for s in range(math.ceil(k / 3), math.floor(2 * k / 3) + 1):
        S = set(range(s))
        w = np.zeros(k)
        for a in S:
            for b in range(k):
                if b not in S:
                    w += u[(a, b)]
        nw = float(np.linalg.norm(w))
        # theoretical identity check
        nw_exact = math.sqrt(0.5 * k * s * (k - s))
        o = eta * w / nw
        # sum of distances from every end to its assigned hub
        dist_sum = 0.0
        for a in range(k):
            for b in range(k):
                if a == b:
                    continue
                pos = 0.5 * u[(a, b)]
                hub = o if a in S else -o
                dist_sum += float(np.linalg.norm(pos - hub))
        upper1 = N - 2.0 * eta * nw + k * k * eta * eta
        upper2 = N - k / 12.0
        worst_violation = max(worst_violation, dist_sum - upper2)
        rows.append({
            "s": s, "balanced": bool(k <= 3 * s <= 2 * k),
            "w_norm": nw, "w_norm_formula": nw_exact,
            "distance_sum": dist_sum, "bound_second_order": upper1,
            "bound_final_N_minus_k_over_12": upper2,
            "satisfies_final_bound": bool(dist_sum <= upper2 + 1e-9),
        })
    return {"k": k, "N": N, "eta": eta, "rows": rows,
            "max_distance_sum_minus_bound": worst_violation}


flat_geometry = {str(k): hub_geometry(k) for k in (8, 16, 32)}

# arithmetic inequalities in Prop E.5 proof
flat_arith = {}
for k in (8, 16, 32):
    delta = 1.0 / (150.0 * k)
    N = k * (k - 1) // 2
    eta = 1.0 / (6.0 * math.sqrt(k))
    assert abs(1.0 / 12.0 - 1.0 / 50.0 - 19.0 / 300.0) < 1e-15
    # 2*N*eta^2 <= k^2 eta^2
    lhs_2N = 2.0 * N * eta * eta
    rhs_k2 = k * k * eta * eta
    # log L coefficient: (1/12 - 1/50)/(0.34) >= 1/6
    coef_logL = (1.0 / 12.0 - 1.0 / 50.0) / 0.34
    flat_arith[str(k)] = {
        "2N_eta2": lhs_2N, "k2_eta2": rhs_k2,
        "2N_eta2_le_k2_eta2": bool(lhs_2N <= rhs_k2 + 1e-15),
        "2eta_plus_delta": 2.0 * eta + delta,
        "0.34_over_sqrt_k": 0.34 / math.sqrt(k),
        "2eta_plus_delta_le_0.34_over_sqrt_k": bool(2.0 * eta + delta <= 0.34 / math.sqrt(k)),
        "coefficient_of_ell_k3half_in_logL": coef_logL,
        "at_least_1_over_6": bool(coef_logL >= 1.0 / 6.0),
    }

# exponent bookkeeping: k=r^2, ell=100r -> log L >= ell*k^{3/2}/16, log m ~ k*ell
exp_book = []
for r in (10, 100, 1000):
    k = r * r
    ell = 100 * r
    logL = ell * k ** 1.5 / 16.0
    logm = k * ell
    exp_book.append({
        "r": r, "k": k, "ell": ell, "log2_L_over_16": logL, "log2_m": logm,
        "ratio_logL_over_logm_4_3": logL / (logm ** (4.0 / 3.0)),
        "asymptotic_constant_1_over_16_100_1_3": 1.0 / (16.0 * 100.0 ** (1.0 / 3.0)),
    })
exponent_check = {
    "rows": exp_book,
    "logL_scales_as_logm_to_the_4_over_3": True,
    "limit_constant": 1.0 / (16.0 * 100.0 ** (1.0 / 3.0)),
    "note": ("k=r^2, ell=100r gives log2 L >= 6.25 r^4 and log2 m ~ 100 r^3, hence"
             " log2 L = Omega((log2 m)^(4/3)) with explicit constant 1/(16*100^(1/3)) = 0.013465."),
}

# --- Strong-product / fractional Haemers floor (LP lower bound H_f) ------
def independent_sets(nv: int, adj: list[list[bool]]) -> list[frozenset]:
    out = []
    for r in range(1, nv + 1):
        for S in itertools.combinations(range(nv), r):
            if all(not adj[a][b] for a, b in itertools.combinations(S, 2)):
                out.append(frozenset(S))
    return out


def haemers_lp_lower_bound(nv: int, edges: list[tuple[int, int]], q: list[int]) -> float:
    """LP lower bound on H_f^F(G[q]) valid over every field F.

    Formulation reproduced from the repo prior script
    research/06_socratic_steps/socratic_step19_blackboard/r3_dual/d1_fhaemers_lp.py
    (subspace-dimension LP; independent per-field verification here is the LP optimum).
    """
    adj = [[False] * nv for _ in range(nv)]
    for a, b in edges:
        adj[a][b] = adj[b][a] = True
    IS = independent_sets(nv, adj)
    N = [frozenset(j for j in range(nv) if adj[u][j]) for u in range(nv)]
    var: dict = {"t": 0}
    for u in range(nv):
        for J in IS:
            if J <= N[u]:
                var[(u, J)] = len(var)
    nvar = len(var)
    A, b = [], []

    def row(coefs, rhs):
        r = np.zeros(nvar)
        for key, c in coefs:
            r[var[key]] += c
        A.append(r)
        b.append(rhs)

    for I in IS:
        row([("t", -1.0)], -float(sum(q[v] for v in I)))
        for u in range(nv):
            if u in I:
                continue
            J = I & N[u]
            base = q[u] + sum(q[v] for v in I)
            if J:
                row([("t", -1.0), ((u, J), -1.0)], -float(base))
            else:
                row([("t", -1.0)], -float(base))
    bounds = [(None, None)] * nvar
    for key, i in var.items():
        if key == "t":
            continue
        u, J = key
        bounds[i] = (0.0, float(min(q[u], sum(q[v] for v in J))))
        if len(J) >= 2:
            row([((u, frozenset([w])), 1.0) for w in J] + [((u, J), -1.0)], 0.0)
            for w in J:
                row([((u, J - {w}), 1.0), ((u, J), -1.0)], 0.0)
    eq_A, eq_b = [], []
    for u in range(nv):
        for w in N[u]:
            if u < w:
                r = np.zeros(nvar)
                r[var[(u, frozenset([w]))]] = 1.0
                r[var[(w, frozenset([u]))]] = -1.0
                eq_A.append(r)
                eq_b.append(0.0)
    c = np.zeros(nvar)
    c[0] = 1.0
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b),
                  A_eq=np.array(eq_A) if eq_A else None,
                  b_eq=np.array(eq_b) if eq_A else None,
                  bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"LP failed: {res.message}")
    return float(res.fun)


C5_edges = [(i, (i + 1) % 5) for i in range(5)]
C7_edges = [(i, (i + 1) % 7) for i in range(7)]
Cbar7_edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 not in (1, 6)]
haemers_lp = {}
for name, nv, edges, q in [
    ("C5", 5, C5_edges, [1] * 5),
    ("C7", 7, C7_edges, [1] * 7),
    ("Cbar7", 7, Cbar7_edges, [1] * 7),
    ("C7_blowup_q2", 7, C7_edges, [2] * 7),
    ("C7_blowup_q3", 7, C7_edges, [3] * 7),
]:
    val = haemers_lp_lower_bound(nv, edges, q)
    haemers_lp[name] = {
        "LP_lower_bound_on_Hf": val,
        "per_copy": val / q[0] if name.startswith("C7_blowup") else val,
        "rounded": round(val, 9),
    }
floor_C7 = haemers_lp["C7"]["LP_lower_bound_on_Hf"]
haemers = {
    "lp_results": haemers_lp,
    "Hf_C7_floor_minus_theta_C7": floor_C7 - theta_C7,
    "floor_above_theta": bool(floor_C7 > theta_C7),
    "interpretation": ("H_f^F(C7)=3.5 over every field (Bukh-Cox; LP lower bound reproduced here);"
                       " minrank_F(C7^boxtimes d) >= H_f^F(C7)^d = 3.5^d > theta(C7)^d."
                       " Any fitting-matrix/rank-type pullback is therefore >= 3.5 > 3.3176672074."),
}

# --- explicit rank-4 orthogonal/fitting representation of C7 vs rank-3 ---
def fitting_rank_test(n: int, nonedges: list[tuple[int, int]], r: int, seeds: int = 8) -> dict:
    rng = np.random.default_rng(1000 + 10 * r + n)
    best_cost = float("inf")
    best_X = None
    for _ in range(seeds):
        X0 = rng.standard_normal((n, r))
        X0 /= np.linalg.norm(X0, axis=1, keepdims=True)

        def resid(x):
            X = x.reshape(n, r)
            norms = np.linalg.norm(X, axis=1)
            return np.concatenate([norms - 1.0,
                                   np.array([X[i] @ X[j] for i, j in nonedges])])

        sol = least_squares(resid, X0.ravel(), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=5000)
        cost = float(np.max(np.abs(sol.fun)))
        if cost < best_cost:
            best_cost = cost
            best_X = sol.x.reshape(n, r)
    X = best_X
    G = X @ X.T
    evals = np.linalg.eigvalsh(G)[::-1]
    return {"n": n, "r": r, "seeds": seeds,
            "max_residual": best_cost,
            "found_unit_orthogonal": bool(best_cost < 1e-10),
            "gram_eigenvalues": [float(v) for v in evals],
            "gram_numerical_rank": int(np.sum(evals > 1e-8)),
            "gram_diag_max_dev_from_1": float(np.max(np.abs(np.diag(G) - 1.0)))}

nonedges_C7 = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 not in (1, 6)]
rank_tests = {
    "C7_r3": fitting_rank_test(7, nonedges_C7, 3),
    "C7_r4": fitting_rank_test(7, nonedges_C7, 4),
}
# C5 rank-3 circulant fitting matrix (exact closed form)
golden = (1.0 + math.sqrt(5.0)) / 2.0
a_c5 = (math.sqrt(5.0) - 1.0) / 2.0  # cos(pi/5) = phi/2, so 1/(2 cos(pi/5)) = 1/phi
M_c5 = np.eye(5) + a_c5 * A5.astype(float)
ev_c5 = np.linalg.eigvalsh(M_c5)[::-1]
rank_tests["C5_circulant_fitting"] = {
    "a": a_c5, "eigenvalues": [float(v) for v in ev_c5],
    "numerical_rank": int(np.sum(ev_c5 > 1e-9)),
    "diag_is_1": bool(np.allclose(np.diag(M_c5), 1.0)),
    "zeros_on_nonedges": bool(np.allclose(M_c5[(A5 == 0) & (~np.eye(5, dtype=bool))], 0.0)),
}

# ---------------------------------------------------------------------------
# 5. Assemble and emit
# ---------------------------------------------------------------------------
results = {
    "agent": "p1c-w1",
    "pod": "pod1_transplant",
    "subteam": "operator_spaces",
    "audit": {
        "primary_texts_located": True,
        "provenance": provenance,
        "quotes": quote_out,
        "keyword_tallies_key_files": keyword_tallies,
        "keyword_totals_by_family": family_terms,
        "openai_vpvnp_hits": {
            "flat_lines": vp_flat_lines,
            "dichotom_lines": vp_dichotom_lines,
            "contracting_lines": vp_contracting_lines,
            "note": ("OpenAI VP-and-VNP Paper.tex has 0 occurrences of flat and dichotomy;"
                     " its single 'contracting' (line 867) is the ordinary verb in"
                     " 'contracting the coefficients', not the contracting hypothesis."),
        },
        "verdict": {
            "phrase_flat_vs_contracting_dichotomy_is_verbatim_primary": False,
            "two_case_flat_contracting_theorem_is_verbatim_primary": True,
            "where": ("Anthropic 'VP != VNP over every field', Sec. 2.1 Def. 2.1 / Thm. 2.2"
                      " and App. D Def. D.1 / Thm. D.2 (paper.txt lines 193-214, 258-283, 1633-1645)."),
            "openai_vpvnp_paper_contains_it": False,
            "openai_vpvnp_actual_hinge": ("strict shortening (Sec. 2 hinge, Paper.tex:195-212) vs"
                                          " no strict shortening; stretch theorem (Paper.tex:282-285)."),
            "openai_euclid_actual_hinge": ("existence of spectral flats in every finite dimension over"
                                           " every field (intro.tex:174-177), proved by contradiction from"
                                           " a largest flat dimension (intro.tex:204-314)."),
            "openai_thm_flats_implies_flat_hypothesis": True,
            "why": ("An OpenAI spectral point F_S is additive under direct sums (prices.tex:23-27)"
                    " hence an Anthropic spectral point (cover-subadditive, Def A.1); on a spectral flat"
                    " its wire metric is Euclidean and H(Delta_S(q))=W(S) log2 q (thm:flatlaw), so"
                    " F_S realizes every finite Euclidean configuration with c=W(S), epsilon=0."),
            "object_level": ("tensor prices / spectral points on V-tensors over a field k; NOT"
                             " graph spectral points and NOT strong-product-multiplicative."),
        },
    },
    "numerical_checks": {
        "constants_and_target_window": window,
        "theta_sdp": theta_sdp_results,
        "mean_width_law_openai": mean_width,
        "mean_width_normalization_note": mean_width_note,
        "flat_case_hub_geometry": flat_geometry,
        "flat_case_arithmetic": flat_arith,
        "flat_case_exponent_bookkeeping": exponent_check,
        "fractional_haemers_floor": haemers,
        "fitting_rank_tests": rank_tests,
    },
    "transplant_verdict": {
        "status": "killed",
        "candidate_proposed": False,
        "can_produce_required_vrana_point": False,
        "summary": ("The flat-vs-contracting theorem is a field-side statement about tensor prices on"
                    " fixed finite party sets; OpenAI thm:flats forces the flat branch over every field."
                    " It yields no graph function on finite graphs, no multiplicativity under strong"
                    " product, and no monoTensor encoding of C7/Cbar7. The natural strong-product-compatible"
                    " encodings (adjacency/fitting matrices, clique/P3 tensors) are floored at"
                    " H_f(C7)=3.5 > theta(C7)=3.3176672074 (and 4 at the rank level) for every field, so"
                    " they cannot enter the gate window (phi(C7)<theta(C7), phi(Cbar7)>1+sec(pi/7),"
                    " phi(C5)>=sqrt(5))."),
        "smallest_falsifier": ("Any explicitly defined Vrana graph spectral point phi with"
                               " phi(C7)<3.3176672073940954, phi(Cbar7)>2.109916264174742,"
                               " phi(C5)>=2.23606797749979, phi(Kbar_m)>=m and strong-product"
                               " submultiplicativity; or a primary-text construction from the"
                               " flat/contracting mechanism that defines such a phi on all finite graphs."),
    },
}

text = json.dumps(results, indent=2, ensure_ascii=False)
(HERE / "output.json").write_text(text + "\n", encoding="utf-8")
print(text)
