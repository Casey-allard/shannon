"""Exact Lovasz-theta certificates for C5, C7, G27 and the Schlafli graph.

For each graph G we produce, in an exact ordered field:
  * primal X: symmetric PSD, trace 1, X_ij = 0 on edges -> theta(G) >= <J,X>.
  * dual  Y: symmetric PSD with Y = t I + (edge-supported) - J -> theta(G) <= t.
  * orthonormal representation Gram matrix G_ij = u_i . u_j with unit vectors,
    zeros on non-edges, PSD, and handle c = sum_i alpha_i u_i giving
    max_j 1/(c.u_j)^2 = t -> theta(G) <= t (Lovasz representation theorem).
All fields:
  Q (rational) for G27 and Schlafli;
  Q(sqrt5) for C5;
  Q(y), y=2cos(pi/7), for C7.
"""
from __future__ import annotations

import json
from fractions import Fraction

from .fields import QRoot5, QSeven, is_psd_ordered
from .graphs import Graph, build_g27, cycle, library
from .polynomial import theta_c7_bracket, sqrt5_bracket, y_bracket
from .interval import Interval

F = Fraction

FIELD_Q = "Q"
FIELD_Q5 = "Q(sqrt5)"
FIELD_Q7 = "Q(2cos(pi/7))"


# ---------------------------------------------------------------------------
# Field helpers / JSON encoding
# ---------------------------------------------------------------------------

def field_one(tag):
    return {FIELD_Q: F(1), FIELD_Q5: QRoot5(1, 0), FIELD_Q7: QSeven(1, 0, 0)}[tag]


def field_zero(tag):
    return {FIELD_Q: F(0), FIELD_Q5: QRoot5(0, 0), FIELD_Q7: QSeven(0, 0, 0)}[tag]


def field_from_rat(tag, r):
    r = F(r)
    return {FIELD_Q: r, FIELD_Q5: QRoot5(r, 0), FIELD_Q7: QSeven(r, 0, 0)}[tag]


def enc_value(x, tag):
    if tag == FIELD_Q:
        return str(F(x))
    if tag == FIELD_Q5:
        return x.to_pair()
    if tag == FIELD_Q7:
        return x.to_triple()
    raise ValueError(tag)


def dec_value(obj, tag):
    if tag == FIELD_Q:
        return F(obj)
    if tag == FIELD_Q5:
        a, b = obj
        return QRoot5(F(a), F(b))
    if tag == FIELD_Q7:
        a, b, c = obj
        return QSeven(F(a), F(b), F(c))
    raise ValueError(tag)


def enc_matrix(M, tag):
    return [[enc_value(x, tag) for x in row] for row in M]


def dec_matrix(obj, tag):
    return [[dec_value(x, tag) for x in row] for row in obj]


def zero_matrix(n, tag):
    z = field_zero(tag)
    return [[z for _ in range(n)] for _ in range(n)]


# ---------------------------------------------------------------------------
# Constructors (closed-form exact certificates)
# ---------------------------------------------------------------------------

def two_cos_2pi_k_over7(k: int) -> QSeven:
    """2 cos(2*pi*k/7) as a polynomial in y = 2cos(pi/7) via P_{2k}(y)."""
    y = QSeven(0, 1, 0)
    n = 2 * k
    if n == 0:
        return QSeven(2)
    a, b = QSeven(2), y
    if n == 1:
        return b
    for _ in range(2, n + 1):
        a, b = b, y * b - a
    return b


def build_theta_C5() -> dict:
    tag = FIELD_Q5
    G = library()["C5"]
    n = G.n
    sqrt5 = QRoot5(0, 1)
    z = QRoot5(F(-1, 10), F(1, 10))           # (sqrt5 - 1)/10
    beta = QRoot5(F(5, 2), F(-1, 2))          # (5 - sqrt5)/2
    # primal X = (1/5) I + z * A(complement)
    X = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                X[i][j] = QRoot5(F(1, 5), 0)
            elif G.has_edge(i, j):
                X[i][j] = QRoot5(0, 0)
            else:
                X[i][j] = z
    Y = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                Y[i][j] = sqrt5 - 1
            elif G.has_edge(i, j):
                Y[i][j] = beta - 1
            else:
                Y[i][j] = QRoot5(-1, 0)
    # orthonormal representation: Gram = I + ((sqrt5-1)/2) A(C5)
    c = QRoot5(F(-1, 2), F(1, 2))
    Gram = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                Gram[i][j] = QRoot5(1, 0)
            elif G.has_edge(i, j):
                Gram[i][j] = c
            else:
                Gram[i][j] = QRoot5(0, 0)
    return {
        "name": "theta_C5",
        "graph": G.to_json(),
        "field": tag,
        "theta_value": enc_value(sqrt5, tag),
        "primal_X": enc_matrix(X, tag),
        "dual_Y": enc_matrix(Y, tag),
        "orthonormal": {"gram": enc_matrix(Gram, tag),
                        "handle_weights": [str(F(1)) for _ in range(n)]},
        "exact_formula": "theta(C5) = sqrt(5) = (5 - sqrt(5))/2 + ... (see derivation)",
        "notes": "X=(1/5)I+((sqrt5-1)/10)*Abar(C5); Y=sqrt5*I+((5-sqrt5)/2)*A(C5)-J; Gram=I+((sqrt5-1)/2)A(C5).",
    }


def build_theta_C7() -> dict:
    tag = FIELD_Q7
    G = library()["C7"]
    n = G.n
    y = QSeven(0, 1, 0)
    t = QSeven(7) * y / (QSeven(2) + y)          # 7y/(2+y)
    # distance matrices on the 7-cycle
    dist = [[min((i - j) % n, (j - i) % n) for j in range(n)] for i in range(n)]
    # solve primal circulant coefficients c2,c3 from active characters k=1,2:
    # 1/7 + c2*2cos(4pi k/7) + c3*2cos(6pi k/7) = 0
    a, b = two_cos_2pi_k_over7(2), two_cos_2pi_k_over7(3)
    e, f = two_cos_2pi_k_over7(4), two_cos_2pi_k_over7(6)
    rhs = QSeven(F(-1, 7))
    det = a * f - b * e
    c2 = (rhs * f - b * rhs) / det
    c3 = (a * rhs - rhs * e) / det
    X = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                X[i][j] = QSeven(F(1, 7))
            elif dist[i][j] == 1:
                X[i][j] = QSeven(0)
            elif dist[i][j] == 2:
                X[i][j] = c2
            else:
                X[i][j] = c3
    beta = QSeven(7) / (QSeven(2) + y)
    Y = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                Y[i][j] = t - 1
            elif G.has_edge(i, j):
                Y[i][j] = beta - 1
            else:
                Y[i][j] = QSeven(-1)
    # orthonormal representation Gram = I + (1/y) A(C7)
    inv_y = QSeven(1) / y
    Gram = zero_matrix(n, tag)
    for i in range(n):
        for j in range(n):
            if i == j:
                Gram[i][j] = QSeven(1)
            elif G.has_edge(i, j):
                Gram[i][j] = inv_y
            else:
                Gram[i][j] = QSeven(0)
    return {
        "name": "theta_C7",
        "graph": G.to_json(),
        "field": tag,
        "theta_value": enc_value(t, tag),
        "primal_X": enc_matrix(X, tag),
        "dual_Y": enc_matrix(Y, tag),
        "orthonormal": {"gram": enc_matrix(Gram, tag),
                        "handle_weights": [str(F(1)) for _ in range(n)]},
        "exact_formula": "theta(C7) = 7y/(2+y), y = 2cos(pi/7) = unique root of y^3-y^2-2y+1 in (1,2)",
        "notes": "X=(1/7)I+c2*A2+c3*A3 (distance-2/3 classes); Y=t*I+(7/(2+y))*A-J; Gram=I+(1/y)A(C7).",
        "primal_circulant_coeffs": {"c2": enc_value(c2, tag), "c3": enc_value(c3, tag)},
    }


def build_theta_G27() -> dict:
    tag = FIELD_Q
    G = build_g27()
    n = G.n
    X = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                X[i][j] = F(1, 27)
            elif G.has_edge(i, j):
                X[i][j] = F(0)
            else:
                X[i][j] = F(1, 54)
    # verify said formula equals (1/54)(I + J - A)
    Y = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                Y[i][j] = F(8)                 # 9 - 1
            elif G.has_edge(i, j):
                Y[i][j] = F(9, 5) - 1          # beta = 9/5
            else:
                Y[i][j] = F(-1)
    Gram = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                Gram[i][j] = F(1)
            elif G.has_edge(i, j):
                Gram[i][j] = F(1, 5)
            else:
                Gram[i][j] = F(0)
    return {
        "name": "theta_G27",
        "graph": G.to_json(),
        "field": tag,
        "theta_value": enc_value(F(9), tag),
        "primal_X": enc_matrix(X, tag),
        "dual_Y": enc_matrix(Y, tag),
        "orthonormal": {"gram": enc_matrix(Gram, tag),
                        "handle_weights": [str(F(1)) for _ in range(n)]},
        "exact_formula": "theta(G27) = 9 exactly (rational SDP optimum)",
        "notes": "G27 = SRG(27,10,1,5) (27-line intersection graph). X=(1/27)I+(1/54)*Abar; Y=9I+(9/5)A-J; Gram=I+(1/5)A.",
    }


def build_theta_Schlafli() -> dict:
    tag = FIELD_Q
    G = build_g27().complement("Schlafli")
    n = G.n
    X = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                X[i][j] = F(1, 27)
            elif G.has_edge(i, j):
                X[i][j] = F(0)
            else:
                X[i][j] = F(1, 135)
    # dual: theta = 3, beta = 27/(16+2)=3/2
    Y = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                Y[i][j] = F(2)
            elif G.has_edge(i, j):
                Y[i][j] = F(3, 2) - 1
            else:
                Y[i][j] = F(-1)
    Gram = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                Gram[i][j] = F(1)
            elif G.has_edge(i, j):
                Gram[i][j] = F(1, 2)
            else:
                Gram[i][j] = F(0)
    return {
        "name": "theta_Schlafli",
        "graph": G.to_json(),
        "field": tag,
        "theta_value": enc_value(F(3), tag),
        "primal_X": enc_matrix(X, tag),
        "dual_Y": enc_matrix(Y, tag),
        "orthonormal": {"gram": enc_matrix(Gram, tag),
                        "handle_weights": [str(F(1)) for _ in range(n)]},
        "exact_formula": "theta(Schlafli) = 3 exactly (rational SDP optimum)",
        "notes": "Schlafli = complement of G27 = SRG(27,16,10,8). X=(1/27)I+(1/135)A(G27); Y=3I+(3/2)A-J; Gram=I+(1/2)A.",
    }


def build_all_certificates() -> dict:
    return {
        "C5": build_theta_C5(),
        "C7": build_theta_C7(),
        "G27": build_theta_G27(),
        "Schlafli": build_theta_Schlafli(),
    }


# ---------------------------------------------------------------------------
# Independent verifiers (take decoded JSON certificate)
# ---------------------------------------------------------------------------

def _psd_report(M, tag):
    z = field_zero(tag)
    res = is_psd_ordered(M, field_zero=z)
    return res


def verify_theta_certificate(cert: dict) -> dict:
    """Re-verify a serialized certificate from scratch (exact arithmetic)."""
    tag = cert["field"]
    gj = cert["graph"]
    adj = tuple(int(x) for x in gj["adj_bitmasks"])
    G = Graph(adj, gj.get("name", "G"))
    n = G.n
    one = field_one(tag)
    zero = field_zero(tag)
    t = dec_value(cert["theta_value"], tag)
    X = dec_matrix(cert["primal_X"], tag)
    Y = dec_matrix(cert["dual_Y"], tag)
    checks = {}

    # ---- primal
    checks["X_symmetric"] = all(X[i][j] == X[j][i] for i in range(n) for j in range(n))
    tr = zero
    for i in range(n):
        tr = tr + X[i][i]
    checks["trace_X_eq_1"] = (tr == one)
    checks["X_zero_on_edges"] = all(X[i][j] == zero for (i, j) in G.edges())
    psd_X = _psd_report(X, tag)
    checks["X_psd"] = psd_X["psd"]
    obj = zero
    for i in range(n):
        for j in range(n):
            obj = obj + X[i][j]
    checks["primal_objective_eq_value"] = (obj == t)
    lower = obj

    # ---- dual
    checks["Y_symmetric"] = all(Y[i][j] == Y[j][i] for i in range(n) for j in range(n))
    diag_ok = all(Y[i][i] == t - one for i in range(n))
    nonedge_ok = all(Y[i][j] == -one for i in range(n) for j in range(n)
                     if i != j and not G.has_edge(i, j))
    checks["Y_eq_tI_plus_edge_support_minus_J"] = diag_ok and nonedge_ok
    psd_Y = _psd_report(Y, tag)
    checks["Y_psd"] = psd_Y["psd"]
    upper_dual = t

    # ---- orthonormal representation
    orth = cert["orthonormal"]
    Gram = dec_matrix(orth["gram"], tag)
    alpha = [F(s) for s in orth["handle_weights"]]
    checks["Gram_symmetric"] = all(Gram[i][j] == Gram[j][i] for i in range(n) for j in range(n))
    checks["Gram_unit_diagonal"] = all(Gram[i][i] == one for i in range(n))
    checks["Gram_orthogonal_on_nonedges"] = all(Gram[i][j] == zero for i in range(n)
                                                for j in range(n) if i != j and not G.has_edge(i, j))
    psd_G = _psd_report(Gram, tag)
    checks["Gram_psd"] = psd_G["psd"]
    # handle c = sum_i alpha_i u_i ; (c.u_j)^2 = (sum_i alpha_i G_ij)^2 / (alpha^T G alpha)
    norm_sq = zero
    for i in range(n):
        for j in range(n):
            norm_sq = norm_sq + field_from_rat(tag, alpha[i] * alpha[j]) * Gram[i][j]
    checks["handle_norm_sq_positive"] = bool(norm_sq > zero)
    bound_orth = None
    row_sq = []
    for j in range(n):
        s = zero
        for i in range(n):
            s = s + field_from_rat(tag, alpha[i]) * Gram[i][j]
        if s == zero:
            checks["handle_nonzero_on_every_vertex"] = False
            row_sq = None
            break
        row_sq.append(s * s)
    if row_sq is not None:
        checks["handle_nonzero_on_every_vertex"] = True
        # bound = max_j norm_sq / (c.u_j)^2
        best = None
        for j in range(n):
            val = norm_sq / row_sq[j]
            if best is None or val > best:
                best = val
        bound_orth = best
        checks["orthonormal_bound_eq_value"] = (bound_orth == t)
    else:
        checks["orthonormal_bound_eq_value"] = False

    ok = all(checks.values())
    return {
        "name": cert["name"],
        "graph": G.name,
        "n": n,
        "field": tag,
        "value": enc_value(t, tag),
        "value_approx": float(t.approx()) if hasattr(t, "approx") else float(t),
        "checks": checks,
        "psd_primal": {"psd": psd_X["psd"], "rank": psd_X.get("rank"), "pivots": len(psd_X.get("pivots", []))},
        "psd_dual": {"psd": psd_Y["psd"], "rank": psd_Y.get("rank")},
        "psd_gram": {"psd": psd_G["psd"], "rank": psd_G.get("rank")},
        "lower_bound": enc_value(lower, tag),
        "upper_bound_dual": enc_value(upper_dual, tag),
        "upper_bound_orthonormal": enc_value(bound_orth, tag) if bound_orth is not None else None,
        "ok": ok,
        "verdict": ("theta(G) = value EXACTLY (primal=dual=orthonormal, all PSD checks exact)"
                    if ok else "CERTIFICATE FAILED"),
    }


def verify_all_certificates(certs: dict) -> dict:
    out = {}
    for key, cert in certs.items():
        out[key] = verify_theta_certificate(cert)
        assert out[key]["ok"], out[key]
    return out


def verify_tensor_product_theta_certificate(cert: dict, expected_value) -> dict:
    """Exact tensor-product orthonormal representation: theta(G x G) <= theta(G)^2.

    Given theta(G) <= t via Gram matrix G and handle c = sum_i alpha_i u_i, the
    tensor representation on G^2 uses Gram K = G x G (Kronecker product) and
    handle c x c.  K is PSD (Kronecker product of PSD matrices); we also check
    PSD exactly here for C5^2 (25x25) and C7^2 (49x49).  The handle bound is
    max_{i,j} norm_sq / (row_{ij})^2 = t^2 exactly.
    """
    tag = cert["field"]
    n = len(cert["graph"]["adj_bitmasks"])
    Gram = dec_matrix(cert["orthonormal"]["gram"], tag)
    alpha = [F(s) for s in cert["orthonormal"]["handle_weights"]]
    zero = field_zero(tag)
    N = n * n
    K = [[zero for _ in range(N)] for _ in range(N)]
    for i in range(n):
        for j in range(n):
            for a in range(n):
                for b in range(n):
                    K[i * n + a][j * n + b] = Gram[i][j] * Gram[a][b]
    psd = is_psd_ordered(K, field_zero=zero)
    # handle weights on tensor vertices: alpha_i * alpha_a
    beta = [alpha[i] * alpha[a] for i in range(n) for a in range(n)]
    norm_sq = zero
    for u in range(N):
        for v in range(N):
            norm_sq = norm_sq + field_from_rat(tag, beta[u] * beta[v]) * K[u][v]
    # row sums r_j = sum_i beta_i K_ij
    best = None
    for j in range(N):
        r = zero
        for i in range(N):
            r = r + field_from_rat(tag, beta[i]) * K[i][j]
        if r == zero:
            raise AssertionError("tensor handle vanishes on a vertex")
        val = norm_sq / (r * r)
        if best is None or val > best:
            best = val
    # coerce expected into the same field
    if tag == FIELD_Q:
        exp = F(expected_value)
    elif tag == FIELD_Q5:
        exp = expected_value if isinstance(expected_value, QRoot5) else QRoot5(F(expected_value))
    else:
        exp = expected_value if isinstance(expected_value, QSeven) else QSeven(F(expected_value))
    ok = psd["psd"] and (best == exp)
    return {
        "field": tag,
        "n_tensor": N,
        "gram_kron_psd": psd["psd"],
        "gram_kron_rank": psd.get("rank"),
        "orthonormal_bound": enc_value(best, tag),
        "expected_theta_squared": enc_value(exp, tag),
        "ok": ok,
    }
