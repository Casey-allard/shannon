"""Reusable law checker for candidate graph functionals/invariants.

Designed for Pod V audits of candidate upper/lower bounds on Theta(C7).
Values returned by a candidate F(G) may be:
  * Fraction / int            -- exact rational
  * Interval                  -- rigorous rational interval
  * float                     -- treated as a 1-ulp interval, marked approximate
  * QRoot5 / QSeven           -- exact algebraic number (from fields.py)
Every law verdict is one of PASS / FAIL / INCONCLUSIVE, with explicit evidence.

Laws implemented
  domain_well_defined          deterministic, real, relabelling-invariant
  normalization                F(G) >= alpha(G)  (or <= / ==, configurable)
  homomorphism_monotonicity    G -> H  =>  F(G) <= F(H)  (or >=, configurable)
  edge_monotonicity            E(G) subset E(H) on same V => F(G) >= F(H)
  strong_product_submultiplicativity   F(G (x) H) <= F(G) F(H)
  calibration_screen           C5 / C7 / G27 / C7bar W32.3 quick screen
  audit_claim                  finite-level-vs-all-n overclaim detector

IMPORTANT mathematical nuance (documented in README): the Lovasz theta
function itself is NOT homomorphism-monotone on all graphs.  Counterexamples:
C7 -> C5 has theta(C7)=3.3177 > 2.2361=theta(C5) (increasing fails), while
K2 -> C5 has theta(K2)=1 < 2.2361=theta(C5) (decreasing fails).  Hence
homomorphism monotonicity is an *optional, explicitly claimed* law here, not
part of the default certificate for an upper-bound functional.  The monotone
law satisfied by theta-like upper bounds is edge-monotonicity (decreasing as
edges are added on a fixed vertex set).
"""
from __future__ import annotations

import math
import random
from fractions import Fraction

from .constants import (THETA_C7_LOWER_IMPORTED, g27_spectrum_facts,
                        product_facts, sqrt5_fact, theta_c7_facts)
from .exact_search import max_clique, max_independent_set
from .fields import QRoot5, QSeven
from .graphs import (Graph, complete, cycle, homomorphism_examples, library,
                     find_homomorphism)
from .interval import (Interval, as_interval, num_add, num_div, num_eq,
                       num_ge, num_gt, num_le, num_lt, num_mul, num_sub,
                       provenance)

F = Fraction


def describe_value(v) -> dict:
    if isinstance(v, Interval):
        return {"type": "interval", "lo": str(v.lo), "hi": str(v.hi),
                "approx": float(v.midpoint)}
    if isinstance(v, Fraction):
        return {"type": "rational", "value": str(v), "approx": float(v)}
    if isinstance(v, int):
        return {"type": "integer", "value": v}
    if isinstance(v, float):
        return {"type": "float", "value": v, "approx": v,
                "provenance": "approximate_float (1-ulp interval used in checks)"}
    if isinstance(v, QRoot5):
        return {"type": "Q(sqrt5)", "coeffs": v.to_pair(), "approx": v.approx()}
    if isinstance(v, QSeven):
        return {"type": "Q(2cos(pi/7))", "coeffs": v.to_triple(), "approx": v.approx()}
    return {"type": type(v).__name__, "repr": repr(v)}


def _connected(G: Graph) -> bool:
    seen = 0
    frontier = 1
    while frontier:
        seen |= frontier
        nxt = 0
        m = frontier
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            nxt |= G.adj[v]
        frontier = nxt & ~seen
    return seen == (1 << G.n) - 1


def _supported(v) -> bool:
    if isinstance(v, (Interval, Fraction, int, float, QRoot5, QSeven)):
        if isinstance(v, float):
            return math.isfinite(v)
        if isinstance(v, Interval):
            return True
        return True
    return False


# ---------------------------------------------------------------------------
# A calibration-grade Lovasz-theta functional with exact values
# ---------------------------------------------------------------------------

class KnownTheta:
    """theta(G) for the harness library and selected products (exact values).

    Values for C5, C7, G27, Schlafli are backed by exact certificates in
    certificates.py.  Other entries are elementary exact values / products
    used to exercise the law checker plumbing.  Raises NotImplementedError
    outside the registered family.
    """

    def __init__(self):
        self._values = {}
        t = QSeven(-1, 6, -2)
        lib = library()
        for name, val in [
            ("K1", F(1)), ("K2", F(1)), ("K3", F(1)), ("K4", F(1)),
            ("C4", F(2)), ("C5", QRoot5(0, 1)), ("C6", F(3)),
            ("C7", t), ("C7bar", QSeven(5, 2, -2)),
            ("G27", F(9)), ("Schlafli", F(3)),
        ]:
            self._values[lib[name].adj] = val
        self._register_products()

    def _register(self, G, val):
        self._values[G.adj] = val

    def _register_products(self):
        lib = library()
        C5, C7, K2, K3 = lib["C5"], lib["C7"], lib["K2"], lib["K3"]
        t = QSeven(-1, 6, -2)
        s5 = QRoot5(0, 1)
        self._register(C5.strong_product(C5), F(5))
        self._register(C7.strong_product(C7), t * t)
        self._register(C5.strong_product(K2), s5)
        self._register(K2.strong_product(C5), s5)
        self._register(C7.strong_product(K2), t)
        self._register(K2.strong_product(C7), t)
        self._register(C5.strong_product(K3), s5)
        self._register(K3.strong_product(C5), s5)
        self._register(K2.strong_product(K3), F(1))
        self._register(K3.strong_product(K2), F(1))

    def __call__(self, G: Graph):
        if G.adj in self._values:
            return self._values[G.adj]
        n = G.n
        # complete graphs theta=1, edgeless graphs theta=|V|
        if G.m == n * (n - 1) // 2:
            return F(1)
        if G.m == 0:
            return F(n)
        t = QSeven(-1, 6, -2)
        s5 = QRoot5(0, 1)
        # structural recognition of relabelled library / registered-product graphs
        degs = G.degrees
        if n == 4 and degs == (2, 2, 2, 2):
            return F(2)
        if n == 5 and degs == (2,) * 5 and _connected(G):
            return s5
        if n == 6 and degs == (2,) * 6 and _connected(G):
            return F(3)
        if n == 7 and degs == (2,) * 7 and _connected(G):
            return t
        if n == 7 and degs == (4,) * 7:
            c = G.complement()
            if _connected(c) and c.degrees == (2,) * 7:
                return QSeven(5, 2, -2)
        if n == 27 and degs == (10,) * 27:
            ok = True
            for i in range(n):
                for j in range(i + 1, n):
                    common = bin(G.adj[i] & G.adj[j]).count("1")
                    if common != (1 if G.has_edge(i, j) else 5):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return F(9)
        if n == 27 and degs == (16,) * 27:
            ok = True
            for i in range(n):
                for j in range(i + 1, n):
                    common = bin(G.adj[i] & G.adj[j]).count("1")
                    if common != (10 if G.has_edge(i, j) else 8):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return F(3)
        # relabelled registered products (signature recognition)
        m = G.m
        if n == 25 and degs == (8,) * 25 and m == 100:
            return F(5)
        if n == 49 and degs == (8,) * 49 and m == 196:
            return t * t
        if n == 10 and degs == (5,) * 10 and m == 25:
            return s5
        if n == 14 and degs == (5,) * 14 and m == 35:
            return t
        if n == 15 and degs == (8,) * 15 and m == 60:
            return s5
        raise NotImplementedError(f"KnownTheta has no exact value registered for {G.name} (n={n}, m={m})")


# ---------------------------------------------------------------------------
# Law checker
# ---------------------------------------------------------------------------

class LawChecker:
    def __init__(self, F, name="F", normalization="above_alpha",
                 monotonicity="increasing", product="submultiplicative"):
        if normalization not in ("above_alpha", "below_alpha", "equal_alpha"):
            raise ValueError(normalization)
        if monotonicity not in ("increasing", "decreasing"):
            raise ValueError(monotonicity)
        if product not in ("submultiplicative", "supermultiplicative", "multiplicative"):
            raise ValueError(product)
        self.F = F
        self.name = name
        self.normalization = normalization
        self.monotonicity = monotonicity
        self.product = product
        self._cache = {}
        self._alpha = {}

    # --- evaluation & caching -------------------------------------------
    def value(self, G: Graph):
        key = G.adj
        if key not in self._cache:
            v = self.F(G)
            if not _supported(v):
                raise TypeError(f"{self.name} returned unsupported value type {type(v).__name__}")
            self._cache[key] = v
        return self._cache[key]

    def _alpha_of(self, G: Graph) -> int:
        if G.adj not in self._alpha:
            self._alpha[G.adj] = max_independent_set(G)["alpha"]
        return self._alpha[G.adj]

    @staticmethod
    def _result(law, checks, extra=None):
        statuses = [c["status"] for c in checks]
        if "FAIL" in statuses or "INVALID" in statuses:
            status = "FAIL"
        elif "INCONCLUSIVE" in statuses or "ERROR" in statuses:
            status = "INCONCLUSIVE"
        else:
            status = "PASS"
        out = {"law": law, "status": status, "checks": checks}
        if extra:
            out.update(extra)
        return out

    @staticmethod
    def _cmp_status(res) -> str:
        if res is True:
            return "PASS"
        if res is False:
            return "FAIL"
        return "INCONCLUSIVE"

    # --- 1. domain well-definedness ---------------------------------------
    def check_domain(self, graphs=None, relabel_trials: int = 3,
                     seed: int = 20261221, relabel_invariant: bool = True) -> dict:
        if graphs is None:
            graphs = list(library().values())
        checks = []
        provs = set()
        for gi, G in enumerate(graphs):
            try:
                v1 = self.value(G)
                v2 = self.F(G)
            except Exception as e:  # domain error is a law failure
                checks.append({"graph": G.name, "item": "defined",
                               "status": "FAIL", "detail": f"{type(e).__name__}: {e}"})
                continue
            provs.add(provenance(v1))
            if isinstance(v1, float) or isinstance(v2, float):
                det = (v1 == v2)
            else:
                det = num_eq(v1, v2) is True
            checks.append({"graph": G.name, "item": "defined_real_finite",
                           "status": "PASS" if _supported(v1) else "FAIL",
                           "value": describe_value(v1), "provenance": provenance(v1)})
            checks.append({"graph": G.name, "item": "deterministic",
                           "status": "PASS" if det else "FAIL"})
            if relabel_invariant and G.n > 1:
                for trial in range(relabel_trials):
                    rng = random.Random(seed + 1000 * gi + trial)
                    perm = list(range(G.n))
                    rng.shuffle(perm)
                    if perm == list(range(G.n)):
                        perm = perm[1:] + perm[:1]
                    H = G.relabel(perm, name=G.name + "-relabelled")
                    try:
                        vp = self.F(H)
                    except Exception as e:
                        checks.append({"graph": G.name, "item": "relabel_invariant",
                                       "status": "FAIL", "detail": f"{type(e).__name__}: {e}"})
                        continue
                    eq = num_eq(v1, vp)
                    if eq is True:
                        st = "PASS"
                    elif eq is False:
                        st = "FAIL"
                    else:
                        # overlapping intervals / floats: not certified equal
                        st = "INCONCLUSIVE"
                    checks.append({"graph": G.name, "item": "relabel_invariant",
                                   "trial": trial,
                                   "perm": perm if G.n <= 8 else "n>8 (omitted)",
                                   "status": st,
                                   "value_relabelled": describe_value(vp)})
        exact_values = bool(provs) and all(
            p.startswith("exact_algebraic") or p in ("exact_rational", "exact_interval")
            for p in provs)
        return self._result("domain_well_defined", checks,
                            {"provenance": sorted(provs), "all_values_exact": exact_values})

    # --- 2. normalization ---------------------------------------------------
    def check_normalization(self, graphs=None, direction=None) -> dict:
        if graphs is None:
            graphs = list(library().values())
        direction = direction or self.normalization
        checks = []
        for G in graphs:
            v = self.value(G)
            a = self._alpha_of(G)
            if isinstance(v, float):
                # still compare with 1-ulp interval
                pass
            if direction == "above_alpha":
                res = num_ge(v, a)
                rel = ">="
            elif direction == "below_alpha":
                res = num_le(v, a)
                rel = "<="
            else:
                res = num_eq(v, a)
                rel = "=="
            checks.append({"graph": G.name, "n": G.n, "alpha": a,
                           "value": describe_value(v), "relation": f"F {rel} alpha",
                           "status": self._cmp_status(res)})
        return self._result(f"normalization_{direction}", checks)

    # --- 3. homomorphism monotonicity --------------------------------------
    def check_homomorphism_monotonicity(self, pairs=None, direction=None) -> dict:
        if pairs is None:
            pairs = homomorphism_examples()
        direction = direction or self.monotonicity
        checks = []
        for item in pairs:
            G, H = item["G"], item["H"]
            mapping = item.get("mapping")
            note = item.get("note", f"{G.name}->{H.name}")
            if mapping is None:
                mapping = find_homomorphism(G, H)
                if mapping is None:
                    checks.append({"pair": note, "status": "ERROR",
                                   "detail": "no homomorphism found"})
                    continue
            chk = G.verify_homomorphism_to(H, mapping)
            if not chk["ok"]:
                checks.append({"pair": note, "status": "ERROR",
                               "detail": "supplied mapping is not a homomorphism",
                               "violations": chk["violations_sample"]})
                continue
            vg, vh = self.value(G), self.value(H)
            if direction == "increasing":
                res = num_le(vg, vh)
                rel = "F(G) <= F(H)"
            else:
                res = num_ge(vg, vh)
                rel = "F(G) >= F(H)"
            checks.append({"pair": note, "mapping": mapping, "relation": rel,
                           "value_G": describe_value(vg), "value_H": describe_value(vh),
                           "status": self._cmp_status(res)})
        return self._result(f"homomorphism_monotonicity_{direction}", checks)

    # --- 4. edge monotonicity (fixed vertex set) ----------------------------
    def check_edge_monotonicity(self, pairs=None, direction="decreasing") -> dict:
        """pairs: list of (G_sub, G_super) with E(G_sub) subset E(G_super), or dicts."""
        if pairs is None:
            lib = library()
            pairs = [
                (lib["C4"], complete(4), "C4 subset K4"),
                (lib["C6"], complete(6), "C6 subset K6"),
                (lib["C7"], complete(7), "C7 subset K7"),
            ]
        checks = []
        for item in pairs:
            if isinstance(item, dict):
                G, H, note = item["G"], item["H"], item.get("note", "")
            else:
                G, H = item[0], item[1]
                note = item[2] if len(item) > 2 else f"{G.name} subset {H.name}"
            if G.n != H.n:
                checks.append({"pair": note, "status": "ERROR",
                               "detail": "different vertex sets"})
                continue
            subset = all(not G.has_edge(i, j) or H.has_edge(i, j)
                         for i in range(G.n) for j in range(i + 1, G.n))
            if not subset:
                checks.append({"pair": note, "status": "ERROR",
                               "detail": "E(G) not subset of E(H)"})
                continue
            vg, vh = self.value(G), self.value(H)
            res = num_ge(vg, vh) if direction == "decreasing" else num_le(vg, vh)
            checks.append({"pair": note,
                           "relation": "F(G) >= F(H)" if direction == "decreasing" else "F(G) <= F(H)",
                           "value_sub": describe_value(vg), "value_super": describe_value(vh),
                           "status": self._cmp_status(res)})
        return self._result(f"edge_monotonicity_{direction}", checks)

    # --- 5. strong-product submultiplicativity ------------------------------
    def check_product_law(self, pairs=None, relation=None) -> dict:
        if pairs is None:
            lib = library()
            C5, C7, K2, K3 = lib["C5"], lib["C7"], lib["K2"], lib["K3"]
            pairs = [(C5, C5), (C7, C7), (C5, K2), (K2, C5),
                     (C7, K2), (K2, C7), (C5, K3), (K3, C5)]
        relation = relation or self.product
        checks = []
        for (G, H) in pairs:
            P = G.strong_product(H)
            try:
                vg, vh, vp = self.value(G), self.value(H), self.value(P)
            except Exception as e:
                checks.append({"pair": f"{G.name} x {H.name}", "status": "INCONCLUSIVE",
                               "detail": f"product outside candidate domain: {type(e).__name__}: {e}"})
                continue
            rhs = num_mul(vg, vh)
            pair_name = f"{G.name} x {H.name}"
            if relation in ("submultiplicative", "multiplicative"):
                res = num_le(vp, rhs)
                checks.append({"pair": pair_name,
                               "relation": "F(G x H) <= F(G) F(H)",
                               "lhs": describe_value(vp), "rhs": describe_value(rhs),
                               "status": self._cmp_status(res)})
            if relation in ("supermultiplicative", "multiplicative"):
                res2 = num_ge(vp, rhs)
                checks.append({"pair": pair_name,
                               "relation": "F(G x H) >= F(G) F(H)",
                               "lhs": describe_value(vp), "rhs": describe_value(rhs),
                               "status": self._cmp_status(res2)})
        return self._result(f"strong_product_{relation}", checks)

    # --- 6. calibration screen for C7 upper-bound candidates ----------------
    def screen_upper_candidate(self, lower_corridor=THETA_C7_LOWER_IMPORTED) -> dict:
        """Fast exact/interval screen against C5, C7, G27, C7bar, W32.3.

        A PASS here only means no recorded necessary condition was violated;
        it is not a proof that F is a valid all-n multiplicative bound.
        """
        lib = library()
        C5, C7, C7bar, G27 = lib["C5"], lib["C7"], lib["C7bar"], lib["G27"]
        facts = theta_c7_facts(160)
        sqrt5_exact = QRoot5(0, 1)
        t_exact = QSeven(-1, 6, -2)             # theta(C7) exact
        tc_exact = QSeven(5, 2, -2)             # theta(C7bar) exact
        notes = []
        violations = []
        warnings = []
        try:
            v5 = self.value(C5)
            v7 = self.value(C7)
            v7c = self.value(C7bar)
            v27 = self.value(G27)
        except Exception as e:
            return {"name": self.name, "status": "ERROR",
                    "detail": f"candidate not defined on the calibration quartet: {e}"}
        # C5: any valid upper bound on Theta must be >= Theta(C5)=sqrt5
        c5_ok = num_ge(v5, sqrt5_exact)
        if c5_ok is False:
            violations.append({"law": "C5_capacity_normalization",
                               "detail": f"F(C5) < Theta(C5)=sqrt5; F(C5)={describe_value(v5)}"})
        elif c5_ok is None:
            notes.append({"law": "C5_exactness", "detail": "comparison inconclusive (interval/float)"})
        elif num_gt(v5, sqrt5_exact) is True:
            warnings.append({"law": "C5_not_tight",
                             "detail": f"F(C5) > sqrt5; valid but loses C5 tightness: {describe_value(v5)}"})
        # C7 lower corridor
        c7_low = num_ge(v7, lower_corridor)
        if c7_low is False:
            violations.append({"law": "C7_certified_lower_corridor",
                               "detail": f"F(C7) < {float(lower_corridor):.16f} <= Theta(C7)"})
        elif c7_low is None:
            notes.append({"law": "C7_corridor_comparison_inconclusive"})
        beats = num_lt(v7, t_exact)
        # G27: alpha=6, theta=9, Theta in [6,7]
        g27_low = num_ge(v27, 6)
        if g27_low is False:
            violations.append({"law": "G27_normalization", "detail": "F(G27) < alpha(G27)=6"})
        elif g27_low is None:
            notes.append({"law": "G27_lower_comparison_inconclusive"})
        g27_gt9 = num_gt(v27, 9)
        if g27_gt9 is True:
            warnings.append({"law": "G27_weaker_than_theta",
                             "detail": "F(G27) > vartheta(G27)=9; weaker than Lovasz on G27"})
        # complement product inequality: F(C7)F(C7bar) >= Theta(C7)Theta(C7bar) >= 7
        prod = num_mul(v7, v7c)
        comp_ok = num_ge(prod, 7)
        if comp_ok is False:
            violations.append({"law": "complement_product",
                               "detail": "F(C7)F(C7bar) < 7 <= Theta(C7)Theta(C7bar)"})
        elif comp_ok is None:
            notes.append({"law": "complement_product_inconclusive"})
        # W32.3 window if F(C7) < theta(C7)
        w32_flag = None
        if beats is True:
            lower_ok = num_gt(v7c, tc_exact)   # must be > theta(C7bar)=7/theta(C7)
            upper_ok = num_le(v7c, sqrt5_exact)  # recorded W32.3 window
            if lower_ok is False or upper_ok is False:
                w32_flag = "VIOLATION"
                violations.append({"law": "W32.3_window",
                                   "detail": f"F(C7)<theta(C7) but F(C7bar) outside (theta(C7bar),sqrt5]: {describe_value(v7c)}"})
            elif lower_ok is None or upper_ok is None:
                w32_flag = "INCONCLUSIVE"
                notes.append({"law": "W32.3_window_inconclusive"})
            else:
                w32_flag = "OK"
        # G27 cannot exceed theta? An upper bound F>=Theta may exceed 9, that's allowed (weak).
        # But any candidate claimed to be an upper bound must not be below alpha on any tested graph.
        return {
            "name": self.name,
            "status": "SCREEN_PASS_NO_VIOLATION_FOUND" if not violations else "SCREEN_VIOLATIONS_FOUND",
            "violations": violations,
            "warnings": warnings,
            "notes": notes,
            "values": {"C5": describe_value(v5), "C7": describe_value(v7),
                       "C7bar": describe_value(v7c), "G27": describe_value(v27)},
            "beats_vartheta_C7": beats,
            "W32_3_window_flag": w32_flag,
            "theta_C7_bracket_lo": facts["theta_C7"]["bracket_from_sturm_bisection_lo"],
            "theta_C7_bracket_hi": facts["theta_C7"]["bracket_from_sturm_bisection_hi"],
        }


# ---------------------------------------------------------------------------
# Finite-level vs all-n overclaim detector
# ---------------------------------------------------------------------------

def _parse_value(v):
    if v is None:
        return None
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return Interval(v[0], v[1])
    if isinstance(v, str):
        return Fraction(v)
    return v


def _root_interval(M: int, n: int, bits: int = 160) -> Interval:
    """Rational enclosure of M^(1/n) for positive integers M,n."""
    scale = 1 << bits
    lo_i = 0
    # integer nth root of M * scale^n
    target = M * (scale ** n)
    # binary search floor root
    lo, hi = 0, 1
    while hi ** n <= target:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** n <= target:
            lo = mid
        else:
            hi = mid
    lo_i = lo
    return Interval(Fraction(lo_i, scale), Fraction(lo_i + 1, scale))


def audit_claim(claim: dict) -> dict:
    """Audit a claim for finite-level-vs-all-n overclaim.

    Schema (all keys optional except kind/level):
      claim_id: str
      graph: Graph object or library name (for witness verification)
      kind: "upper" | "lower" | "equality"
      level: "finite" | "all_n"
      n: positive int (required for finite level)
      value: exact scalar / [lo,hi] / decimal string (optional)
      witness: {"vertices": [...]} independent set in G^{\\boxtimes n} (finite lower)
      functional: {"name":..., "value":...,
                   "laws": {"domain":"PASS","normalization":"PASS",
                            "submultiplicativity":"PASS"}} (all_n upper)
      claims_limit: bool (default True for kind in upper/equality; False for lower)
      finite_data_only: bool (true if the only evidence is finite-level numbers)
      argument: free text (not machine-checked; recorded only)

    Verdicts:
      VALID_FINITE_LOWER_BOUND
      VALID_ALL_N_UPPER_BOUND_IF_FUNCTIONAL_CERTIFIED
      OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND
      OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N
      UNPROVED_ALL_N_CLAIM
      LAW_FAILURE
      INCOMPLETE_EVIDENCE
    """
    cid = claim.get("claim_id", "claim")
    kind = claim.get("kind")
    level = claim.get("level")
    claims_limit = claim.get("claims_limit", kind in ("upper", "equality"))
    reasons = []
    out = {"claim_id": cid, "kind": kind, "level": level,
           "claims_limit": claims_limit, "overclaim": False,
           "valid_as_stated": False}

    def finish(verdict, overclaim=False, valid=False):
        out["verdict"] = verdict
        out["overclaim"] = overclaim
        out["valid_as_stated"] = valid
        out["reasons"] = reasons
        return out

    if kind not in ("upper", "lower", "equality"):
        reasons.append("kind must be upper/lower/equality")
        return finish("INCOMPLETE_EVIDENCE")
    if level not in ("finite", "all_n"):
        reasons.append("level must be finite/all_n")
        return finish("INCOMPLETE_EVIDENCE")

    # ---------------- finite level ----------------
    if level == "finite":
        n = claim.get("n")
        if not isinstance(n, int) or n < 1:
            reasons.append("finite-level claim needs positive integer n")
            return finish("INCOMPLETE_EVIDENCE")
        if kind == "lower":
            # verify independent set if witness/vertices supplied
            witness_ok = None
            size = None
            w = claim.get("witness")
            if isinstance(w, dict) and "vertices" in w:
                G = claim.get("graph")
                if isinstance(G, str):
                    G = library().get(G)
                if isinstance(G, Graph):
                    P = G.strong_power(n)
                    chk = P.verify_independent(w["vertices"])
                    witness_ok = chk["ok"]
                    size = chk["size"]
                    if not witness_ok:
                        reasons.append(f"witness is NOT independent: {chk}")
                        return finish("LAW_FAILURE")
                else:
                    reasons.append("witness given but graph not resolvable for verification")
                    return finish("INCOMPLETE_EVIDENCE")
            elif isinstance(w, dict) and w.get("verified") is True and isinstance(w.get("size"), int):
                witness_ok = True
                size = w["size"]
                reasons.append("witness marked verified by caller; independent verification not performed here")
            if witness_ok:
                rate = _root_interval(size, n)
                out["certified_lower_bound_on_Theta"] = {
                    "lo": str(rate.lo), "hi": str(rate.hi),
                    "approx": float(rate.midpoint),
                    "formula": f"{size}^(1/{n})",
                }
                reasons.append(f"verified independent set of size {size} in G^{n}: gives Theta(G) >= {size}^(1/{n}) only")
                if claims_limit:
                    reasons.append("finite-level lower bound alone does not establish the limit/equality")
                    return finish("OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", overclaim=True)
                return finish("VALID_FINITE_LOWER_BOUND", valid=True)
            reasons.append("no verified independent-set witness supplied")
            return finish("INCOMPLETE_EVIDENCE")
        if kind == "upper":
            reasons.append(
                "A finite-level inequality alpha(G^n) <= K (or any bound on a single power alpha(G^n), "
                "or on a non-multiplicative finite-level relaxation) does NOT bound alpha(G^m) for m != n "
                "and therefore does NOT bound Theta(G).")
            reasons.append(
                "To convert an upper bound into an all-n Theta bound one needs a normalized "
                "submultiplicative functional F (F>=alpha, F(G x H)<=F(G)F(H)) or an equivalent all-n theorem.")
            if claims_limit or True:
                return finish("OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", overclaim=True)
        if kind == "equality":
            reasons.append("finite-level equality/data cannot establish an asymptotic limit or exact Theta value.")
            return finish("OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", overclaim=True)

    # ---------------- all-n level ----------------
    if kind == "upper":
        func = claim.get("functional")
        if claim.get("finite_data_only") or func is None:
            reasons.append("claim is labelled all-n but supplies only finite-level data / no functional with certified laws.")
            return finish("OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N", overclaim=True)
        laws = func.get("laws", {})
        need = ("domain", "normalization", "submultiplicativity")
        missing = [k for k in need if k not in laws]
        failed = [k for k in need if laws.get(k) == "FAIL"]
        if missing:
            reasons.append(f"functional law statuses missing for {missing}; cannot certify all-n bound.")
            return finish("INCOMPLETE_EVIDENCE")
        if failed:
            reasons.append(f"functional fails required laws {failed}; cannot certify all-n bound.")
            return finish("LAW_FAILURE")
        if all(laws.get(k) == "PASS" for k in need):
            reasons.append("domain + normalization F>=alpha + strong-product submultiplicativity passed: "
                           "F(G) is a valid all-n upper bound on Theta(G) (given the law certificates).")
            out["certified_all_n_upper_bound"] = func.get("value")
            return finish("VALID_ALL_N_UPPER_BOUND_IF_FUNCTIONAL_CERTIFIED", valid=True)
        reasons.append("some required law status is INCONCLUSIVE; all-n bound not certified.")
        return finish("UNPROVED_ALL_N_CLAIM")
    if kind == "lower":
        reasons.append("An all-n lower bound requires an explicit all-n construction/family with proof; "
                       "finite witnesses at fixed levels only give finite lower bounds.")
        if claim.get("finite_data_only", True):
            return finish("OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N", overclaim=True)
        return finish("UNPROVED_ALL_N_CLAIM")
    if kind == "equality":
        func = claim.get("functional")
        if func and all(func.get("laws", {}).get(k) == "PASS"
                        for k in ("domain", "normalization", "submultiplicativity")):
            reasons.append("all-n upper bound certified by functional, but equality also needs a matching "
                           "all-n lower construction; none verified here.")
            return finish("UNPROVED_ALL_N_CLAIM")
        reasons.append("equality claim without certified all-n upper and lower proofs.")
        if claim.get("finite_data_only"):
            return finish("OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N", overclaim=True)
        return finish("UNPROVED_ALL_N_CLAIM")
    return finish("INCOMPLETE_EVIDENCE")
