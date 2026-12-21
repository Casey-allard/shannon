#!/usr/bin/env python3
"""Exact reusable engine for the Stage21 / baseR5 heterogeneous C5-catalytic lift.

Background (public sources, all read-only):
  * ShannonC7/TandonDataLower.lean defines seven ``Trie7 5`` sets
    tB5, tS5, tPH5, tPV5, tX05, tXH5, tXV5 (five coordinate words over Z/7Z).
  * ShannonC7/TandonLower.lean defines ``baseR5_P`` and proves
    ``baseR5_w : B=359, N=322, A=19, D=26, O=8, H=8, V=8`` and the
    ``Letter.sep`` separation facts.
  * research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json
    contains the 70-vertex C5 x C7^3 catalyst U.
  * Stage21C1's zero-split fibres are
        F(0)=B=tB5, F(1)=H=tPH5, F(2)=A u N=tXV5 u tX05,
        F(3)=D=tXH5, F(4)=V=tPV5
    (cardinalities [359, 8, 341, 26, 8], total 742; the letter O=tS5 is unused).

The lift rule.  Let U subseteq C5 (strong) C7^k be independent with points
(h, u), h in Z/5Z, u in Z7^k.  Let tau: Z/5Z -> Z/5Z be the complement
isomorphism tau(h) = 2h mod 5 (or tau(h)=3h mod 5; the two isomorphisms
C5 -> complement(C5)).  For every (h,u) in U and every v in F(tau(h))
emit the concatenation (u, v) in Z7^{k+5}.  This is independent because:
  * if two catalyst points have h,h' close in C5 (equal or adjacent), then
    independence of U gives some catalyst coordinate where u,u' differ by
    cyclic distance >= 2;
  * if h,h' are far in C5 (cyclic distance 2), then tau(h),tau(h') are close
    in C5, and independence of the zero-split base embedding
    {(t,v): v in F(t)} subseteq C5 (strong) C7^5 gives a base coordinate where
    v,v' differ by cyclic distance >= 2.
For baseR5 the resulting size with fibre counts c_h = |U_h| is
    W(U) = 359 c_0 + 341 c_1 + 8 c_2 + 8 c_3 + 26 c_4
         = 367*alpha_k + 8*(alpha_k - c_0) - 341 d_01 - 26 d_04 - 8 d_23,
where alpha_k = alpha(C7^k), d_01 = alpha_k-(c0+c1), d_04 = alpha_k-(c0+c4),
d_23 = alpha_k-(c2+c3) (all >= 0 by projection to C7^k of adjacent fiber
unions).

All routines here are exact integer arithmetic; numpy is used only for
vectorised pairwise checks (still integer arithmetic, no floats for claims).
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

# Repository paths.  This file lives at
# research/08_open_exploration/<campaign>/runs/round1/pod3_blowup/agents/<agent>/
THIS_FILE = Path(__file__).resolve()
AGENT_DIR = THIS_FILE.parent
RUN_DIR = AGENT_DIR.parents[1]           # runs/round1/pod3_blowup
ROUND_DIR = AGENT_DIR.parents[2]         # runs/round1
CAMPAIGN_DIR = AGENT_DIR.parents[4]      # campaign root
REPO_ROOT = AGENT_DIR.parents[7]         # repository root

SEED_D8 = CAMPAIGN_DIR / "seeds" / "d8_M12143.txt"
TANDON_DATA_LOWER = REPO_ROOT / "ShannonC7" / "TandonDataLower.lean"
CATALYST_C1_D8 = (
    REPO_ROOT / "research" / "02_discovery_stages" / "stage21" / "cycle1"
    / "witness_wa_c1_c5_c7_d3_pow8_12143.json"
)
CATALYST_C1_D9 = (
    REPO_ROOT / "research" / "02_discovery_stages" / "stage21" / "cycle1"
    / "witness_wa_c1_c5_c7_d4_pow9_39676.json"
)
CATALYST_C2_D9 = (
    REPO_ROOT / "research" / "02_discovery_stages" / "stage21" / "cycle2"
    / "witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json"
)

# Exact certified baseline 3.2588407547461085 = 32588407547461085 / 10^16.
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
STARTING_RECORDS = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
THRESHOLDS = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455,
              10: 135093, 11: 440246, 12: 1434689}


# ---------------------------------------------------------------------------
# 1. Parsing the public Lean trie data and baseR5 fibres
# ---------------------------------------------------------------------------
_TRIE_TOKEN = re.compile(r"\.node|\.empty|\.leaf|\(|\)")
_DEF_CACHE: dict[tuple[str, str], tuple] = {}


def _read_text(path: Path) -> str:
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def parse_trie7_lean(path: Path, def_name: str, depth: int = 5) -> list[tuple[int, ...]]:
    """Parse ``def <name> : Trie7 <depth> := ...`` from TandonDataLower.lean.

    Child order is 0..6 at every level; the first trie coordinate is the first
    tuple coordinate.  Returns the list of coordinate tuples in lexicographic
    order.
    """
    key = (str(path), def_name)
    if key in _DEF_CACHE:
        return list(_DEF_CACHE[key])
    txt = _read_text(path)
    m = re.search(
        rf"def\s+{re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*", txt
    )
    if not m:
        raise ValueError(f"definition {def_name} not found in {path}")
    line_end = txt.find("\n", m.end())
    if line_end < 0:
        line_end = len(txt)
    tokens = _TRIE_TOKEN.findall(txt[m.end():line_end])
    idx = 0

    def parse_node(dep: int):
        nonlocal idx
        tok = tokens[idx]
        idx += 1
        if tok == "(":
            out = parse_node(dep)
            if tokens[idx] != ")":
                raise ValueError("missing closing parenthesis in trie")
            idx += 1
            return out
        if tok == ".empty":
            return []
        if tok == ".leaf":
            if dep != 0:
                raise ValueError(f"leaf at depth {dep}")
            return [()]
        if tok == ".node":
            if dep <= 0:
                raise ValueError("node at depth 0")
            out = []
            for d in range(7):
                sub = parse_node(dep - 1)
                for tup in sub:
                    out.append((d,) + tup)
            return out
        raise ValueError(f"unexpected trie token {tok!r}")

    res = parse_node(depth)
    if idx != len(tokens):
        # trailing tokens would mean the parser stopped early
        # (normally only an outer ')' of the def line could remain, which is
        # consumed by parse_node; be strict).
        raise ValueError(f"unconsumed trie tokens: {tokens[idx:idx+5]}")
    _DEF_CACHE[key] = tuple(res)
    return res


def load_baseR5(path: Path = TANDON_DATA_LOWER) -> dict:
    """Return the baseR5 letter sets and the Stage21 zero-split C5 fibres."""
    names = ["tB5", "tPH5", "tXV5", "tX05", "tXH5", "tPV5", "tS5"]
    trie = {n: parse_trie7_lean(path, n) for n in names}
    sets = {n: frozenset(trie[n]) for n in names}
    expected_cards = {"tB5": 359, "tPH5": 8, "tXV5": 19, "tX05": 322,
                      "tXH5": 26, "tPV5": 8, "tS5": 8}
    for n, c in expected_cards.items():
        if len(sets[n]) != c:
            raise AssertionError(f"{n}: card {len(sets[n])} != {c}")
    named = {
        "B": sets["tB5"], "N": sets["tX05"], "A": sets["tXV5"],
        "D": sets["tXH5"], "O": sets["tS5"], "H": sets["tPH5"],
        "V": sets["tPV5"],
    }
    fibers = {
        0: sets["tB5"],
        1: sets["tPH5"],
        2: sets["tXV5"] | sets["tX05"],
        3: sets["tXH5"],
        4: sets["tPV5"],
    }
    counts = [len(fibers[h]) for h in range(5)]
    if counts != [359, 8, 341, 26, 8]:
        raise AssertionError(f"unexpected baseR5 fibre counts {counts}")
    return {
        "named": named,
        "trie": trie,
        "fibers": fibers,
        "counts": counts,
        "total": sum(counts),
        "path": str(path),
        "sha256_file": sha256_file(path),
    }


# ---------------------------------------------------------------------------
# 2. Exact distance / independence primitives
# ---------------------------------------------------------------------------
def z7_dist(a: int, b: int) -> int:
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def z5_dist(a: int, b: int) -> int:
    d = (a - b) % 5
    return d if d <= 2 else 5 - d


def check_independent_z7(points, d: int) -> tuple[bool, tuple | None]:
    """Direct exact pair check for an independent set in Z7^d (d small)."""
    pts = list(points)
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i):
            pj = pts[j]
            if all(z7_dist(pi[c], pj[c]) <= 1 for c in range(d)):
                return False, (pts[j], pi)
    return True, None


def check_independent_c5_c7k(catalyst, k: int) -> tuple[bool, tuple | None]:
    """Exact pair check for an independent set in C5 (strong) C7^k.

    ``catalyst`` is a list of (h, u) with h in 0..4 and u a k-tuple.
    Two points are confusable iff h is close (cyclic distance <= 1 in C5) and
    every u coordinate is close (cyclic distance <= 1 in C7).
    """
    pts = [(int(h), tuple(int(x) for x in u)) for h, u in catalyst]
    for i in range(len(pts)):
        hi, ui = pts[i]
        for j in range(i):
            hj, uj = pts[j]
            if z5_dist(hi, hj) <= 1 and all(z7_dist(ui[c], uj[c]) <= 1 for c in range(k)):
                return False, (pts[j], pts[i])
    return True, None


def check_lift_block_lemma(catalyst, k: int, fibers: dict, tau: dict) -> dict:
    """Exact symbolic check of the hypotheses of the lift block lemma.

    Verifies:
      * U is independent in C5 (strong) C7^k;
      * tau maps far C5 pairs (cyclic distance 2) to close C5 pairs
        (cyclic distance <= 1);
      * every fibre F(t) is independent in C7^5;
      * for adjacent t,t' in C5, F(t) and F(t') are completely cross-separated
        in C7^5 (every pair has some coordinate of cyclic distance >= 2).
    Under these conditions the lift is independent (block lemma).
    """
    ok_u, bad_u = check_independent_c5_c7k(catalyst, k)
    if not ok_u:
        return {"ok": False, "reason": "catalyst_not_independent", "pair": bad_u}
    for h in range(5):
        for h2 in range(5):
            if h != h2 and z5_dist(h, h2) == 2:
                if z5_dist(tau[h], tau[h2]) > 1:
                    return {"ok": False, "reason": "tau_far_not_close",
                            "pair": (h, h2, tau[h], tau[h2])}
    ok_f = {}
    for t in range(5):
        ok, bad = check_independent_z7(fibers[t], 5)
        if not ok:
            return {"ok": False, "reason": f"fiber_{t}_not_independent", "pair": bad}
        ok_f[t] = len(fibers[t])
    n_adj_pairs = 0
    for t in range(5):
        for t2 in range(t + 1, 5):
            if z5_dist(t, t2) == 1:
                for v in fibers[t]:
                    for w in fibers[t2]:
                        n_adj_pairs += 1
                        if not any(z7_dist(v[c], w[c]) >= 2 for c in range(5)):
                            return {"ok": False, "reason": "fiber_cross_conflict",
                                    "fibers": (t, t2), "pair": (v, w)}
    return {"ok": True, "catalyst_size": len(catalyst), "fiber_cards": ok_f,
            "adjacent_fiber_pairs_checked": n_adj_pairs}


def fiber_separation_matrix(fibers: dict) -> dict:
    """sep[t][t'] = True iff every distinct pair across F(t),F(t') is non-close.

    For t==t' this is False (a word is close to itself); for distinct t,t'
    this is the exact complete cross-separation predicate.
    """
    sep = {}
    for t in range(5):
        for t2 in range(5):
            if t == t2:
                sep[(t, t2)] = False
                continue
            ok = True
            for v in fibers[t]:
                for w in fibers[t2]:
                    if not any(z7_dist(v[c], w[c]) >= 2 for c in range(5)):
                        ok = False
                        break
                if not ok:
                    break
            sep[(t, t2)] = ok
    return sep


def check_lift_independence_criterion(catalyst, k: int, fibers: dict, tau: dict,
                                      sep: dict | None = None) -> dict:
    """Exact necessary-and-sufficient independence criterion for the lift.

    Given that the catalyst is independent in C5 (strong) C7^k and every fibre
    is independent in C7^5, the lift with map tau is independent iff for every
    pair of catalyst points (h,u),(h',u') with h,h' far in C5 and u,u' close
    in C7^k, the base fibres F(tau(h)) and F(tau(h')) are completely
    cross-separated (sep[t][t'] true; in particular tau(h) != tau(h')).
    """
    if sep is None:
        sep = fiber_separation_matrix(fibers)
    pts = [(int(h), tuple(int(x) for x in u)) for h, u in catalyst]
    n_far_close = 0
    bad_pairs = []
    for i in range(len(pts)):
        hi, ui = pts[i]
        for j in range(i):
            hj, uj = pts[j]
            if z5_dist(hi, hj) == 2 and all(z7_dist(ui[c], uj[c]) <= 1 for c in range(k)):
                n_far_close += 1
                t, t2 = tau[hi], tau[hj]
                if not sep[(t, t2)]:
                    if len(bad_pairs) < 3:
                        bad_pairs.append({"catalyst_pair": [pts[j], pts[i]],
                                          "tau_pair": [t, t2]})
                    return {"ok": False, "n_far_close_pairs": n_far_close,
                            "first_bad": bad_pairs[0],
                            "fibers": (t, t2)}
    return {"ok": True, "n_far_close_pairs": n_far_close}


# ---------------------------------------------------------------------------
# 3. Lift and exact two-method verification
# ---------------------------------------------------------------------------
def make_tau_multiplier(mult: int) -> dict:
    """Return the complement isomorphism tau(h) = mult*h mod 5."""
    return {h: (mult * h) % 5 for h in range(5)}


def normalize_catalyst(raw_vertices) -> list[tuple[int, tuple[int, ...]]]:
    """Convert JSON vertices [[h,[u...]], ...] into sorted (h, tuple) pairs."""
    return sorted((int(h), tuple(int(x) for x in u)) for h, u in raw_vertices)


def load_catalyst_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    return data, normalize_catalyst(data["vertices"])


def lift_catalyst(catalyst, fibers: dict, tau: dict, base_dim: int = 5) -> dict:
    """Apply the exact heterogeneous C5-catalytic lift.

    Returns sorted unique lifted points, duplicate count, and fibre-weighted
    expected size sum_h c_h |F(tau(h))| (which equals the unique count when no
    collisions occur, as for the Stage21 baseR5 data and tau=2h/3h).
    """
    out = set()
    weighted = 0
    counts = [0] * 5
    for h, u in catalyst:
        h = int(h)
        counts[h] += 1
        fu = fibers[tau[h]]
        weighted += len(fu)
        for v in fu:
            out.add(tuple(u) + tuple(v))
    pts = sorted(out)
    return {
        "points": pts,
        "size": len(pts),
        "weighted_size": weighted,
        "duplicates": weighted - len(pts),
        "h_counts": counts,
        "dim": len(catalyst[0][1]) + base_dim if catalyst else base_dim,
    }


def _bitset_masks(d: int):
    """Masks for digit_j == 6 and digit_j == 0 in a base-7 bit index."""
    masks6 = []
    masks0 = []
    for j in range(d):
        b = 7 ** j
        n = 7 ** (d - j - 1)
        period = 7 * b
        geom = ((1 << (period * n)) - 1) // ((1 << period) - 1)
        m6 = (((1 << b) - 1) << (6 * b)) * geom
        m0 = ((1 << b) - 1) * geom
        masks6.append(m6)
        masks0.append(m0)
    return masks6, masks0


def verify_bitset_closed_nbr(points, d: int, verbose: bool = False) -> dict:
    """Method (i): exact big-integer bitset of the closed-neighbourhood union.

    Every point of Z7^d is a bit of one Python int (base-7 index).  We build
    the occupied bitset S and test, for every nonzero delta in {-1,0,1}^d,
    whether S intersects the delta-translated bitset of S.  A non-empty
    intersection is exactly a pair of distinct points at cyclic Chebyshev
    distance <= 1 (a conflict).  Translations are done by exact bit rotations
    along each base-7 coordinate with precomputed digit masks.
    """
    t0 = time.time()
    pts = [tuple(int(x) for x in p) for p in points]
    n = 7 ** d
    powers = [7 ** j for j in range(d)]
    idxs = [sum(p[j] * powers[j] for j in range(d)) for p in pts]
    if len(set(idxs)) != len(idxs):
        return {"ok": False, "reason": "duplicate_points", "method": "bitset_dfs",
                "elapsed_s": time.time() - t0}
    buf = bytearray((n + 7) // 8)
    for idx in idxs:
        buf[idx >> 3] |= 1 << (idx & 7)
    S = int.from_bytes(buf, "little")
    if S.bit_count() != len(pts):
        return {"ok": False, "reason": "bitcount_mismatch", "method": "bitset_dfs"}
    masks6, masks0 = _bitset_masks(d)
    powers = [7 ** j for j in range(d)]

    checked = 0
    found_conflict_pair = None
    # Use recursive DFS with early exit; depth d <= 9 here.
    def dfs(j, T, nonzero):
        nonlocal checked, found_conflict_pair
        if j == d:
            checked += 1
            if nonzero and (T & S):
                return True
            return False
        # delta_j = 0
        if dfs(j + 1, T, nonzero):
            return True
        b = powers[j]
        m6 = masks6[j]
        m0 = masks0[j]
        Tp = ((T & ~m6) << b) | ((T & m6) >> (6 * b))
        if dfs(j + 1, Tp, True):
            return True
        Tm = ((T & ~m0) >> b) | ((T & m0) << (6 * b))
        if dfs(j + 1, Tm, True):
            return True
        return False

    conflict = dfs(0, S, False)
    return {
        "ok": not conflict,
        "method": "bitset_closed_neighbour_dfs",
        "dim": d,
        "size": len(pts),
        "deltas_checked": checked,
        "expected_deltas": 3 ** d,
        "elapsed_s": time.time() - t0,
    }


def find_conflict_chebyshev(points, d: int, chunk: int = 512) -> tuple[bool, tuple | None]:
    """Method (ii): independent direct cyclic-coordinate Chebyshev loop."""
    arr = np.array(points, dtype=np.int16)
    M = len(arr)
    for start in range(0, M, chunk):
        B = arr[start:start + chunk]
        close = np.ones((len(B), M), dtype=bool)
        for j in range(d):
            diff = np.abs(B[:, j, None].astype(np.int32) - arr[None, :, j].astype(np.int32))
            diff = np.minimum(diff, 7 - diff)
            close &= (diff <= 1)
        for local in range(len(B)):
            close[local, start + local] = False
        if close.any():
            loc, col = np.argwhere(close)[0]
            i = start + int(loc)
            j = int(col)
            return False, (points[j], points[i])
    return True, None


def verify_direct_chebyshev(points, d: int, chunk: int = 512) -> dict:
    t0 = time.time()
    ok, bad = find_conflict_chebyshev(points, d, chunk)
    return {
        "ok": ok,
        "method": "direct_cyclic_chebyshev_pairs",
        "dim": d,
        "size": len(points),
        "pairs_checked": len(points) * (len(points) - 1) // 2,
        "conflict_pair": bad if bad is not None else None,
        "elapsed_s": time.time() - t0,
    }


def verify_two_methods(points, d: int, run_bitset: bool = True,
                       run_chebyshev: bool = True, chunk: int = 512) -> dict:
    res = {"dim": d, "size": len(points)}
    if run_bitset:
        res["method_i_bitset"] = verify_bitset_closed_nbr(points, d)
    if run_chebyshev:
        res["method_ii_chebyshev"] = verify_direct_chebyshev(points, d, chunk)
    ok = True
    for k in ("method_i_bitset", "method_ii_chebyshev"):
        if k in res:
            ok = ok and bool(res[k]["ok"])
    res["all_ok"] = ok
    return res


# ---------------------------------------------------------------------------
# 4. Hashing, witness I/O, exact baseline comparison
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def canonical_points_text(points, d: int) -> str:
    pts = sorted(tuple(int(x) for x in p) for p in points)
    return "".join(" ".join(map(str, p)) + "\n" for p in pts)


def canonical_points_sha256(points, d: int) -> str:
    return hashlib.sha256(canonical_points_text(points, d).encode("ascii")).hexdigest()


def parse_seed_coordinates(path: Path) -> list[tuple[int, ...]]:
    pts = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def beats_baseline_exact(M: int, d: int) -> bool:
    """Exact integer comparison M > (32588407547461085/10^16)^d."""
    return M * (BASELINE_DEN ** d) > BASELINE_NUM ** d


def baseline_gap_exact(M: int, d: int) -> dict:
    lhs = M * (BASELINE_DEN ** d)
    rhs = BASELINE_NUM ** d
    return {
        "M": M, "d": d,
        "beats": lhs > rhs,
        "lhs_minus_rhs": int(lhs - rhs),
        "threshold_M": THRESHOLDS.get(d),
        "above_starting_record": M > STARTING_RECORDS.get(d, -1),
    }


def write_witness_json(path: Path, witness_id: str, d: int, points,
                       source: dict, notes: str = "") -> dict:
    pts = [list(map(int, p)) for p in sorted(tuple(int(x) for x in q) for q in points)]
    doc = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": pts,
        "source": source,
        "notes": notes,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, separators=(",", ":"))
        fh.write("\n")
    return {
        "path": str(path),
        "sha256": sha256_file(path),
        "canonical_points_sha256": canonical_points_sha256(pts, d),
        "d": d, "M": len(pts),
    }


def load_witness_points(path: Path) -> tuple[dict, list[tuple[int, ...]]]:
    with open(path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    pts = [tuple(int(x) for x in p) for p in doc["points"]]
    return doc, pts


# ---------------------------------------------------------------------------
# 5. Self-test
# ---------------------------------------------------------------------------
def self_test():
    base = load_baseR5()
    assert base["counts"] == [359, 8, 341, 26, 8] and base["total"] == 742
    # small exact checks
    assert not beats_baseline_exact(12143, 8)
    assert beats_baseline_exact(12721, 8)
    assert not beats_baseline_exact(39684, 9)
    assert beats_baseline_exact(41455, 9)
    # bitset method on a tiny independent/conflicting set in d=4
    good = [(0, 0, 0, 0), (2, 2, 2, 2), (4, 4, 4, 4)]
    bad = [(0, 0, 0, 0), (1, 6, 0, 0)]
    assert verify_bitset_closed_nbr(good, 4)["ok"]
    assert not verify_bitset_closed_nbr(bad, 4)["ok"]
    assert find_conflict_chebyshev(good, 4)[0]
    assert not find_conflict_chebyshev(bad, 4)[0]
    return {"ok": True, "base_counts": base["counts"], "base_total": base["total"]}


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        print(json.dumps(self_test(), indent=2))
    else:
        print(json.dumps(self_test(), indent=2))
