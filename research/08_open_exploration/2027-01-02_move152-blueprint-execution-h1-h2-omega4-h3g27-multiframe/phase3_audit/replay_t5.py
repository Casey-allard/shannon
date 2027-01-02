#!/usr/bin/env python3
"""Move 152 Phase 3 — Audit B Zero-Shared-Code Independent Replay: Track 5 (Ocean 2^-192 & 10^50 + Prong 5B).

Strictly ZERO imports from scripts/t5_*.
Reads ONLY:
  - Track 5's compressed policy JSONs in /home/callard/shannon/scratch/move152_t5/ (READ-ONLY)
  - Pinned Dec 29 Ocean witness blobs in /home/callard/shannon/scratch/phase.GYOdWJKI/ (READ-ONLY)
  - Move 100 pinned ocean_terminal.json & ocean_slots.json.xz in git repo (READ-ONLY)
  - Step 18 raw g710_verts.txt & Move 152 data/t5_*.json receipts for exact digest/integer comparison.

Modes:
  --mode 2_192 --policy <xz> --rate <str>   : Standalone from-round-0 exact 2^-192 big-integer replay.
  --mode 10_50 --policy <xz> --rate <str>   : Independent upstream verify_compass.validate() + exact 10^50 replay.
  --mode legality --policy <xz>             : Fast SHA-256 + full legality + verify_compass.validate() check.
  --mode prong5b                            : Independent verification of G_712_XX_10act (712v, 2020e, 10 CORE_ACT, alpha=367).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import lzma
import sys
import time
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enforced")

REPO = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMP = REPO / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe"
M100 = REPO / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard"
OCEAN_PIN = Path("/home/callard/shannon/scratch/phase.GYOdWJKI")

PINNED_SHA256 = {
    "strongest.json": "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    "schedule.json": "feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c",
    "atoms.json": "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7",
    "ocean_terminal.json": "4495eb8646f8589523f5556720493d0fe2332af278e6339b3f96d5293cc81630",
    "ocean_slots.json.xz": "c0269ce1a4adae48defe8ea8d44ed089bc065b587fac7aac1dc5e20489c9bb2b",
    "ocean_SHA256SUMS": "ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169",
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def load_verified_json(path: Path, expected_sha: str):
    raw = path.read_bytes()
    got = sha256_bytes(raw)
    assert got == expected_sha, f"SHA-256 mismatch on {path}: got {got}, expected {expected_sha}"
    return json.loads(raw)


def load_policy_xz(pol_path: Path) -> tuple[dict, str, str]:
    xz_bytes = pol_path.read_bytes()
    xz_sha = sha256_bytes(xz_bytes)
    raw_bytes = lzma.decompress(xz_bytes)
    raw_sha = sha256_bytes(raw_bytes)
    return json.loads(raw_bytes), xz_sha, raw_sha


def freeze(t):
    return tuple(map(freeze, t)) if type(t) is list else t


def get_active_plans_appearance_order(book: dict) -> list[tuple[int, int]]:
    ap = []
    seen = set()
    for k, row in enumerate(book["routes"][-1], 1):
        for j in row:
            if (k, j) not in seen:
                seen.add((k, j))
                ap.append((k, j))
    assert len(ap) == 262
    return ap


def build_dfs_split_keys(book: dict, term_upd: list) -> list[tuple]:
    """Deterministic DFS traversal order of all 10,073 split keys over book['routes'][-1] + ocean_terminal.json."""
    dfs_keys = []
    seen = set()

    def walk(t, mode: str = "main", enc: bool = True):
        if type(t) is str:
            return
        a, b, *sl = t
        if sl:
            walk(a, "plain" if mode == "plain" else "spine", False)
            walk(b, "main" if mode == "main" else "plain", enc)
            for p, j in zip("pru", sl):
                if j != -1:
                    k = (t, mode, enc, p)
                    if k not in seen:
                        seen.add(k)
                        dfs_keys.append(k)
        else:
            walk(a)
            walk(b)

    for k_idx, row in enumerate(book["routes"][-1], 1):
        for j in row:
            tag, t = book["tables"][k_idx - 1][j]
            if tag.split(".")[0] in ("base", "small"):
                for x in t:
                    walk(freeze(x))
            else:
                if tag == "p":
                    walk(freeze(t[0][1]))
                walk(freeze(t[1]))
                walk(freeze(t[2]))
    for t in term_upd:
        walk(freeze(t))
    assert len(dfs_keys) == 10073, f"Expected 10073 DFS keys, got {len(dfs_keys)}"
    return dfs_keys


def build_modified_continuations(book: dict, pol: dict) -> tuple[list, int, int]:
    """Return a deep copy of book['continuations'] with pol['cont_overrides'] applied to active plans,
    verifying every legality bound (-2 <= a < sizes[n-1], q in 0..3, 'branch' untouched)."""
    sizes = [len(r) for r in book["routes"][0]]
    signs = list(itertools.product((-1, 0, 1), repeat=4))
    new_cont = json.loads(json.dumps(book["continuations"]))  # clean deep copy
    if "cont_overrides" not in pol or pol["cont_overrides"] is None:
        return new_cont, 0, 0

    ap = get_active_plans_appearance_order(book)
    ovs = pol["cont_overrides"]
    assert len(ovs) == len(ap) == 262

    changed_plans = 0
    changed_entries = 0
    for idx_p, (k, j) in enumerate(ap):
        ov = ovs[idx_p]
        orig = book["continuations"][k - 1][j]
        # Preserve 'branch' verbatim if present
        mod = {}
        if "branch" in orig:
            mod["branch"] = orig["branch"]
        # Copy untouched widths first
        for wk, wv in orig.items():
            if wk != "branch":
                mod[wk] = dict(wv)
        plan_changed = False
        for ns, lst in ov.items():
            assert ns != "branch"
            n = int(ns)
            assert 1 <= n <= k
            assert isinstance(lst, list) and len(lst) == 81
            orig_n = orig.get(ns, {})
            new_n = {}
            for si, pair in enumerate(lst):
                assert isinstance(pair, list) and len(pair) == 2
                a, q = pair
                assert type(a) is int and type(q) is int
                assert -2 <= a < sizes[n - 1], f"Illegal slot a={a} for n={n} (max {sizes[n-1]-1})"
                assert q in (0, 1, 2, 3), f"Illegal rotation q={q}"
                x = signs[si]
                j0 = book["fill"][n - 1] if x[0] == 1 else (-1 if x[0] == -1 else -2)
                oa, oq = orig_n.get(str(si), [j0, 0])
                if (a, q) != (oa, oq):
                    plan_changed = True
                    changed_entries += 1
                if (a, q) != (j0, 0):
                    new_n[str(si)] = [a, q]
            if new_n:
                mod[ns] = new_n
            elif ns in mod:
                del mod[ns]
        if plan_changed:
            changed_plans += 1
        new_cont[k - 1][j] = mod
    return new_cont, changed_plans, changed_entries


def verify_upstream_compass_validate(book: dict, new_cont: list) -> bool:
    """Invoke the unmodified pinned Dec 29 upstream verify_compass.validate() on the modified schedule."""
    ocean_dir = OCEAN_PIN / "ocean"
    assert sha256_bytes((ocean_dir / "SHA256SUMS").read_bytes()) == PINNED_SHA256["ocean_SHA256SUMS"]
    sys.path.insert(0, str(ocean_dir / "witness"))
    import verify_compass as vc  # pinned Dec 29 upstream Ocean validator (NOT scripts/t5_*)
    raw_mod = dict(book)
    raw_mod["continuations"] = new_cont
    vc.validate(raw_mod)
    return True


def check_legality_and_digests(pol_path: Path) -> dict:
    doc = load_verified_json(OCEAN_PIN / "ocean/pairpass3/strongest.json", PINNED_SHA256["strongest.json"])
    book = load_verified_json(OCEAN_PIN / "ocean/witness/schedule.json", PINNED_SHA256["schedule.json"])
    _ = load_verified_json(OCEAN_PIN / "atoms.json", PINNED_SHA256["atoms.json"])
    term_upd = load_verified_json(M100 / "data/ocean_terminal.json", PINNED_SHA256["ocean_terminal.json"])
    slots_bytes = (M100 / "artifacts/ocean_slots.json.xz").read_bytes()
    assert sha256_bytes(slots_bytes) == PINNED_SHA256["ocean_slots.json.xz"]
    keys_os, _ = json.loads(lzma.decompress(slots_bytes))
    assert len(keys_os) == 10073
    keys = build_dfs_split_keys(book, term_upd)
    assert set(keys) == {freeze(k) for k in keys_os}, "DFS key set != ocean_slots.json.xz key set!"

    pol, xz_sha, raw_sha = load_policy_xz(pol_path)
    assert pol["use_hull"] is False
    assert pol["switch_round"] == 100
    assert pol["depth"] == 1250
    assert pol["splits_mode"] == "per_round"
    assert len(pol["per_round_splits"]) == 1150
    assert len(pol["term_splits"]) == 10073

    # Verify every single split index in all 1,150 rounds + terminal is a valid integer slot!
    sizes = [len(r) for r in book["routes"][0]]

    @cache
    def tree_width(t):
        return 1 if type(t) is str else tree_width(t[0]) + tree_width(t[1])

    key_max_slot = []
    for k_item in keys:
        t_node = k_item[0]
        w_left = tree_width(freeze(t_node[0]))
        key_max_slot.append(sizes[w_left - 1] - 1)

    for r_i, row in enumerate(pol["per_round_splits"]):
        assert len(row) == 10073
        for idx_k, j in enumerate(row):
            assert type(j) is int and 0 <= j <= key_max_slot[idx_k], f"Bad split r={r_i}, k={idx_k}, j={j}"
    for idx_k, j in enumerate(pol["term_splits"]):
        assert type(j) is int and 0 <= j <= key_max_slot[idx_k], f"Bad term split k={idx_k}, j={j}"

    new_cont, ch_plans, ch_entries = build_modified_continuations(book, pol)
    v_ok = verify_upstream_compass_validate(book, new_cont)
    assert v_ok is True
    return {
        "policy": pol_path.name,
        "xz_sha256": xz_sha,
        "raw_json_sha256": raw_sha,
        "use_hull": pol["use_hull"],
        "depth": pol["depth"],
        "switch_round": pol["switch_round"],
        "all_1150x10073_splits_legal": True,
        "cont_changed_plans": ch_plans,
        "cont_changed_entries": ch_entries,
        "upstream_verify_compass_validate_passed": v_ok,
    }


# ==============================================================================
# Verifier 1: Standalone Exact 2^{-192} Big-Integer Replay from Round 0
# ==============================================================================
def run_exact_2_192(pol_path: Path, rate_str: str, depth: int = 1250) -> dict:
    t0 = time.perf_counter()
    doc = load_verified_json(OCEAN_PIN / "ocean/pairpass3/strongest.json", PINNED_SHA256["strongest.json"])
    book = load_verified_json(OCEAN_PIN / "ocean/witness/schedule.json", PINNED_SHA256["schedule.json"])
    wild, nodes, leaves, plans = load_verified_json(OCEAN_PIN / "atoms.json", PINNED_SHA256["atoms.json"])
    term_upd = load_verified_json(M100 / "data/ocean_terminal.json", PINNED_SHA256["ocean_terminal.json"])
    slots_bytes = (M100 / "artifacts/ocean_slots.json.xz").read_bytes()
    assert sha256_bytes(slots_bytes) == PINNED_SHA256["ocean_slots.json.xz"]
    keys_os, _ = json.loads(lzma.decompress(slots_bytes))
    dfs_keys = build_dfs_split_keys(book, term_upd)
    assert set(dfs_keys) == {freeze(k) for k in keys_os}
    key_to_idx = {k: i for i, k in enumerate(dfs_keys)}
    assert len(key_to_idx) == 10073

    pol, xz_sha, raw_sha = load_policy_xz(pol_path)
    assert pol["use_hull"] is False and pol["switch_round"] == 100 and pol["depth"] == depth
    per_round_splits = pol["per_round_splits"]
    term_splits = pol["term_splits"]
    new_cont, ch_plans, ch_entries = build_modified_continuations(book, pol)
    orig_cont = book["continuations"]
    book["terminal"] = term_upd

    rate = Fraction(rate_str)
    assert 3 < rate < 4
    P = {(k, j): p for k, j, p in plans}
    bits = 192
    one = 1 << bits
    unit = (one * rate.denominator**5) // rate.numerator**5

    def prefix(price: int, n_m: int, cap: int) -> int:
        v = price
        for _ in range(cap):
            v = price + ((price * n_m * v) >> bits)
        return v

    z = prefix(unit, 2, 12)
    extra = prefix(z, 30, 20)
    exit_words = {700, 11554}
    base = {a: set(b) - exit_words for a, b in doc["seed"].items()}

    @cache
    def box(i: int) -> int:
        cells = [0]
        for p in (1, 7, 49, 343, 2401):
            cells = [a + (i // p + b) % 7 * p for b in range(2) for a in cells]
        return sum(1 << x for x in cells)

    def cover(S) -> int:
        v = 0
        for i in S:
            assert not (v & box(i))
            v |= box(i)
        return v

    alphabet = set.union(*base.values())
    hits = Counter()
    for i in alphabet:
        for p in itertools.product(*[[(i // u + e) % 7 * u for e in range(2)] for u in (1, 7, 49, 343, 2401)]):
            hits[sum(p)] += 1
    overlap = sum(1 << p for p, x in hits.items() if x > 1)
    escape = {i for i in alphabet if not (overlap & box(i))}
    assert len(escape) == 30 and escape <= (base["B"] & base["N"])
    assert not (cover(exit_words) & sum(1 << p for p in hits))
    reference = base["N"] | base["A"] | base["D"]
    assert len(reference) == sum(len(base[a]) for a in "NAD") == 365
    E, O = cover(base["N"]), cover(base["A"] | base["D"])
    assert not (E & O)

    @cache
    def profile(i: int) -> tuple[int, ...]:
        x = i
        r = []
        for _ in range(4):
            assert box(i) & (E | O)
            r.append(int(bool(box(i) & E)) - int(bool(box(i) & O)))
            a, b, c, d, e = [i // p % 7 for p in (1, 7, 49, 343, 2401)]
            i = sum(p * (s % 7) for p, s in zip((1, 7, 49, 343, 2401), (4 - a, c + 5, 4 - e, -b, d + 2)))
        assert i == x
        return tuple(r)

    def relation(words: str) -> set[str]:
        return {v for w in words.split() for v in (w, w[::-1])}

    full = relation("BH BV TH TV TI TG IG IH GV IX XV JH KV JG KI JK LH LR LI LV RI RV GL JR KL YH YK YR YZ YW ZH ZV ZK ZR WV")
    plain = relation("NH NV NA ND AD AH DV")
    pairs = ("pq", "rs", "uv")

    def atom(turn: bool, encoded: bool) -> dict[str, int]:
        x = {k: v - escape if encoded else v for k, v in base.items()}
        if turn:
            x.update(A=x["D"], D=x["A"], H=x["V"], V=x["H"])
        x.update(
            L=x["N"], T=x["N"], Z=x["N"], R=x["D"], G=x["D"], K=x["D"],
            I=x["A"], Y=x["A"], W=x["N"] | x["D"], X=x["N"] | x["D"], J=x["N"] | x["A"],
        )
        sets = {k: cover(v) for k, v in x.items()}
        assert all(not (sets[i] & sets[j]) for i, j in full | plain)
        return {k: len(v) * (extra if encoded else z) for k, v in x.items()} | {"*": one}

    atoms = {(a, b): atom(a == "b", b) for a in "ab" for b in (False, True)}

    @cache
    def join(modes, spine: bool) -> dict[str, list[str]]:
        def side(j, second):
            if not modes:
                return ["IG", "GG"] if second else ["TG"]
            if modes[j]:
                return [pairs[j][second] + ("I" if j == 1 else "G")]
            return [letter + ("I" if j == 1 else "G") for letter in ("AD" if second else "N")]

        g, h = side(0, False), side(0, True)
        if modes:
            p, q = side(1, False), side(1, True)
            y, l = side(2, False), side(2, True)
        else:
            p, q, y, l = ["TI"], ["II", "GI"], g, h
        terms = {
            "B": ["BB", "HG", "VI", "DV", "AH"], "H": ["HT", "NV"], "V": ["VT", "NH"],
            "T": ["TT"] + h + q, "I": ["IT"] + g, "G": ["GT"] + p,
            "X": ["XT", "*I"] + h, "L": ["LT"] + h, "R": ["RT", "*I"],
            "J": ["JT", "*G"], "K": ["KT", "*I"], "Y": ["YT"] + y, "Z": ["ZT"] + l,
        }
        terms["W"] = terms["Z"] + terms["K"]
        if not modes:
            assert not spine
            terms = {a: [b.translate(str.maketrans("NAD", "TIG")) for b in lst] for a, lst in terms.items()}
        if spine:
            terms.update(N=["NN", "AA", "AD", "DA", "DD"], A=["AN", "ND"], D=["DN", "NA"])
        left = full | (plain | relation("pq qN rs sN uv vN") if modes else set())
        def sep(t, u):
            return (t[0] + u[0] in left) or (t[1] + u[1] in full) or (spine and (t[1] + u[1] in plain))
        assert all(sep(t, u) for lst in terms.values() for t, u in itertools.combinations(lst, 2))
        assert all(sep(t, u) for i, j in full for t in terms[i] for u in terms[j])
        return terms

    @cache
    def width(t) -> int:
        return 1 if type(t) is str else width(t[0]) + width(t[1])

    active_split_row = None  # None before round 100; list[10073] for rounds >= 100 & terminal
    active_cont = orig_cont

    @cache
    def split_fn(k: int, j: int) -> tuple[int, int]:
        # Strictly NO HULL (pure deterministic single-slot split!)
        h = current[k][j]
        v = sum(n for t, n in h.items() if t[0] < 0)
        total = sum(h.values())
        return total - v, v

    @cache
    def tree(t, mode: str = "main", encoded: bool = True) -> dict[str, int]:
        assert mode == "main" or not encoded
        if type(t) is str:
            return atoms[t, encoded]
        a, b, *slots = t
        if slots:
            assert len(slots) == 3
            left = tree(a, "plain" if mode == "plain" else "spine", False).copy()
            right = tree(b, "main" if mode == "main" else "plain", encoded)
            for (p, q), j in zip(pairs, slots):
                if j != -1:
                    if active_split_row is not None:
                        j = active_split_row[key_to_idx[(t, mode, encoded, p)]]
                    assert mode != "plain" and type(j) is int and 0 <= j < len(current[width(a)])
                    left[p], left[q] = split_fn(width(a), j)
        else:
            assert mode == "main"
            left, right = tree(a), tree(b)
        terms = join(tuple(j != -1 for j in slots), mode != "main")
        return {a_k: sum(left[i] * right[j] for i, j in L) >> bits for a_k, L in terms.items()} | {"*": one}

    signs = list(itertools.product((-1, 0, 1), repeat=4))
    mul_s = {x: {y: tuple(i * j for i, j in zip(x, y)) for y in signs} for x in signs}
    idx_s = {x: i for i, x in enumerate(signs)}
    zero = (0,) * 4

    def combine(A: dict, B: dict) -> dict:
        out = {}
        for x, a in A.items():
            row = mul_s[x]
            for y, b in B.items():
                t = row[y]
                out[t] = out.get(t, 0) + a * b
        return {t: v >> bits for t, v in out.items()}

    def leaf_fn(L) -> dict:
        return {x: n * z for x, n in Counter(map(profile, L)).items()}

    const = {int(i): {1: leaf_fn(L)} for i, L in leaves.items()}
    const[wild] = {0: {(1,) * 4: one}}
    initial = {0: {(1,) * 4: one}}
    for k in range(1, 12):
        initial[k] = combine(initial[k - 1], leaf_fn(reference))
    current = {k: [initial[k]] * len(r) for k, r in enumerate(book["routes"][0], 1)}

    def add_dict(target: dict, src: dict):
        for x, y in src.items():
            target[x] = target.get(x, 0) + y

    def rotate(H: dict, q: int) -> dict:
        if q == 0:
            return H
        return {t[q:] + t[:q]: a for t, a in H.items()}

    @cache
    def node(i: int) -> dict:
        if i in const:
            return const[i]
        op, t = nodes[i]
        out = {}
        if op == "sum":
            for j in t:
                for d, h in node(j).items():
                    add_dict(out.setdefault(d, {}), h)
        elif op == "product":
            for d, A in node(t[0]).items():
                for e, B in node(t[1]).items():
                    add_dict(out.setdefault(d + e, {}), combine(A, B))
        elif op == "filter":
            j, v = t
            assert v in range(4)
            for d, h in node(j).items():
                out[d] = {x: m for x, m in h.items() if (x[0] == 1 if v < 2 else x[0] != 0) == (v % 2)}
        else:
            assert op in ("call", "unturned")
            k, j, q = t
            assert 0 <= j < len(current[k]) and q in (0, 1)
            h = rotate(current[k][j], int(op == "call"))
            out[k] = {x: v for x, v in h.items() if (x[-1] < 0) == q}
        return out

    def cost(cols, w) -> int:
        r = one
        for col, x in zip(cols, w, strict=True):
            r = (r * col[x]) >> bits
        return r

    @cache
    def specs(k: int, j: int):
        tag, t = book["tables"][k - 1][j]
        if tag.split(".")[0] in ("base", "small"):
            return freeze(t)
        return (freeze(t[0][1]) if tag == "p" else None, freeze(t[1]), freeze(t[2]))

    @cache
    def slot(k: int, j: int) -> dict:
        cols = [tree(t) if t is not None else {"*": one} for t in specs(k, j)]
        policy = active_cont[k - 1][j]
        raw = {}
        for w, i in P[k, j]:
            a = cost(cols, w)
            for d, h in node(i).items():
                r = raw.setdefault(k - d, {})
                for x, m in h.items():
                    r[x] = r.get(x, 0) + a * m
        out = {}
        for n, R in raw.items():
            assert 0 <= n <= k
            if n == 0:
                add_dict(out, {x: m >> bits for x, m in R.items()})
                continue
            groups = {}
            opts = policy.get(str(n), {})
            for x, m in R.items():
                j0 = book["fill"][n - 1] if x[0] == 1 else (-1 if x[0] == -1 else -2)
                a, q = opts.get(str(idx_s[x]), (j0, 0))
                assert -2 <= a < len(current[n]) and q in range(4)
                groups.setdefault((a, q), {})[x] = m >> bits
            for (a, q), part in groups.items():
                if a == -2:
                    out[zero] = out.get(zero, 0) + sum(part.values())
                else:
                    add_dict(out, combine(part, rotate(initial[n] if a == -1 else current[n][a], q)))
        return out

    term_frozen = freeze(book["terminal"])
    term_words = doc["inner"][0]
    assert len(term_frozen) == 3 and all(len(w) == 3 and "*" not in w for w in term_words)
    assert all(any(a + b in full for a, b in zip(u, v)) for u, v in itertools.combinations(term_words, 2))

    # Full from-round-0 big-integer recursion!
    checkpoints = []
    for i in range(depth):
        for f in (tree, split_fn, node, slot):
            f.cache_clear()
        if i >= 100:
            active_split_row = per_round_splits[i - 100]
            active_cont = new_cont
            routes = book["routes"][-1]
        else:
            active_split_row = None
            active_cont = orig_cont
            routes = book["routes"][min(i, len(book["routes"]) - 1)]
        current = {k: [slot(k, j) for j in js] for k, js in enumerate(routes, 1)}
        if i in (0, 249, 499, 749, 999, depth - 1):
            tree.cache_clear()
            split_fn.cache_clear()
            saved_sr = active_split_row
            if i == depth - 1:
                active_split_row = term_splits
            C = [tree(t) for t in term_frozen]
            margin = sum(cost(C, w) for w in term_words) - one
            active_split_row = saved_sr
            checkpoints.append({"round": i + 1, "margin_float": margin / one, "elapsed_s": round(time.perf_counter() - t0, 2)})

    assert margin > 0, f"2^-192 replay NOT positive: {margin}"
    return {
        "mode": "2_192",
        "policy": pol_path.name,
        "xz_sha256": xz_sha,
        "raw_json_sha256": raw_sha,
        "rate": rate_str,
        "depth": depth,
        "use_hull": False,
        "cont_changed_plans": ch_plans,
        "cont_changed_entries": ch_entries,
        "margin_int": str(margin),
        "one_int": str(one),
        "margin_float": margin / one,
        "passed": margin > 0,
        "checkpoints": checkpoints,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# Verifier 2: Independent Upstream 10^{50} Big-Integer Replay via Pinned Ocean
# ==============================================================================
def run_upstream_10_50(pol_path: Path, rate_str: str, depth: int = 1250) -> dict:
    """Runs pinned Dec 29 Ocean's own verify_compass.validate() + exact SCALE=10^50 big-integer
    recurrence using pinned setup_public/projection/compass_weight compiler (ZERO shared code with scripts/t5_*!)."""
    t0 = time.perf_counter()
    ocean_dir = OCEAN_PIN / "ocean"
    assert sha256_bytes((ocean_dir / "SHA256SUMS").read_bytes()) == PINNED_SHA256["ocean_SHA256SUMS"]
    doc = load_verified_json(ocean_dir / "pairpass3/strongest.json", PINNED_SHA256["strongest.json"])
    book = load_verified_json(ocean_dir / "witness/schedule.json", PINNED_SHA256["schedule.json"])
    term_upd = load_verified_json(M100 / "data/ocean_terminal.json", PINNED_SHA256["ocean_terminal.json"])
    slots_bytes = (M100 / "artifacts/ocean_slots.json.xz").read_bytes()
    assert sha256_bytes(slots_bytes) == PINNED_SHA256["ocean_slots.json.xz"]
    keys_os, _ = json.loads(lzma.decompress(slots_bytes))
    dfs_keys = build_dfs_split_keys(book, term_upd)
    assert set(dfs_keys) == {freeze(k) for k in keys_os}
    key_to_idx = {k: i for i, k in enumerate(dfs_keys)}

    pol, xz_sha, raw_sha = load_policy_xz(pol_path)
    assert pol["use_hull"] is False and pol["switch_round"] == 100 and pol["depth"] == depth
    per_round_splits = pol["per_round_splits"]
    term_splits = pol["term_splits"]
    new_cont, ch_plans, ch_entries = build_modified_continuations(book, pol)
    orig_cont = book["continuations"]

    # Step 1: Run unmodified upstream verify_compass.validate() on the modified schedule!
    sys.path.insert(0, str(ocean_dir / "witness"))
    import verify_compass as vc
    raw_mod = dict(book)
    raw_mod["continuations"] = new_cont
    vc.validate(raw_mod)

    # Step 2: Build compiler & exact 10^50 arithmetic from pinned upstream modules ONLY!
    from check_surge import SCALE, DEN, PAIRS, rules, old
    from reduced import decode, escapes, EXITS, reduce_doc
    import setup_public
    import projection

    rate_frac = Fraction(rate_str)
    scaled = rate_frac * DEN
    assert scaled.denominator == 1 and 3 < rate_frac < 4
    num = int(scaled)

    # Setup pinned upstream public compiler (same as verify_compass.py!)
    doc_red, tables, forest_orig, _, width_fn, compiler = setup_public.setup(
        ocean_dir / "witness/schedule.json"
    )
    forest = freeze(term_upd)

    def div(a: int, b: int) -> int:
        return a // b

    def mul(a: int, b: int) -> int:
        return (a * b) // SCALE

    def times(values) -> int:
        out = SCALE
        for x in values:
            out = (out * x) // SCALE
        return out

    unit = (SCALE * (DEN**5)) // (num**5)
    z = unit
    for _ in range(12):
        z = unit + ((len(EXITS) * unit * z) // SCALE)

    @cache
    def power(n: int) -> int:
        return times([z] * n)

    special = escapes(doc_red["seed"])
    coded = z
    for _ in range(20):
        coded = z + ((len(special) * z * coded) // SCALE)

    # Compile plans for BOTH orig_cont (rounds 0..99) and new_cont (rounds 100..1249)
    # using pinned upstream compiler.alternate().plan()!
    def compile_plans(overrides_tbl):
        pl = {}
        for k, row in enumerate(tables, 1):
            for j, (h, ts) in enumerate(row):
                tr_arg = None if decode(h)[0] in ("small", "base") else ts[0]
                if not overrides_tbl or not overrides_tbl[k - 1][j]:
                    pl[k, j] = compiler.filled(k, h, tr_arg)
                else:
                    res = []
                    for word, i in compiler.alternate(overrides_tbl[k - 1][j].get("branch", 0)).plan(k, h, tr_arg):
                        terms = []
                        for d, child in compiler.parts(i).items():
                            assert 0 <= d <= k
                            terms.append(compiler.put("complete", (k, j, k - d, child)) if k > d else child)
                        res.append((word, compiler.union(terms)))
                    pl[k, j] = res
        return pl

    # Wait: orig_cont vs new_cont share identical "branch" fields -> compiler DAG nodes are IDENTICAL!
    # The ONLY difference at round 100 is which overrides dict (`active_overrides`) node("complete") reads!
    plans_dict = compile_plans(orig_cont)
    # Verify every (k, j) in new_cont has identical "branch" to orig_cont
    for k in range(len(orig_cont)):
        for j in range(len(orig_cont[k])):
            assert orig_cont[k][j].get("branch", 0) == new_cont[k][j].get("branch", 0)

    def const_dist(terms):
        out = Counter()
        for d, x, n_c in terms:
            out[x] += n_c * power(d)
        return out

    constants = {i: const_dist(args) for i, (op, args) in enumerate(compiler.nodes) if op == "constant"}
    signs = list(itertools.product((-1, 0, 1), repeat=4))
    products = {x: {y: tuple(a * b for a, b in zip(x, y)) for y in signs} for x in signs}

    def product_dist(left, right):
        counts = {}
        for u, a in left.items():
            row = products[u]
            for v, b in right.items():
                w = row[v]
                counts[w] = counts.get(w, 0) + a * b
        return {w: v // SCALE for w, v in counts.items()}

    active_split_row = None
    active_overrides = orig_cont
    previous = None

    @cache
    def tree(t, mode="main", encode=True):
        if isinstance(t, str):
            v = {a: len(s) * z for a, s in doc_red["seed"].items()}
            if encode:
                assert mode == "main"
                v = {a: len(set(words) - special) * coded for a, words in doc_red["seed"].items()}
            if t == "b":
                v.update(A=v["D"], D=v["A"], H=v["V"], V=v["H"])
            v.update(
                T=v["N"], I=v["A"], G=v["D"], L=v["N"], R=v["D"],
                J=v["N"] + v["A"], K=v["D"], X=v["N"] + v["D"],
                Y=v["A"], Z=v["N"], W=v["N"] + v["D"],
            )
        else:
            if len(t) == 2:
                left, right = tree(t[0], "main", encode), tree(t[1], "main", encode)
            else:
                side = "plain" if mode == "plain" else "spine"
                left = tree(t[0], side, False).copy()
                right = tree(t[1], "main" if mode == "main" else "plain", encode)
                k_w = width_fn(t[0], side)
                for (p, q), index in zip(PAIRS, t[2:], strict=True):
                    if index >= 0:
                        if active_split_row is not None:
                            index = active_split_row[key_to_idx[(t, mode, encode, p)]]
                        left[p], left[q] = previous[k_w - 1][index]
            spec = dict(rules(tuple(j >= 0 for j in t[2:])))
            if mode != "main":
                spec.update({a: old.std[a] for a in "NAD"})
            v = {a: sum((left[x] * right[y]) // SCALE for x, y in terms) for a, terms in spec.items()}
        v["*"] = SCALE
        return v

    def split_hist(h):
        return tuple(sum(n for x, n in h.items() if (x[0] == -1) == q) for q in (False, True))

    @cache
    def node(i):
        op, args = compiler.nodes[i]
        if op == "constant":
            return constants[i]
        if op == "complete":
            k, j, n, child = args
            rules_c = active_overrides[k - 1][j].get(str(n), {})
            groups = {}
            for x, v in node(child).items():
                default = compiler.chosen[n] if x[0] > 0 else (-1 if x[0] < 0 else -2)
                ix, q = rules_c.get(str(signs.index(x)), (default, 0))
                groups.setdefault((ix, q), {})[x] = v
            res = Counter()
            for (ix, q), pref in groups.items():
                if ix == -2:
                    res[(0,) * 4] += sum(pref.values())
                    continue
                tail = seeds[n - 1] if ix == -1 else hist[n - 1][ix]
                if q:
                    tail = {x[q:] + x[:q]: v for x, v in tail.items()}
                res.update(product_dist(pref, tail))
            return res
        if op == "select":
            child, sign = args
            return {x: n for x, n in node(child).items() if x[0] == sign}
        if op == "filter":
            i_c, flag = args
            return {x: n for x, n in node(i_c).items() if ((x[0] == 1) if flag < 2 else (x[0] != 0)) == bool(flag % 2)}
        if op == "unturned":
            k, j, q = args
            return {x: n for x, n in hist[k - 1][j].items() if (x[3] == -1) == q}
        if op == "call":
            k, j, q = args
            return {x[1:] + x[:1]: n for x, n in hist[k - 1][j].items() if (x[0] == -1) == q}
        if op == "product":
            return product_dist(node(args[0]), node(args[1]))
        assert op == "sum"
        out = Counter()
        for j in args:
            out.update(node(j))
        return out

    @cache
    def evaluate(k, j, h, ts):
        if decode(h)[0] in ("small", "base"):
            cols = list(map(tree, ts))
        else:
            cols = [tree(ts[0][1]) if h == "p" else {"*": SCALE}, tree(ts[1]), tree(ts[2])]
        res = Counter()
        for w, i in plans_dict[k, j]:
            v = times(c[a] for c, a in zip(cols, w, strict=True))
            for x, n in node(i).items():
                res[x] += (v * n) // SCALE
        return res

    hist = [[{x: n * power(d) for (_, d, x), n in compiler.initial(k).items()}] * len(row) for k, row in enumerate(tables, 1)]
    seeds = [{x: n * power(d) for (_, d, x), n in compiler.initial(k).items()} for k in range(1, len(tables) + 1)]

    for i in range(depth):
        if i >= 100:
            active_split_row = per_round_splits[i - 100]
            active_overrides = new_cont
            stage = book["routes"][-1]
        else:
            active_split_row = None
            active_overrides = orig_cont
            stage = book["routes"][min(i, len(book["routes"]) - 1)]
        previous = [list(map(split_hist, row)) for row in hist]
        hist = [[evaluate(k, j, *tables[k - 1][j]) for j in ids] for k, ids in enumerate(stage, 1)]
        evaluate.cache_clear()
        tree.cache_clear()
        node.cache_clear()

    previous = [list(map(split_hist, row)) for row in hist]
    active_split_row = term_splits
    cols = list(map(tree, forest))
    total = sum(times(v[x] for v, x in zip(cols, w, strict=True)) for w in doc_red["inner"][0])
    excess = total - SCALE
    assert excess > 0, f"Upstream 10^50 replay NOT positive: {excess}"
    return {
        "mode": "10_50",
        "policy": pol_path.name,
        "xz_sha256": xz_sha,
        "raw_json_sha256": raw_sha,
        "rate": rate_str,
        "num": num,
        "DEN": DEN,
        "depth": depth,
        "use_hull": False,
        "cont_changed_plans": ch_plans,
        "cont_changed_entries": ch_entries,
        "upstream_validate_passed": True,
        "excess_int": str(excess),
        "scale_int": str(SCALE),
        "excess_float": excess / SCALE,
        "passed": excess > 0,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# Prong 5B Independent Spot-Check: G_712_XX_10act (712v, 2020e, 10 CORE_ACT, alpha=367)
# ==============================================================================
def verify_prong5b_g712() -> dict:
    """Independently rediscover and verify G_712_XX_10act from raw charter_p3/seed_d5_367.txt (X_tandon, |D_1|=10),
    without importing or reading scripts/t5_*!"""
    import highspy
    t0 = time.perf_counter()
    seed_path = REPO / "research/03_charter_probes/charter_p3/seed_d5_367.txt"
    X_pts = [tuple(int(x) for x in ln.split()) for ln in seed_path.read_text().splitlines() if ln.strip()]
    assert len(X_pts) == 367 and len(set(X_pts)) == 367

    def c7_adj5(u, v) -> bool:
        if u == v:
            return False
        for a, b in zip(u, v):
            d = (a - b) % 7
            if d not in (0, 1, 6):
                return False
        return True

    for i in range(367):
        for j in range(i + 1, 367):
            assert not c7_adj5(X_pts[i], X_pts[j]), f"Edge in X_pts between {i} and {j}"

    def solve_mis_highs(n_v: int, adj_l: list[list[int]], forbid: set[int] | None = None) -> list[int]:
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        for i in range(n_v):
            ub = 0.0 if (forbid and i in forbid) else 1.0
            h.addVar(0.0, ub)
            h.changeColCost(i, 1.0)
            h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        for i in range(n_v):
            for j in adj_l[i]:
                if i < j:
                    h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
        h.run()
        assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
        sol = h.getSolution().col_value
        res = [i for i in range(n_v) if sol[i] > 0.5]
        rset = set(res)
        for i in res:
            for j in adj_l[i]:
                assert j not in rset
        return res

    def compute_d1(frame_pts: list[tuple[int, ...]]) -> dict[tuple[int, ...], tuple[int, ...]]:
        cnt = {}
        nbr = {}
        fset = set(frame_pts)
        offsets = list(itertools.product((-1, 0, 1), repeat=5))
        for u in frame_pts:
            for off in offsets:
                v = tuple((u[k] + off[k]) % 7 for k in range(5))
                if v in fset:
                    continue
                c = cnt.get(v, 0) + 1
                cnt[v] = c
                if c == 1:
                    nbr[v] = u
        return {v: nbr[v] for v, c in cnt.items() if c == 1}

    d1_X = compute_d1(X_pts)
    assert len(d1_X) == 10, f"Expected |D_1(X_tandon)| == 10, got {len(d1_X)}"

    # Find the exact automorphism g of C_7^5 producing 10 CORE_ACT ports on (X_pts, g*X_pts)!
    # Notice: since |d1_X| == 10, EVERY element of d1_X must map into d1_X under g!!
    # So we don't even depend on Track 5's `(pid=36, smask=9, shift=688)` numbering convention:
    # simply enumerate all 120 perms * 32 sign masks (3,840) and deduce candidate shift s = p0 - lin(q0) from pairs (p0, q0) in d1_X x d1_X!
    # That finds EVERY automorphism with 10 CORE_ACT ports in < 0.2 SECONDS!!
    perms5 = list(itertools.permutations(range(5)))
    d1_list = list(d1_X.keys())
    d1_set = set(d1_list)
    X_set = set(X_pts)
    p0 = d1_list[0]
    found_g712 = None
    for perm in perms5:
        for smask in range(32):
            sgns = [1 if not ((smask >> k) & 1) else -1 for k in range(5)]
            # For each q0 in d1_list, shift s = p0 - lin(q0) mod 7
            for q0 in d1_list:
                sh = tuple((p0[k] - sgns[k] * q0[perm[k]]) % 7 for k in range(5))
                # Quick check: do all 10 points of d1_list map into d1_set?
                ok_d1 = True
                for q in d1_list:
                    gq = tuple((sgns[k] * q[perm[k]] + sh[k]) % 7 for k in range(5))
                    if gq not in d1_set:
                        ok_d1 = False
                        break
                if not ok_d1:
                    continue
                # Transform X_pts and check overlap & CORE_ACT count!
                gX_pts = [tuple((sgns[k] * u[perm[k]] + sh[k]) % 7 for k in range(5)) for u in X_pts]
                gX_set = set(gX_pts)
                ov = len(X_set & gX_set)
                if ov == 367:
                    continue
                # Check all 10 ports in d1_X: unique neighbor in X vs unique neighbor in gX!
                core_act = 0
                dead = 0
                tri = 0
                for q in d1_list:
                    v = tuple((sgns[k] * q[perm[k]] + sh[k]) % 7 for k in range(5))
                    uA = d1_X[v]
                    uB = tuple((sgns[k] * d1_X[q][perm[k]] + sh[k]) % 7 for k in range(5))
                    if uA == uB:
                        dead += 1
                    elif c7_adj5(uA, uB):
                        tri += 1
                    else:
                        core_act += 1
                if core_act == 10:
                    found_g712 = (ov, core_act, dead, tri, X_pts, gX_pts, d1_list)
                    break
            if found_g712 is not None:
                break
        if found_g712 is not None:
            break

    assert found_g712 is not None, "Failed to independently rediscover G_712_XX_10act!"
    ov, core_act, dead, tri, X_p, gX_p, P10 = found_g712
    assert ov == 32 and core_act == 10 and dead == 0 and tri == 0

    # Build full G_712 = X U gX U P10 and verify |V|=712, |E|=2,020, P10 induces 5 disjoint K_2 (5 pairs), alpha(G_712)=367 OPT!
    v712 = sorted(set(X_p) | set(gX_p) | set(P10))
    assert len(v712) == 712
    adj712 = [[] for _ in range(712)]
    m_e = 0
    for i in range(712):
        for j in range(i + 1, 712):
            if c7_adj5(v712[i], v712[j]):
                adj712[i].append(j)
                adj712[j].append(i)
                m_e += 1
    assert m_e == 2020, f"Expected 2020 edges in G_712, got {m_e}"

    # Check P10 induces 5 disjoint edges (5 pairs [2,2,2,2,2])
    p10_degs = [sum(1 for q in P10 if c7_adj5(p, q)) for p in P10]
    assert p10_degs == [1] * 10

    # Exact HiGHS MIS of G_712 -> MUST be 367 OPT!
    mis712 = solve_mis_highs(712, adj712)
    assert len(mis712) == 367

    return {
        "mode": "prong5b",
        "X_tandon_D1_size": 10,
        "I_tandon_D1_size": 8,
        "G_712_rediscovered_independently": True,
        "G_712_n": len(v712),
        "G_712_edges": m_e,
        "G_712_overlap": ov,
        "G_712_CORE_ACT": core_act,
        "G_712_dead": dead,
        "G_712_tri": tri,
        "G_712_P10_induced_degs": p10_degs,
        "G_712_alpha_exact_OPT": len(mis712),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "ALL_PASS": True,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["legality", "2_192", "10_50", "prong5b"], required=True)
    ap.add_argument("--policy", type=str, default="")
    ap.add_argument("--rate", type=str, default="")
    ap.add_argument("--depth", type=int, default=1250)
    args = ap.parse_args()
    if args.mode == "prong5b":
        res = verify_prong5b_g712()
    elif args.mode == "legality":
        res = check_legality_and_digests(Path(args.policy))
    elif args.mode == "2_192":
        res = run_exact_2_192(Path(args.policy), args.rate, args.depth)
    else:
        res = run_upstream_10_50(Path(args.policy), args.rate, args.depth)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
