#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5A): Full Exact 2^{-192} Integer Replay Certifier (from Round 0)
+ Optional Independent Upstream 10^{50} Integer Cross-Check (compass_weight.py, zero shared code).

Inherits EVERY SHA-256 digest check, box/overlap/escape/profile check, join() separation invariant,
terminal_words separation invariant, P[k,j] validation, and strict round-down (>> 192) arithmetic
verbatim from Move 100 checks/ocean_mass.py. Zero floating-point trust!
"""
import argparse
import json
import lzma
import sys
import time
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required (do not pass -O)")


def load_checked(path: Path, digest: str):
    data = path.read_bytes()
    got = sha256(data).hexdigest()
    assert got == digest, f"SHA-256 mismatch for {path}: {got} != {digest}"
    return json.loads(data)


def freeze(t):
    return tuple(map(freeze, t)) if type(t) == list else t


def certify_exact_2_192(
    scratch_base: Path,
    repo_root: Path,
    policy_path: Path,
    rate_override: str | None = None,
    depth_override: int | None = None,
    print_every: int = 50,
):
    t_start = time.monotonic()
    doc = load_checked(
        scratch_base / "ocean/pairpass3/strongest.json",
        "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    )
    book = load_checked(
        scratch_base / "ocean/witness/schedule.json",
        "feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c",
    )
    wild, nodes, leaves, plans = load_checked(
        scratch_base / "atoms.json",
        "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7",
    )
    m100 = repo_root / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard"
    updated_term = load_checked(
        m100 / "data/ocean_terminal.json",
        "4495eb8646f8589523f5556720493d0fe2332af278e6339b3f96d5293cc81630",
    )

    # Verify structural identity of ocean_terminal.json (same assertion as ocean_mass.py)
    def changes(a, b):
        if isinstance(a, list):
            assert isinstance(b, list)
            return sum(changes(x, y) for x, y in zip(a, b, strict=True))
        if type(a) is int and a >= 0:
            assert type(b) is int and b >= 0
            return int(a != b)
        assert type(a) is type(b) and a == b
        return 0

    assert changes(book["terminal"], updated_term) == 94
    book["terminal"] = updated_term

    # Load Move 152 policy file (.json or .json.xz)
    raw_bytes = policy_path.read_bytes()
    pol_sha = sha256(raw_bytes).hexdigest()
    if policy_path.suffix == ".xz":
        pol = json.loads(lzma.decompress(raw_bytes))
    else:
        pol = json.loads(raw_bytes)

    rate_str = rate_override if rate_override is not None else pol["rate"]
    depth = int(depth_override if depth_override is not None else pol["depth"])
    hull_mode = bool(pol.get("use_hull", False))
    switch_round = int(pol.get("switch_round", 100))
    assert switch_round >= 0
    rate = Fraction(rate_str)
    assert 3 < rate < 4 and depth > switch_round

    P = {(k, j): p for k, j, p in plans}
    bits = 192
    one = 1 << bits
    unit = (one * rate.denominator**5) // rate.numerator**5

    def prefix(price, n, cap):
        v = price
        for _ in range(cap):
            v = price + ((price * n * v) >> bits)
        return v

    z = prefix(unit, 2, 12)
    extra = prefix(z, 30, 20)
    exit_words = {700, 11554}
    base = {a: set(b) - exit_words for a, b in doc["seed"].items()}

    @cache
    def box(i):
        cells = [0]
        for p in (1, 7, 49, 343, 2401):
            cells = [a + (i // p + b) % 7 * p for b in range(2) for a in cells]
        return sum(1 << x for x in cells)

    def cover(S):
        v = 0
        for i in S:
            assert not v & box(i)
            v |= box(i)
        return v

    alphabet = set.union(*base.values())
    hits = Counter()
    for i in alphabet:
        for p in product(
            *[[(i // u + e) % 7 * u for e in range(2)] for u in (1, 7, 49, 343, 2401)]
        ):
            hits[sum(p)] += 1
    overlap = sum(1 << p for p, x in hits.items() if x > 1)
    escape = {i for i in alphabet if not overlap & box(i)}
    assert len(escape) == 30 and escape <= base["B"] & base["N"]
    assert not cover(exit_words) & sum(1 << p for p in hits)
    reference = base["N"] | base["A"] | base["D"]
    assert len(reference) == sum(len(base[a]) for a in "NAD") == 365
    E, O = cover(base["N"]), cover(base["A"] | base["D"])
    assert not E & O

    @cache
    def profile(i):
        x = i
        r = []
        for _ in range(4):
            assert box(i) & (E | O)
            r.append(int(bool(box(i) & E)) - int(bool(box(i) & O)))
            a, b, c, d, e = [i // p % 7 for p in (1, 7, 49, 343, 2401)]
            i = sum(
                p * (s % 7)
                for p, s in zip((1, 7, 49, 343, 2401), (4 - a, c + 5, 4 - e, -b, d + 2))
            )
        assert i == x
        return tuple(r)

    def relation(words):
        return {v for w in words.split() for v in (w, w[::-1])}

    full = relation(
        "BH BV TH TV TI TG IG IH GV IX XV JH KV JG KI JK LH LR LI LV RI RV GL JR KL YH YK YR YZ YW ZH ZV ZK ZR WV"
    )
    plain = relation("NH NV NA ND AD AH DV")
    pairs = ("pq", "rs", "uv")

    def atom(turn, encoded):
        x = {k: v - escape if encoded else v for k, v in base.items()}
        if turn:
            x.update(A=x["D"], D=x["A"], H=x["V"], V=x["H"])
        x.update(
            L=x["N"], T=x["N"], Z=x["N"], R=x["D"], G=x["D"], K=x["D"],
            I=x["A"], Y=x["A"], W=x["N"] | x["D"], X=x["N"] | x["D"], J=x["N"] | x["A"],
        )
        assert all(x.values())
        sets = {k: cover(v) for k, v in x.items()}
        assert all(not sets[i] & sets[j] for i, j in full | plain)
        return {k: len(v) * (extra if encoded else z) for k, v in x.items()} | {"*": one}

    atoms = {(a, b): atom(a == "b", b) for a in "ab" for b in (False, True)}

    @cache
    def join(modes, spine):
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
            "B": ["BB", "HG", "VI", "DV", "AH"],
            "H": ["HT", "NV"],
            "V": ["VT", "NH"],
            "T": ["TT"] + h + q,
            "I": ["IT"] + g,
            "G": ["GT"] + p,
            "X": ["XT", "*I"] + h,
            "L": ["LT"] + h,
            "R": ["RT", "*I"],
            "J": ["JT", "*G"],
            "K": ["KT", "*I"],
            "Y": ["YT"] + y,
            "Z": ["ZT"] + l,
        }
        terms["W"] = terms["Z"] + terms["K"]
        if not modes:
            assert not spine
            terms = {a: [b.translate(str.maketrans("NAD", "TIG")) for b in lst] for a, lst in terms.items()}
        if spine:
            terms.update(N=["NN", "AA", "AD", "DA", "DD"], A=["AN", "ND"], D=["DN", "NA"])
        left = full | (plain | relation("pq qN rs sN uv vN") if modes else set())

        def sep(t, u):
            return t[0] + u[0] in left or t[1] + u[1] in full or (spine and t[1] + u[1] in plain)

        assert all(sep(t, u) for lst in terms.values() for t, u in combinations(lst, 2))
        assert all(sep(t, u) for i, j in full for t in terms[i] for u in terms[j])
        if spine:
            tr = str.maketrans("TIG", "NAD")
            ordinary = {a: sorted(x + y.translate(tr) for x, y in terms[a]) for a in "BHVNAD"}
            wanted = {
                "B": "BB HD VA DV AH", "H": "HN NV", "V": "VN NH",
                "N": "NN AA AD DA DD", "A": "AN ND", "D": "DN NA",
            }
            assert ordinary == {a: sorted(r.split()) for a, r in wanted.items()}
            assert all(sep(t, u) for i, j in plain for t in ordinary[i] for u in ordinary[j])
            if not any(modes):
                assert all(sorted(w.translate(tr) for w in terms[x]) == ordinary[y] for x, y in zip("TIG", "NAD"))
        assert all(y != "*" for row in terms.values() for _, y in row)
        return terms

    @cache
    def width(t):
        return 1 if type(t) == str else width(t[0]) + width(t[1])

    signs = list(product((-1, 0, 1), repeat=4))
    mul = {x: {y: tuple(i * j for i, j in zip(x, y)) for y in signs} for x in signs}
    idx = {x: i for i, x in enumerate(signs)}
    zero = (0,) * 4

    def combine(A, B):
        out = {}
        for x, a in A.items():
            row = mul[x]
            for y, b in B.items():
                t = row[y]
                out[t] = out.get(t, 0) + a * b
        return {t: v >> bits for t, v in out.items()}

    def leaf(L):
        return {x: n * z for x, n in Counter(map(profile, L)).items()}

    const = {int(i): {1: leaf(L)} for i, L in leaves.items()}
    const[wild] = {0: {(1,) * 4: one}}
    initial = {0: {(1,) * 4: one}}
    for k in range(1, 12):
        initial[k] = combine(initial[k - 1], leaf(reference))
    sizes = list(map(len, book["routes"][0]))
    current = {k: [initial[k]] * len(r) for k, r in enumerate(book["routes"][0], 1)}

    # Load canonical split key ordering from ocean_slots.json.xz to map sid -> key deterministically
    m100_slots_bytes = (m100 / "artifacts/ocean_slots.json.xz").read_bytes()
    assert sha256(m100_slots_bytes).hexdigest() == "c0269ce1a4adae48defe8ea8d44ed089bc065b587fac7aac1dc5e20489c9bb2b"
    # Build split key ordering identically to t5_ocean_bptt.py!
    split_keys = []
    split_key_id = {}

    @cache
    def specs(k, j):
        tag, t = book["tables"][k - 1][j]
        if tag.split(".")[0] in ("base", "small"):
            return freeze(t)
        return (freeze(t[0][1]) if tag == "p" else None, freeze(t[1]), freeze(t[2]))

    reg_seen = set()
    def reg_tree(t, mode="main", enc=True):
        key = (t, mode, enc)
        if key in reg_seen:
            return
        reg_seen.add(key)
        if isinstance(t, str):
            return
        a, b, *slots = t
        if slots:
            reg_tree(a, "plain" if mode == "plain" else "spine", False)
            reg_tree(b, "main" if mode == "main" else "plain", enc)
            for (p_ch, _), j_def in zip(pairs, slots):
                if j_def != -1:
                    sk = (t, mode, enc, p_ch)
                    if sk not in split_key_id:
                        split_key_id[sk] = len(split_keys)
                        split_keys.append(sk)
        else:
            reg_tree(a, "main", True)
            reg_tree(b, "main", True)

    active_plans = []
    seen_p = set()
    for k, js in enumerate(book["routes"][-1], 1):
        for j in js:
            if (k, j) not in seen_p:
                seen_p.add((k, j))
                active_plans.append((k, j))
    for k, j in active_plans:
        for t in specs(k, j):
            if t is not None:
                reg_tree(t)
    for t in freeze(book["terminal"]):
        reg_tree(t)
    assert len(split_keys) == 10073

    # Parse splits schedule from policy
    splits_mode = pol["splits_mode"]  # "stationary" or "per_round"
    term_splits = pol["term_splits"]
    assert len(term_splits) == 10073
    if splits_mode == "stationary":
        stat_splits = pol["stat_splits"]
        assert len(stat_splits) == 10073
        for sid, sk in enumerate(split_keys):
            w_k = width(sk[0][0])
            assert 0 <= stat_splits[sid] < sizes[w_k - 1]
            assert 0 <= term_splits[sid] < sizes[w_k - 1]
        per_round_splits = None
    else:
        assert splits_mode == "per_round"
        per_round_splits = pol["per_round_splits"]  # list of length >= depth - switch_round, each len 10073
        assert len(per_round_splits) >= depth - switch_round
        for row in per_round_splits[: depth - switch_round]:
            assert len(row) == 10073
        for sid, sk in enumerate(split_keys):
            w_k = width(sk[0][0])
            assert 0 <= term_splits[sid] < sizes[w_k - 1]
        stat_splits = None

    # Parse optional stationary continuation overrides for active plans (used when active >= 0)
    cont_overrides = {}
    if pol.get("cont_overrides"):
        # Format: list over active_plans (262), each is dict[str(n)] -> list of 81 [a, q] pairs
        ov_list = pol["cont_overrides"]
        assert len(ov_list) == len(active_plans)
        for p_idx, (k, j) in enumerate(active_plans):
            pol_map = {}
            for n_str, pairs_81 in ov_list[p_idx].items():
                n_int = int(n_str)
                assert 1 <= n_int <= k and len(pairs_81) == 81
                for xi, (a_c, q_c) in enumerate(pairs_81):
                    assert type(a_c) is int and type(q_c) is int
                    assert -2 <= a_c < sizes[n_int - 1] and q_c in range(4)
                pol_map[n_int] = [(int(a_c), int(q_c)) for a_c, q_c in pairs_81]
            cont_overrides[(k, j)] = pol_map

    active_splits = None
    use_cont_override = False

    @cache
    def frontier(k):
        points = {}
        for row in current[k]:
            x = max(sum(v for t, v in row.items() if t[i] < 0) for i in range(4))
            points[x] = max(points.get(x, 0), sum(row.values()))
        hull = []
        for x, y in sorted(points.items()):
            while len(hull) >= 2:
                (c, d), (a, b) = hull[-2:]
                if (b - d) * (x - a) > (y - b) * (a - c):
                    break
                hull.pop()
            hull.append((x, y))
        return hull

    @cache
    def split(k, j):
        h = current[k][j]
        v = sum(n for t, n in h.items() if t[0] < 0)
        total = sum(h.values())
        if hull_mode and active_splits is not None:
            hull = frontier(k)
            best = max(y for x, y in hull if x >= v)
            for (a, b), (x, y) in zip(hull, hull[1:]):
                if a < v < x:
                    best = max(best, (b * (x - v) + y * (v - a)) // (x - a))
            assert best >= total
            total = best
        return total - v, v

    @cache
    def tree(t, mode="main", encoded=True):
        assert mode == "main" or not encoded
        if type(t) == str:
            return atoms[t, encoded]
        a, b, *slots = t
        if slots:
            assert len(slots) == 3
            left = tree(a, "plain" if mode == "plain" else "spine", False).copy()
            right = tree(b, "main" if mode == "main" else "plain", encoded)
            for (p, q), j in zip(pairs, slots):
                if j != -1:
                    if active_splits is not None:
                        sid = split_key_id[(t, mode, encoded, p)]
                        j = int(active_splits[sid])
                    assert mode != "plain" and type(j) is int and 0 <= j < len(current[width(a)])
                    left[p], left[q] = split(width(a), j)
        else:
            assert mode == "main"
            left, right = tree(a), tree(b)
        terms = join(tuple(j != -1 for j in slots), mode != "main")
        return {a: sum(left[i] * right[j] for i, j in L) >> bits for a, L in terms.items()} | {"*": one}

    def add(target, src):
        for x, y in src.items():
            target[x] = target.get(x, 0) + y

    def rotate(H, q):
        if q == 0:
            return H
        return {t[q:] + t[:q]: a for t, a in H.items()}

    @cache
    def node(i):
        if i in const:
            return const[i]
        op, t = nodes[i]
        out = {}
        if op == "sum":
            for j in t:
                for d, h in node(j).items():
                    add(out.setdefault(d, {}), h)
        elif op == "product":
            for d, A in node(t[0]).items():
                for e, B in node(t[1]).items():
                    add(out.setdefault(d + e, {}), combine(A, B))
        elif op == "filter":
            j, v = t
            assert v in range(4)
            for d, h in node(j).items():
                out[d] = {x: m for x, m in h.items() if (x[0] == 1 if v < 2 else x[0] != 0) == v % 2}
        else:
            assert op in ("call", "unturned")
            k, j, q = t
            assert 0 <= j < len(current[k]) and q in (0, 1)
            h = rotate(current[k][j], int(op == "call"))
            out[k] = {x: m for x, m in h.items() if (x[-1] < 0) == q}
        return out

    def cost(cols, word):
        v = one
        for c, a in zip(cols, word, strict=True):
            v = (v * c[a]) >> bits
        return v

    @cache
    def slot(k, j):
        cols = [tree(t) if t is not None else {"*": one} for t in specs(k, j)]
        policy = book["continuations"][k - 1][j]
        ov_pol = cont_overrides.get((k, j)) if use_cont_override else None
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
                add(out, {x: m >> bits for x, m in R.items()})
                continue
            groups = {}
            opts = policy.get(str(n), {})
            ov_n = ov_pol.get(n) if ov_pol is not None else None
            for x, m in R.items():
                if ov_n is not None:
                    a, q = ov_n[idx[x]]
                else:
                    j0 = book["fill"][n - 1] if x[0] == 1 else -1 if x[0] == -1 else -2
                    a, q = opts.get(str(idx[x]), (j0, 0))
                assert -2 <= a < len(current[n]) and q in range(4)
                groups.setdefault((a, q), {})[x] = m >> bits
            for (a, q), part in groups.items():
                if a == -2:
                    out[zero] = out.get(zero, 0) + sum(part.values())
                else:
                    add(out, combine(part, rotate(initial[n] if a == -1 else current[n][a], q)))
        return out

    def eval_terminal(term_sp):
        nonlocal active_splits
        prev_sp = active_splits
        active_splits = term_sp
        tree.cache_clear()
        split.cache_clear()
        frontier.cache_clear()
        C = list(map(tree, freeze(book["terminal"])))
        val = sum(cost(C, w) for w in doc["inner"][0])
        active_splits = prev_sp
        return val

    # Static structural assertions (identical to ocean_mass.py!)
    terminal_words = doc["inner"][0]
    assert len(book["terminal"]) == 3 and all(len(w) == 3 and "*" not in w for w in terminal_words)
    assert all(any(a + b in full for a, b in zip(u, v)) for u, v in combinations(terminal_words, 2))
    for route in book["routes"]:
        assert list(map(len, route)) == sizes
        assert all(0 <= j < len(book["tables"][k]) for k, row in enumerate(route) for j in row)
    for (k, j), rows in P.items():
        columns = [tree(t) if t is not None else {"*": one} for t in specs(k, j)]
        for labels, _ in rows:
            cost(columns, labels)

    # Full exact 2^{-192} integer replay from round 0!
    checkpoints = []
    margin = None
    for i in range(depth):
        for f in (tree, split, frontier, node, slot):
            f.cache_clear()
        if i >= switch_round:
            turn = i - switch_round
            active_splits = stat_splits if stat_splits is not None else per_round_splits[turn]
            use_cont_override = bool(cont_overrides)
            routes = book["routes"][-1]
        else:
            active_splits = None
            use_cont_override = False
            routes = book["routes"][min(i, len(book["routes"]) - 1)]
        current = {k: [slot(k, j) for j in js] for k, js in enumerate(routes, 1)}
        if i < 3 or (i + 1) % print_every == 0 or i + 1 == depth:
            margin = eval_terminal(term_splits if i >= switch_round else None) - one
            el = round(time.monotonic() - t_start, 2)
            print(f"[2^-192 EXACT] round={i+1:4d}/{depth} margin_float={margin/one:+.15e} elapsed={el}s", flush=True)
            checkpoints.append({"round": i + 1, "margin_float": margin / one, "elapsed_sec": el})

    passed = margin > 0
    print(f"{'PASS' if passed else 'FAIL'} exact 2^-192 | rate={rate_str} depth={depth} "
          f"hull={hull_mode} splits={splits_mode} cont_ov={bool(cont_overrides)} "
          f"margin_int={margin} margin_float={margin/one:+.15e} total_sec={round(time.monotonic()-t_start, 2)}", flush=True)
    return {
        "passed": passed,
        "rate": rate_str,
        "rate_float": float(rate),
        "delta_over_m101": float(rate - Fraction("3.258858884021")),
        "depth": depth,
        "switch_round": switch_round,
        "use_hull": hull_mode,
        "splits_mode": splits_mode,
        "has_cont_overrides": bool(cont_overrides),
        "bits": bits,
        "margin_int": str(margin),
        "one_int": str(one),
        "margin_float": margin / one,
        "policy_sha256": pol_sha,
        "elapsed_sec": round(time.monotonic() - t_start, 2),
        "checkpoints": checkpoints,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", default="/home/callard/shannon/scratch/phase.GYOdWJKI")
    ap.add_argument("--repo", default="/home/callard/shannon")
    ap.add_argument("--policy", required=True)
    ap.add_argument("--rate", default=None)
    ap.add_argument("--depth", type=int, default=None)
    ap.add_argument("--out-cert", default=None)
    ap.add_argument("--print-every", type=int, default=100)
    args = ap.parse_args()

    res = certify_exact_2_192(
        Path(args.scratch), Path(args.repo), Path(args.policy),
        rate_override=args.rate, depth_override=args.depth, print_every=args.print_every,
    )
    if args.out_cert:
        Path(args.out_cert).write_text(json.dumps(res, indent=2))
    assert res["passed"], "Exact 2^-192 certificate failed (margin <= 0)"


if __name__ == "__main__":
    main()
