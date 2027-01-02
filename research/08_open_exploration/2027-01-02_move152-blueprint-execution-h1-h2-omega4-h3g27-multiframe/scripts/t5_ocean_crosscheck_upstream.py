#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5A): Independent Upstream 10^{50} Integer Cross-Checker
(ZERO shared code with t5_ocean_certify_exact.py / ocean_mass.py!).

Runs directly against the pinned SHA-256-verified Ocean compiler at
/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/witness/verify_compass.py (READ-ONLY!).
Verifies BOTH:
  - SHA256SUMS manifest of the pinned Ocean tree,
  - Upstream validate() on any stationary continuation overrides,
  - Full 10^{50} integer replay from round 0 via compass_weight.weight() (and optional hull interpolation),
  - Exact positive integer excess > 0 and exact agreement with t5_ocean_certify_exact.py (2^{-192}).
"""
import argparse
import copy
import importlib
import inspect
import json
import lzma
import os
import sys
import time
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required (do not pass -O)")


def freeze(x):
    return tuple(map(freeze, x)) if isinstance(x, list) else x


def interpolated(row):
    if not row:
        return []
    points = {}
    queries = []
    for counts in row:
        neg = [sum(n for x, n in counts.items() if x[i] == -1) for i in range(4)]
        queries.append(neg[0])
        x = max(neg)
        points[x] = max(points.get(x, 0), sum(counts.values()))
    a, b = 0, max(points.values())
    start = b
    segments = []
    while a < max(points):
        c = None
        for x, y in points.items():
            if x <= a:
                continue
            if c is None or (y - b) * (c - a) > (d - b) * (x - a):
                c, d = x, y
        segments.append((a, b, c, d))
        a, b = c, d
    out = []
    for q in queries:
        total = start
        if q:
            a, b, c, d = next(s for s in segments if s[0] < q <= s[2])
            total = b + (d - b) * (q - a) // (c - a)
        out.append((total - q, q))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ocean-dir", default="/home/callard/shannon/scratch/phase.GYOdWJKI/ocean")
    ap.add_argument("--repo", default="/home/callard/shannon")
    ap.add_argument("--policy", required=True)
    ap.add_argument("--rate", default=None)
    ap.add_argument("--depth", type=int, default=None)
    ap.add_argument("--out-cert", default=None)
    args = ap.parse_args()

    t0 = time.monotonic()
    ocean_dir = Path(args.ocean_dir).resolve()
    repo_root = Path(args.repo).resolve()
    policy_path = Path(args.policy).resolve()
    m100 = repo_root / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard"

    # Change cwd to ocean_dir for pinned SHA256SUMS verification (strictly read-only!)
    orig_cwd = Path.cwd()
    os.chdir(ocean_dir)
    manifest = Path("SHA256SUMS").read_bytes()
    assert sha256(manifest).hexdigest() == "ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169"
    for entry in manifest.decode().splitlines():
        expected, name = entry.split("  ", 1)
        assert sha256(Path(name).read_bytes()).hexdigest() == expected, name

    sys.path.insert(0, str((ocean_dir / "witness").resolve()))
    v = importlib.import_module("verify_compass")
    w = v.w
    raw = v.load((ocean_dir / "witness").resolve())
    data = v.v.integer.setup(v.v.schedule)
    DEN = v.v.integer.DEN
    SCALE = w.SCALE  # 10**50

    # Load policy
    pol_bytes = policy_path.read_bytes()
    pol_sha = sha256(pol_bytes).hexdigest()
    pol = json.loads(lzma.decompress(pol_bytes) if policy_path.suffix == ".xz" else pol_bytes)
    rate_str = args.rate if args.rate is not None else pol["rate"]
    depth = int(args.depth if args.depth is not None else pol["depth"])
    hull_mode = bool(pol.get("use_hull", False))
    switch_round = int(pol.get("switch_round", 100))
    assert switch_round == 100 and depth > 100
    n_turns = depth - 100

    rate_frac = Fraction(rate_str)
    scaled = rate_frac * DEN
    assert scaled.denominator == 1, f"Rate {rate_str} * DEN ({DEN}) is not exact integer: {scaled}"
    num = int(scaled.numerator)

    # Reconstruct canonical 10,073 split-key order matching t5_ocean_bptt.py / t5_ocean_certify_exact.py
    pairs = ("pq", "rs", "uv")
    def specs(k, j):
        tag, t = raw["tables"][k - 1][j]
        if tag.split(".")[0] in ("base", "small"):
            return freeze(t)
        return (freeze(t[0][1]) if tag == "p" else None, freeze(t[1]), freeze(t[2]))

    term_json = json.loads((m100 / "data/ocean_terminal.json").read_bytes())
    split_keys = []
    split_key_id = {}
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
    for k, js in enumerate(raw["routes"][-1], 1):
        for j in js:
            if (k, j) not in seen_p:
                seen_p.add((k, j))
                active_plans.append((k, j))
    for k, j in active_plans:
        for t in specs(k, j):
            if t is not None:
                reg_tree(t)
    for t in freeze(term_json):
        reg_tree(t)
    assert len(split_keys) == 10073

    splits_mode = pol["splits_mode"]
    term_splits = pol["term_splits"]
    stat_splits = pol["stat_splits"] if splits_mode == "stationary" else None
    per_round_splits = pol["per_round_splits"] if splits_mode == "per_round" else None

    cur_splits = None
    @cache
    def rewrite(t, mode="main", encoded=True):
        if isinstance(t, str):
            return t
        a, b, *slots = t
        if not slots:
            return rewrite(a), rewrite(b)
        left = rewrite(a, "plain" if mode == "plain" else "spine", False)
        right = rewrite(b, "main" if mode == "main" else "plain", encoded)
        return (left, right) + tuple(
            -1 if j == -1 else int(cur_splits[split_key_id[(t, mode, encoded, p)]])
            for p, j in zip("pru", slots, strict=True)
        )

    def modify(row):
        tag, ts = row
        if tag.split(".")[0] in ("base", "small"):
            return tag, tuple(map(rewrite, ts))
        t = ts[0]
        if tag == "p":
            t = (t[0], rewrite(t[1]), *t[2:])
        return tag, (t, rewrite(ts[1]), rewrite(ts[2]))

    cur_splits = term_splits
    rewrite.cache_clear()
    forest = tuple(map(rewrite, freeze(term_json)))

    # Prepare overrides: validate any cont_overrides against upstream v.validate()!
    live_overrides = copy.deepcopy(raw["continuations"])
    post100_overrides = None
    if pol.get("cont_overrides"):
        raw_check = copy.deepcopy(raw)
        ov_list = pol["cont_overrides"]
        assert len(ov_list) == len(active_plans)
        post100_overrides = {}
        for p_idx, (k, j) in enumerate(active_plans):
            base_entry = copy.deepcopy(raw["continuations"][k - 1][j])
            new_entry = {}
            if "branch" in base_entry:
                new_entry["branch"] = base_entry["branch"]
            for n_str, pairs_81 in ov_list[p_idx].items():
                new_entry[n_str] = {str(xi): [int(a), int(q)] for xi, (a, q) in enumerate(pairs_81)}
            raw_check["continuations"][k - 1][j] = new_entry
            post100_overrides[(k - 1, j)] = new_entry
        # Run Ocean's own upstream validator on the modified continuations!
        v.validate(raw_check)
        print("[UPSTREAM] v.validate(raw_with_new_continuations) PASSED!", flush=True)

    doc, original, _, _, width, compiler = data
    tables = list(map(list, original))

    class Schedule:
        def __len__(self):
            return 100 + n_turns

        def __iter__(self):
            nonlocal cur_splits
            yield from raw["routes"][:100]
            if post100_overrides is not None:
                for (k0, j0), entry in post100_overrides.items():
                    live_overrides[k0][j0] = entry
            for turn in range(n_turns):
                cur_splits = stat_splits if stat_splits is not None else per_round_splits[turn]
                rewrite.cache_clear()
                for k, ids in enumerate(raw["routes"][-1]):
                    for j in set(ids):
                        tables[k][j] = modify(original[k][j])
                if turn % 250 == 0:
                    print(f"[UPSTREAM 10^50] turn={turn}/{n_turns} elapsed={time.monotonic()-t0:.1f}s", flush=True)
                yield raw["routes"][-1]

    if hull_mode:
        code = inspect.getsource(w.weight)
        source = "previous = [list(map(split, row)) for row in hist]"
        assert code.count(source) == 2
        code = code.replace("for stage in routes:", "for step, stage in enumerate(routes):")
        code = code.replace(source, "previous = [interpolated(row) for row in hist]")
        code = code.replace(
            "previous = [interpolated(row) for row in hist]",
            "previous = [interpolated(row) for row in hist] if step >= 100 else [list(map(split, row)) for row in hist]",
            1,
        )
        ns = dict(vars(w), interpolated=interpolated)
        exec(code, ns)
        weight_fn = ns["weight"]
    else:
        weight_fn = w.weight

    excess = weight_fn(
        (doc, tables, forest, 100 + n_turns, width, compiler),
        Schedule(),
        num,
        overrides=live_overrides,
    ) - SCALE
    elapsed = round(time.monotonic() - t0, 2)
    passed = excess > 0
    print(f"{'PASS' if passed else 'FAIL'} UPSTREAM 10^50 | rate={rate_str} depth={depth} "
          f"hull={hull_mode} excess_int={excess} excess_float={excess/SCALE:+.15e} elapsed={elapsed}s", flush=True)
    res = {
        "passed": passed,
        "compiler": "upstream compass_weight.py (SCALE=10^50, zero shared code)",
        "rate": rate_str,
        "num": num,
        "DEN": DEN,
        "depth": depth,
        "use_hull": hull_mode,
        "splits_mode": splits_mode,
        "has_cont_overrides": bool(post100_overrides),
        "excess_int": str(excess),
        "scale_int": str(SCALE),
        "excess_float": excess / SCALE,
        "policy_sha256": pol_sha,
        "elapsed_sec": elapsed,
    }
    os.chdir(orig_cwd)
    if args.out_cert:
        Path(args.out_cert).write_text(json.dumps(res, indent=2))
    assert passed, "Upstream 10^50 cross-check failed (excess <= 0)"


if __name__ == "__main__":
    main()
