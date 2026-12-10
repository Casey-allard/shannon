"""Replay the two-source width experiment against two pinned source checkouts."""
import argparse
import hashlib
import importlib
import itertools
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


AHMED_REV = "312ee77f931dfef8236a60d63e6828c9f71e71d8"
SPARKS_REV = "708730d9ba17032513c8e515c315d2201c7fe967"
AHMED_BOOK_HASH = "e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95"
X002_HASH = "e50245bf8d594265c91cc90c134feca20cec0a47618e0d6f308c0d1d8c73fcf1"
WINNER_SPARKS = (3, 5, 6, 8)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def pin(checkout, revision):
    head = subprocess.check_output(
        ["git", "-C", checkout, "rev-parse", "HEAD"], text=True
    ).strip()
    check(head == revision, f"Wrong checkout revision for {checkout}")
    subprocess.run(["git", "-C", checkout, "diff", "--exit-code", "HEAD"], check=True)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_books(path, wanted_hash):
    check(digest(path) == wanted_hash, f"Physical input digest mismatch for {path}")
    return json.loads(path.read_bytes())


def side_profiles(doc):
    return {int(k): tuple(map(int, v)) for k, v in doc.items()}


def terminal_volume(api, rect, seed, rule, side):
    geometry = api.V.Geometry(seed, side, rule, rect["nodes"])
    weights, _, triples, templates, parents = api.V.load_tables(rect, geometry)
    tails = [
        sum(math.prod(weights[x] for x in triples[i]) for i in template)
        for template in templates
    ]
    return sum(math.prod(weights[x] for x in p[:-1]) * tails[p[-1]] for p in parents)


def reconstruct_rows(api, ahmed, sparks, selected_rows, base):
    # Name a factor by its complete physical subset of Z_7^5. Different
    # source indices can denote exactly the same subset.
    regions, balls, _, _ = api.F.seed_families(base)
    prefix = [regions[a] for a in "BNADOHVZ"]
    banks = [ahmed["factors"], prefix + sparks["factors"]]
    check(all(set(a) == b for a, b in zip(banks[0][:8], prefix, strict=True)),
          "Ahmed ordering differs from the physical base")
    books = [ahmed["books"], sparks["rows"]]
    keys = {}
    physical = {}
    rows = {}
    names = [{}, {}]
    for width in range(3, 10):
        rows[width] = []
        for source, row_index in selected_rows[width]:
            row = books[source][str(width)][row_index]
            for index in row:
                if index in names[source]:
                    continue
                points = banks[source][index]
                key = frozenset(points)
                check(key and len(points) == len(key) and all(map(api.F.valid_point, key)),
                      "Malformed factor")
                if key not in keys:
                    check(api.F.independent(key), "Confusable points in a factor")
                    name = chr(0x100 + len(keys))
                    keys[key] = name
                    physical[name] = key
                names[source][index] = keys[key]
            rows[width].append("".join(names[source][i] for i in row))

    halos = {name: api.F.neighborhood(points) for name, points in physical.items()}
    sep = {name: {b for b, points in physical.items() if halo.isdisjoint(points)}
           for name, halo in halos.items()}
    hist = api.F.mask_histograms(physical, balls["N"], balls["A"] | balls["D"])
    side = {k: api.F.count_flat(words, k, sep, hist) for k, words in rows.items()}
    pair_count = sum(math.comb(len(words), 2) for words in rows.values())
    return side, pair_count, {k: len(w) for k, w in rows.items()}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("ahmed", type=Path)
    args.add_argument("sparks", type=Path)
    args = args.parse_args()
    a, s = args.ahmed.resolve(), args.sparks.resolve()
    pin(a, AHMED_REV)
    pin(s, SPARKS_REV)
    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    ahmed = parse_books(a / "data/improved-books.json", AHMED_BOOK_HASH)
    sparks = parse_books(s / "updates/2026-12-07/certificate.json", X002_HASH)
    base = api.read(api.DATA / "bpz_seed.json")
    rect = api.read(api.DATA / "rectangles.json.gz")
    lower = api.F.audit(api.DATA)
    rule = lower["rules"]["S3b"]
    for f in ("bpz_seed.json", "side_codes.json.gz", "rules.json", "rectangles.json.gz"):
        check(digest(api.DATA / f) == digest(s / "upstream/data" / f), f"Different {f}")
    api.V.check_terminal_origin(rect, lower["rules"])
    a_proof = api.read(a / "results/certificate.json")
    a_side = side_profiles(a_proof["side"])
    s_side = side_profiles(sparks["sideCounts"])
    trials = {}
    for length in range(8):
        for selected in itertools.combinations(range(3, 10), length):
            side = {k: (s_side if k in selected else a_side)[k] for k in range(2, 10)}
            trials[selected] = terminal_volume(api, rect, lower["seed"], rule, side)
    check(trials[()] == int(a_proof["M"]), "Ahmed control")
    check(trials[tuple(range(3, 10))] == int(sparks["M"]), "Sparks control")
    mass = max(trials.values())
    check([k for k, v in trials.items() if v == mass] == [WINNER_SPARKS],
          "Unexpected winner in the 128 width assignments")

    selected_rows = {}
    for k in range(3, 10):
        source = int(k in WINNER_SPARKS)
        input_book = sparks["rows"] if source else ahmed["books"]
        selected_rows[k] = [(source, i) for i in range(len(input_book[str(k)]))]
    side, side_pairs, rows = reconstruct_rows(api, ahmed, sparks, selected_rows, base)
    side[2] = lower["side"][2]
    for k in range(2, 10):
        check(side[k] == (s_side if k in WINNER_SPARKS else a_side)[k],
              f"Physical count disagrees at width {k}")
    grouped = api.V.grouped_check(*api.V.load_tables(
        rect, api.V.Geometry(lower["seed"], side, rule, rect["nodes"])))
    expanded, coverage = api.expanded_count(rect, lower["seed"], side, rule)
    check(int(grouped["M"]) == expanded == mass, "Disagreeing terminal cardinalities")
    root = api.X.checked_floor(mass, 700, 30)
    scaled = int(root.replace(".", ""))
    check(scaled**700 < mass * 10**21000 < (scaled + 1)**700, "Strict root enclosure")

    outer_input = {"dimension": 700, "root": root, "M": str(mass),
                   "sideCounts": {k: list(map(str, pair)) for k, pair in side.items()}}
    with tempfile.TemporaryDirectory() as tmp:
        input_file = Path(tmp) / "outer.json"
        input_file.write_text(json.dumps(outer_input))
        result = subprocess.check_output(
            ["node", s / "verify_outer.js", s / "upstream", input_file], text=True
        )
    node = json.loads(result)
    check(node["M"] == str(mass) and node["allPairs"] == coverage["rectangle_pairs"],
          "Node and Python outer replays disagree")
    result = {
        "dimension": 700, "M": str(mass), "strictLowerEndpoint": root,
        "ahmedCommit": AHMED_REV, "sparksCommit": SPARKS_REV,
        "ahmedWidths": [4, 7, 9], "sparksWidths": list(WINNER_SPARKS),
        "assignments": len(trials), "assignmentsStrictlyAboveAhmed":
            sum(value > int(a_proof["M"]) for value in trials.values()),
        "uniqueWinner": True, "physicalSideRows": rows,
        "physicalSidePairs": side_pairs, "terminalRectangles": node["rectangles"],
        "terminalPairs": node["allPairs"], "sideCounts": outer_input["sideCounts"],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
