"""Replay a side-code choice indexed by width, ordered operands and side role."""
import argparse
import importlib
import importlib.util
import itertools
import json
import math
from pathlib import Path
import sys


def decode(masks, width, inventories):
    selected = []
    for source, (mask, inventory) in enumerate(zip(masks, inventories, strict=True)):
        bits = int(mask, 16)
        count = len(inventory[str(width)])
        if not 0 <= bits < 1 << count:
            raise ValueError("Physical row index exceeds supplied inventory")
        selected.extend((source, i) for i in range(count) if bits & (1 << i))
    return selected


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("ahmed", type=Path)
    args.add_argument("sparks", type=Path)
    args.add_argument("--base", type=Path, default=Path(__file__).with_name("component_masks.json"))
    args.add_argument("--roles", type=Path, default=Path(__file__).with_name("role_component_masks.json"))
    args = args.parse_args()
    replay_path = Path(__file__).with_name("verify.py")
    spec = importlib.util.spec_from_file_location("width_replay", replay_path)
    replay = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(replay)
    a, s = args.ahmed.resolve(), args.sparks.resolve()
    replay.pin(a, replay.AHMED_REV)
    replay.pin(s, replay.SPARKS_REV)
    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    books_a = replay.parse_books(a / "data/improved-books.json", replay.AHMED_BOOK_HASH)
    books_s = replay.parse_books(s / "updates/2026-12-07/certificate.json", replay.X002_HASH)
    inventories = books_a["books"], books_s["rows"]
    seed = api.read(api.DATA / "bpz_seed.json")
    rect = api.read(api.DATA / "rectangles.json.gz")
    foundation = api.F.audit(api.DATA)
    api.V.check_terminal_origin(rect, foundation["rules"])
    rule = foundation["rules"]["S3b"]
    basemask = json.loads(args.base.read_text())["selection"]
    default_rows = {k: decode(basemask[str(k)], k, inventories) for k in range(3, 10)}
    default, _, _ = replay.reconstruct_rows(api, books_a, books_s, default_rows, seed)
    default[2] = foundation["side"][2]
    result = json.loads(args.roles.read_text())
    exceptions = {}
    for key, expected, masks in result["exceptions"]:
        width, left, right, role = key
        if width not in default_rows or role not in (0, 1) or tuple(key) in exceptions:
            raise ValueError("Invalid role-specific domain")
        selected = default_rows | {width: decode(masks, width, inventories)}
        counts, _, _ = replay.reconstruct_rows(api, books_a, books_s, selected, seed)
        if tuple(counts[width]) != tuple(expected):
            raise ValueError("Role-specific physical side count differs")
        exceptions[tuple(key)] = tuple(counts[width])

    # In the pinned separator, the exceptional N/A and N/D comparisons use
    # sides from the same ordered pair of operands and the same role. Flips
    # return to their source nodes. Thus equal flat modes in those comparisons
    # denote the same physically reconstructed book.
    class Geometry(api.V.Geometry):
        def __init__(self, overrides):
            self.overrides = overrides
            self.used = set()
            super().__init__(foundation["seed"], default, rule, rect["nodes"])

        def make_node(self, key):
            node = super().make_node(key)
            if key[0] == "h":
                left, right = (self.nodes[key[i]] for i in (1, 2))
                width = left.width // 5
                for role, (mode, outer, output) in enumerate(zip(key[4:], ("D", "A"), ("A", "D"), strict=True)):
                    request = width, key[1], key[2], role
                    if mode == "flat" and request in self.overrides:
                        self.used.add(request)
                        (total, outside), (old_total, old_outside) = self.overrides[request], default[width]
                        r = right.sizes[outer]
                        node.sizes["N"] += (outside - old_outside) * r
                        node.sizes[output] += ((total - outside) - (old_total - old_outside)) * r
            return node

    default_geometry = Geometry({})
    changed = Geometry(exceptions)
    if changed.used != set(exceptions):
        raise ValueError("Some supplied physical side replacements were unused")
    old_tables = api.V.load_tables(rect, default_geometry)
    weights, lookup, triples, templates, parents = api.V.load_tables(rect, changed)
    if old_tables[1] != lookup:
        raise ValueError("Unexpected change in the separation lookup")
    grouped = api.V.grouped_check(weights, lookup, triples, templates, parents)
    mass = sum(math.prod(weights[x] for x in itertools.chain(parent[:-1], triples[t]))
               for parent in parents for t in templates[parent[-1]])
    lower = api.X.checked_floor(mass, 700, 30)
    scaled = int(lower.replace(".", ""))
    if not scaled**700 < mass * 10**21000 < (scaled+1)**700:
        raise ValueError("Inexact root bracket")
    if str(mass) != grouped["M"] or str(mass) != result["M"] or lower != result["lower"]:
        raise ValueError("Inconsistent terminal cardinality or root")
    if mass <= int(api.V.grouped_check(*old_tables)["M"]):
        raise ValueError("Role exceptions do not improve the default certificate")
    print(json.dumps({"M": str(mass), "root": lower, "pairs": grouped["all_pairs"],
                      "rectangles": grouped["rectangles"], "exceptions": sorted(exceptions)}))


if __name__ == "__main__":
    main()
