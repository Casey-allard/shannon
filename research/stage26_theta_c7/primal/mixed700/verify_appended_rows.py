"""Check the appended physical rectangles and their dimension-700 terminal code."""
import argparse
import importlib
import json
import math
from pathlib import Path
import subprocess
import sys

from verify_physical_extension import local_module


def row_profile(api, factors, neighborhoods):
    """Return (total words, words outside the parity-neutral neighborhood)."""
    counts = api.F.mask_histograms(
        dict(enumerate(factors)), neighborhoods["N"], neighborhoods["A"] | neighborhoods["D"]
    )
    # Four parity statistics tensorize. A product avoids the neutral set if a
    # component has an empty mask, or all components are singleton masks and
    # the number with an odd mask is odd.
    moments = [
        (z + e + o + t, e + o + t, e + o, e - o)
        for z, e, o, t in counts.values()
    ]
    total, nonempty, singleton, signed = [
        math.prod(factor[i] for factor in moments) for i in range(4)
    ]
    return total, total - nonempty + (singleton - signed) // 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed", type=Path)
    parser.add_argument("sparks", type=Path)
    args = parser.parse_args()
    a, s = args.ahmed.resolve(), args.sparks.resolve()
    here = Path(__file__).resolve().parent
    source = local_module("widths_replay", "verify.py")
    decode = local_module("role_replay", "verify_roles.py").decode
    packet = json.loads((here / "cycle3_appended_rows.json").read_text())
    extension_path = here / "cycle3_physical_extension.json"
    assert source.digest(extension_path) == packet["baselineSHA256"]
    previous = json.loads(subprocess.check_output(
        [sys.executable, "-B", str(here / "verify_physical_extension.py"), str(a), str(s)],
        text=True
    ))
    assert previous["M"] == packet["baselineM"]
    previous_packet = json.loads(extension_path.read_text())

    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    ahmed = source.parse_books(a / "data/improved-books.json", source.AHMED_BOOK_HASH)
    sparks = source.parse_books(s / "updates/2026-12-07/certificate.json", source.X002_HASH)
    regions, balls, _, _ = api.F.seed_families(api.read(api.DATA / "bpz_seed.json"))
    catalogs = ahmed["books"], sparks["rows"]
    banks = ahmed["factors"], [regions[x] for x in "BNADOHVZ"] + sparks["factors"]
    # The baseline replay above checked this identical edit in both width-nine books.
    edit, = previous_packet["books"][0]["edits"]
    assert previous_packet["books"][1]["edits"] == [edit]
    ahmed["books"]["9"][edit["sourceRow"]][edit["slot"]] = len(banks[0])
    banks[0].append(edit["newPoints"])

    mask_file = here / "mincut_masks.json"
    roles_file = here / "cycle3_role_masks.json"
    assert source.digest(mask_file) == previous_packet["sharedMasksSHA256"]
    assert source.digest(roles_file) == previous_packet["roleMasksSHA256"]
    shared = json.loads(mask_file.read_text())["selection"]
    role = json.loads(roles_file.read_text())
    assert role["M"] == previous_packet["baseM"]
    masks = {"shared" + k: (int(k), value) for k, value in shared.items()}
    profiles = {tuple(key): tuple(jq) for key, jq, _ in role["exceptions"]}
    named_roles = {"H" + str(key): tuple(key) for key, _, _ in role["exceptions"]}
    for key, _, mask in role["exceptions"]:
        masks["H" + str(key)] = key[0], mask
    defaults = source.side_profiles(json.loads((here / "mincut_result.json").read_text())["sideCounts"])
    defaults[9] = tuple(previous_packet["books"][0]["afterSideCounts"])
    profiles[9, 155, 15, 0] = tuple(previous_packet["books"][1]["afterSideCounts"])
    assert set(packet["books"]) == {"shared7", "shared8", "shared9"} | set(named_roles)

    for name, entry in packet["books"].items():
        width, mask = masks[name]
        factors = entry["row"]
        assert width == entry["width"] == len(factors)
        for factor in factors:
            assert factor and factor == sorted(set(factor))
            assert all(0 <= x < 16807 for x in factor) and api.F.independent(factor)
        # Check the complete appended product against all occupied original products.
        separated = []
        for factor in factors:
            neighborhood = api.F.neighborhood(factor)
            separated.append({
                (src, i) for src, bank in enumerate(banks) for i, other in enumerate(bank)
                if neighborhood.isdisjoint(other)
            })
        originals = decode(mask, width, catalogs)
        for src, index in originals:
            word = catalogs[src][str(width)][index]
            assert any((src, i) in allowed for i, allowed in zip(word, separated, strict=True)), (name, index)
        addition = row_profile(api, factors, balls)
        assert list(addition) == entry["addProfile"]
        if name in named_roles:
            key = named_roles[name]
            profiles[key] = tuple(x + y for x, y in zip(profiles[key], addition))
        else:
            defaults[width] = tuple(x + y for x, y in zip(defaults[width], addition))

    class Geometry(api.V.Geometry):
        def make_node(self, key):
            node = super().make_node(key)
            if key[0] == "h":
                left, right = (self.nodes[key[i]] for i in (1, 2))
                width = left.width // 5
                for axis, (mode, out, other) in enumerate(zip(key[4:], ("A", "D"), ("D", "A"), strict=True)):
                    request = width, key[1], key[2], axis
                    if mode == "flat" and request in profiles:
                        (j, q), (old_j, old_q) = profiles[request], defaults[width]
                        node.sizes["N"] += (q - old_q) * right.sizes[other]
                        node.sizes[out] += ((j - q) - (old_j - old_q)) * right.sizes[other]
            return node

    foundation = api.F.audit(api.DATA)
    rect = api.read(api.DATA / "rectangles.json.gz")
    api.V.check_terminal_origin(rect, foundation["rules"])
    geom = Geometry(foundation["seed"], defaults, foundation["rules"]["S3b"], rect["nodes"])
    weights, lookup, triples, templates, parents = api.V.load_tables(rect, geom)
    grouped = api.V.grouped_check(weights, lookup, triples, templates, parents)
    mass = sum(
        math.prod(weights[i] for i in parent[:-1] + triples[t])
        for parent in parents for t in templates[parent[-1]]
    )
    rate = api.X.checked_floor(mass, 700, 30)
    scaled = int(rate.replace(".", ""))
    assert str(mass) == grouped["M"] == packet["M"] and mass > int(previous["M"])
    assert scaled**700 < mass * 10**21000 < (scaled + 1)**700 and rate == packet["root"]
    print(json.dumps({
        "M": str(mass), "root": rate, "terminalPairs": grouped["all_pairs"],
        "terminalRows": grouped["rectangles"]
    }))


if __name__ == "__main__":
    main()
