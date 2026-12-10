"""Verify the explicit five-coordinate factor extension and the resulting dimension-700 code."""
import argparse
import hashlib
import importlib
import importlib.util
import json
import math
from pathlib import Path
import sys


def local_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed", type=Path)
    parser.add_argument("sparks", type=Path)
    parser.add_argument("--packet", type=Path, default=Path(__file__).with_name("cycle3_physical_extension.json"))
    paths = parser.parse_args()
    replay = local_module("widths_replay", "verify.py")
    decode = local_module("verified_roles", "verify_roles.py").decode
    check = replay.check
    a, s = paths.ahmed.resolve(), paths.sparks.resolve()
    replay.pin(a, replay.AHMED_REV)
    replay.pin(s, replay.SPARKS_REV)
    packet = json.loads(paths.packet.read_text())
    check((packet["ahmedCommit"], packet["sparksCommit"]) == (replay.AHMED_REV, replay.SPARKS_REV), "Pins")
    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    ahmed = replay.parse_books(a / "data/improved-books.json", replay.AHMED_BOOK_HASH)
    sparks = replay.parse_books(s / "updates/2026-12-07/certificate.json", replay.X002_HASH)
    seed = api.read(api.DATA / "bpz_seed.json")
    regions, balls, _, _ = api.F.seed_families(seed)
    seed_prefix = [regions[x] for x in "BNADOHVZ"]
    source_factors = {frozenset(x) for x in ahmed["factors"] + seed_prefix + sparks["factors"]}
    source_books = ahmed["books"], sparks["rows"]
    frozen = Path(__file__).resolve().parent
    def read_checked(name, digest):
        path = frozen / name
        check(replay.digest(path) == digest, name)
        return json.loads(path.read_text())

    shared = read_checked("mincut_masks.json", packet["sharedMasksSHA256"])["selection"]
    roles = read_checked("cycle3_role_masks.json", packet["roleMasksSHA256"])
    shared_sel = {k: decode(shared[str(k)], k, source_books) for k in range(3, 10)}
    role_masks = {tuple(key): masks for key, _, masks in roles["exceptions"]}
    role_books = {key: shared_sel | {key[0]: decode(masks, key[0], source_books)}
                  for key, masks in role_masks.items()}
    check(packet["baseM"] == roles["M"], "Original mass")

    # The same raw row and edit occur in both width-nine books. This exact
    # certificate can therefore use one in-memory copy of the amended inventory.
    books = packet["books"]
    check([b["target"] for b in books] == ["shared", "H:9:155:15"], "Targets")
    check(all(b["width"] == 9 and len(b["edits"]) == 1 for b in books), "Edit scope")
    check(books[0]["edits"] == books[1]["edits"], "Physical edit differs by role")
    edit = books[0]["edits"][0]
    source, row_id, position = edit["source"], edit["sourceRow"], edit["slot"]
    check(source == "Ahmed" and 0 <= position < 9, "Source and slot")
    check(all((0, row_id) in selection[9] for selection in [shared_sel] + list(role_books.values())),
          "Edited physical row missing from a width-nine book")
    raw_row = ahmed["books"]["9"][row_id]
    old = sorted(ahmed["factors"][raw_row[position]])
    add = edit["add"]
    check(old == edit["oldPoints"] and set(old).isdisjoint(add) and sorted(set(add)) == add, "Added points")
    new = sorted(old + add)
    check(new == edit["newPoints"] and all(map(api.F.valid_point, new)) and api.F.independent(new), "New factor")
    check(frozenset(new) not in source_factors, "Factor already in a parent inventory")
    for label, points in [("before", old), ("after", new)]:
        digest = hashlib.sha256(json.dumps(points, separators=(",", ":")).encode("ascii")).hexdigest()
        check(digest == edit[label+"FactorSHA256"] and len(points) == edit[label+"FactorSize"], "Factor identity")
    images = [api.F.image(point, api.F.STAR) for point in add]
    parity = [int(x in balls["N"]) + 2*int(x in balls["A"] | balls["D"]) for x in images]
    check(parity == edit["addedPointParityMasks"], "Parity masks")
    raw_row[position] = len(ahmed["factors"])
    ahmed["factors"].append(new)
    defaults, _, counts = replay.reconstruct_rows(api, ahmed, sparks, shared_sel, seed)
    foundation = api.F.audit(api.DATA)
    defaults[2] = foundation["side"][2]
    check(list(defaults[9]) == books[0]["afterSideCounts"] and counts[9] == books[0]["rowCount"], "Shared side")
    overrides = {}
    for key, expected, _ in roles["exceptions"]:
        key = tuple(key)
        measured, _, counts = replay.reconstruct_rows(api, ahmed, sparks, role_books[key], seed)
        if key == (9, 155, 15, 0):
            expected = books[1]["afterSideCounts"]
            check(counts[9] == books[1]["rowCount"], "Exception row count")
        check(list(measured[key[0]]) == list(expected), "Exceptional side")
        overrides[key] = measured[key[0]]

    class RoleGeometry(api.V.Geometry):
        def make_node(self, key):
            node = super().make_node(key)
            if key[0] == "h":
                left, right = (self.nodes[key[i]] for i in (1, 2))
                k = left.width // 5
                for axis, (mode, port, output) in enumerate(zip(key[4:], ("D", "A"), ("A", "D"), strict=True)):
                    request = k, key[1], key[2], axis
                    if mode == "flat" and request in overrides:
                        (j,q), (old_j,old_q) = overrides[request], defaults[k]
                        node.sizes["N"] += (q-old_q) * right.sizes[port]
                        node.sizes[output] += (j-q-old_j+old_q) * right.sizes[port]
            return node

    rect = api.read(api.DATA / "rectangles.json.gz")
    api.V.check_terminal_origin(rect, foundation["rules"])
    geom = RoleGeometry(foundation["seed"], defaults, foundation["rules"]["S3b"], rect["nodes"])
    tables = api.V.load_tables(rect, geom)
    verified = api.V.grouped_check(*tables)
    weights, _, triples, templates, parents = tables
    mass = sum(math.prod(weights[v] for v in parent[:-1]+triples[t])
               for parent in parents for t in templates[parent[-1]])
    check(str(mass) == packet["M"] == verified["M"] and str(mass-int(roles["M"])) == packet["gainWords"],
          "Final cardinality")
    rate = api.X.checked_floor(mass, 700, 30)
    q = int(rate.replace(".", ""))
    check(q**700 < mass*10**21000 < (q+1)**700 and rate == packet["root"], "Decimal bracket")
    print(json.dumps({"root":rate, "M":str(mass), "rectangles":verified["rectangles"],
                      "pairs":verified["all_pairs"], "newPhysicalFactorSize":len(new)}))


if __name__ == "__main__":
    main()
