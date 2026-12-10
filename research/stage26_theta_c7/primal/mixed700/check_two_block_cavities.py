"""Test append-only two-slot rectangles at the two measured one-block cavities."""
import argparse
import importlib
from itertools import combinations
import json
from pathlib import Path
import sys

from verify_physical_extension import local_module


def count_insertions(rows, template, slots, halos, separated):
    first, second = slots
    fixed = [j for j in range(9) if j not in slots]
    possible = {(w[first],w[second]) for w in rows if all(w[j] not in separated[template[j]] for j in fixed)}
    second_halos = {}
    for f,g in possible:
        second_halos[f] = second_halos.get(f,0) | halos[g]
    labels = sorted(second_halos)
    all_words = (1 << 16807)-1
    # Partition the first free slot by exact closed-neighborhood membership.
    groups = {0:all_words}
    for i,f in enumerate(labels):
        refined = {}
        for mask,points in groups.items():
            inside = points & halos[f]
            outside = points & ~halos[f]
            if inside:
                refined[mask | (1<<i)] = inside
            if outside:
                refined[mask] = outside
        groups = refined
    count = 0
    for mask,points in groups.items():
        free = all_words
        while mask and free:
            bit = mask & -mask
            free &= ~second_halos[labels[bit.bit_length()-1]]
            mask ^= bit
        count += free.bit_count()*points.bit_count()
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed",type=Path)
    parser.add_argument("sparks",type=Path)
    args = parser.parse_args()
    a,s = args.ahmed.resolve(),args.sparks.resolve()
    source = local_module("width_replay","verify.py")
    decoder = local_module("role_replay","verify_roles.py").decode
    source.pin(a,source.AHMED_REV)
    source.pin(s,source.SPARKS_REV)
    A = source.parse_books(a/"data/improved-books.json",source.AHMED_BOOK_HASH)
    S = source.parse_books(s/"updates/2026-12-07/certificate.json",source.X002_HASH)
    sys.path.insert(0, str(a/"src"))
    api = importlib.import_module("verify_final")
    regions = api.F.seed_families(api.read(api.DATA/"bpz_seed.json"))[0]
    here = Path(__file__).resolve().parent
    cert = json.loads((here/"cycle3_physical_extension.json").read_text())
    def pinned(name,expected):
        path = here / name
        assert source.digest(path) == expected
        return json.loads(path.read_text())
    shared = pinned("mincut_masks.json",cert["sharedMasksSHA256"])["selection"]["9"]
    roles = pinned("cycle3_role_masks.json",cert["roleMasksSHA256"])["exceptions"]
    exception = next(mask for key,_,mask in roles if key == [9,155,15,0])
    assert cert["books"][0]["edits"] == cert["books"][1]["edits"]
    edit, = cert["books"][0]["edits"]
    assert (edit["source"], edit["sourceRow"], edit["slot"]) == ("Ahmed",8371,6)
    old_row = A["books"]["9"][8371]
    assert sorted(A["factors"][old_row[6]]) == edit["oldPoints"]
    assert sorted(set(edit["oldPoints"]) | set(edit["add"])) == edit["newPoints"]
    old_row[6] = len(A["factors"])
    A["factors"].append(edit["newPoints"])
    banks = A["factors"], [regions[c] for c in "BNADOHVZ"]+S["factors"]
    catalogs = A["books"],S["rows"]
    keys = {}
    ids = [[keys.setdefault(frozenset(points),len(keys)) for points in bank] for bank in banks]
    physical = {i:f for f,i in keys.items()}
    neighborhoods = {i:api.F.neighborhood(points) for i,points in physical.items()}
    halos = {i:sum(1<<x for x in h) for i,h in neighborhoods.items()}
    separated = {i:{j for j,f in physical.items() if h.isdisjoint(f)} for i,h in neighborhoods.items()}
    for name,masks in [("shared",shared),("H:9:155:15",exception)]:
        addr = decoder(masks,9,catalogs)
        rows = [tuple(ids[src][i] for i in catalogs[src]["9"][n]) for src,n in addr]
        for source_row in (8371,11667):
            r = rows[addr.index((0,source_row))]
            for slots in combinations(range(9),2):
                opportunities = count_insertions(rows,r,slots,halos,separated)
                assert opportunities == 0,(name,source_row,slots,opportunities)
            print(name,source_row,"36 slot pairs, zero feasible insertions")


if __name__ == "__main__":
    main()
