"""Enumerate every one-free-block augmentation of the frozen three-role books."""
import argparse
from functools import lru_cache
import importlib
from itertools import combinations
import json
from math import prod
from pathlib import Path
import sys

from verify_physical_extension import local_module


def close(x, y):
    for _ in range(5):
        if (x-y) % 7 not in (0, 1, 6):
            return False
        x, y = x//7, y//7
    return True


def independent_number(points):
    n = len(points)
    neighbors = [sum(1 << j for j,y in enumerate(points) if i != j and close(x,y))
                 for i,x in enumerate(points)]
    @lru_cache(None)
    def alpha(remaining):
        if not remaining:
            return 0
        live = [i for i in range(n) if remaining >> i & 1]
        v = max(live, key=lambda i: (remaining & neighbors[i]).bit_count())
        if remaining & neighbors[v] == 0:
            return len(live)
        without = remaining ^ (1 << v)
        return max(alpha(without), 1+alpha(without & ~neighbors[v]))
    return alpha((1 << n)-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed", type=Path)
    parser.add_argument("sparks", type=Path)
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
    regions, balls, _, _ = api.F.seed_families(api.read(api.DATA/"bpz_seed.json"))
    catalogs = A["books"],S["rows"]
    banks = A["factors"],[regions[c] for c in "BNADOHVZ"]+S["factors"]
    keys = {}
    index = []
    for bank in banks:
        index.append([keys.setdefault(frozenset(f),len(keys)) for f in bank])
    physical = {i:f for f,i in keys.items()}
    halo_sets = {i:api.F.neighborhood(f) for i,f in physical.items()}
    # Each bit is one concrete five-coordinate word.
    halos = {i:sum(1<<x for x in h) for i,h in halo_sets.items()}
    separated = {i:{j for j,f in physical.items() if f.isdisjoint(h)} for i,h in halo_sets.items()}
    hist = api.F.mask_histograms(physical,balls["N"],balls["A"]|balls["D"])
    def weight(masks):
        moments = [(z+e+o+t,e+o+t,e+o,e-o) for z,e,o,t in masks]
        j,u,v,delta = [prod(x[i] for x in moments) for i in range(4)]
        return j, j-u+(v-delta)//2
    here = Path(__file__).resolve().parent
    cert = json.loads((here/"cycle3_physical_extension.json").read_text())
    def pinned(name,expected):
        path = here/name
        assert source.digest(path) == expected
        return json.loads(path.read_text())
    shared = pinned("mincut_masks.json",cert["sharedMasksSHA256"])["selection"]
    overrides = pinned("cycle3_role_masks.json",cert["roleMasksSHA256"])["exceptions"]
    subjects = [(f"shared-{k}",int(k),m) for k,m in sorted(shared.items())]
    subjects += [(f"role-{cl}",cl[0],m) for cl,_,m in overrides]
    for book,k,masks in subjects:
        ids = decoder(masks,k,catalogs)
        rows = [tuple(index[src][i] for i in catalogs[src][str(k)][n]) for src,n in ids]
        all_rows = (1<<len(rows))-1
        columns = []
        for j in range(k):
            by_factor = {}
            for ri,r in enumerate(rows):
                by_factor[r[j]] = by_factor.get(r[j],0) | (1<<ri)
            columns.append(by_factor)
        collision = [{f:sum(bits for v,bits in col.items() if v not in separated[f])
                      for f in physical} for col in columns]
        holes = []
        for ri,r in enumerate(rows):
            prefix = [all_rows]
            for j,f in enumerate(r):
                prefix.append(prefix[-1] & collision[j][f])
            suffix = all_rows
            for j in reversed(range(k)):
                nearby = prefix[j] & suffix
                suffix &= collision[j][r[j]]
                points = (1 << 16807)-1
                for f,mask in columns[j].items():
                    if nearby & mask:
                        points &= ~halos[f]
                    if points == 0:
                        break
                if points:
                    holes.append((ri,j,[t for t in range(16807) if points>>t&1]))
        if k < 9:
            assert not holes
            print(book,k*len(rows),"locations, none augmentable")
            continue
        assert sorted((ids[ri],j,len(xs)) for ri,j,xs in holes) == [((0,8371),6,39),((0,11667),5,16)]
        (ia,ja,xs),(ib,jb,ys) = sorted(holes)
        ra,rb = rows[ia],rows[ib]
        assert all(rb[t] not in separated[ra[t]] for t in range(k) if t not in (ja,jb))
        assert all(x in halo_sets[rb[ja]] for x in xs) and all(y in halo_sets[ra[jb]] for y in ys)
        for ri,j,pool in (holes[0],holes[1]):
            r = rows[ri]
            small_hist = api.F.mask_histograms({v:{v} for v in pool},balls["N"],balls["A"]|balls["D"])
            unit = {weight([small_hist[v] if col==j else hist[f] for col,f in enumerate(r)]) for v in pool}
            alpha = independent_number(pool)
            assert len(unit)==1
            step, outside = unit.pop()
            assert outside==0 and alpha*step == 3986137186304
            print(book,ids[ri],j,len(pool),"candidates",alpha,"independent",step,"words per point")
        print(book,"624 cross-site conflicts, maximum side gain 3986137186304")


if __name__ == "__main__":
    main()
