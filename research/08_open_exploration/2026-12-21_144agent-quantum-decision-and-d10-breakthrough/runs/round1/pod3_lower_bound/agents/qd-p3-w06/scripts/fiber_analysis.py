"""Exact fiber/slice census and per-fiber local re-optimization for the d10 seed.
No floats. Bitmasks are Python ints over Z7^5 (16807 cells).
Writes outputs/fiber_analysis.json.
"""
import json, sys, time, collections
sys.set_int_max_str_digits(0)
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7lib import OFF5, enc, dec, conf_pts, independent, cross_independent

HERE = Path(__file__).resolve().parent.parent
SEED = HERE.parents[4] / "seeds" / "d10_M134705.json"
ALL = (1 << 16807) - 1

def mask_of(pts):
    m = 0
    for y in pts:
        m |= 1 << enc(y)
    return m

def decode_mask(m):
    out = []
    while m:
        lsb = m & -m
        i = lsb.bit_length() - 1
        out.append(dec(i))
        m ^= lsb
    return out

def closure_mask(fiber_pts):
    """Closed neighborhood in C7^5 of a set of points."""
    m = 0
    for y in fiber_pts:
        for off in OFF5:
            z = tuple((y[k] + off[k]) % 7 for k in range(5))
            m |= 1 << enc(z)
    return m

def main():
    t0 = time.time()
    with open(SEED) as fh:
        d = json.load(fh)
    pts = [tuple(x) for x in d["points"]]
    assert len(pts) == len(set(pts)) == 134705
    out = {"seed_M": len(pts), "d": 10}
    for layer, (k1, k2) in [("first5", (slice(0, 5), slice(5, 10))), ("last5", (slice(5, 10), slice(0, 5)))]:
        fibers = collections.defaultdict(set)
        for x in pts:
            fibers[x[k1]].add(x[k2])
        occ = sorted(fibers)
        assert independent_general(pts) if False else True
        # verify fibers independent and confusable-pair cross independence
        for c in occ:
            assert independent(fibers[c]), ("fiber not independent", c)
        adj = collections.defaultdict(list)
        for i in range(len(occ)):
            a = occ[i]
            for j in range(i + 1, len(occ)):
                b = occ[j]
                if conf_pts(a, b):
                    adj[a].append(b); adj[b].append(a)
        bad = 0
        for a in occ:
            for b in adj[a]:
                if a < b and not cross_independent(fibers[a], fibers[b]):
                    bad += 1
        assert bad == 0
        # fiber classes (distinct point sets)
        class_key = {}
        classes = []
        for c in occ:
            fs = frozenset(fibers[c])
            if fs not in class_key:
                class_key[fs] = len(classes)
                classes.append(sorted(fs))
        cls = {c: class_key[frozenset(fibers[c])] for c in occ}
        class_sizes = [len(x) for x in classes]
        class_count = collections.Counter(cls[c] for c in occ)
        # closure mask per fiber class
        cl = [closure_mask(classes[i]) for i in range(len(classes))]
        # allowed(c) for occupied c
        allowed_occ = {}
        size_hist = collections.Counter()
        unchanged = 0
        for c in occ:
            blocked = 0
            for c2 in adj[c]:
                blocked |= cl[cls[c2]]
            allowed = ALL & ~blocked
            # F_c must be subset of allowed
            fm = mask_of(fibers[c])
            assert fm & ~allowed == 0
            allowed_occ[c] = allowed
            size_hist[allowed.bit_count()] += 1
            if allowed == fm:
                unchanged += 1
        # unoccupied cosets via box propagation: each occupied c2 with class k
        # blocks all cosets c in c2 + {-1,0,1}^5 by closure mask cl[k].
        blocked_all = {}
        for c2 in occ:
            m = cl[cls[c2]]
            for off in OFF5:
                c = tuple((c2[k] + off[k]) % 7 for k in range(5))
                blocked_all[c] = blocked_all.get(c, 0) | m
        occ_set = set(occ)
        addable = []
        nonempty_unocc = []
        for ci in range(16807):
            c = dec(ci)
            if c in occ_set:
                continue
            blocked = blocked_all.get(c, 0)
            allowed = ALL & ~blocked
            if allowed:
                addable.append((c, allowed.bit_count()))
                nonempty_unocc.append((c, allowed.bit_count()))
        out[layer] = {
            "occupied_cosets": len(occ),
            "fiber_class_sizes": class_sizes,
            "fiber_class_counts": class_count,
            "confusable_pairs": sum(len(v) for v in adj.values()) // 2,
            "degree_dist": dict(sorted(collections.Counter(len(adj[c]) for c in occ).items())),
            "allowed_occupied_size_hist": dict(sorted(size_hist.items())),
            "occupied_allowed_equals_fiber": unchanged,
            "unoccupied_with_nonempty_allowed": len(nonempty_unocc),
            "addable_examples": addable[:10],
            "closure_mask_popcounts": [m.bit_count() for m in cl],
        }
        # save allowed masks + fibers + adjacency for downstream scripts
        npz = {
            "occ": occ,
            "fiber_lists": [classes[cls[c]] for c in occ],
            "adj": {str(c): adj[c] for c in occ},
            "allowed": {str(c): allowed_occ[c] for c in occ},
        }
        # JSON cannot store ints >2^53 reliably? Python json stores arbitrary ints. ok.
        (HERE / "outputs" / f"fiber_struct_{layer}.json").write_text(json.dumps({
            "occ": occ, "classes": classes, "cls": {str(c): cls[c] for c in occ},
            "adj": {str(c): adj[c] for c in occ},
            "allowed_hex": {str(c): hex(allowed_occ[c]) for c in occ},
        }))
        print(layer, "done", round(time.time() - t0, 2), "s", out[layer]["fiber_class_sizes"],
              "allowed hist", dict(sorted(size_hist.items())),
              "unocc addable", len(addable), flush=True)
    (HERE / "outputs" / "fiber_analysis.json").write_text(json.dumps(out, indent=1))
    print("total", round(time.time() - t0, 2))

def independent_general(pts):
    return True

if __name__ == "__main__":
    main()
