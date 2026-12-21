#!/usr/bin/env python3
"""Analyze the d=5 M=367 seed as 7 slices over the last coordinate."""
import importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
TOOLS = HERE.parents[2] / "tools" / "pod2_exact.py"
spec = importlib.util.spec_from_file_location("pod2_exact", TOOLS)
pe = importlib.util.module_from_spec(spec); spec.loader.exec_module(pe)

def cyclic_dist_matrix_4d():
    coords = np.array([[a,b,c,d] for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int16)
    return coords

coords4 = cyclic_dist_matrix_4d()  # (2401,4)

def confusable_mask(point):
    """boolean length 2401: vertices confusable (cyclic L_inf <=1) with point in Z7^4."""
    diff = np.abs(coords4 - np.array(point, dtype=np.int16))
    cyc = np.minimum(diff, 7 - diff)
    return (cyc <= 1).all(axis=1)

# precompute neighborhood bitmasks as Python ints for speed
CONF = [int(''.join('1' if b else '0' for b in confusable_mask(tuple(coords4[i])))[::-1], 2) for i in range(2401)]
# Actually simpler: build bitset via numpy packbits
def mask_from_bool(b):
    return int.from_bytes(np.packbits(b.astype(np.uint8), bitorder='little').tobytes(), 'little')
CONF = [mask_from_bool(confusable_mask(tuple(coords4[i]))) for i in range(2401)]
ALL = (1 << 2401) - 1

def vert_idx(p):
    return p[0]*343 + p[1]*49 + p[2]*7 + p[3]

def analyze(points):
    slices = [[] for _ in range(7)]
    for p in points:
        slices[p[4]].append(tuple(p[:4]))
    out = {"slice_sizes": [len(s) for s in slices], "slices": slices}
    # internal independence
    indep = []
    for i, s in enumerate(slices):
        ok = True
        for a in range(len(s)):
            for b in range(a):
                va, vb = np.array(s[a], dtype=np.int16), np.array(s[b], dtype=np.int16)
                diff = np.abs(va - vb); cyc = np.minimum(diff, 7 - diff)
                if (cyc <= 1).all():
                    ok = False; break
            if not ok: break
        indep.append(ok)
    out["internal_independent"] = indep
    # adjacent compatibility
    compat = []
    for i in range(7):
        a, b = slices[i], slices[(i+1)%7]
        ok = True; nconf = 0
        for x in a:
            for y in b:
                diff = np.abs(np.array(x, dtype=np.int16) - np.array(y, dtype=np.int16))
                cyc = np.minimum(diff, 7 - diff)
                if (cyc <= 1).all():
                    ok = False; nconf += 1
        compat.append({"ok": ok, "conflicts": nconf})
    out["adjacent_compat"] = compat
    # allowed region for slice i given other slices: nonconfusable with S_{i-1} and S_{i+1}
    allowed = []
    for i in range(7):
        neigh = slices[(i-1)%7] + slices[(i+1)%7]
        forb = 0
        for p in neigh:
            forb |= CONF[vert_idx(p)]
        allow = ALL & ~forb
        allowed.append(allow)
    out["allowed_sizes"] = [bin(a).count('1') for a in allowed]
    out["allowed_bits"] = allowed
    # For each slice, is S_i a subset of allowed (should be), and max independent set in allowed?
    out["seed_slices_contained_in_allowed"] = []
    for i, s in enumerate(slices):
        contained = all((allowed[i] >> vert_idx(p)) & 1 for p in s)
        out["seed_slices_contained_in_allowed"].append(contained)
    return out

if __name__ == "__main__":
    pts = pe.load_points_txt(str(CAMPAIGN / "seeds" / "d5_M367.txt"), 5)
    print("seed size", len(pts), "distinct", len(set(map(tuple, pts))))
    v = pe.verify_discrete(pts, 5, methods=("kdtree", "pair"))
    print("verify", v.get("ok"), v.get("reason"), v.get("methods"))
    res = analyze(pts)
    print("slice sizes", res["slice_sizes"], "sum", sum(res["slice_sizes"]))
    print("internal independent", res["internal_independent"])
    print("adjacent compat", res["adjacent_compat"])
    print("allowed sizes", res["allowed_sizes"])
    print("seed slices contained in allowed", res["seed_slices_contained_in_allowed"])
    out = {k: v for k, v in res.items() if k not in ("slices", "allowed_bits")}
    (AGENT / "logs" / "seed_structure.json").write_text(json.dumps(out, indent=1) + "\n")
