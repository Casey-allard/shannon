"""Exact MIS (branch and bound, exact integer arithmetic) for all allowed masks
with <= 64 vertices of a witness, comparing against current fiber sizes."""
import json, sys, argparse
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from r2_common import build_struct, dec, enc

def pts_of(mask):
    out = []
    while mask:
        b = mask & -mask; out.append(dec(b.bit_length()-1)); mask ^= b
    return out

def conf(a, b):
    return all(min((a[k]-b[k]) % 7, (b[k]-a[k]) % 7) <= 1 for k in range(5))

def mis_exact_points(pts):
    n = len(pts)
    if n == 0: return 0
    nb = [0]*n
    for i in range(n):
        for j in range(i+1, n):
            if conf(pts[i], pts[j]):
                nb[i] |= 1 << j; nb[j] |= 1 << i
    best = 0
    def rec(cand, chosen):
        nonlocal best
        if chosen + cand.bit_count() <= best: return
        if cand == 0:
            if chosen > best: best = chosen
            return
        v = -1; md = -1; cc = cand
        while cc:
            b = cc & -cc; i = b.bit_length()-1; cc ^= b
            d = (nb[i] & cand).bit_count()
            if d > md: md = d; v = i
        rec(cand & ~(1 << v), chosen)
        rec(cand & ~(1 << v) & ~nb[v], chosen + 1)
    rec((1 << n) - 1, 0)
    return best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True); ap.add_argument("--tag", required=True)
    args = ap.parse_args()
    with open(args.witness) as f: doc = json.load(f)
    pts = [tuple(x) for x in doc["points"]]
    S = build_struct(pts)
    rows = []
    for m, cs in sorted(S["groups"].items(), key=lambda kv: kv[0].bit_count()):
        bits = m.bit_count()
        if bits > 64: continue
        fiset = set(S["sizes"][S["cls"][c]] for c in cs)
        mis = mis_exact_points(pts_of(m))
        rows.append({"allowed_bits": bits, "cosets": len(cs), "fiber_sizes": sorted(fiset),
                     "exact_MIS": mis, "max_gain": mis - min(fiset),
                     "gain_per_coset": {str(fs): mis - fs for fs in fiset}})
        print("mask bits", bits, "cosets", len(cs), "fibers", rows[-1]["fiber_sizes"], "exact_MIS", mis, flush=True)
    out = {"tag": args.tag, "M": len(pts), "small_masks": rows}
    (HERE / "outputs" / f"exact_small_{args.tag}.json").write_text(json.dumps(out, indent=1))
    print("wrote exact_small", args.tag)
if __name__ == "__main__":
    main()
