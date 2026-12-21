"""For each coordinate pair (a,b) used as base axes, compute for every 2D slice
cell the number of candidate vertices (not blocked by frozen points outside the
cell), using the d6 M=1118 seed.  A single-slice release re-optimizes one cell."""
import itertools, json, os
import numpy as np
import common

OFFS = np.array(list(itertools.product((-1,0,1), repeat=6)), dtype=np.int64)  # 729 x 6

def main():
    pts = common.load_seed(6)
    N = len(pts)
    # count[v] = number of seed points in the closed {-1,0,1}^6 neighborhood of v
    count = np.zeros((7,)*6, dtype=np.int16)
    allpos = (pts[:,None,:] + OFFS[None,:,:]) % 7  # N x 729 x 6
    flat = np.ravel_multi_index(tuple(allpos.reshape(-1,6).T), (7,)*6)
    np.add.at(count.reshape(-1), flat, 1)
    print("seed count check:", int((count>0).sum()), "blocked vertices; max count", int(count.max()))
    out = {}
    for a in range(6):
        for b in range(a+1,6):
            rest = [j for j in range(6) if j not in (a,b)]
            # for each cell, temporarily remove its points' contributions
            cellinfo = []
            for va in range(7):
                for vb in range(7):
                    mask = (pts[:,a]==va) & (pts[:,b]==vb)
                    cpts = pts[mask]
                    cur = int(mask.sum())
                    # decrement contributions of this cell
                    if len(cpts):
                        pos = (cpts[:,None,:] + OFFS[None,:,:]) % 7
                        fl = np.ravel_multi_index(tuple(pos.reshape(-1,6).T), (7,)*6)
                        np.add.at(count.reshape(-1), fl, -1)
                    # now count==0 inside this cell are the candidates
                    # indices in cell: other axes vary
                    sub = count[tuple([va if j==a else (vb if j==b else slice(None)) for j in range(6)])]
                    # Above indexing order may differ; easier: build via np.ix_
                    idx = [np.array([va]) if j==a else (np.array([vb]) if j==b else np.arange(7)) for j in range(6)]
                    sub = count[np.ix_(*idx)]
                    cc = int((sub==0).sum())
                    cellinfo.append((va, vb, cur, cc))
                    if len(cpts):
                        np.add.at(count.reshape(-1), fl, 1)
            out[f"{a},{b}"] = cellinfo
            best = sorted(cellinfo, key=lambda t: -t[3])
            print(f"({a},{b}) total_cand {sum(x[3] for x in cellinfo):7d}  top5: {best[:5]}")
            print("   sizes:", " ".join(f"{x[2]}/{x[3]}" for x in cellinfo))
    with open(os.path.join(common.ROOT,"output","slice_release_stats.json"),"w") as f:
        json.dump(out,f,indent=1)

if __name__=="__main__":
    main()
