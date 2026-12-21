#!/usr/bin/env python3
"""Explore degree-4 convention-B relation matrix: sizes, sparsity, rank attempts."""
import sys, time
from explore_relations import OrbitSpace, build_convention_B_rows, rank_sparse_mod, canon_pattern, rotate_seq

P = 1000000007


def build_rows_k4(m, verbose=True):
    t0 = time.time()
    sp = OrbitSpace(4, m)
    if verbose:
        print(f"m={m}: OrbitSpace k=4: states={sp.nstates}, slots={sp.nslots}, elapsed {time.time()-t0:.1f}s", flush=True)
    off = 0  # local columns 0..sp.nslots-1
    rows = []
    V = sp.V
    for pi, pat in enumerate(sp.pats):
        # alternative patterns at position 0
        alts = []
        mx = max(pat)
        for b in range(1, mx + 1):
            if b != pat[0]:
                q = list(pat); q[0] = b
                alts.append(sp.pidx[canon_pattern(tuple(q))])
        if mx + 1 < m:
            q = list(pat); q[0] = mx + 1
            alts.append(sp.pidx[canon_pattern(tuple(q))])
        alts = sorted(set(alts) - {pi})
        for vi in range(V):
            base = {}
            for uidx in range(49):
                nvi = int(sp.repl_vid[vi, uidx])
                slot = sp.slot_of_ordered(pi, nvi)
                if slot is not None:
                    base[slot] = base.get(slot, 0) + 1
            for api in alts:
                row = dict(base)
                for uidx in range(49):
                    nvi = int(sp.repl_vid[vi, uidx])
                    slot = sp.slot_of_ordered(api, nvi)
                    if slot is not None:
                        row[slot] = row.get(slot, 0) - 1
                row = {c: v for c, v in row.items() if v}
                if row:
                    rows.append(row)
    if verbose:
        nnz = sum(len(r) for r in rows)
        print(f"m={m}: k=4 rows(nonzero)={len(rows)}, nnz={nnz}, avg nnz/row={nnz/max(1,len(rows)):.2f}", flush=True)
    return sp, rows


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "2"
    m = int(which)
    sp, rows = build_rows_k4(m)
    # deduplicate rows exactly (as integer dicts), keep one representative each
    uniq = {}
    for r in rows:
        key = tuple(sorted((c, v) for c, v in r.items() if v))
        uniq[key] = uniq.get(key, 0) + 1
    print("distinct rows:", len(uniq), "max multiplicity", max(uniq.values()), flush=True)
    urows = [dict(k) for k in uniq.keys()]
    unnz = sum(len(r) for r in urows)
    print("unique rows nnz:", unnz, "avg", unnz / max(1, len(urows)), flush=True)
    # sparse rank over GF(P)
    t0 = time.time()
    pivots = {}
    rank = 0
    maxlen = 0
    for ridx, r in enumerate(urows):
        rr = {c: v % P for c, v in r.items() if v % P}
        while rr:
            c = min(rr.keys())
            if c in pivots:
                f = rr[c]
                pr = pivots[c]
                for cc, vv in pr.items():
                    nv = (rr.get(cc, 0) - f * vv) % P
                    if nv:
                        rr[cc] = nv
                    elif cc in rr:
                        del rr[cc]
            else:
                inv = pow(rr[c], P - 2, P)
                rr = {cc: (vv * inv) % P for cc, vv in rr.items()}
                pivots[c] = rr
                rank += 1
                maxlen = max(maxlen, len(rr))
                break
        if (ridx + 1) % 200 == 0:
            print(f"  row {ridx+1}/{len(urows)} rank {rank} maxpivotlen {maxlen} elapsed {time.time()-t0:.1f}s", flush=True)
    print(f"m={m}: RANK k=4 (mod {P}) = {rank}; slots={sp.nslots}; quotient dim={sp.nslots-rank}", flush=True)
