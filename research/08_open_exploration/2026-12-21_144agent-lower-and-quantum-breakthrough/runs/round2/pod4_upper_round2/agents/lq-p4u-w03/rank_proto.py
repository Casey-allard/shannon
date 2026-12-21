#!/usr/bin/env python3
"""Prototype: independent equality-rank builder for degree<=3 and degree-4 convention-B."""
import itertools, time
import numpy as np
import orbit_counts as oc

P = 1000000007
NV = oc.NV

def rgs_patterns(k, m):
    out = []
    for tup in itertools.product(range(k), repeat=k):
        if tup[0] != 0: continue
        ok = True; mx = 0
        for z in tup:
            if z > mx + 1: ok = False; break
            mx = max(mx, z)
        if ok and mx + 1 <= m: out.append(tup)
    return out

def word_slot_maps(k, m):
    """Enumerate nonzero cyclic word orbits -> slot ids; return dict canon->slot, patterns."""
    pats = rgs_patterns(k, m)
    vts = [(0,) + tail for tail in itertools.product(range(NV), repeat=k - 1)] if k > 1 else [(0,)]
    slots = {}
    reps = []
    for pat in pats:
        for vt in vts:
            if oc.word_is_zero(pat, vt): continue
            c = oc.word_canonical(pat, vt)
            if c not in slots:
                slots[c] = len(reps)
                reps.append(c)
    return slots, reps, pats

def sum_row(k, m, msgs, u, v, slots, offset_T):
    """Row over complex slots for sum_w tau(A_(msgs[0],w) A_(msgs[1],u) A_(msgs[2],v)) (k=3)."""
    row = {}
    for w in range(NV):
        verts = (w, u, v)
        c = oc.word_canonical(msgs, verts)
        # zero check
        if oc.word_is_zero(msgs, verts): continue
        s = slots.get(c)
        assert s is not None, (msgs, verts, c)
        col = offset_T + s
        row[col] = row.get(col, 0) + 1
    return row

def rows_k3(m):
    slots, reps, pats = word_slot_maps(3, m)
    assert len(reps) == (317 if m == 2 else 371), (m, len(reps))
    npar = 1 + 20 + len(reps)
    offT = 21
    # pair orbit reps: enumerate vertex pairs under Aut = differences modulo sign+swap
    seen = {}
    reps_pair = []
    for u in range(NV):
        for v in range(NV):
            d = ((oc.VERTICES[v][0]-oc.VERTICES[u][0]) % 7, (oc.VERTICES[v][1]-oc.VERTICES[u][1]) % 7)
            key = tuple(sorted((min(d[0], 7-d[0]), min(d[1], 7-d[1]))))
            if key not in seen:
                seen[key] = (u, v); reps_pair.append((u, v))
    assert len(reps_pair) == 10
    rows = []
    # same-message pairs (0,u),(0,v)
    for (u, v) in reps_pair:
        r0 = sum_row(3, m, (0, 0, 0), u, v, slots, offT)
        r1 = sum_row(3, m, (1, 0, 0), u, v, slots, offT)
        rows.append(("same", {c: r0.get(c, 0) - r1.get(c, 0) for c in set(r0) | set(r1)}))
    # distinct-message pairs (0,u),(1,v)
    for (u, v) in reps_pair:
        r0 = sum_row(3, m, (0, 0, 1), u, v, slots, offT)
        for im in range(1, min(3, m)):
            ri = sum_row(3, m, (im, 0, 1), u, v, slots, offT)
            rows.append(("dist", {c: ri.get(c, 0) - r0.get(c, 0) for c in set(r0) | set(ri)}))
    # level-2 row: sum_d n_d a_d - sum_d n_d b_d = 0
    counts = [0] * 10
    # compute orbit counts
    from collections import Counter
    cnt = Counter()
    for x in range(7):
        for y in range(7):
            d = tuple(sorted((min(x, 7-x), min(y, 7-y))))
            cnt[d] += 1
    keys = sorted(cnt.keys())
    i_to_d = {k_: i for i, k_ in enumerate(keys)}
    # This ordering must match (a_d) ordering used in rows? rows only touch T slots here, so only for lvl2 row.
    lvl2 = {}
    for x in range(7):
        for y in range(7):
            d = tuple(sorted((min(x, 7-x), min(y, 7-y))))
            i = i_to_d[d]
            lvl2[1 + i] = lvl2.get(1 + i, 0) + 1
            lvl2[1 + 10 + i] = lvl2.get(1 + 10 + i, 0) - 1
    rows.append(("lvl2", lvl2))
    # convert to dense real rows (purely real coefficients expected)
    dense = np.zeros((len(rows), npar), dtype=np.int64)
    for ri, (_, row) in enumerate(rows):
        for c, v in row.items():
            dense[ri, c] = v % P
    return dense, [r[0] for r in rows], npar

def rank_mod(dense, P=P):
    M = dense.copy() % P
    nr, nc = M.shape
    rank = 0
    for col in range(nc):
        nz = np.nonzero(M[rank:, col])[0]
        if len(nz) == 0: continue
        piv = rank + int(nz[0])
        if piv != rank: M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, col]), P - 2, P)
        M[rank] = (M[rank] * inv) % P
        colv = M[rank + 1:, col].copy()
        idx = np.nonzero(colv)[0]
        if len(idx):
            M[rank + 1 + idx] = (M[rank + 1 + idx] - colv[idx, None] * M[rank][None, :]) % P
        rank += 1
        if rank == nr: break
    return rank

if __name__ == "__main__":
    for m in (2, 3, 11):
        t0 = time.time()
        dense, labels, npar = rows_k3(m)
        nz = int(np.sum(np.any(dense != 0, axis=1)))
        rk = rank_mod(dense)
        print(f"m={m}: npar={npar}, rows={dense.shape[0]} nonzero_rows={nz}, rank={rk}, elapsed={time.time()-t0:.1f}s")


def slot_reversal(reps):
    """Map slot -> reversed cyclic slot using canonical forms."""
    sl = {}
    for i, (pat, vt) in enumerate(reps):
        sl[(pat, vt)] = i
    rev = np.zeros(len(reps), dtype=int)
    for i, (pat, vt) in enumerate(reps):
        c = oc.word_canonical(tuple(reversed(pat)), tuple(reversed(vt)))
        rev[i] = sl[c]
    assert np.all(rev[rev] == np.arange(len(reps)))
    return rev


def real_rank_k3(m):
    slots, reps, pats = word_slot_maps(3, m)
    rev = slot_reversal(reps)
    nblk = len(reps)
    # real parameter index layout: p(0), a(1..10), b(11..20), then T params
    tparam = {}  # slot -> list of (real_col, coefficient as complex 1 or i)
    nxt = 21
    for o in range(nblk):
        if o in tparam: continue
        ro = int(rev[o])
        if ro == o:
            tparam[o] = [(nxt, 1.0 + 0j)]; nxt += 1
        else:
            # T_o = re + i im ; T_ro = re - i im
            tparam[o] = [(nxt, 1.0 + 0j), (nxt + 1, 1.0j)]
            tparam[ro] = [(nxt, 1.0 + 0j), (nxt + 1, -1.0j)]
            nxt += 2
    assert nxt == 21 + nblk, (nxt, 21 + nblk)
    # Build complex rows in slot basis, then real linear rows on params (Re and Im parts)
    def sum_row_complex(msgs, u, v):
        row = {}
        for w in range(NV):
            verts = (w, u, v)
            if oc.word_is_zero(msgs, verts): continue
            c = oc.word_canonical(msgs, verts)
            s = slots[c]
            row[s] = row.get(s, 0) + 1.0
        return row
    rows = []
    seen = {}; reps_pair = []
    for u in range(NV):
        for v in range(NV):
            d = ((oc.VERTICES[v][0]-oc.VERTICES[u][0]) % 7, (oc.VERTICES[v][1]-oc.VERTICES[u][1]) % 7)
            key = tuple(sorted((min(d[0], 7-d[0]), min(d[1], 7-d[1]))))
            if key not in seen:
                seen[key] = (u, v); reps_pair.append((u, v))
    for (u, v) in reps_pair:
        r0 = sum_row_complex((0, 0, 0), u, v); r1 = sum_row_complex((1, 0, 0), u, v)
        rows.append({c: r0.get(c, 0) - r1.get(c, 0) for c in set(r0) | set(r1)})
    for (u, v) in reps_pair:
        r0 = sum_row_complex((0, 0, 1), u, v)
        for im in range(1, min(3, m)):
            ri = sum_row_complex((im, 0, 1), u, v)
            rows.append({c: ri.get(c, 0) - r0.get(c, 0) for c in set(r0) | set(ri)})
    # convert each complex row to real rows (Re, Im) over T real params
    dense = []
    for row in rows:
        re = np.zeros(nxt); imv = np.zeros(nxt)
        for s, coef in row.items():
            for col, mult in tparam[s]:
                # coef * mult is complex
                prod = coef * mult
                re[col] += prod.real
                imv[col] += prod.imag
        if np.any(re != 0): dense.append(re.astype(np.int64) % P)
        if np.any(imv != 0): dense.append(imv.astype(np.int64) % P)
    # level-2 row real
    from collections import Counter
    cnt = Counter()
    for x in range(7):
        for y in range(7):
            cnt[tuple(sorted((min(x, 7-x), min(y, 7-y))))] += 1
    keys = sorted(cnt.keys())
    lvl2 = np.zeros(nxt, dtype=np.int64)
    for i, kk in enumerate(keys):
        lvl2[1 + i] = cnt[kk] % P
        lvl2[1 + 10 + i] = (-cnt[kk]) % P
    dense.append(lvl2)
    dense = np.array(dense, dtype=np.int64)
    return dense, nxt
