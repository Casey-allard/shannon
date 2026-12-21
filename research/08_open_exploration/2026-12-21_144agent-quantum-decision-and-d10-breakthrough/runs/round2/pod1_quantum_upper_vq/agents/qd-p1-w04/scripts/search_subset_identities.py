#!/usr/bin/env python3
"""Search additional valid cyclicity/sum identities among H/Q0-subset-summed
moments of X/E/T beyond the 188 sum-rule rows.

Rows are linear forms on the 4957 real parameters:
  sum_{b in S1, c in S2} F[b,c], F in {X,E,T}, S in {H(full msg a), B_a(Q0 clique)}
Group by abstract operator word modulo cyclic rotation, S_m relabeling, and
zero products B_a B_b = 0 (a != b).  Equal-word rows give valid identities;
self-reverse words give reality constraints.
"""
from __future__ import annotations
import sys, json, time, itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import round2_common as RC

N = 4957

def main():
    t0 = time.time()
    CL, orb, layout = RC.build_model()
    orbX = orb["orbX"]; orbTE = orb["orbTE"]; M = orb["M"]
    offX = layout["offset_X"]
    E_param = layout["E_param"]; T_param = layout["T_param"]
    Q0 = [CL.VERT_INDEX[q] for q in CL.QVERTS]
    assert len(Q0) == 4
    # site options (representative message a)
    def sites_full(a): return np.arange(a*49, (a+1)*49, dtype=np.int32)
    def sites_q0(a): return (a*49 + np.array(Q0, dtype=np.int32)).astype(np.int32)

    # precompute per-orbit coefficient arrays (complex) for E/T
    def orbit_coeff_dict(param):
        d = {}
        for o, plist in param.items():
            dd = {}
            for (pidx, coef) in plist:
                dd[pidx] = dd.get(pidx, 0) + complex(coef)
            d[int(o)] = dd
        return d
    Ecoeff = orbit_coeff_dict(E_param)
    Tcoeff = orbit_coeff_dict(T_param)

    def add_orbit_counts(row, counts, off, coeffdict=None):
        if coeffdict is None:
            for o, c in enumerate(counts):
                if c:
                    row[off+o] = row.get(off+o, 0) + complex(c)
        else:
            for o, c in enumerate(counts):
                if c and o in coeffdict:
                    for pidx, co in coeffdict[o].items():
                        row[pidx] = row.get(pidx, 0) + c * co
        return row

    def build_row(F, S1, S2):
        # S1,S2 arrays of site indices
        sub = orbX[np.ix_(S1, S2)] if F == "X" else orbTE[np.ix_(S1, S2)]
        norb = 20 if F == "X" else orb["nte"]
        counts = np.bincount(sub.ravel(), minlength=norb).astype(np.int64)
        row = {}
        if F == "X":
            return add_orbit_counts(row, counts, offX, None)
        return add_orbit_counts(row, counts, 0, Ecoeff if F == "E" else Tcoeff)

    # abstract word utilities: symbol -1 = H, nonnegative int = B_a
    def canon_word(syms, anchored):
        L = len(syms)
        best = None
        for r in range(L):
            rot = syms[r:] + syms[:r]
            mp = {}
            out = []
            for s in rot:
                if s == -1:
                    out.append(-1)
                else:
                    a = int(s)
                    if anchored and a == 0:
                        out.append(0)
                    else:
                        if a not in mp:
                            mp[a] = len(mp) + (1 if anchored else 0)
                        out.append(mp[a])
            key = tuple(out)
            if best is None or key < best:
                best = key
        return best

    def word_zero(syms):
        L = len(syms)
        for i in range(L):
            a = syms[i]; b = syms[(i+1) % L]
            if a != -1 and b != -1 and int(a) != int(b):
                return True
        return False

    def reverse_word(syms):
        return [syms[0]] + list(reversed(syms[1:])) if False else list(reversed(syms))

    def word_is_self_reverse(syms, anchored):
        # cyclic reverse equal to some rotation after relabeling
        rev = list(reversed(syms))
        return canon_word(rev, anchored) == canon_word(syms, anchored)

    # enumerate all rows
    rows = []         # list of (F,o1type,a1,o2type,a2, word_syms, rowdict)
    groups = defaultdict(list)
    t1 = time.time()
    for F in ("X", "E", "T"):
        anchored = (F != "X")
        opts = [("H", a) for a in range(11)] + [("B", a) for a in range(11)]
        for typ1, a1 in opts:
            for typ2, a2 in opts:
                # abstract symbols
                s1 = -1 if typ1 == "H" else int(a1)
                s2 = -1 if typ2 == "H" else int(a2)
                if F == "X":
                    syms = [s1, -1, -1, s2]
                elif F == "T":
                    syms = [s1, -1, 0, s2]   # H B_0
                else:
                    syms = [s1, 0, 0, s2]     # B_0 B_0
                if word_zero(syms):
                    continue
                key = canon_word(syms, anchored)
                S1 = sites_full(a1) if typ1 == "H" else sites_q0(a1)
                S2 = sites_full(a2) if typ2 == "H" else sites_q0(a2)
                rd = build_row(F, S1, S2)
                rd = {k: v for k, v in rd.items() if v != 0}
                rows.append({"F": F, "typ1": typ1, "a1": a1, "typ2": typ2, "a2": a2,
                             "syms": syms, "key": key, "row": rd})
                groups[key].append(len(rows)-1)
    print(f"built {len(rows)} aggregate rows, {len(groups)} canonical word classes, t={time.time()-t1:.1f}s")

    # --- candidate identity rows (real integer coefficient rows) ---
    candidates = {}
    def add_complex(d, label):
        # split Gaussian-integer dict into real/imag int rows, canonical primitive
        r = {int(k): int(round(v.real)) for k, v in d.items() if int(round(v.real)) != 0}
        im = {int(k): int(round(v.imag)) for k, v in d.items() if int(round(v.imag)) != 0}
        # verify integrality
        for k, v in d.items():
            assert abs(v.real - round(v.real)) < 1e-9 and abs(v.imag - round(v.imag)) < 1e-9
        for rr in (r, im):
            if not rr: continue
            items = sorted(rr.items())
            # primitive normalize
            from math import gcd
            g = 0
            for _k, _v in items: g = gcd(g, abs(_v))
            if g > 1: items = [(k, v//g) for k, v in items]
            if items[0][1] < 0: items = [(k, -v) for k, v in items]
            key = tuple(items)
            if key not in candidates:
                candidates[key] = label
    real_groups = 0
    for key, idxs in groups.items():
        if len(idxs) <= 1:
            continue
        real_groups += 1
        ref = rows[idxs[0]]
        for j in idxs[1:]:
            rj = rows[j]
            keys = set(ref["row"]) | set(rj["row"])
            diff = {k: ref["row"].get(k, 0) - rj["row"].get(k, 0) for k in keys}
            diff = {k: v for k, v in diff.items() if v != 0}
            if diff:
                add_complex(diff, f"cyc:{ref['F']}/{ref['typ1']}{ref['a1']}-{ref['typ2']}{ref['a2']}"
                                  f" == {rj['F']}/{rj['typ1']}{rj['a1']}-{rj['typ2']}{rj['a2']}")
        # reality of self-reverse classes using reference row
        syms = ref["syms"]; anch = (ref["F"] != "X")
        if word_is_self_reverse(syms, anch):
            imrow = {int(k): int(round(v.imag)) for k, v in ref["row"].items() if int(round(v.imag)) != 0}
            if imrow:
                add_complex(complex(0, 1) * sum(0 for _ in []) if False else {k: complex(0, v) for k, v in imrow.items()},
                            f"reality:{ref['F']}")
    print(f"candidate raw real rows: {len(candidates)} from {real_groups} multi-rep word classes, t={time.time()-t0:.1f}s")

    # --- compare to known 188+552 rows ---
    # load round-1 sumrule candidates (188 rows) and zero columns from my round1 meta
    r1 = RC.ROUND1_W04 / "outputs"
    meta = json.loads((r1/"sumrule_candidates_meta.json").read_text())
    zc = set(meta["zero_columns_info"]["zero_columns_sorted"])
    sr = np.load(r1/"sumrule_candidates.npz")
    known_rows = [{} for _ in range(int(sr["shape"][0]))]
    for i,c,v in zip(sr["row"],sr["col"],sr["val"]): known_rows[int(i)][int(c)] = int(v)
    zero_rows = [{int(c):1} for c in zc]
    # candidate rows
    cand_rows = [dict(k) for k in candidates.keys()]
    # exact rank via sparse RREF over Q
    from fractions import Fraction
    def sparse_rref_count(rows, ncols=4957):
        piv = {}
        for row in rows:
            cur = {int(c): Fraction(int(v)) for c, v in row.items() if v != 0}
            for pc in sorted(piv):
                if pc in cur:
                    f = cur[pc]; pr = piv[pc]
                    for k, v in pr.items():
                        nv = cur.get(k, 0) - f*v
                        if nv == 0: cur.pop(k, None)
                        else: cur[k] = nv
            if not cur: continue
            c = min(cur); pv = cur[c]
            cur = {k: v/pv for k, v in cur.items()}
            for pc in list(piv):
                qr = piv[pc]
                if c in qr:
                    f = qr[c]
                    for k, v in cur.items():
                        nv = qr.get(k, 0) - f*v
                        if nv == 0: qr.pop(k, None)
                        else: qr[k] = nv
            piv[c] = cur
        return len(piv), piv

    # rank of candidates alone
    t2 = time.time()
    rk_c, piv_c = sparse_rref_count(cand_rows)
    print(f"candidate combined rank alone: {rk_c} (t={time.time()-t2:.1f}s)")
    # rank with known rows
    t2 = time.time()
    rk_known, piv_k = sparse_rref_count(known_rows + zero_rows)
    print(f"known 188+552 rank: {rk_known} (t={time.time()-t2:.1f}s)")
    t2 = time.time()
    rk_union, piv_u = sparse_rref_count(known_rows + zero_rows + cand_rows)
    print(f"union rank: {rk_union}; added by candidates: {rk_union - rk_known} (t={time.time()-t2:.1f}s)")

    # extract new independent candidate rows (greedy over candidates against known)
    piv = piv_k
    new_rows = []
    new_labels = []
    cand_labels = list(candidates.values())
    for ri, row in enumerate(cand_rows):
        cur = {int(c): Fraction(int(v)) for c, v in row.items() if v != 0}
        for pc in sorted(piv):
            if pc in cur:
                f = cur[pc]; pr = piv[pc]
                for k, v in pr.items():
                    nv = cur.get(k, 0) - f*v
                    if nv == 0: cur.pop(k, None)
                    else: cur[k] = nv
        if cur:
            c = min(cur); pv = cur[c]
            cur = {k: v/pv for k, v in cur.items()}
            for pc in list(piv):
                qr = piv[pc]
                if c in qr:
                    f = qr[c]
                    for k, v in cur.items():
                        nv = qr.get(k, 0) - f*v
                        if nv == 0: qr.pop(k, None)
                        else: qr[k] = nv
            piv[c] = cur
            new_rows.append(row)
            new_labels.append(cand_labels[ri])
    print("greedy new independent candidates beyond known 188+zeros:", len(new_rows))
    print("new labels:", new_labels)
    # group info
    ginfo = []
    for k, idxs in groups.items():
        ginfo.append({"key": list(k), "size": len(idxs),
                      "examples": [{"F": rows[j]["F"], "typ1": rows[j]["typ1"], "a1": rows[j]["a1"],
                                    "typ2": rows[j]["typ2"], "a2": rows[j]["a2"],
                                    "syms": rows[j]["syms"]} for j in idxs[:6]]})
    (RC.OUT / "subset_search_groups.json").write_text(json.dumps(ginfo, indent=1))
    print("new rank total", len(piv))
    # save summary
    out = {
        "n_aggregate_rows": len(rows),
        "n_word_classes": len(groups),
        "n_candidate_real_rows": len(candidates),
        "candidate_rank_alone": rk_c,
        "known_rank_188_plus_552zeros": rk_known,
        "union_rank": rk_union,
        "added_rank": rk_union - rk_known,
        "n_new_independent_rows": len(new_rows),
        "elapsed_s": round(time.time()-t0,2),
    }
    (RC.OUT / "subset_search_summary.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(RC.OUT / "subset_search_new_rows.npz",
        row=np.concatenate([np.full(len(r), i, dtype=np.int32) for i,r in enumerate(new_rows)]) if new_rows else np.array([],dtype=np.int32),
        col=np.array([k for r in new_rows for k in r],dtype=np.int32),
        val=np.array([v for r in new_rows for v in r.values()],dtype=np.int32),
        shape=np.array([len(new_rows),N],dtype=np.int64))
    (RC.OUT / "subset_search_new_rows_labels.json").write_text(json.dumps(
        {"n_new": len(new_rows), "labels": new_labels, "rows": new_rows}, indent=1))
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
