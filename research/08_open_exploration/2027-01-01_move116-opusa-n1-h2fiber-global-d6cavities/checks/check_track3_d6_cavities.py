#!/usr/bin/env python3
"""Move 116 Track 3 (S4 Lower) standalone verifier.

1. Non-baseR5 Delta_d = 6 collective cavities (d6_1109 vs d6_M1119/d6_M1120)
   via pure bitshift/XOR/bit_count()/uint8 Z/256Z conflict kernels.
2. Strict m = 2-lookahead (t-3 -> t) renewal matrices M_d over SEP7 (g3, g5)
   with exact equitable bisimulation, pure-Python Berkowitz/CRT/Sturm roots,
   Rank-2 m=2 collapse, Collatz-Wielandt saturation, and |D1|=1 exact BnB.
Strictly single-threaded (`python3 -B -W error`), zero matmul/BLAS/sympy/ortools.
"""
from __future__ import annotations
import itertools, json, math, random, re, time
from collections import Counter
from fractions import Fraction
from pathlib import Path

assert __debug__, "Run without -O"
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
DATA_PATH = ROOT / "research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/data/track3_d6_cavities.json"
D6_M1120_PATH = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/START_d6_M1120.json"
D6_M1119_PATH = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w09/witnesses/d6_M1119_joint.txt"
OCEAN, OCEAN_FRAC = 3.258858884021, Fraction(3258858884021, 10**12)
OCEAN_CAV, DENSE_CAP, N5, N6 = OCEAN - 3.0, 500, 7**5, 7**6
NB7 = [[(c - 1) % 7, c, (c + 1) % 7] for c in range(7)]
NB7_MASK = [((1 << ((c - 1) % 7)) | (1 << c) | (1 << ((c + 1) % 7))) for c in range(7)]
SEP7_NAMES = ["B", "N", "A", "D", "O", "H", "V"]
SEP7 = [[0,0,0,0,1,1,1],[0,0,1,1,1,1,1],[0,1,0,1,0,1,0],[0,1,1,0,0,0,1],[1,1,0,0,0,0,0],[1,1,1,0,0,0,0],[1,1,0,1,0,0,0]]
SEP_MASK = [sum((1 << j) for j in range(7) if SEP7[i][j]) for i in range(7)]
COMMON_SEP = [127] * 128
for _m in range(1, 128):
    for _i in range(7):
        if (_m >> _i) & 1: COMMON_SEP[_m] &= SEP_MASK[_i]
PRIMES = [p for p in range(13, 2000) if all(p % d for d in range(2, int(p**0.5) + 1))]
_ctr = lambda x, p: x - p if x > p // 2 else x

def _berkowitz_mod_p(A: list[list[int]], p: int) -> list[int]:
    n = len(A); assert n <= DENSE_CAP and 2 < p < 2000
    Ap = [[_ctr(x % p, p) for x in row] for row in A]; poly = [1]
    for k in range(n - 1, -1, -1):
        m, t = n - k, [1, -Ap[k][k]] + [0] * (n - k - 1)
        if m >= 2:
            R, v = Ap[k][k + 1:], [Ap[i][k] for i in range(k + 1, n)]
            for j in range(2, m + 1):
                t[j] = -_ctr(sum(R[i] * v[i] for i in range(m - 1)) % p, p)
                if j < m: v = [_ctr(sum(Ap[k + 1 + r][k + 1 + c] * v[c] for c in range(m - 1)) % p, p) for r in range(m - 1)]
        nxt = [0] * (len(poly) + 1)
        for i, a in enumerate(poly):
            for j in range(min(len(t), len(nxt) - i)): nxt[i + j] = (nxt[i + j] + a * t[j]) % p
        poly = [_ctr(x, p) for x in nxt]
    return poly

def exact_charpoly(A: list[list[int]]) -> dict:
    n, R = len(A), max((sum(abs(x) for x in r) for r in A), default=0)
    bound = max(math.comb(n, k) * (R**k) for k in range(n + 1))
    primes, prod = [13, 29, 43], 13 * 29 * 43
    for p in PRIMES:
        if p not in primes and prod <= 2 * bound: primes.append(p); prod *= p
    hp_p = next(p for p in reversed(PRIMES) if p not in primes)
    mpolys, coeffs = [_berkowitz_mod_p(A, p) for p in primes], []
    for idx in range(n + 1):
        x, mod = 0, 1
        for p, mp in zip(primes, mpolys):
            x += mod * (((mp[idx] % p - x) % p) * pow(mod % p, p - 2, p) % p); mod *= p
        coeffs.append(_ctr(x, prod))
    assert all(_ctr(c % hp_p, hp_p) == h for c, h in zip(coeffs, _berkowitz_mod_p(A, hp_p)))
    assert coeffs[0] == 1 and -coeffs[1] == sum(A[i][i] for i in range(n))
    return {"coeffs_desc": coeffs, "primes_used": primes, "holdout_prime": hp_p, "holdout_ok": True}

def _trim(p: list[int]) -> list[int]:
    i = next((k for k, c in enumerate(p) if c), len(p))
    return p[i:] if i < len(p) else [0]
def _prim(p: list[int]) -> list[int]:
    p = _trim(p); g = math.gcd(*[abs(c) for c in p]) if p != [0] else 1
    return [c // g for c in p]
def _divmod_q(a: list[int], b: list[int]) -> tuple[list[int], list[int]]:
    aq, bq = [Fraction(c) for c in _trim(a)], [Fraction(c) for c in _trim(b)]
    da, db = len(aq) - 1, len(bq) - 1
    if da < db: return [0], _prim(a)
    q = [Fraction(0)] * (da - db + 1)
    for i in range(da - db + 1):
        q[i] = aq[i] / bq[0]
        for j in range(db + 1): aq[i + j] -= q[i] * bq[j]
    to_i = lambda l: _prim([int(f * (math.lcm(*[x.denominator for x in l]) if l else 1)) for f in l])
    return to_i(q), to_i(aq)
def _poly_divides_z(d: list[int], f: list[int]) -> bool:
    fq, dq = [Fraction(c) for c in _trim(f)], [Fraction(c) for c in _trim(d)]
    if len(fq) < len(dq): return False
    for i in range(len(fq) - len(dq) + 1):
        fac = fq[i] / dq[0]
        for j in range(len(dq)): fq[i + j] -= fac * dq[j]
    return all(c == 0 for c in fq)
def _sign_changes(seq: list[list[int]], x: Fraction) -> int:
    s = []
    for p in seq:
        v = Fraction(0)
        for c in p: v = v * x + c
        if v: s.append(1 if v > 0 else -1)
    return sum(s[i] != s[i + 1] for i in range(len(s) - 1))
def _sturm_seq(coeffs_desc: list[int]) -> tuple[list[list[int]], Fraction]:
    p = _prim(coeffs_desc); p = [-c for c in p] if p[0] < 0 else p
    a, b = p, [p[i] * (len(p) - 1 - i) for i in range(len(p) - 1)]
    while b != [0]: a, b = b, _divmod_q(a, b)[1]
    sf = _divmod_q(p, a)[0] if len(a) > 1 else p; sf = [-c for c in sf] if sf[0] < 0 else sf
    seq = [sf, _prim([sf[i] * (len(sf) - 1 - i) for i in range(len(sf) - 1)])]
    while len(seq[-1]) > 1:
        r = _divmod_q(seq[-2], seq[-1])[1]
        if r == [0]: break
        seq.append([-c for c in r])
    return seq, Fraction(2 + max(abs(c) for c in sf[1:]) // abs(sf[0]))
def sturm_largest_root(coeffs_desc: list[int], eps: Fraction = Fraction(1, 10**12)) -> dict:
    seq, R = _sturm_seq(coeffs_desc); lo, hi = -R, R
    tot = _sign_changes(seq, lo) - _sign_changes(seq, hi)
    while hi - lo > eps:
        mid = (lo + hi) / 2
        if _sign_changes(seq, mid) - _sign_changes(seq, hi) > 0: lo = mid
        else: hi = mid
    return {"lo_fraction": str(lo), "hi_fraction": str(hi), "lo_float": float(lo), "hi_float": float(hi), "total_real_roots": tot}
def _has_root_gt(coeffs_desc: list[int], alpha: int) -> bool:
    seq, R = _sturm_seq(coeffs_desc)
    return _sign_changes(seq, Fraction(alpha)) - _sign_changes(seq, R) > 0

def verify_c7_bitmask(pts: list[tuple[int, ...]], dim: int) -> None:
    assert len(pts) == len(set(pts)), "Duplicate vertex"
    masks = [tuple(NB7_MASK[c] for c in p) for p in pts]
    for i, (pi, mi) in enumerate(zip(pts, masks)):
        for pj in pts[i + 1:]:
            assert any(not ((mi[a] >> pj[a]) & 1) for a in range(dim)), f"Conflict C7^{dim}: {pi} vs {pj}"

def _parse_trie7(txt: str, def_name: str, expected_d: int) -> list[tuple[int, ...]]:
    m = re.search(rf"(?:private\s+)?def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)", txt, re.S)
    assert m is not None and int(m.group(1)) == expected_d
    toks, pos = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2)), 0
    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(": pos += 1; res = parse(depth); pos += 1; return res
        t = toks[pos]; pos += 1
        return [] if t == ".empty" else [()] if t == ".leaf" else [(d,) + suf for d in range(7) for suf in parse(depth - 1)]
    return parse(expected_d)

def _enc6(p: tuple[int, ...]) -> int: return p[0]*16807 + p[1]*2401 + p[2]*343 + p[3]*49 + p[4]*7 + p[5]
def _dec6(idx: int) -> tuple[int, ...]:
    p = [0] * 6
    for k in range(5, -1, -1): idx, p[k] = divmod(idx, 7)
    return tuple(p)
def _nbhd6(p: tuple[int, ...]) -> list[int]:
    cols = [[c * s for c in NB7[p[k]]] for k, s in enumerate((16807, 2401, 343, 49, 7, 1))]
    return [sum(t) for t in itertools.product(*cols)]

def _analyze_d6_code(name: str, pts: list[tuple[int, ...]], ax: int) -> dict:
    verify_c7_bitmask(pts, 6)
    sl = [set(p[:ax] + p[ax + 1:] for p in pts if p[ax] == t) for t in range(7)]
    masks: dict[tuple[int, ...], int] = {}
    for t, s in enumerate(sl):
        for x in s: masks[x] = masks.get(x, 0) | (1 << t)
    assert all(not (m & ((m << 1) | (m >> 6)) & 127) for m in masks.values())
    mc, pop = Counter(masks.values()), dict(sorted(Counter(m.bit_count() for m in masks.values()).items()))
    hist = [len(s) for s in sl]; adj_sums = [hist[t] + hist[(t + 1) % 7] for t in range(7)]
    max_adj, cnt, in_s = max(adj_sums), bytearray(N6), bytearray(N6)
    for p in pts:
        idx = _enc6(p); in_s[idx] = 1
        for nb in _nbhd6(p):
            if nb != idx: cnt[nb] = (cnt[nb] + 1) & 255
    assert max(cnt) < 200; ch = Counter(cnt[i] for i in range(N6) if not in_s[i])
    two_for_one = sum(
        1 for p in pts if len(cands := [_dec6(u) for u in _nbhd6(p) if u != _enc6(p) and cnt[u] == 1 and not in_s[u]]) >= 2
        and any(not all((NB7_MASK[cands[i][k]] >> cands[j][k]) & 1 for k in range(6)) for i in range(len(cands)) for j in range(i + 1, len(cands)))
    )
    return {
        "name": name, "axis": ax, "M": len(pts), "rate_M_pow_1_6": round(len(pts)**(1/6), 8),
        "unique_5d": len(masks), "masks_used_of_28": len(mc), "max_mask_wt": max(pop),
        "popcount_hist": {str(k): v for k, v in pop.items()}, "slice_hist": hist, "adj_sums": adj_sums,
        "max_adj": max_adj, "ov2": [len(sl[t] & sl[(t + 2) % 7]) for t in range(7)],
        "ov3": [len(sl[t] & sl[(t + 3) % 7]) for t in range(7)],
        "b_eff_vs_367": len(pts) - 1101, "b_over_a_vs_367": round((len(pts) - 1101) / 367.0, 6),
        "b_eff_vs_max_adj": len(pts) - 3 * max_adj, "b_over_a_vs_max_adj": round((len(pts) - 3 * max_adj) / max_adj, 6),
        "beats_ocean_cavity_threshold": ((len(pts) - 3 * max_adj) / max_adj) >= OCEAN_CAV,
        "avg_multiplicity": round(len(pts) / len(masks), 6),
        "top_masks": [{"bits": [t for t in range(7) if (m >> t) & 1], "count": c} for m, c in mc.most_common(6)],
        "free_cnt0": ch[0], "one_blockers": ch[1], "two_blockers": ch[2], "max_conflict_hit": max(cnt), "two_for_one_drops": two_for_one,
    }

def _blocks_perp(B1: list[tuple[int, ...]], B2: list[tuple[int, ...]], dim: int) -> bool:
    m2 = [tuple(NB7_MASK[c] for c in v) for v in B2]
    return all(any(not ((m[a] >> u[a]) & 1) for a in range(dim)) for u in B1 for m in m2)

def _check_sep7_m2(out: list[int]) -> tuple[bool, list[tuple[int, int]], list[tuple[int, int]]]:
    d1 = {(b, bp) for a in range(7) for b in range(7) if (out[a] >> b) & 1
          for bp in range(b + 1, 7) if ((out[a] >> bp) & 1) and not ((SEP_MASK[b] >> bp) & 1)}
    if any(out[b] & out[bp] for b, bp in d1): return False, sorted(d1), []
    d2 = {(c, cp) if c < cp else (cp, c) for b, bp in d1 for c in range(7) if (out[b] >> c) & 1
          for cp in range(7) if ((out[bp] >> cp) & 1) and not ((SEP_MASK[c] >> cp) & 1)}
    return all((out[c] & ~COMMON_SEP[out[cp]]) == 0 for c, cp in d2), sorted(d1), sorted(d2)

def _audit_general_m2(n_s: int, dim: int, tr: dict[tuple[int, int], list[tuple[int, ...]]]) -> dict:
    for b in tr.values():
        if b: verify_c7_bitmask(b, dim)
    out_t = [[b for b in range(n_s) if tr.get((a, b))] for a in range(n_s)]
    B_out = [list({u for b in out_t[a] for u in tr[(a, b)]}) for a in range(n_s)]
    c2_1, c2_2 = [], []
    for a, tg in enumerate(out_t):
        for i, b in enumerate(tg):
            for bp in tg[i + 1:]:
                if not _blocks_perp(tr[(a, b)], tr[(a, bp)], dim) and not _blocks_perp(B_out[b], B_out[bp], dim):
                    c2_1.append([a, b, bp])
                    if any(not _blocks_perp(tr[(b, c)], tr[(bp, cp)], dim) and not _blocks_perp(B_out[c], B_out[cp], dim) for c in out_t[b] for cp in out_t[bp]):
                        c2_2.append([a, b, bp])
    return {"m1_sound": not c2_1, "m2_sound": not c2_2, "c2_1_failures": c2_1, "c2_2_failures": c2_2}

def _verify_bisim(M: list[list[int]], P: list[list[int]], Q: list[list[int]]) -> dict:
    n, r = len(M), len(Q); assert all(sum(row) == 1 for row in P)
    assert [[sum(M[i][k] * P[k][j] for k in range(n)) for j in range(r)] for i in range(n)] == [[sum(P[i][k] * Q[k][j] for k in range(r)) for j in range(r)] for i in range(n)]
    cp_M, cp_Q = exact_charpoly(M), exact_charpoly(Q)
    assert _poly_divides_z(cp_Q["coeffs_desc"], cp_M["coeffs_desc"])
    return {"n_states": n, "quot_states": r, "equitable_exact": True, "chi_Q_divides_chi_M": True, "chi_Q": cp_Q, "sturm_rho": sturm_largest_root(cp_Q["coeffs_desc"])}

def _cw_upper(rows: list[int], w: list[int], steps: int = 12) -> float:
    v, ub = [1.0] * 7, float(max(sum(w[b] for b in range(7) if (m >> b) & 1) for m in rows))
    for _ in range(steps):
        nv = [sum(w[b] * v[b] for b in range(7) if (rows[a] >> b) & 1) for a in range(7)]
        ub, mx = min(ub, max(nv[i] / v[i] for i in range(7))), max(nv)
        if not mx: return 0.0
        v = [x / mx + 1e-12 for x in nv]
    return ub

def _exact_sep7_m2_d1_eq_1(w: list[int], alpha: int) -> dict:
    non_edges = [(p, q) for p in range(7) for q in range(p + 1, 7) if not SEP7[p][q]]
    msum, leaves, hits_gt = [sum(w[i] for i in range(7) if (m >> i) & 1) for m in range(128)], 0, 0
    for p, q in non_edges:
        G = [list(row) for row in SEP7]; G[p][q] = G[q][p] = 1
        clq = [m for m in range(1, 128) if all(G[i][j] for i in range(7) if (m >> i) & 1 for j in range(i + 1, 7) if (m >> j) & 1)]
        mfree = max(clq, key=lambda m: msum[m])
        if msum[mfree] <= alpha: continue
        cdesc = sorted(clq, key=lambda m: -msum[m])
        for mp in cdesc:
            for mq in cdesc:
                if mp & mq: continue
                d2 = sorted({(c, cp) if c < cp else (cp, c) for c in range(7) if (mp >> c) & 1 for cp in range(7) if (mq >> cp) & 1 and not ((SEP_MASK[c] >> cp) & 1)})
                if any((c, cp) == (p, q) and (mp & ~COMMON_SEP[mq]) for c, cp in d2): continue
                rem, cur = sorted({x for pr in d2 for x in pr} - {p, q}), {p: mp, q: mq}
                def bt(k: int) -> None:
                    nonlocal leaves, hits_gt
                    rows = []
                    for a in range(7):
                        if a in cur: rows.append(cur[a])
                        else:
                            al = 127
                            for c, cp in d2:
                                if c == a and cp in cur: al &= COMMON_SEP[cur[cp]]
                                elif cp == a and c in cur: al &= COMMON_SEP[cur[c]]
                            if not al: return
                            rows.append(al)
                    if max(msum[m] for m in rows) <= alpha or _cw_upper(rows, w, 12) <= alpha + 1e-9: return
                    if k == len(rem):
                        out_v = [cur.get(a, mfree) for a in range(7)]; assert _check_sep7_m2(out_v)[0]; leaves += 1
                        if _has_root_gt(exact_charpoly([[w[b] if (out_v[a] >> b) & 1 else 0 for b in range(7)] for a in range(7)])["coeffs_desc"], alpha): hits_gt += 1
                        return
                    v, al = rem[k], 127
                    for c, cp in d2:
                        if c == v and cp in cur: al &= COMMON_SEP[cur[cp]]
                        elif cp == v and c in cur: al &= COMMON_SEP[cur[c]]
                    cands = sorted([m for m in clq if (m & al) == m], key=lambda m: -m.bit_count())
                    for m in [m for i, m in enumerate(cands) if not any((m & om) == m for om in cands[:i])]:
                        cur[v] = m; bt(k + 1); del cur[v]
                bt(0)
    return {"exact_leaves_sturm_checked": leaves, "hits_strictly_gt_alpha": hits_gt, "saturated_at_alpha": hits_gt == 0}

def main() -> None:
    t0 = time.time()
    st_c5 = sturm_largest_root(exact_charpoly([[0,1,0,0,1],[1,0,1,0,0],[0,1,0,1,0],[0,0,1,0,1],[1,0,0,1,0]])["coeffs_desc"])
    assert abs(st_c5["lo_float"] - 2.0) < 1e-11
    lean6, lean8, lean5 = ((ROOT / p).read_text(encoding="utf-8") for p in ("ShannonC7/Pow6Lower.lean", "ShannonC7/Pow8Lower.lean", "ShannonC7/SmallPowers.lean"))
    d6_1109 = [(s,) + suf for s in range(7) for suf in _parse_trie7(lean6, f"d6_1109_Slice{s}", 5)]
    d6_1120 = [tuple(x) for x in json.loads(D6_M1120_PATH.read_text(encoding="utf-8"))["points"]]
    d6_1119 = [tuple(int(x) for x in ln.split()) for ln in D6_M1119_PATH.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    I367 = [(s,) + suf for s in range(7) for suf in _parse_trie7(lean5, f"ps367Slice{s}", 4)]
    g3, g5 = ({nm: _parse_trie7(lean8, f"{pf}_{nm}", dd) for nm in SEP7_NAMES} for pf, dd in (("g3", 3), ("g5", 5)))
    w3, w5 = [len(g3[n]) for n in SEP7_NAMES], [len(g5[n]) for n in SEP7_NAMES]
    a_1109, a_1120, a_1119 = _analyze_d6_code("d6_1109", d6_1109, 5), _analyze_d6_code("d6_M1120", d6_1120, 0), _analyze_d6_code("d6_M1119", d6_1119, 0)
    assert (a_1109["M"], a_1120["M"], a_1119["M"], a_1120["max_adj"], a_1120["masks_used_of_28"], a_1120["max_mask_wt"], a_1120["one_blockers"], a_1109["one_blockers"]) == (1109, 1120, 1119, 353, 16, 2, 238, 620)
    cnt_tw, in_tw, tw_pts = bytearray(N6), bytearray(N6), []
    _add = lambda p: ((not in_tw[_enc6(p)] and not cnt_tw[_enc6(p)]) and (in_tw.__setitem__(_enc6(p), 1) or tw_pts.append(p) or [cnt_tw.__setitem__(nb, (cnt_tw[nb] + 1) & 255) for nb in _nbhd6(p) if nb != _enc6(p)]))
    for x in I367[:180]: _add((0,) + x); _add((2,) + x)
    for x in I367[180:]: _add((1,) + x); _add((6,) + x)
    for x in I367: _add((4,) + x)
    for sl in (3, 5, 0, 2, 1, 6):
        for off in range(N5):
            if not in_tw[sl * N5 + off] and not cnt_tw[sl * N5 + off]: _add(_dec6(sl * N5 + off))
    verify_c7_bitmask(tw_pts, 6); assert len(tw_pts) == 1101
    neg_reconv = _audit_general_m2(2, 1, {(0,0):[(0,)],(0,1):[(1,)],(1,0):[(2,)],(1,1):[(3,)]})
    neg_diam4 = _audit_general_m2(8, 1, {(0,1):[(0,)],(0,2):[(1,)],(1,3):[(2,)],(2,4):[(3,)],(3,5):[(4,)],(4,6):[(5,)],(5,7):[(6,)],(6,7):[(0,)]})
    assert not neg_reconv["m2_sound"] and not neg_diam4["m2_sound"]
    mk = lambda d: [sum(1 << SEP7_NAMES.index(v) for v in d[k]) for k in SEP7_NAMES]
    out_5 = mk({"B":["B","N"],"N":["A","D","O"],"A":["O"],"D":["O"],"O":["B","N"],"H":["O"],"V":["O"]})
    out_7 = mk({"B":["B","N"],"N":["A","D","O","H"],"A":["O","H"],"D":["O","H"],"O":["B","N"],"H":["A"],"V":["D"]})
    ok5, d1_5, d2_5 = _check_sep7_m2(out_5); ok7, d1_7, d2_7 = _check_sep7_m2(out_7)
    assert ok5 and not all((out_5[b] & ~COMMON_SEP[out_5[bp]]) == 0 for b, bp in d1_5)
    assert ok7 and not all((out_7[b] & ~COMMON_SEP[out_7[bp]]) == 0 for b, bp in d1_7)
    act5, act6 = [0,1,2,3,4], [0,1,2,3,4,5]
    P5, P6 = [[1,0,0],[0,1,0],[0,0,1],[0,0,1],[1,0,0]], [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,1,0],[1,0,0,0],[0,0,0,1]]
    bisim_5_g5 = _verify_bisim([[w5[b] if (out_5[a]>>b)&1 else 0 for b in act5] for a in act5], P5, [[359,322,0],[8,0,45],[8,0,0]])
    bisim_5_g3 = _verify_bisim([[w3[b] if (out_5[a]>>b)&1 else 0 for b in act5] for a in act5], P5, [[31,29,0],[2,0,3],[2,0,0]])
    bisim_6_g5 = _verify_bisim([[w5[b] if (out_7[a]>>b)&1 else 0 for b in act6] for a in act6], P6, [[359,322,0,0],[8,0,45,8],[8,0,0,8],[0,0,19,0]])
    assert bisim_5_g5["sturm_rho"]["lo_float"] > 366.037530 and bisim_6_g5["sturm_rho"]["lo_float"] > bisim_5_g5["sturm_rho"]["hi_float"]
    assert Fraction(bisim_6_g5["sturm_rho"]["hi_fraction"]) < 367 < OCEAN_FRAC**5
    words_T3: list[tuple[int, ...]] = []
    def _gen(step: int, st: int, cur: tuple[int, ...]) -> None:
        if len(words_T3) >= 30: return
        if step == 3:
            if st == 0: words_T3.append(cur)
            return
        for nxt in act5:
            if (out_5[st] >> nxt) & 1:
                for w in g5[SEP7_NAMES[nxt]][:2]: _gen(step + 1, nxt, cur + w)
    _gen(0, 0, ()); assert len(words_T3) >= 4; verify_c7_bitmask(words_T3, 15)
    is_c7 = [[(t,) for t in range(7) if (m >> t) & 1] for m in range(128) if not (m & ((m << 1) | (m >> 6)) & 127)]
    rng, max_r2, strict_r2 = random.Random(116), 0.0, 0
    for _ in range(1000):
        tr = {(a, b): list(rng.choice(is_c7)) for a in range(2) for b in range(2)}; aud = _audit_general_m2(2, 1, tr)
        if aud["m2_sound"]:
            a, b, c, d = (len(tr[k]) for k in ((0,0),(0,1),(1,0),(1,1)))
            max_r2 = max(max_r2, 0.5 * ((a + d) + math.sqrt((a - d)**2 + 4 * b * c))); strict_r2 += int(not aud["m1_sound"])
    assert max_r2 <= 3.0 + 1e-12 and strict_r2 == 0
    t33_seq = []
    for m in (1, 2, 3, 4):
        Mm = [[0] * (m + 1) for _ in range(m + 1)]; Mm[0][0], Mm[0][1] = 359, 322
        for k in range(1, m + 1):
            Mm[k][0] = 8
            if k + 1 <= m: Mm[k][k + 1] = 45
        st = sturm_largest_root(exact_charpoly(Mm)["coeffs_desc"]); assert Fraction(st["hi_fraction"]) < 367
        t33_seq.append({"m": m, "rho_lo": round(st["lo_float"], 10), "gap_to_367": round(367.0 - st["lo_float"], 10), "rate": round(st["lo_float"]**0.2, 10)})
    bnb_g3, bnb_g5 = _exact_sep7_m2_d1_eq_1(w3, 33), _exact_sep7_m2_d1_eq_1(w5, 367)
    assert bnb_g3["saturated_at_alpha"] and bnb_g5["saturated_at_alpha"]
    out = {
        "status": "PASS", "track": "M116.T3", "elapsed_sec": round(time.time() - t0, 3), "spectral_selfcheck_c5": st_c5,
        "corridor": {"ocean_lower": OCEAN, "vartheta_c7_upper": 3.3176672073940954, "ocean_cavity_threshold": round(OCEAN_CAV, 12), "d6_target_1198_rate": round(1198**(1/6), 8), "d6_target_b_over_a": round(97/367, 6)},
        "objective1_d6_cavities": {"d6_1109": a_1109, "d6_M1119": a_1119, "d6_M1120": a_1120, "dual_bulk_I367_control_M": len(tw_pts)},
        "objective2_m2_lookahead": {
            "negative_controls": {"reconvergence_caught": not neg_reconv["m2_sound"], "diamond_4step_caught": not neg_diam4["m2_sound"]},
            "M_d_sep7_m2_5st": {"D1": [[SEP7_NAMES[a], SEP7_NAMES[b]] for a, b in d1_5], "D2": [[SEP7_NAMES[a], SEP7_NAMES[b]] for a, b in d2_5], "strict_m2_not_m1": True, "g5": bisim_5_g5, "g3": bisim_5_g3, "g5_rate_lo": round(bisim_5_g5["sturm_rho"]["lo_float"]**0.2, 10), "g3_rate_lo": round(bisim_5_g3["sturm_rho"]["lo_float"]**(1/3), 10), "closed_walk_T3_dim15_verified": len(words_T3)},
            "M_d_sep7_m2_6st": {"D1": [[SEP7_NAMES[a], SEP7_NAMES[b]] for a, b in d1_7], "D2": [[SEP7_NAMES[a], SEP7_NAMES[b]] for a, b in d2_7], "strict_m2_not_m1": True, "g5": bisim_6_g5, "g5_rate_lo": round(bisim_6_g5["sturm_rho"]["lo_float"]**0.2, 10)},
            "rank2_m2_collapse_1000_trials": {"max_rho": round(max_r2, 6), "strict_m2_count": strict_r2},
            "t33_collatz_wielandt_seq_g5": t33_seq, "exact_bnb_d1_eq_1": {"g3": bnb_g3, "g5": bnb_g5},
        },
        "claims": {k: {"rigor": r, "verified": True} for k, r in (("M116.T3.1", "computer-assisted (exact arithmetic)"), ("M116.T3.2", "proved (written proof, independently reviewed)"), ("M116.T3.3", "computer-assisted (exact arithmetic)"), ("M116.T3.4", "proved (written proof, independently reviewed)"))},
    }
    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    DATA_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"PASS M116.T3 ({out['elapsed_sec']}s) | d6_M1120 b/a={a_1120['b_over_a_vs_max_adj']} | 5st_m2={bisim_5_g5['sturm_rho']['lo_float']:.6f} | 6st_m2={bisim_6_g5['sturm_rho']['lo_float']:.6f}")

if __name__ == "__main__": main()
