#!/usr/bin/env python3
"""Move 117 Track 3 (S4 Lower) standalone verifier: SEP16/ACT16 multi-gate m=2 renewal + d6_M1120 rigidity/LNS.
Strictly single-threaded (`python3 -B -W error`), zero matmul/BLAS/sympy/ortools."""
from __future__ import annotations
import json, math, random, time
from collections import Counter
from fractions import Fraction
from pathlib import Path
assert __debug__, "Run without -O"
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMPAIGN = ROOT / "research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16"
DATA_PATH = CAMPAIGN / "data/track3_sep16_renewal.json"
D6_M1120_PATH = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/START_d6_M1120.json"
D6_M1119_PATH = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w09/witnesses/d6_M1119_joint.txt"
OCEAN, OCEAN_FRAC, M116_6ST_M2_RATE = 3.258858884021, Fraction(3258858884021, 10**12), 3.2576728244
DENSE_CAP, N6 = 500, 7**6
NB7 = [[(c - 1) % 7, c, (c + 1) % 7] for c in range(7)]
NB7_MASK = [((1 << ((c - 1) % 7)) | (1 << c) | (1 << ((c + 1) % 7))) for c in range(7)]
_nb_m = lambda m: (m | (m << 1) | (m >> 1) | (m << 6) | (m >> 6)) & 127
_ctr = lambda x, p: x - p if x > p // 2 else x
PRIMES = [p for p in range(13, 2000) if all(p % d for d in range(2, int(p**0.5) + 1))]
def _berkowitz_mod_p(A: list[list[int]], p: int) -> list[int]:
    n = len(A); assert n <= DENSE_CAP and 2 < p < 2000
    Ap, poly = [[_ctr(x % p, p) for x in row] for row in A], [1]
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
    hp, coeffs = next(p for p in reversed(PRIMES) if p not in primes), []
    mpolys = [_berkowitz_mod_p(A, p) for p in primes]
    for idx in range(n + 1):
        x, mod = 0, 1
        for p, mp in zip(primes, mpolys):
            x += mod * (((mp[idx] % p - x) % p) * pow(mod % p, p - 2, p) % p); mod *= p
        coeffs.append(_ctr(x, prod))
    assert all(_ctr(c % hp, hp) == h for c, h in zip(coeffs, _berkowitz_mod_p(A, hp)))
    assert coeffs[0] == 1 and -coeffs[1] == sum(A[i][i] for i in range(n))
    return {"coeffs_desc": coeffs, "primes_used": primes, "holdout_prime": hp, "holdout_ok": True}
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
def sturm_largest_root(coeffs_desc: list[int], eps: Fraction = Fraction(1, 10**12)) -> dict:
    p = _prim(coeffs_desc); p = [-c for c in p] if p[0] < 0 else p
    a, b = p, [p[i] * (len(p) - 1 - i) for i in range(len(p) - 1)]
    while b != [0]: a, b = b, _divmod_q(a, b)[1]
    sf = _divmod_q(p, a)[0] if len(a) > 1 else p; sf = [-c for c in sf] if sf[0] < 0 else sf
    seq = [sf, _prim([sf[i] * (len(sf) - 1 - i) for i in range(len(sf) - 1)])]
    while len(seq[-1]) > 1:
        r = _divmod_q(seq[-2], seq[-1])[1]
        if r == [0]: break
        seq.append([-c for c in r])
    R = Fraction(2 + max(abs(c) for c in sf[1:]) // abs(sf[0])); lo, hi = -R, R
    tot = _sign_changes(seq, lo) - _sign_changes(seq, hi)
    while hi - lo > eps:
        mid = (lo + hi) / 2
        if _sign_changes(seq, mid) - _sign_changes(seq, hi) > 0: lo = mid
        else: hi = mid
    return {"lo_fraction": str(lo), "hi_fraction": str(hi), "lo_float": float(lo), "hi_float": float(hi), "total_real_roots": tot}
def verify_c7_bitmask(pts: list[tuple[int, ...]], dim: int) -> None:
    assert len(pts) == len(set(pts)), "Duplicate vertex"
    masks = [tuple(NB7_MASK[c] for c in p) for p in pts]
    for i, (pi, mi) in enumerate(zip(pts, masks)):
        for pj in pts[i + 1:]:
            assert any(not ((mi[a] >> pj[a]) & 1) for a in range(dim)), f"Conflict C7^{dim}: {pi} vs {pj}"
def _blocks_perp(B1: list[tuple[int, ...]], B2: list[tuple[int, ...]], dim: int = 5) -> bool:
    m2 = [tuple(NB7_MASK[c] for c in v) for v in B2]
    return all(any(not ((m[a] >> u[a]) & 1) for a in range(dim)) for u in B1 for m in m2)
def _extract_sep_act(pts: list[tuple[int, ...]], ax: int = 0) -> dict:
    verify_c7_bitmask(pts, 6); blocks: dict[tuple[int, ...], int] = {}
    for pt in pts: x = pt[:ax] + pt[ax + 1:]; blocks[x] = blocks.get(x, 0) | (1 << pt[ax])
    assert all(not (m & ((m << 1) | (m >> 6)) & 127) for m in blocks.values())
    mc = Counter(blocks.values()); masks = sorted(mc.keys(), key=lambda m: (-mc[m], m))
    W, N = [mc[m] for m in masks], len(masks)
    S = [[x for x, m in blocks.items() if m == mk] for mk in masks]
    SEP = [sum((1 << j) for j in range(N) if i != j and (_nb_m(masks[i]) & masks[j])) for i in range(N)]
    ACT = [sum((1 << j) for j in range(N) if i != j and _blocks_perp(S[i], S[j], 5)) for i in range(N)]
    extra = [(i, j) for i in range(N) for j in range(i + 1, N) if ((ACT[i] >> j) & 1) and not ((SEP[i] >> j) & 1)]
    return {"masks": masks, "W": W, "N": N, "S": S, "SEP": SEP, "ACT": ACT, "extra_edges": extra}
def _msum(m: int, W: list[int]) -> int:
    s = 0
    while m: lb = m & -m; s += W[lb.bit_length() - 1]; m ^= lb
    return s
def _common(m: int, sm: list[int], N: int) -> int:
    res = (1 << N) - 1
    while m: lb = m & -m; res &= sm[lb.bit_length() - 1]; m ^= lb
    return res
def _max_clqs(sm: list[int], N: int, mask: int | None = None) -> list[int]:
    res: list[int] = []
    def bk(R: int, P: int, X: int) -> None:
        if not P and not X: res.append(R); return
        piv = ((P | X) & -(P | X)).bit_length() - 1; cand = P & ~sm[piv]
        while cand:
            lb = cand & -cand; v = lb.bit_length() - 1
            bk(R | lb, P & sm[v], X & sm[v]); P ^= lb; X |= lb; cand ^= lb
    bk(0, (1 << N) - 1 if mask is None else mask, 0); return res
def _max_biclique(sm: list[int], W: list[int], N: int) -> dict:
    best = [0, 0, 0, 0, 0]
    def bt(i: int, A: int, B: int, rA: int, rB: int) -> None:
        if A and B and (wa := _msum(A, W)) + (wb := _msum(B, W)) > best[0]: best[:] = [wa + wb, wa, wb, A, B]
        if i == N or _msum(A, W) + _msum(B, W) + _msum(rA | rB, W) <= best[0]: return
        b = 1 << i
        if rA & b: bt(i + 1, A | b, B, rA & ~b, rB & sm[i])
        if rB & b: bt(i + 1, A, B | b, rA & sm[i], rB & ~b)
        bt(i + 1, A, B, rA & ~b, rB & ~b)
    bt(0, 0, 0, (1 << N) - 1, (1 << N) - 1)
    return {"sum": best[0], "wA": best[1], "wB": best[2], "A": [i for i in range(N) if (best[3] >> i) & 1], "B": [i for i in range(N) if (best[4] >> i) & 1]}
def _check_m1(out: list[int], sm: list[int], N: int) -> tuple[bool, list[list[int]]]:
    ne = [(p, q) for p in range(N) for q in range(p + 1, N) if not ((sm[p] >> q) & 1)]
    d1 = [[p, q] for p, q in ne if any((oa & ((1 << p) | (1 << q))) == ((1 << p) | (1 << q)) for oa in out)]
    return all(not (out[p] & ~_common(out[q], sm, N)) for p, q in d1), d1
def _check_m2(out: list[int], sm: list[int], N: int) -> tuple[bool, list[list[int]], list[list[int]]]:
    ne = [(p, q) for p in range(N) for q in range(p + 1, N) if not ((sm[p] >> q) & 1)]
    d1 = [[p, q] for p, q in ne if any((oa & ((1 << p) | (1 << q))) == ((1 << p) | (1 << q)) for oa in out)]
    if any(out[p] & out[q] for p, q in d1): return False, d1, []
    d2 = sorted({(c, cp) for p, q in d1 for c, cp in ne if (((out[p] >> c) & 1) and ((out[q] >> cp) & 1)) or (((out[p] >> cp) & 1) and ((out[q] >> c) & 1))})
    return all(not (out[c] & ~_common(out[cp], sm, N)) for c, cp in d2), d1, [[c, cp] for c, cp in d2]
def _verify_model(name: str, out: list[int], classes: list[list[int]], ctx: dict, sm_key: str, expect_m1: bool, pin_t3: tuple[int, int, int]) -> dict:
    W, N, sm, S = ctx["W"], ctx["N"], ctx[sm_key], ctx["S"]
    ok1, _ = _check_m1(out, sm, N); ok2, d1, d2 = _check_m2(out, sm, N)
    assert ok1 == expect_m1 and ok2, f"{name}: ok1={ok1} ok2={ok2}"
    act = [i for cls in classes for i in cls]; na, r = len(act), len(classes); assert len(act) == len(set(act))
    M = [[W[act[j]] if (out[act[i]] >> act[j]) & 1 else 0 for j in range(na)] for i in range(na)]
    P = [[1 if s in classes[j] else 0 for j in range(r)] for s in act]
    Q = [[sum(W[b] for b in classes[j] if (out[classes[i][0]] >> b) & 1) for j in range(r)] for i in range(r)]
    assert [[sum(M[i][k] * P[k][j] for k in range(na)) for j in range(r)] for i in range(na)] == [[sum(P[i][k] * Q[k][j] for k in range(r)) for j in range(r)] for i in range(na)]
    cp_M, cp_Q = exact_charpoly(M), exact_charpoly(Q)
    assert _poly_divides_z(cp_Q["coeffs_desc"], cp_M["coeffs_desc"])
    st = sturm_largest_root(cp_Q["coeffs_desc"]); assert Fraction(st["hi_fraction"]) < 364 < 367 < OCEAN_FRAC**5
    s0, s2, s3 = pin_t3; words: list[tuple[int, ...]] = []
    val_s1 = [s1 for s1 in act if ((out[s0] >> s1) & 1) and ((out[s1] >> s2) & 1) and ((out[s2] >> s3) & 1)]
    for w_i in range(4):
        for s1 in val_s1:
            if len(words) < 24 and w_i < len(S[s1]) * len(S[s2]): words.append(S[s1][w_i % len(S[s1])] + S[s2][(w_i // max(1, len(S[s1]))) % len(S[s2])] + S[s3][0])
    assert len(words) >= 24, f'{name}:{len(words)}'; verify_c7_bitmask(words, 15)
    return {
        "name": name, "graph": sm_key, "active_states": na, "quot_classes": r, "classes": classes,
        "m1_sound": ok1, "m2_sound": ok2, "strict_m2_not_m1": (ok2 and not ok1),
        "d1_count": len(d1), "d2_count": len(d2), "max_row_sum": max(sum(row) for row in Q),
        "equitable_exact": True, "chi_Q_divides_chi_M": True, "chi_Q": cp_Q, "sturm_rho": st,
        "rate_lo": round(st["lo_float"]**0.2, 10), "gap_to_364": round(364.0 - st["lo_float"], 10),
        "gap_to_ocean5": round(float(OCEAN_FRAC**5) - st["lo_float"], 10),
        "closed_walk_T3_dim15_verified": len(words), "Q": Q,
    }
def _scan_common_O(ctx: dict, sm_key: str) -> dict:
    W, N, sm = ctx["W"], ctx["N"], ctx[sm_key]; by_co: dict[int, int] = {}
    def ec(i: int, cur: int, av: int) -> None:
        if cur and (co := _common(cur, sm, N)) and (co not in by_co or _msum(cur, W) > _msum(by_co[co], W)): by_co[co] = cur
        if i == N: return
        b = 1 << i
        if av & b: ec(i + 1, cur | b, av & sm[i])
        ec(i + 1, cur, av & ~b)
    ec(0, 0, (1 << N) - 1); top_clq = max(_msum(c, W) for c in _max_clqs(sm, N))
    gt_na, best_inf, max_nao = 0, (0.0, ()), (0, ())
    for co, o in by_co.items():
        wo, sclqs = _msum(o, W), sorted(_max_clqs(sm, N, co), key=lambda m: -_msum(m, W))
        for B in sclqs:
            wb, rem1 = _msum(B, W), co & ~B
            if not rem1: continue
            for c2 in sclqs:
                Ns = c2 & rem1
                if not Ns: continue
                wn, rem2 = _msum(Ns, W), rem1 & ~Ns
                As = max((c & rem2 for c in sclqs), key=lambda m: _msum(m, W)) if rem2 else 0
                wa = _msum(As, W); gt_na += int(wn + wa > top_clq)
                if wn + wa + wo > max_nao[0]: max_nao = (wn + wa + wo, (wo, wb, wn, wa, [i for i in range(N) if (o >> i) & 1]))
                if (ri := 0.5 * ((wa + wb) + math.sqrt((wa - wb)**2 + 4 * wn * wo))) > best_inf[0]: best_inf = (ri, (wo, wb, wn, wa))
    return {"distinct_common_O": len(by_co), "top_clique": top_clq, "triples_NA_gt_top_clq": gt_na, "max_NAO_break": {"sum": max_nao[0], "wO_wB_wN_wA": list(max_nao[1][:4]), "O": max_nao[1][4]}, "max_M_inf_rho": round(best_inf[0], 8), "max_M_inf_wO_wB_wN_wA": list(best_inf[1]), "all_M_inf_le_top_clq": best_inf[0] <= top_clq + 1e-12}
_DEC6, _NBC = {}, {}
_enc6 = lambda p: p[0]*16807 + p[1]*2401 + p[2]*343 + p[3]*49 + p[4]*7 + p[5]
def _dec6(idx: int) -> tuple[int, ...]:
    if (r := _DEC6.get(idx)) is None:
        p, x = [0]*6, idx
        for k in range(5, -1, -1): x, p[k] = divmod(x, 7)
        r = _DEC6[idx] = tuple(p)
    return r
def _get_nb(idx: int) -> list[int]:
    if (r := _NBC.get(idx)) is None:
        p = _dec6(idx); cs = [[c * s for c in NB7[p[k]]] for k, s in enumerate((16807, 2401, 343, 49, 7, 1))]
        r = [a0+a1+a2+a3+a4+a5 for a0 in cs[0] for a1 in cs[1] for a2 in cs[2] for a3 in cs[3] for a4 in cs[4] for a5 in cs[5]]
        r.remove(idx); _NBC[idx] = r
    return r
_indep6 = lambda u, v: any(not ((NB7_MASK[_dec6(u)[k]] >> _dec6(v)[k]) & 1) for k in range(6))
def _audit_d6_rigidity_and_lns(pts: list[tuple[int, ...]]) -> dict:
    in_s, cnt, S = bytearray(N6), bytearray(N6), [_enc6(p) for p in pts]
    def _tog(u: int, d: int) -> None:
        in_s[u] = 1 if d > 0 else 0
        for nb in _get_nb(u): cnt[nb] = (cnt[nb] + d) & 255
    for u in S: _tog(u, 1)
    assert all(cnt[u] == 0 for u in S) and max(cnt) < 200
    ones = [u for u in range(N6) if not in_s[u] and cnt[u] == 1]
    twos = [u for u in range(N6) if not in_s[u] and cnt[u] == 2]
    by_v: dict[int, list[int]] = {}
    for u in ones: by_v.setdefault(next(nb for nb in _get_nb(u) if in_s[nb]), []).append(u)
    swap_12 = sum(1 for cs in by_v.values() if len(cs) >= 2 and any(_indep6(cs[i], cs[j]) for i in range(len(cs)) for j in range(i + 1, len(cs))))
    swap_11_free = 0
    for w in ones:
        v1 = next(nb for nb in _get_nb(w) if in_s[nb]); _tog(v1, -1); _tog(w, 1)
        swap_11_free += int(any(not in_s[nb] and cnt[nb] == 0 for nb in _get_nb(v1))); _tog(w, -1); _tog(v1, 1)
    pair_twos: dict[tuple[int, int], list[int]] = {}
    for u in twos:
        if len(b := [nb for nb in _get_nb(u) if in_s[nb]]) == 2: pair_twos.setdefault((min(b), max(b)), []).append(u)
    swap_23 = 0
    for (v1, v2), ul in pair_twos.items():
        if len(cs := ul + by_v.get(v1, []) + by_v.get(v2, [])) >= 3:
            m, adj = len(cs), [0]*len(cs)
            for i in range(m):
                for j in range(i + 1, m):
                    if not _indep6(cs[i], cs[j]): adj[i] |= 1 << j; adj[j] |= 1 << i
            swap_23 += int(any(not (((adj[i] >> j) & 1) or ((adj[i] >> k) & 1) or ((adj[j] >> k) & 1)) for i in range(m) for j in range(i + 1, m) for k in range(j + 1, m)))
    rng, pos, best_M, accepts = random.Random(117), {u: i for i, u in enumerate(S)}, len(S), 0
    for _ in range(3):
        for _it in range(200):
            seed, k = rng.choice(S), rng.randint(3, 6); rem_set = {seed}
            for w in _get_nb(seed):
                if not in_s[w] and cnt[w] <= 2:
                    for v in _get_nb(w):
                        if in_s[v]: rem_set.add(v)
                        if len(rem_set) >= k: break
                if len(rem_set) >= k: break
            rem = list(rem_set); freed = set(rem)
            for v in rem:
                _tog(v, -1); idx = pos.pop(v); last = S.pop()
                if idx < len(S): S[idx] = last; pos[last] = idx
                freed.update(nb for nb in _get_nb(v) if not in_s[nb] and cnt[nb] == 0)
            fl, chosen = list(freed), []; rng.shuffle(fl)
            for w in fl:
                if not in_s[w] and cnt[w] == 0: _tog(w, 1); pos[w] = len(S); S.append(w); chosen.append(w)
            if len(chosen) >= len(rem): accepts += 1; best_M = max(best_M, len(S))
            else:
                for w in chosen:
                    _tog(w, -1); idx = pos.pop(w); last = S.pop()
                    if idx < len(S): S[idx] = last; pos[last] = idx
                for v in rem: _tog(v, 1); pos[v] = len(S); S.append(v)
    assert best_M == len(S) == 1120 and all(cnt[u] == 0 for u in S)
    return {"M_init": 1120, "M_best": best_M, "one_blockers": len(ones), "two_blockers": len(twos), "s_pairs_sharing_2blk": len(pair_twos), "swap_1_to_ge2": swap_12, "swap_11_to_free": swap_11_free, "swap_2_to_ge3": swap_23, "lns_restarts": 3, "lns_iters_per_restart": 200, "lns_plateau_accepts": accepts, "max_conflict_hit": max(cnt)}
def main() -> None:
    t0 = time.time()
    st_c5 = sturm_largest_root(exact_charpoly([[0,1,0,0,1],[1,0,1,0,0],[0,1,0,1,0],[0,0,1,0,1],[1,0,0,1,0]])["coeffs_desc"])
    assert abs(st_c5["lo_float"] - 2.0) < 1e-11
    pts_1120 = [tuple(x) for x in json.loads(D6_M1120_PATH.read_text(encoding="utf-8"))["points"]]
    pts_1119 = [tuple(int(x) for x in ln.split()) for ln in D6_M1119_PATH.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    c1120, c1119 = _extract_sep_act(pts_1120, 0), _extract_sep_act(pts_1119, 0)
    assert (c1120["N"], c1120["extra_edges"], c1119["N"], len(c1119["extra_edges"])) == (16, [(9, 14)], 15, 1)
    clq_sep = sorted(_max_clqs(c1120["SEP"], 16), key=lambda m: -_msum(m, c1120["W"]))
    clq_act = sorted(_max_clqs(c1120["ACT"], 16), key=lambda m: -_msum(m, c1120["W"]))
    k0_idx = [i for i in range(16) if (clq_sep[0] >> i) & 1]
    k0_pts = [x for i in k0_idx for x in c1120["S"][i]]
    assert len(k0_pts) == 364 and _msum(clq_act[0], c1120["W"]) == 364; verify_c7_bitmask(k0_pts, 5)
    bc_sep, bc_act = _max_biclique(c1120["SEP"], c1120["W"], 16), _max_biclique(c1120["ACT"], c1120["W"], 16)
    assert (bc_sep["sum"], bc_act["sum"]) == (754, 765)
    mk = lambda l: sum(1 << i for i in l)
    out_sep_2g = [0] * 16
    for i in (0, 3, 14): out_sep_2g[i] = mk([7, 12])
    for i in (1, 2, 6, 9, 11): out_sep_2g[i] = mk([0, 1, 2, 3, 5, 6, 9, 10, 11, 13, 14, 15])
    for i in (5, 10): out_sep_2g[i] = mk([0, 1, 2, 3, 5, 6, 9, 10, 11, 14, 15])
    out_sep_2g[7] = mk([13]); out_sep_2g[15] = mk([7, 12, 13])
    for i in (12, 13): out_sep_2g[i] = mk([0, 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15])
    out_act_2g = list(out_sep_2g); out_act_2g[14] = mk([7, 12, 13])
    out_o11 = [0] * 16; out_o11[0] = mk([11])
    for i in (1, 6): out_o11[i] = mk([0, 1, 2, 4, 5, 6, 9, 10, 12, 13, 14, 15])
    for i in (2, 9, 10, 12, 13): out_o11[i] = mk([1, 2, 4, 5, 6, 9, 10, 12, 13, 14, 15])
    for i in (4, 14, 15): out_o11[i] = mk([0, 11])
    for i in (5, 11): out_o11[i] = mk([0, 1, 2, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15])
    out_p10 = [0] * 16; out_p10[8] = mk([10])
    for i in (1, 2, 5, 6, 9, 10, 11, 12, 13): out_p10[i] = mk([1, 2, 5, 6, 8, 9, 11, 12, 13])
    m_sep_2g = _verify_model("M_d_sep16_m2_O12_O13", out_sep_2g, [[12],[13],[1,2,6,9,11],[5,10],[0,3,14],[15],[7]], c1120, "SEP", False, (12, 0, 12))
    m_act_2g = _verify_model("M_d_act16_m2_O12_O13", out_act_2g, [[12],[13],[1,2,6,9,11],[5,10],[0,3],[14,15],[7]], c1120, "ACT", False, (12, 0, 12))
    m_o11 = _verify_model("M_d_sep16_m2_O11", out_o11, [[5],[11],[1,6],[2,9,10,12,13],[4,14,15],[0]], c1120, "SEP", False, (11, 4, 11))
    m_p10 = _verify_model("M_d_sep16_m1_port10", out_p10, [[1,2,5,6,9,11,12,13],[8],[10]], c1120, "SEP", True, (10, 1, 1))
    assert m_act_2g["sturm_rho"]["lo_float"] > m_sep_2g["sturm_rho"]["hi_float"]
    out_o13 = [0] * 16; out_o13[7] = mk([13])
    for i in (1,2,5,6,9,10,11,12,13): out_o13[i] = mk([0,1,2,3,5,6,9,10,11,12,14,15])
    for i in (0,3,14,15): out_o13[i] = mk([7,13])
    neg_o13_ok2, _, _ = _check_m2(out_o13, c1120["SEP"], 16); assert not neg_o13_ok2
    neg_col_caught = False
    try:
        w_a, w_b = next((u, v) for u in c1120["S"][0] for v in c1120["S"][1] if all((NB7_MASK[u[k]] >> v[k]) & 1 for k in range(5)))
        verify_c7_bitmask([w_a + c1120["S"][12][0] * 2, w_b + c1120["S"][12][0] * 2], 15)
    except AssertionError: neg_col_caught = True
    assert neg_col_caught
    scan_1120_sep, scan_1120_act, scan_1119_sep = _scan_common_O(c1120, "SEP"), _scan_common_O(c1120, "ACT"), _scan_common_O(c1119, "SEP")
    assert scan_1120_sep["all_M_inf_le_top_clq"] and scan_1120_act["all_M_inf_le_top_clq"] and scan_1119_sep["all_M_inf_le_top_clq"]
    M3, v3 = [[220, 0, 220], [220, 147, 220], [0, 147, 0]], [220, 367, 147]
    assert [sum(M3[i][j] * v3[j] for j in range(3)) for i in range(3)] == [367 * x for x in v3]
    cp_M3 = exact_charpoly(M3); assert cp_M3["coeffs_desc"] == [1, -367, 0, 0]
    m3_ok1, _ = _check_m1([mk([10,15]) if i==10 else mk([10,13,15]) if i==13 else mk([13]) if i==15 else 0 for i in range(16)], c1120["SEP"], 16); assert m3_ok1
    rig = _audit_d6_rigidity_and_lns(pts_1120)
    assert (rig["swap_1_to_ge2"], rig["swap_11_to_free"], rig["swap_2_to_ge3"], rig["M_best"]) == (0, 0, 0, 1120)
    out = {"status": "PASS", "track": "M117.T3", "elapsed_sec": round(time.time() - t0, 3), "spectral_selfcheck_c5": st_c5,
        "benchmarks": {"ocean_lower": OCEAN, "ocean5": round(float(OCEAN_FRAC**5), 6), "m116_6st_m2_rate": M116_6ST_M2_RATE, "k0_364_rate": round(364**(1/5), 10), "d6_M1120_rate": round(1120**(1/6), 10)},
        "objective1_sep16_act16": {"d6_M1120_masks": [{"idx": i, "mask": c1120["masks"][i], "bits": [t for t in range(7) if (c1120["masks"][i] >> t) & 1], "w": c1120["W"][i]} for i in range(16)], "sep16_edges": sum(m.bit_count() for m in c1120["SEP"]) // 2, "act16_edges": sum(m.bit_count() for m in c1120["ACT"]) // 2, "extra_actual_edges": c1120["extra_edges"], "sep16_max_cliques": len(clq_sep), "act16_max_cliques": len(clq_act), "k0_non_interval_clique": {"indices": k0_idx, "size": 364, "delta_vs_max_adj_353": 11, "rate": round(364**(1/5), 10), "verified_c7_5": True}, "max_biclique_sep16": bc_sep, "max_biclique_act16": bc_act, "d6_M1119_max_clique": max(_msum(c, c1119["W"]) for c in _max_clqs(c1119["SEP"], 15)), "d6_M1119_extra_edges": c1119["extra_edges"]},
        "objective2_multigate_models": {"M_d_sep16_m2_O12_O13": m_sep_2g, "M_d_act16_m2_O12_O13": m_act_2g, "act16_minus_sep16_rho": round(m_act_2g["sturm_rho"]["lo_float"] - m_sep_2g["sturm_rho"]["lo_float"], 10), "M_d_sep16_m2_O11": m_o11, "M_d_sep16_m1_port10": m_p10, "negative_controls": {"O13_candidate_rejected_m2": not neg_o13_ok2, "dim15_collision_trap_caught": neg_col_caught}},
        "objective3_ceilings_and_scans": {"scan_d6_M1120_sep16": scan_1120_sep, "scan_d6_M1120_act16": scan_1120_act, "scan_d6_M1119_sep15": scan_1119_sep, "M3_tightness_10_13_15": {"m1_sound": m3_ok1, "weights": [220, 147, 220], "max_clique": 367, "chi_M3": cp_M3["coeffs_desc"], "exact_eigvec": v3, "exact_rho": 367}},
        "objective4_d6_rigidity_lns": rig,
        "claims": {k: {"rigor": r, "verified": True} for k, r in (("M117.T3.1", "computer-assisted (exact arithmetic)"), ("M117.T3.2", "computer-assisted (exact arithmetic)"), ("M117.T3.3", "proved (written proof, independently reviewed)"), ("M117.T3.4", "computer-assisted (exact arithmetic)"))}}
    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    DATA_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"PASS M117.T3 ({out['elapsed_sec']}s) | K0=364 | SEP16_2g={m_sep_2g['sturm_rho']['lo_float']:.6f} | ACT16_2g={m_act_2g['sturm_rho']['lo_float']:.6f} | O11={m_o11['sturm_rho']['lo_float']:.6f} | p10={m_p10['sturm_rho']['lo_float']:.6f} | d6_LNS={rig['M_best']}")
if __name__ == "__main__": main()
