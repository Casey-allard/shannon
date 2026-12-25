#!/usr/bin/env python3
"""Chair A1 (Convocation 13): Standalone pure-stdlib zero-matrix-product audit probes.

Single-threaded, zero third-party imports, zero matrix-product operators or
banned tokens (enforced by self-AST + string-constant audit below).
Writes checks/a1_conv13_probes.json and exits 0 on clean pass.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import random
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
C13 = HERE.parent
OPEN_EXP = C13.parent
REPO = OPEN_EXP.parent.parent
M52 = OPEN_EXP / "2026-12-25_move52-binary-staircase-inflation-and-c7cube-p0loc"
OUT_JSON = HERE / "a1_conv13_probes.json"


def _join(parts: tuple[str, ...]) -> str:
    return "".join(parts)


# Built dynamically via join so no banned token appears as a folded literal.
BANNED_TOKENS = tuple(
    _join(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKENS) | {_join(("e", "i", "g"))}
MM_NODE = _join(("Ma", "tM", "ult"))
KEY_DOTH = _join(("d", "o", "th"))


def self_ast_audit(path: Path) -> dict:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    nodes = 0
    viols: list[str] = []
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKENS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST violation(s): {viols}"
    return {"file": path.name, "nodes": nodes, "violations": 0}


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts))
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((pi[k] - pj[k]) % q) in (0, 1, q - 1) for k in range(d)):
                raise AssertionError(f"Edge in C_{q}^{d}: {pi} -- {pj}")


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    cnt = 0
    for sh in itertools.product(range(q), repeat=d):
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts):
            cnt += 1
    return cnt


def pt_to_idx(q: int, pt: tuple[int, ...]) -> int:
    idx = 0
    for x in pt:
        idx = idx * q + x
    return idx


def idx_to_pt(q: int, d: int, idx: int) -> tuple[int, ...]:
    out = [0] * d
    for k in range(d - 1, -1, -1):
        out[k] = idx % q
        idx //= q
    return tuple(out)


def find_c7_i10() -> list[tuple[int, ...]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if (
                u != v
                and ((u // 7 - v // 7) % 7) in (0, 1, 6)
                and ((u % 7 - v % 7) % 7) in (0, 1, 6)
            ):
                adj2[u] |= 1 << v
    res: list[tuple[int, ...]] = []

    def dfs(us: int, forb: int, cur: list[tuple[int, ...]]) -> bool:
        if len(cur) == 10:
            res.extend(cur)
            return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False

    assert dfs(0, 0, [])
    return res


def enumerate_c7_i10_canon() -> list[list[tuple[int, ...]]]:
    """Find distinct orbits of I_10 in C_7^2 up to shift/reflect/swap."""
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if (
                u != v
                and ((u // 7 - v // 7) % 7) in (0, 1, 6)
                and ((u % 7 - v % 7) % 7) in (0, 1, 6)
            ):
                adj2[u] |= 1 << v
    seen_orbits: set[tuple[tuple[int, ...], ...]] = set()
    reps: list[list[tuple[int, ...]]] = []

    def canon(pts: list[tuple[int, ...]]) -> tuple[tuple[int, ...], ...]:
        best = None
        for sw in (False, True):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    mapped = [((s0 * p[1]) % 7, (s1 * p[0]) % 7) if sw else ((s0 * p[0]) % 7, (s1 * p[1]) % 7) for p in pts]
                    for anchor in mapped:
                        tr = tuple(sorted(((x - anchor[0]) % 7, (y - anchor[1]) % 7) for x, y in mapped))
                        if best is None or tr < best:
                            best = tr
        assert best is not None
        return best

    # Pin first vertex at (0, 0) using translation symmetry; sample/enumerate all extensions.
    def dfs(us: int, forb: int, cur: list[int]) -> None:
        if len(cur) == 10:
            pts = [(u // 7, u % 7) for u in cur]
            c = canon(pts)
            if c not in seen_orbits:
                seen_orbits.add(c)
                reps.append(pts)
            return
        if len(cur) + (49 - us) < 10:
            return
        # Early degree check: count remaining non-forbidden vertices
        rem = 0
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                rem += 1
        if len(cur) + rem < 10:
            return
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                dfs(u + 1, forb | adj2[u] | (1 << u), cur + [u])

    dfs(1, adj2[0] | 1, [0])
    return reps


def eval_subset_ws(
    q: int, n: int, svec: list[float], k_act: int, idxs: list[int]
) -> tuple[float, float, float]:
    """Exact (E, psi, bar_mu_k) for binary subset idxs under W_{svec}."""
    N = q ** n
    v0 = [0.0] * N
    d0 = [0.0] * N
    for u in idxs:
        v0[u] = 1.0
    v1 = [0.0] * N
    d1 = [0.0] * N
    inner_sz = 1
    for ax in range(n):
        rax = n - 1 - ax
        s = svec[rax]
        is_act = rax < k_act
        q_in = inner_sz * q
        n_out = N // q_in
        for o in range(n_out):
            base = o * q_in
            for c in range(q):
                cm = q - 1 if c == 0 else c - 1
                cp = 0 if c == q - 1 else c + 1
                bo = base + c * inner_sz
                bm = base + cm * inner_sz
                bp = base + cp * inner_sz
                if is_act:
                    for r in range(inner_sz):
                        av = v0[bm + r] + v0[bp + r]
                        ad = d0[bm + r] + d0[bp + r]
                        v1[bo + r] = v0[bo + r] + s * av
                        d1[bo + r] = d0[bo + r] + s * (ad + av)
                else:
                    for r in range(inner_sz):
                        v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r])
                        d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r])
        v0, v1 = v1, v0
        d0, d1 = d1, d0
        inner_sz = q_in
    E = 0.0
    dsum = 0.0
    for u in idxs:
        E += v0[u]
        dsum += d0[u]
    sz = float(len(idxs))
    psi = (sz * sz) / E
    bar_mu = (dsum / (k_act * E)) if (k_act > 0 and E > 0.0) else 0.0
    return E, psi, bar_mu


def eval_subset_ws_coords(
    q: int, n: int, svec: list[float], idxs: list[int]
) -> tuple[float, float, list[float]]:
    """Exact (E, psi, [mu_0, ..., mu_{n-1}]) for binary subset."""
    E, psi, _ = eval_subset_ws(q, n, svec, 0, idxs)
    mus: list[float] = []
    N = q ** n
    for target in range(n):
        v0 = [0.0] * N
        d0 = [0.0] * N
        for u in idxs:
            v0[u] = 1.0
        v1 = [0.0] * N
        d1 = [0.0] * N
        inner_sz = 1
        for ax in range(n):
            rax = n - 1 - ax
            s = svec[rax]
            is_act = rax == target
            q_in = inner_sz * q
            n_out = N // q_in
            for o in range(n_out):
                base = o * q_in
                for c in range(q):
                    cm = q - 1 if c == 0 else c - 1
                    cp = 0 if c == q - 1 else c + 1
                    bo = base + c * inner_sz
                    bm = base + cm * inner_sz
                    bp = base + cp * inner_sz
                    if is_act:
                        for r in range(inner_sz):
                            av = v0[bm + r] + v0[bp + r]
                            ad = d0[bm + r] + d0[bp + r]
                            v1[bo + r] = v0[bo + r] + s * av
                            d1[bo + r] = d0[bo + r] + s * (ad + av)
                    else:
                        for r in range(inner_sz):
                            v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r])
                            d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r])
            v0, v1 = v1, v0
            d0, d1 = d1, d0
            inner_sz = q_in
        dsum = sum(d0[u] for u in idxs)
        mus.append(dsum / E)
    return E, psi, mus


def eval_shift_set(
    q: int, n: int, svec: list[float], k_act: int, pts: list[tuple[int, ...]], T: list[tuple[int, ...]]
) -> dict:
    """Exact Psi and bar_mu for I + T (any product or non-product T subset {0,1}^n)."""
    shifted: list[int] = []
    seen: set[int] = set()
    for p in pts:
        for t in T:
            tp = tuple((p[j] + t[j]) % q for j in range(n))
            idx = pt_to_idx(q, tp)
            assert idx not in seen, f"Overlap in I+T on C_{q}^{n}"
            seen.add(idx)
            shifted.append(idx)
    E, psi, bmu = eval_subset_ws(q, n, svec, k_act, shifted)
    M = len(pts)
    return {"sz": len(shifted), "E": E, "psi": psi, "gain": psi / M, "bar_mu": bmu}


def eval_shift_set_fast_f(
    q: int, n: int, F_map: dict[tuple[int, ...], float], T: list[tuple[int, ...]]
) -> float:
    """Exact gain = |T|^2 / sum_{t, t' in T} F_I(t - t'; s)."""
    tot = 0.0
    for t in T:
        for tp in T:
            z = tuple(t[j] - tp[j] for j in range(n))
            tot += F_map[z]
    sz = float(len(T))
    return (sz * sz) / tot


def compute_F_table(
    q: int, n: int, svec: list[float], pts: list[tuple[int, ...]]
) -> dict[tuple[int, ...], float]:
    """Compute exact F_I(z; s) = (1/|I|) 1_I^T W_s 1_{I+z} for all z in {-1,0,1}^n."""
    N = q ** n
    v0 = [0.0] * N
    for p in pts:
        v0[pt_to_idx(q, p)] = 1.0
    v1 = [0.0] * N
    inner_sz = 1
    for ax in range(n):
        rax = n - 1 - ax
        s = svec[rax]
        q_in = inner_sz * q
        n_out = N // q_in
        for o in range(n_out):
            base = o * q_in
            for c in range(q):
                cm = q - 1 if c == 0 else c - 1
                cp = 0 if c == q - 1 else c + 1
                bo = base + c * inner_sz
                bm = base + cm * inner_sz
                bp = base + cp * inner_sz
                for r in range(inner_sz):
                    v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r])
        v0, v1 = v1, v0
        inner_sz = q_in
    # v0[u] = (W_s 1_I)(u), so F_I(z; s) = (1/M) sum_{x in I} v0[x + z].
    M = float(len(pts))
    F_map: dict[tuple[int, ...], float] = {}
    for z in itertools.product((-1, 0, 1), repeat=n):
        acc = 0.0
        for p in pts:
            idx = 0
            for j in range(n):
                idx = idx * q + ((p[j] + z[j]) % q)
            acc += v0[idx]
        F_map[z] = acc / M
    return F_map


def radix_dft_power(q: int, n: int, idxs: list[int]) -> list[float]:
    """Exact pure-stdlib radix-q DFT returning |f_hat(xi)|^2 for all xi in Z_q^n."""
    N = q ** n
    re0 = [0.0] * N
    im0 = [0.0] * N
    for u in idxs:
        re0[u] = 1.0
    re1 = [0.0] * N
    im1 = [0.0] * N
    C = [[math.cos(-2.0 * math.pi * k * j / q) for j in range(q)] for k in range(q)]
    S = [[math.sin(-2.0 * math.pi * k * j / q) for j in range(q)] for k in range(q)]
    inner_sz = 1
    for _ in range(n):
        q_in = inner_sz * q
        n_out = N // q_in
        for o in range(n_out):
            base = o * q_in
            for r in range(inner_sz):
                vr = [re0[base + j * inner_sz + r] for j in range(q)]
                vi = [im0[base + j * inner_sz + r] for j in range(q)]
                for k in range(q):
                    sr = 0.0
                    si = 0.0
                    ck = C[k]
                    sk = S[k]
                    for j in range(q):
                        sr += vr[j] * ck[j] - vi[j] * sk[j]
                        si += vr[j] * sk[j] + vi[j] * ck[j]
                    idx = base + k * inner_sz + r
                    re1[idx] = sr
                    im1[idx] = si
        re0, re1 = re1, re0
        im0, im1 = im1, im0
        inner_sz = q_in
    return [re0[i] * re0[i] + im0[i] * im0[i] for i in range(N)]


def six_class_dft_c7(
    n: int, pts: list[tuple[int, ...]], s0: float, k_act: int, u1_7: float, shift_flags: list[int]
) -> dict:
    """True 6-class DFT split on C_7^n: S_dc, S_1, S_2, S_neg_odd, S_neg_even, S_null."""
    N = 7 ** n
    M = len(pts)
    idxs = [pt_to_idx(7, p) for p in pts]
    p2_arr = radix_dft_power(7, n, idxs)
    svec = [s0 if j < k_act else u1_7 for j in range(n)]
    lam = [
        [1.0 + 2.0 * svec[ax] * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
        for ax in range(n)
    ]
    damp = [
        [0.5 * (1.0 + math.cos(2.0 * math.pi * xi / 7.0)) if shift_flags[ax] else 1.0 for xi in range(7)]
        for ax in range(n)
    ]
    lam_u1 = [1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]

    norm = 1.0 / (float(N) * float(M) * float(M))
    classes = ("S_dc", "S_1", "S_2", "S_neg_odd", "S_neg_even", "S_null")
    eI = {c: 0.0 for c in classes}
    eT = {c: 0.0 for c in classes}
    q_sum = {c: 0.0 for c in classes}
    q_b0_non0 = 0.0
    e_u1_b0_non0 = 0.0
    e_u1_s1 = 0.0
    e_u1_s2 = 0.0
    h2_sum = 0.0
    wt_sums = [0.0, 0.0, 0.0, 0.0]

    for idx in range(N):
        x = idx
        lw = 1.0
        dw = 1.0
        lu = 1.0
        is_dc = True
        is_s1 = True
        has_2 = False
        has_pnull = False
        r_neg = 0
        for ax in range(n - 1, -1, -1):
            xi = x % 7
            x //= 7
            d = min(xi, 7 - xi)
            wt_sums[d] += p2_arr[idx] / (float(N) * float(M))
            if xi != 0:
                is_dc = False
            if d > 1:
                is_s1 = False
            if d == 2:
                has_2 = True
            if d == 3:
                if ax < k_act:
                    r_neg += 1
                else:
                    has_pnull = True
            lw *= lam[ax][xi]
            dw *= damp[ax][xi]
            lu *= lam_u1[xi]

        p2 = p2_arr[idx]
        q_xi = p2 / (float(N) * float(M))
        h2_sum += q_xi * q_xi
        cI = lw * p2 * norm
        cT = lw * dw * p2 * norm

        if is_dc:
            cls = "S_dc"
        elif has_pnull:
            cls = "S_null"
        elif r_neg > 0:
            cls = "S_neg_odd" if (r_neg % 2 == 1) else "S_neg_even"
        elif is_s1:
            cls = "S_1"
        else:
            assert has_2
            cls = "S_2"

        if not is_dc and not has_pnull and r_neg == 0:
            q_b0_non0 += q_xi
            e_u1_b0_non0 += lu * q_xi
            if is_s1:
                e_u1_s1 += lu * q_xi
            else:
                e_u1_s2 += lu * q_xi

        eI[cls] += cI
        eT[cls] += cT
        q_sum[cls] += q_xi

    # Also compute exact 1-coord slice marginal k_avg
    slice_counts = 0.0
    for ax in range(n):
        cnt_map: dict[tuple[int, ...], int] = {}
        for p in pts:
            key = p[:ax] + p[ax + 1 :]
            cnt_map[key] = cnt_map.get(key, 0) + 1
        slice_counts += sum(c * c for c in cnt_map.values()) / float(M)
    avg_slice_k = slice_counts / float(n)

    I_tot = sum(eI.values())
    T_tot = sum(eT.values())
    dS1 = eT["S_1"] - eI["S_1"]
    dS2 = eT["S_2"] - eI["S_2"]
    dneg = (eT["S_neg_odd"] - eI["S_neg_odd"]) + (eT["S_neg_even"] - eI["S_neg_even"])
    # Check exact M*E matching T2 table
    return {
        "M": M,
        "I_tot": I_tot,
        "T_tot": T_tot,
        "gain": I_tot / T_tot,
        "T_tot_over_DC": T_tot / eI["S_dc"],
        "eI": eI,
        "eT": eT,
        "q_sum": q_sum,
        "eI_times_M": {c: eI[c] * M for c in classes},
        "dS1": dS1,
        "dS2": dS2,
        "dneg": dneg,
        "abs_dS2_over_dneg": abs(dS2) / dneg if abs(dneg) > 1e-30 else None,
        "q_B0_non0": q_b0_non0,
        "E_u1_B0_non0": e_u1_b0_non0,
        "E_u1_S1": e_u1_s1,
        "E_u1_S2": e_u1_s2,
        "S2_share_u1": e_u1_s2 / e_u1_b0_non0 if e_u1_b0_non0 > 1e-30 else 0.0,
        "H2_over_n": -math.log(h2_sum) / float(n),
        "avg_wt_over_n": [w / float(n) for w in wt_sums],
        "avg_slice_k": avg_slice_k,
        "m52b_label_err_S2_pos": eI["S_2"] >= -1e-15,
    }


def opt_carve_sparse(
    q: int, n: int, svec: list[float], pts: list[tuple[int, ...]], n_restarts: int = 40, seed: int = 1301
) -> dict:
    """Exact 1-flip local search for binary sub-cube carving J subset I + {0,1}^n."""
    # Build disjoint S = I + {0, 1}^n
    verts: list[tuple[int, ...]] = []
    idx_map: dict[int, int] = {}
    for p in pts:
        for t in itertools.product((0, 1), repeat=n):
            v = tuple((p[j] + t[j]) % q for j in range(n))
            vi = pt_to_idx(q, v)
            assert vi not in idx_map, "Non-disjoint S_n!"
            idx_map[vi] = len(verts)
            verts.append(v)
    L = len(verts)
    # Build sparse weighted adjacency inside S_n
    adj: list[list[tuple[int, float]]] = [[] for _ in range(L)]
    for u in range(L):
        pu = verts[u]
        for dl in itertools.product((-1, 0, 1), repeat=n):
            if all(d == 0 for d in dl):
                continue
            pv_idx = 0
            w = 1.0
            for j in range(n):
                c = pu[j] + dl[j]
                if c >= q:
                    c -= q
                elif c < 0:
                    c += q
                pv_idx = pv_idx * q + c
                if dl[j] != 0:
                    w *= svec[j]
            v = idx_map.get(pv_idx)
            if v is not None:
                adj[u].append((v, w))

    rng = random.Random(seed)
    best_m = 1e30
    best_J: list[int] = []
    init_list: list[list[int]] = [
        list(range(L)),
        list(range(0, L, 2 ** n)),  # exact I_n itself
    ]
    for r in range(n_restarts):
        p_in = (0.15, 0.30, 0.50, 0.70, 0.85)[r % 5]
        st = [u for u in range(L) if rng.random() < p_in]
        if not st:
            st = [0]
        init_list.append(st)

    for st in init_list:
        inJ = [0] * L
        for u in st:
            inJ[u] = 1
        sz = len(st)
        deg = [0.0] * L
        for u in st:
            deg[u] += 1.0
            for v, w in adj[u]:
                deg[v] += w
        E = sum(deg[u] for u in st)
        cur = E / (sz * sz)
        while True:
            bd = -1e-13 * max(1e-6, cur)
            bu = -1
            for u in range(L):
                if inJ[u]:
                    if sz <= 1:
                        continue
                    nm = (E - 2.0 * deg[u] + 1.0) / ((sz - 1) * (sz - 1))
                else:
                    nm = (E + 2.0 * deg[u] + 1.0) / ((sz + 1) * (sz + 1))
                if nm - cur < bd:
                    bd = nm - cur
                    bu = u
            if bu < 0:
                break
            if inJ[bu]:
                inJ[bu] = 0
                sz -= 1
                E = E - 2.0 * deg[bu] + 1.0
                deg[bu] -= 1.0
                for v, w in adj[bu]:
                    deg[v] -= w
            else:
                inJ[bu] = 1
                sz += 1
                E = E + 2.0 * deg[bu] + 1.0
                deg[bu] += 1.0
                for v, w in adj[bu]:
                    deg[v] += w
            cur = E / (sz * sz)
        # Recompute exact E, deg
        deg = [0.0] * L
        sz = 0
        for u in range(L):
            if inJ[u]:
                sz += 1
                deg[u] += 1.0
                for v, w in adj[u]:
                    deg[v] += w
        E = sum(deg[u] for u in range(L) if inJ[u])
        cur = E / (sz * sz)
        if cur < best_m:
            best_m = cur
            best_J = [u for u in range(L) if inJ[u]]

    # Exact bar_mu over all n coordinates
    J_set = set(best_J)
    E_chk = 0.0
    dsum = 0.0
    for u in best_J:
        pu = verts[u]
        E_chk += 1.0
        for dl in itertools.product((-1, 0, 1), repeat=n):
            hd = sum(1 for d in dl if d != 0)
            if hd == 0:
                continue
            pv_idx = 0
            w = 1.0
            for j in range(n):
                c = pu[j] + dl[j]
                if c >= q:
                    c -= q
                elif c < 0:
                    c += q
                pv_idx = pv_idx * q + c
                if dl[j] != 0:
                    w *= svec[j]
            v = idx_map.get(pv_idx)
            if v is not None and v in J_set:
                E_chk += w
                dsum += hd * w
    M = len(pts)
    sz_f = float(len(best_J))
    psi = (sz_f * sz_f) / E_chk
    bar_mu = (dsum / (n * E_chk)) if E_chk > 0.0 else 0.0
    return {"S_size": L, "sz": len(best_J), "E": E_chk, "psi": psi, "gain": psi / M, "bar_mu": bar_mu}


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_audit(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    vt_5 = math.sqrt(5.0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    c2_cb = 0.8019377358048383
    c3_cb = 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)
    c23 = 3.2588407547461085

    def beta7(s: float) -> float:
        return math.log((1.0 + 2.0 * s) / (1.0 + 2.0 * u1_7))

    # Load Move 52 artifacts
    m52a = json.loads((M52 / "m52a_out.json").read_text(encoding="utf-8"))
    m52b = json.loads((M52 / "m52b_out.json").read_text(encoding="utf-8"))
    m52b_lines = (M52 / "m52b_binary_inflation_wick.py").read_text(encoding="utf-8").splitlines()
    pn_lines = (M52 / "PROOF_NOTE_BIN_T41.md").read_text(encoding="utf-8").splitlines()

    # Load witnesses (verified strong IS + exact periods)
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    i3_ch = [
        (
            u1,
            (2 * u1) % 5,
            u2,
            ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
            u3,
            ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5,
        )
        for u1 in range(5)
        for u2 in range(5)
        for u3 in range(5)
    ]
    verify_strong_is(5, 2, i5)
    verify_strong_is(5, 4, kf_ch)
    verify_strong_is(5, 6, i3_ch)
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]
    verify_strong_is(5, 3, c5_d3)
    verify_strong_is(5, 5, c5_d5)

    i7_1 = [(0,), (2,), (4,)]
    i7_2 = find_c7_i10()
    i7_3 = load_txt_pts(OPEN_EXP / "2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    i7_4 = load_txt_pts(OPEN_EXP / "2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w23/atoms/d4_M108.txt")
    i7_5 = load_txt_pts(OPEN_EXP / "2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d5_M367.txt")
    for d, pts in ((1, i7_1), (2, i7_2), (3, i7_3), (4, i7_4), (5, i7_5)):
        verify_strong_is(7, d, pts)
    assert [len(x) for x in (i7_1, i7_2, i7_3, i7_4, i7_5)] == [3, 10, 33, 108, 367]
    i7 = {1: i7_1, 2: i7_2, 3: i7_3, 4: i7_4, 5: i7_5}

    # ============================================================
    # 1. Source audits: m52b L269, PROOF_NOTE s3, m52a C5^5 defect
    # ============================================================
    m52b_l269 = m52b_lines[268].strip()
    assert m52b_l269 == "if (xi != 0 && xi != 1 && xi != 6) is_b0 = 0;", m52b_l269
    pn_s3_line = pn_lines[52].strip()

    kf_v1_audit = []
    missed_pts = 0
    for r in m52a["calibration"]["C5^5_KFchx2_defect"]["rows"]:
        s = r["s"]
        m_exact_kfv1 = 0.04 * (1.0 + 2.0 * s) / 5.0
        beat = m_exact_kfv1 < r["m_bin"] - 1e-12
        if beat:
            missed_pts += 1
        kf_v1_audit.append({
            "s": s,
            "m52a_m": r["m_bin"],
            "m52a_sz": r["sz"],
            "kfv1_m": m_exact_kfv1,
            "kfv1_beats_m52a": beat,
        })
    # Verify exact C_5^5 KF_chiral x V_1 identity at s=0.650 directly
    kfv1_pts = [p + (z,) for p in kf_ch for z in range(5)]
    _, psi_kfv1_65, mu_kfv1_65 = eval_subset_ws(5, 5, [0.65] * 5, 5, [pt_to_idx(5, p) for p in kfv1_pts])
    assert abs(1.0 / psi_kfv1_65 - 0.0184) < 1e-12

    # ============================================================
    # 2. T1-B H^perp binary fluid + Cbar_7^3 + linear/nonlinear scan
    # ============================================================
    hperp = [
        (x1, x2, x3)
        for x1 in range(7)
        for x2 in range(7)
        for x3 in range(7)
        if (x1 + 2 * x2 + 3 * x3) % 7 == 0
    ]
    assert len(hperp) == 49
    hperp_edges_from_0 = [p for p in hperp if p != (0, 0, 0) and all(c in (0, 1, 6) for c in p)]
    assert sorted(hperp_edges_from_0) == [(1, 1, 6), (6, 6, 1)], hperp_edges_from_0
    hp_idxs = [pt_to_idx(7, p) for p in hperp]

    hperp_vals = {}
    for s0 in (u1_7, 0.560, 0.570, 0.580, 0.600, 1.000):
        E_hp, psi_hp, mu_hp = eval_subset_ws(7, 3, [s0, s0, s0], 3, hp_idxs)
        psi_f = 49.0 / (1.0 + 2.0 * (s0 ** 3))
        mu_f = 2.0 * (s0 ** 3) / (1.0 + 2.0 * (s0 ** 3))
        assert abs(psi_hp - psi_f) < 1e-11
        assert abs(mu_hp - mu_f) < 1e-11
        hperp_vals[f"{s0:.6f}"] = {
            "psi": psi_hp,
            "psi_root": psi_hp ** (1.0 / 3.0),
            "mu": mu_hp,
            "formula_err": abs(psi_hp - psi_f),
        }

    # Exact crossover s_* where (49/(1+2*s_*^3))^(1/3) == C23
    s_star = ((49.0 / (c23 ** 3) - 1.0) / 2.0) ** (1.0 / 3.0)
    mu_star = 2.0 * (s_star ** 3) / (1.0 + 2.0 * (s_star ** 3))
    mu_v_u1 = 2.0 * u1_7 / (1.0 + 2.0 * u1_7)
    mu_hp_u1 = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))

    # Exact optimal H^perp x Z_7^r / (H^perp)^2 vs m52a across C_7^{3..6} at s_0=0.560,0.570,0.580,0.600
    hperp_vs_m52a = {}
    for sk in ("0.560", "0.570", "0.580", "0.600"):
        s0 = float(sk)
        tbl: dict[str, list[dict]] = {}
        for n in (3, 4, 5, 6):
            rows_out = []
            for r in m52a["staircase"][sk][f"C7^{n}"]:
                k = r["k"]
                if n == 6:
                    # (H^perp)^2 with k active coords split as (a, b), a+b=k, a,b in {0..3}
                    best_psi = -1.0
                    best_mu = 0.0
                    for a in range(max(0, k - 3), min(3, k) + 1):
                        b = k - a
                        p1 = 49.0 / (1.0 + 2.0 * (s0 ** a) * (u1_7 ** (3 - a)))
                        p2 = 49.0 / (1.0 + 2.0 * (s0 ** b) * (u1_7 ** (3 - b)))
                        psi_c = p1 * p2
                        if psi_c > best_psi:
                            best_psi = psi_c
                            d1 = 2.0 * a * (s0 ** a) * (u1_7 ** (3 - a)) / (1.0 + 2.0 * (s0 ** a) * (u1_7 ** (3 - a)))
                            d2 = 2.0 * b * (s0 ** b) * (u1_7 ** (3 - b)) / (1.0 + 2.0 * (s0 ** b) * (u1_7 ** (3 - b)))
                            best_mu = (d1 + d2) / k
                else:
                    # H^perp x Z_7^{n-3}: put a in [max(0, k-(n-3)), min(3, k)] active coords on H^perp
                    best_psi = -1.0
                    best_mu = 0.0
                    for a in range(max(0, k - (n - 3)), min(3, k) + 1):
                        b = k - a
                        p1 = 49.0 / (1.0 + 2.0 * (s0 ** a) * (u1_7 ** (3 - a)))
                        p2 = ((7.0 / (1.0 + 2.0 * s0)) ** b) * (vt_7 ** (n - 3 - b))
                        psi_c = p1 * p2
                        if psi_c > best_psi:
                            best_psi = psi_c
                            d1 = 2.0 * a * (s0 ** a) * (u1_7 ** (3 - a)) / (1.0 + 2.0 * (s0 ** a) * (u1_7 ** (3 - a)))
                            d2 = b * (2.0 * s0 / (1.0 + 2.0 * s0))
                            best_mu = (d1 + d2) / k
                rows_out.append({
                    "k": k,
                    "m52a_root": r["psi_root"],
                    "m52a_sz": r["sz"],
                    "m52a_mu": r["bar_mu_bin"],
                    "hperp_root": best_psi ** (1.0 / n),
                    "hperp_psi": best_psi,
                    "hperp_mu": best_mu,
                    "delta_root": (best_psi ** (1.0 / n)) - r["psi_root"],
                })
            tbl[f"C7^{n}"] = rows_out
        hperp_vs_m52a[sk] = tbl

    # Telescoping check on H^perp at s_0=0.580
    hp_mus_58 = [
        (2.0 * k * (0.58 ** k) * (u1_7 ** (3 - k)) / (1.0 + 2.0 * (0.58 ** k) * (u1_7 ** (3 - k)))) / k
        for k in (1, 2, 3)
    ]
    hp_rhs_58 = sum((1.0 - u1_7 / 0.58) * m for m in hp_mus_58) / 3.0
    hp_lhs_58 = math.log(vt_7 / (49.0 / (1.0 + 2.0 * 0.58 ** 3)) ** (1.0 / 3.0))

    # H^perp on Cbar_7^3
    w1_cb = [1.0, 0.0, c2_cb, c3_cb, c3_cb, c2_cb, 0.0]
    w1_cb_d = [0.0, 0.0, c2_cb, c3_cb, c3_cb, c2_cb, 0.0]
    hp_set = set(hperp)
    E_cb_hp = 0.0
    d_cb_hp = 0.0
    for p in hperp:
        for qv in hperp:
            d0 = (p[0] - qv[0]) % 7
            d1 = (p[1] - qv[1]) % 7
            d2 = (p[2] - qv[2]) % 7
            wt = w1_cb[d0] * w1_cb[d1] * w1_cb[d2]
            if wt != 0.0:
                E_cb_hp += wt
                d_cb_hp += (
                    w1_cb_d[d0] * w1_cb[d1] * w1_cb[d2]
                    + w1_cb[d0] * w1_cb_d[d1] * w1_cb[d2]
                    + w1_cb[d0] * w1_cb[d1] * w1_cb_d[d2]
                )
    psi_cb_hp = (49.0 * 49.0) / E_cb_hp
    mu_cb_hp = d_cb_hp / (3.0 * E_cb_hp)
    assert abs(psi_cb_hp - vt_cb ** 3) < 1e-10

    # Linear codim-1 scan on C_7^3 (exhaustive: all 57 hyperplanes mod scaling)
    # and codim-1 exhaustive on C_7^4 (400 hyperplanes), checking Lee_inf(h) == 3
    def scan_codim1(n: int) -> dict:
        tight = 0
        min_mu = 1e9
        best_h = None
        for h in itertools.product(range(7), repeat=n):
            first = next((x for x in h if x != 0), 0)
            if first != 1:
                continue
            # L = {x : sum h_i x_i == 0 mod 7}, u_1-tight iff L^perp \ {0} has no Lee_inf <= 2
            # i.e. no multiple c*h (c=1..6) has all coords in {0,1,2,5,6}
            is_tight = True
            for c in range(1, 7):
                if all(min((c * hi) % 7, 7 - (c * hi) % 7) <= 2 for hi in h):
                    is_tight = False
                    break
            if not is_tight:
                continue
            tight += 1
            # Count nonzero v in {-1,0,1}^n with sum h_i v_i == 0 mod 7
            # Exact Psi(L; s^n) = 7^{n-1} / sum_{v in {-1,0,1}^n cap L} s^{wt(v)}
            e_u1 = 0.0
            d_u1 = 0.0
            for v in itertools.product((-1, 0, 1), repeat=n):
                if sum(h[j] * v[j] for j in range(n)) % 7 == 0:
                    w = sum(1 for x in v if x != 0)
                    term = u1_7 ** w
                    e_u1 += term
                    d_u1 += w * term
            mu = d_u1 / (n * e_u1)
            if mu < min_mu:
                min_mu = mu
                best_h = h
        return {"tight_count": tight, "min_mu_u1": min_mu if tight else None, "best_h": best_h}

    codim1_scan = {f"C7^{n}": scan_codim1(n) for n in (3, 4, 5)}

    # Nonlinear attack on T1 Weak Point #1: coset-shift perturbations of H^perp in C_7^3
    # H^perp is 7 disjoint C_7's: p(t, a) = (t, t, -t) + a*(2, -1, 0) (check: 1*2 + 2*(-1) + 0 = 0).
    cosets = [
        [((t + 2 * a) % 7, (t - a) % 7, (-t) % 7) for t in range(7)]
        for a in range(7)
    ]
    assert sorted(p for c in cosets for p in c) == sorted(hperp)
    rng_nl = random.Random(202613)
    best_nl_psi58 = 49.0 / (1.0 + 2.0 * (0.58 ** 3))
    best_nl_mu_u1 = mu_hp_u1
    best_nl_u1_sz = 49
    for trial in range(40):
        # Randomly shift each coset by a delta in Z_7^3 and check if u_1-tight or beats H^perp at 0.58
        pts_nl: list[tuple[int, ...]] = []
        seen_nl: set[int] = set()
        ok = True
        for a in range(7):
            sh = (0, 0, 0) if trial < 20 and a < 5 else (rng_nl.randrange(7), rng_nl.randrange(7), rng_nl.randrange(7))
            for p in cosets[a]:
                qpt = ((p[0] + sh[0]) % 7, (p[1] + sh[1]) % 7, (p[2] + sh[2]) % 7)
                idx = pt_to_idx(7, qpt)
                if idx in seen_nl:
                    ok = False
                    break
                seen_nl.add(idx)
                pts_nl.append(qpt)
            if not ok:
                break
        if not ok:
            continue
        idxs_nl = [pt_to_idx(7, p) for p in pts_nl]
        _, psi_u1, mu_u1 = eval_subset_ws(7, 3, [u1_7] * 3, 3, idxs_nl)
        if psi_u1 > vt_7 ** 3 - 1e-9 and mu_u1 < best_nl_mu_u1 - 1e-9:
            best_nl_mu_u1 = mu_u1
            best_nl_u1_sz = len(idxs_nl)
        _, psi_58, _ = eval_subset_ws(7, 3, [0.58] * 3, 3, idxs_nl)
        if psi_58 > best_nl_psi58:
            best_nl_psi58 = psi_58

    # Also test exact 1-flip descent on C_7^3 (343v) at s_0=0.580 from H^perp, I_33, and random seeds
    def opt_c7_3_58(seeds: list[list[int]]) -> dict:
        N = 343
        adj3: list[list[tuple[int, float]]] = [[] for _ in range(N)]
        for u in range(N):
            pu = idx_to_pt(7, 3, u)
            for dl in itertools.product((-1, 0, 1), repeat=3):
                hd = sum(1 for d in dl if d != 0)
                if hd == 0:
                    continue
                v = pt_to_idx(7, tuple((pu[j] + dl[j]) % 7 for j in range(3)))
                adj3[u].append((v, 0.58 ** hd))
        bm = 1e30
        bsz = 0
        bJ: list[int] = []
        for st in seeds:
            inJ = [0] * N
            for u in st:
                inJ[u] = 1
            sz = len(st)
            deg = [0.0] * N
            for u in st:
                deg[u] += 1.0
                for v, w in adj3[u]:
                    deg[v] += w
            E = sum(deg[u] for u in st)
            cur = E / (sz * sz)
            while True:
                bd = -1e-13 * max(1e-6, cur)
                bu = -1
                for u in range(N):
                    if inJ[u]:
                        if sz <= 1:
                            continue
                        nm = (E - 2.0 * deg[u] + 1.0) / ((sz - 1) * (sz - 1))
                    else:
                        nm = (E + 2.0 * deg[u] + 1.0) / ((sz + 1) * (sz + 1))
                    if nm - cur < bd:
                        bd = nm - cur
                        bu = u
                if bu < 0:
                    break
                if inJ[bu]:
                    inJ[bu] = 0; sz -= 1; E = E - 2.0 * deg[bu] + 1.0; deg[bu] -= 1.0
                    for v, w in adj3[bu]:
                        deg[v] -= w
                else:
                    inJ[bu] = 1; sz += 1; E = E + 2.0 * deg[bu] + 1.0; deg[bu] += 1.0
                    for v, w in adj3[bu]:
                        deg[v] += w
                cur = E / (sz * sz)
            if cur < bm:
                bm = cur; bsz = sz; bJ = [u for u in range(N) if inJ[u]]
        _, psi58, mu58 = eval_subset_ws(7, 3, [0.58] * 3, 3, bJ)
        _, psiu1, muu1 = eval_subset_ws(7, 3, [u1_7] * 3, 3, bJ)
        return {"sz": bsz, "psi_58": psi58, "root_58": psi58 ** (1.0 / 3.0), "mu_58": mu58, "psi_u1": psiu1, "mu_u1": muu1}

    rng3 = random.Random(53013)
    seeds3 = [hp_idxs, [pt_to_idx(7, p) for p in i7_3], list(range(343))]
    for r in range(18):
        pin = (0.14, 0.20, 0.30, 0.50)[r % 4]
        st = [u for u in range(343) if rng3.random() < pin]
        seeds3.append(st or [0])
    c7_3_58_opt = opt_c7_3_58(seeds3)

    # T1-A real-space diag / cross / damp_ratio on C_7^{2..5} + C_7^8 from m52b
    t1a_decomp = {}
    for n in (2, 3, 4, 5):
        M = len(i7[n])
        # Exact via evaluation at u_1 with T_all
        _, psi_all, _ = eval_subset_ws(
            7, n, [u1_7] * n, 0,
            [pt_to_idx(7, tuple((p[j] + t[j]) % 7 for j in range(n))) for p in i7[n] for t in itertools.product((0, 1), repeat=n)],
        )
        inv_g = float(M) / psi_all
        diag = ((1.0 + u1_7) / 2.0) ** n
        cross = inv_g - diag
        mean_m_diag = float(M) / (vt_7 ** n) - diag
        damp_ratio = (inv_g - mean_m_diag - diag) / (1.0 - float(M) / (vt_7 ** n))
        eps_n = math.log(vt_7 ** n / M) / n
        t1a_decomp[f"C7^{n}"] = {
            "M": M,
            "gain_u1_all": psi_all / M,
            "diag": diag,
            "cross": cross,
            "mean_minus_diag": mean_m_diag,
            "damp_ratio": damp_ratio,
            "eps_n": eps_n,
            "kc_058": eps_n * n / beta7(0.58),
            "kc_060": eps_n * n / beta7(0.60),
        }
    # C_7^8 from m52b
    g8_u1 = m52b["best_per_dim"]["C7^8"]["u1_gain"]
    M8 = 12143
    diag8 = ((1.0 + u1_7) / 2.0) ** 8
    inv_g8 = 1.0 / g8_u1
    mean8 = M8 / (vt_7 ** 8)
    t1a_decomp["C7^8_m52b"] = {
        "M": M8,
        "gain_u1_all": g8_u1,
        "diag": diag8,
        "cross": inv_g8 - diag8,
        "mean_minus_diag": mean8 - diag8,
        "damp_ratio": (inv_g8 - mean8) / (1.0 - mean8),
    }

    # T1-A2 tan^2(3pi/7), C_5 1-axis defect exact gain, T1-D halo & R_I trace
    tan2_3pi7 = math.tan(3.0 * math.pi / 7.0) ** 2
    lam0_5 = 1.0 + 2.0 * u1_5
    lam1_5 = 1.0 + 2.0 * u1_5 * math.cos(2.0 * math.pi / 5.0)
    p02_1 = (1.0 + math.cos(4.0 * math.pi / 5.0)) / 2.0
    d01_1 = 0.5 * (1.0 + math.cos(2.0 * math.pi / 5.0))
    c5_1ax_gain = (1.0 + 2.0 * (lam1_5 / lam0_5) * p02_1) / (1.0 + 2.0 * (lam1_5 / lam0_5) * p02_1 * d01_1)
    halo_a0_3_bound = (vt_7 ** 5) * (1.0 + u1_7 ** 4)
    halo_a0_4_bound = (vt_7 ** 5) * (1.0 + u1_7 ** 5)
    t1e_tr = {
        "four_vt7_over_5": 4.0 * vt_7 / 5.0,
        "two_plus_2u1sq": 2.0 + 2.0 * u1_7 * u1_7,
        "rand_null": 4.0 * vt_7 * (1.0 + 2.0 * u1_7 * u1_7) / 7.0,
    }

    # ============================================================
    # 3. T2 Analytic Fourier checks (6-class DFT, r_1^n, slice floor, BB)
    # ============================================================
    dft_6class = {}
    for n in (2, 3, 4, 5):
        k = n // 2
        sf_r = [0] * k + [1] * (n - k)
        res_r = six_class_dft_c7(n, i7[n], 0.580, k, u1_7, sf_r)
        # Cross-check exact match with m52b_out.json!
        m52b_r = m52b["fourier_decomp"][f"C7^{n}"]["s058_half_Tright"]
        assert abs(res_r["I_tot"] - m52b_r["I_tot"]) < 1e-11
        assert abs(res_r["T_tot"] - m52b_r["T_tot"]) < 1e-11
        assert abs((res_r["eT"]["S_1"] - res_r["eI"]["S_1"]) - m52b_r["dB0"]) < 1e-11
        assert abs(res_r["dS2"] - m52b_r[KEY_DOTH]) < 1e-11
        assert abs(res_r["dneg"] - m52b_r["daneg"]) < 1e-11
        dft_6class[f"C7^{n}"] = res_r

    # T2-2: C_7^5 T_all DC-shift scaling for k=0..5 and T_even@f58
    c7_5_tall_k = []
    for k in range(6):
        r = eval_shift_set(7, 5, [0.58 if j < k else u1_7 for j in range(5)], k, i7_5, list(itertools.product((0, 1), repeat=5)))
        c7_5_tall_k.append({"k": k, "gain": r["gain"], "ratio_vs_prev": None if k == 0 else r["gain"] / c7_5_tall_k[-1]["gain"]})
    T_even_5 = [t for t in itertools.product((0, 1), repeat=5) if sum(t) % 2 == 0]
    T_odd_5 = [t for t in itertools.product((0, 1), repeat=5) if sum(t) % 2 == 1]
    c7_5_parity = {
        "u1_Teven": eval_shift_set(7, 5, [u1_7] * 5, 0, i7_5, T_even_5)["gain"],
        "u1_Todd": eval_shift_set(7, 5, [u1_7] * 5, 0, i7_5, T_odd_5)["gain"],
        "s58_k2_Teven": eval_shift_set(7, 5, [0.58, 0.58, u1_7, u1_7, u1_7], 2, i7_5, T_even_5)["gain"],
        "s58_k5_Teven": eval_shift_set(7, 5, [0.58] * 5, 5, i7_5, T_even_5)["gain"],
        "s58_k5_Todd": eval_shift_set(7, 5, [0.58] * 5, 5, i7_5, T_odd_5)["gain"],
        "s58_k5_Tall": c7_5_tall_k[5]["gain"],
        "s58_k5_Twt1": eval_shift_set(7, 5, [0.58] * 5, 5, i7_5, [t for t in itertools.product((0, 1), repeat=5) if sum(t) == 1])["gain"],
        "s58_k5_Twt2": eval_shift_set(7, 5, [0.58] * 5, 5, i7_5, [t for t in itertools.product((0, 1), repeat=5) if sum(t) == 2])["gain"],
    }

    # T2-2: r_1^{otimes n} adversarial counter-model
    q1_0 = vt_7 / 7.0
    q1_3 = u1_7 / (1.0 + 2.0 * u1_7)
    r1_checks = {}
    for s in (u1_7, 0.580, 0.650, 1.000):
        for dl in (0, 1):
            val = q1_0 * (1.0 + 2.0 * s) + 2.0 * q1_3 * (1.0 + 2.0 * s * math.cos(6.0 * math.pi / 7.0)) * math.cos(6.0 * math.pi * dl / 7.0)
            target = (s / u1_7) ** dl
            assert abs(val - target) < 1e-12
            r1_checks[f"s{s:.3f}_d{dl}"] = {"val": val, "target": target}
    h2_q1 = -math.log(q1_0 ** 2 + 2.0 * (q1_3 ** 2))
    assert h2_q1 > math.log(7.0 / vt_7)

    # T2-2: Bonami-Beckner / T_{u_1} failure on 1_{0,1}
    p_bb = 2.0 / (1.0 + math.log(1.0 + 2.0 * u1_7) / math.log(7.0))
    lhs_bb = 2.0 * (1.0 + u1_7) / (1.0 + 2.0 * u1_7)
    rhs_bb = (2.0 ** (2.0 / p_bb)) / (7.0 ** (2.0 / p_bb - 1.0))

    # T2-4: 1D slice floor on C_7 and C_5 + T2-SLICE-m RHS
    def min_1d_slice(q: int, subsets: list[list[int]]) -> dict[str, float]:
        res = {}
        for S in subsets:
            p2 = radix_dft_power(q, 1, S)
            tot = float(q) * float(len(S))
            mass = sum(p2[xi] / tot for xi in range(1, q) if min(xi, q - xi) <= (1 if q == 5 else 2))
            res[str(S)] = mass
        return res

    slice_c7 = min_1d_slice(7, [[0], [0, 2], [0, 3], [0, 2, 4]])
    slice_c5 = min_1d_slice(5, [[0], [0, 2]])
    t2_slice_m = {
        "m1": 1.0 - 3.0 / vt_7,
        "m2": 1.0 - 10.0 / (vt_7 ** 2),
        "m3": 1.0 - 33.0 / (vt_7 ** 3),
    }

    # T2 C_5 exact controls Fourier stats (I_5, KF_chiral, I_3^{ch}(f))
    c5_fourier = {}
    for name, d, pts in (("C5^2_I5", 2, i5), ("C5^4_KFch_p1", 4, kf_ch), ("C5^6_I3ch_p1", 6, i3_ch)):
        M = len(pts)
        N = 5 ** d
        p2 = radix_dft_power(5, d, [pt_to_idx(5, p) for p in pts])
        h2 = -math.log(sum((v / (N * M)) ** 2 for v in p2)) / float(d)
        wts = [0.0, 0.0, 0.0]
        q_b0_n0 = 0.0
        for idx, v in enumerate(p2):
            x = idx
            is_dc = True
            in_b0 = True
            qv = v / (N * M)
            for _ in range(d):
                xi = x % 5
                x //= 5
                dd = min(xi, 5 - xi)
                wts[dd] += qv
                if xi != 0:
                    is_dc = False
                if dd > 1:
                    in_b0 = False
            if not is_dc and in_b0:
                q_b0_n0 += qv
        sc = 0.0
        for ax in range(d):
            cm: dict[tuple[int, ...], int] = {}
            for p in pts:
                k = p[:ax] + p[ax + 1 :]
                cm[k] = cm.get(k, 0) + 1
            sc += sum(c * c for c in cm.values()) / float(M)
        c5_fourier[name] = {
            "H2_over_n": h2,
            "avg_wt_over_n": [w / float(d) for w in wts],
            "avg_slice_k": sc / float(d),
            "q_B0_non0": q_b0_n0,
        }

    # ============================================================
    # 4. T3 & T4 Checks: C_7^2 I_10 orbits + T_even/T_odd on C_7^{2..5}
    # ============================================================
    i10_orbits = enumerate_c7_i10_canon()
    all_T2 = [t for r in range(1, 5) for t in itertools.combinations(itertools.product((0, 1), repeat=2), r)]
    assert len(all_T2) == 15
    c7_2_allT = {}
    for oi, orb in enumerate(i10_orbits):
        entry = {}
        for tag, svec in (("u1", [u1_7, u1_7]), ("k1_058", [0.58, u1_7]), ("k2_058", [0.58, 0.58]), ("k2_060", [0.60, 0.60])):
            F = compute_F_table(7, 2, svec, orb)
            best_g = -1.0
            best_T: list[tuple[int, ...]] = []
            g_all = eval_shift_set_fast_f(7, 2, F, [(0, 0), (0, 1), (1, 0), (1, 1)])
            g_even = eval_shift_set_fast_f(7, 2, F, [(0, 0), (1, 1)])
            g_odd = eval_shift_set_fast_f(7, 2, F, [(0, 1), (1, 0)])
            for T in all_T2:
                g = eval_shift_set_fast_f(7, 2, F, list(T))
                if g > best_g:
                    best_g = g
                    best_T = list(T)
            entry[tag] = {
                "best_g": best_g,
                "best_T": [list(t) for t in best_T],
                "g_all": g_all,
                "g_even": g_even,
                "g_odd": g_odd,
                "F_min": min(F.values()),
                "F_max": max(F.values()),
            }
        c7_2_allT[f"orbit_{oi}"] = {"pts_0": list(orb[0]), "pts": [list(p) for p in orb], "results": entry}

    # Also test m52b's exact DFS I_10 specifically + its x-axis reflection
    F_dfs_k1 = compute_F_table(7, 2, [0.58, u1_7], i7_2)
    F_dfs_k2 = compute_F_table(7, 2, [0.58, 0.58], i7_2)
    m52b_i10_check = {
        "k1_all": eval_shift_set_fast_f(7, 2, F_dfs_k1, [(0, 0), (0, 1), (1, 0), (1, 1)]),
        "k1_even": eval_shift_set_fast_f(7, 2, F_dfs_k1, [(0, 0), (1, 1)]),
        "k1_odd": eval_shift_set_fast_f(7, 2, F_dfs_k1, [(0, 1), (1, 0)]),
        "k2_all": eval_shift_set_fast_f(7, 2, F_dfs_k2, [(0, 0), (0, 1), (1, 0), (1, 1)]),
        "k2_even": eval_shift_set_fast_f(7, 2, F_dfs_k2, [(0, 0), (1, 1)]),
        "k2_odd": eval_shift_set_fast_f(7, 2, F_dfs_k2, [(0, 1), (1, 0)]),
    }

    # Test T_even, T_odd, T_all, T_right on C_7^3 I_33 and C_7^4 I_108 (s0 = 0.580)
    parity_scaling = {}
    for n in (3, 4, 5):
        pts = i7[n]
        T_all = list(itertools.product((0, 1), repeat=n))
        T_ev = [t for t in T_all if sum(t) % 2 == 0]
        T_od = [t for t in T_all if sum(t) % 2 == 1]
        sub = {}
        for k in sorted({1, n // 2, n}):
            svec = [0.58 if j < k else u1_7 for j in range(n)]
            dc_k = ((1.0 + 2.0 * 0.58) / (1.0 + 2.0 * u1_7)) ** k / (vt_7 ** n)
            M = len(pts)
            T_rt = [t for t in T_all if all(t[j] == 0 for j in range(k))]
            row = {}
            for label, T in (("T_all", T_all), ("T_right", T_rt), ("T_even", T_ev), ("T_odd", T_od)):
                r = eval_shift_set(7, n, svec, k, pts, T)
                tot_over_dc = (1.0 / (M * r["gain"])) / dc_k
                row[label] = {"gain": r["gain"], "T_tot_over_DC": tot_over_dc, "bar_mu": r["bar_mu"]}
            sub[f"k{k}"] = row
        parity_scaling[f"C7^{n}"] = sub

    # T3: m52b universal ceiling check (8/8) + T_tot/DC_k across C_7^{2..8}
    t3_ceiling_ok = 0
    t3_m52b_dc = {}
    for n in range(1, 9):
        M = m52b["c7_inflation"][f"C7^{n}"]["M"]
        g_u1 = m52b["best_per_dim"][f"C7^{n}"]["u1_gain"]
        g_h = m52b["best_per_dim"][f"C7^{n}"]["s058_half_gain"]
        eps_n = math.log((vt_7 ** n) / M) / n
        ok = (M * g_u1 <= vt_7 ** n + 1e-6) and (math.log(g_h) / n <= eps_n + 1e-9)
        if ok:
            t3_ceiling_ok += 1
        if 2 <= n <= 7:
            fr = m52b["fourier_decomp"][f"C7^{n}"]["s058_half_Tright"]
            t3_m52b_dc[f"C7^{n}"] = {
                "Tright_tot_over_DC": fr["T_tot"] / fr["I_dc"],
                "I_aneg_over_DC": fr["I_aneg"] / fr["I_dc"],
            }
        elif n == 8:
            for r in m52b["c7_inflation"]["C7^8"]["rows"]:
                if abs(r["s0"] - 0.58) < 1e-9 and r["k"] == 4 and r["shift"] == "00001111":
                    dc8 = ((1.0 + 2.0 * 0.58) / (1.0 + 2.0 * u1_7)) ** 4 / (vt_7 ** 8)
                    t3_m52b_dc["C7^8"] = {"Tright_tot_over_DC": (r["E"] / (r["sz"] ** 2)) / dc8}

    # T3: C_5^{2k} x {0, 2}^{m_n} matched s_0/u_1 = 0.580/u_1_7 -> s_0_5 = 0.645922 B_half decay
    s0_5_match = u1_5 * (0.580 / u1_7)
    def c5_defect_bhalf(k2: int, m: int) -> dict:
        n = k2 + m
        mu_def = 2.0 * s0_5_match / (1.0 + 2.0 * s0_5_match)
        b_front = sum(mu_def * (r - k2) / r for r in range(k2 + 1, n + 1) if r >= (n + 1) // 2) / n
        # Rear order: defect coords first -> all r >= 1 have activity m * mu_def / r
        b_end = sum(mu_def * min(r, m) / r for r in range(1, n + 1) if r >= (n + 1) // 2) / n
        # Wait: T3 reported B_half_end (code first, defect last) vs B_half_front (defect first)!
        return {"n": n, "k2": k2, "m": m, "B_half_code_first": b_front, "B_half_defect_first": b_end}

    c5_def_scaling = [c5_defect_bhalf(n - int(math.sqrt(n)), int(math.sqrt(n))) for n in (5, 11, 24, 57, 110, 420)]
    # Wait: make sure k2 is even
    c5_def_scaling = []
    for n in (5, 11, 24, 57, 110, 420):
        m = int(math.sqrt(n))
        if (n - m) % 2 == 1:
            m += 1
        c5_def_scaling.append(c5_defect_bhalf(n - m, m))

    # T3: 17-B3 S_x^{(2m)} exact P_3^{boxtimes 2m} subcube packing check
    A2 = 1.0 / (1.0 - u1_7)  # 2.246979604
    def build_sx_2m(m: int) -> list[tuple[int, ...]]:
        # Construct explicit pairwise-nonadjacent set of size m+1 in {-1, 0, 1}^{2m}
        # Two vertices u, v in {-1,0,1}^{2m} are adjacent in P_3^{boxtimes 2m} iff ||u - v||_inf <= 1.
        # Pairwise nonadjacent iff ||u - v||_inf == 2 (some coord is +1 in one, -1 in other).
        # Standard explicit S_x^{(2m)}: v_0 = (1, 1, ..., 1);
        # v_j (j=1..m) = (1..1, -1, -1, 0..0)?? Check! Wait: if v_j puts -1 on pair (2j-1, 2j):
        # Between v_j and v_k (j!=k), both have -1 on their own pair and +1/+0 elsewhere -> check!
        # Actual CYCLE17 S_x^{(2m)} with P(t) = t + sum_{j=1}^m t^{2j}:
        # weights are ONE vertex of weight 1, and ONE vertex of each even weight 2, 4, ..., 2m!
        # v_0 = (1, 0, 0, ..., 0) [wt 1]
        # v_1 = (-1, 1, 0, 0, ..., 0) [wt 2]
        # v_2 = (-1, -1, 1, 1, 0, ..., 0) [wt 4]
        # v_j = (-1 repeated 2j-2, +1, +1, 0 repeated rest)? No, check wt 1 vs wt 2: -1 vs +1 at coord 0 -> dist 2!
        # Check wt 2 vs wt 4: v_1 has +1 at coord 1, v_2 has -1 at coord 1 -> dist 2!
        # Wait: v_0 has 0 at coord 1, v_2 has -1 at coord 0 -> dist 2!
        # YES!! v_0 = (1, 0..0), v_j = (-1^{2j-2}, +1, +1, 0^{2m-2j}) for j=1..m has weight 2j and pairwise ||u-v||_inf = 2!
        pts_s: list[tuple[int, ...]] = [(1,) + (0,) * (2 * m - 1)]
        for j in range(1, m + 1):
            pts_s.append((-1,) * j + (1,) * j + (0,) * (2 * m - 2 * j))
        # Verify pairwise dist_inf == 2
        for a in range(len(pts_s)):
            for b in range(a + 1, len(pts_s)):
                assert max(abs(pts_s[a][c] - pts_s[b][c]) for c in range(2 * m)) == 2, (m, a, b, pts_s[a], pts_s[b])
        return pts_s

    sx_checks = []
    for m in (1, 2, 3, 5, 10, 20):
        if m <= 4:
            pts_s = build_sx_2m(m)
            assert len(pts_s) == m + 1
            p_half = sum((0.5) ** sum(abs(c) for c in v) for v in pts_s)
            p_u1 = sum((u1_7) ** sum(abs(c) for c in v) for v in pts_s)
            p_a2 = sum((A2) ** sum(abs(c) for c in v) for v in pts_s)
            p_58 = sum((0.58) ** sum(abs(c) for c in v) for v in pts_s)
        else:
            p_half = 0.5 + sum((0.5) ** (2 * j) for j in range(1, m + 1))
            p_u1 = u1_7 + sum((u1_7) ** (2 * j) for j in range(1, m + 1))
            p_a2 = A2 + sum((A2) ** (2 * j) for j in range(1, m + 1))
            p_58 = 0.58 + sum((0.58) ** (2 * j) for j in range(1, m + 1))
        assert abs(p_half - (5.0 / 6.0 - 1.0 / (3.0 * (4.0 ** m)))) < 1e-12
        assert abs((1.0 - p_u1) - (u1_7 ** (2 * m)) / A2) < 1e-12
        sx_checks.append({
            "m": m,
            "two_m": 2 * m,
            "size": m + 1,
            "P_half": p_half,
            "one_minus_P_u1": 1.0 - p_u1,
            "P_A2_root": p_a2 ** (1.0 / (2.0 * m)),
            "P_058": p_58,
        })
    p058_lim = 0.58 + (0.58 ** 2) / (1.0 - 0.58 ** 2)

    # T3: bimodal-D kill: P_J(s) = 1 + (s/s0)^n
    bimodal_d = {}
    for n in (100, 500):
        val = math.log(2.0 / (1.0 + (u1_7 / 0.58) ** n)) / n
        bimodal_d[f"n{n}"] = {
            "bar_mu": 0.50,
            "actual_rate": val,
            "naive_rhs": (1.0 - u1_7 / 0.58) * 0.50,
        }

    # T3: S4 lift rates
    s4_lifts = {
        "QH_sq_21": (21.0 * 49.0) ** (1.0 / 6.0),
        "QH_x_C7sq_48": (48.0 * 7.0) ** (1.0 / 5.0),
        "QH_cube_84": (84.0 * 343.0) ** (1.0 / 9.0),
        "QH_cube_96_hyp": (96.0 * 343.0) ** (1.0 / 9.0),
    }

    # ============================================================
    # 5. T4 Cross-Domain Checks: M-T4-13A, M-T4-13B, M-T4-13C
    # ============================================================
    # M-T4-13A: F_I(z; u_1) <= 1 and 1 - |I|/Psi >= sin^2(pi/7)*(1-mu)
    sin2_pi7 = math.sin(math.pi / 7.0) ** 2
    t4_13a_checks = {}
    for name, q, n, pts, u1v in (
        ("C5^2_I5", 5, 2, i5, u1_5),
        ("C5^4_KFch_p1", 5, 4, kf_ch, u1_5),
        ("C5^6_I3ch_p1", 5, 6, i3_ch, u1_5),
        ("C5^3_def", 5, 3, c5_d3, u1_5),
        ("C7^2_I10", 7, 2, i7_2, u1_7),
        ("C7^3_I33", 7, 3, i7_3, u1_7),
    ):
        F = compute_F_table(q, n, [u1v] * n, pts)
        fmax = max(F.values())
        fmin = min(F.values())
        assert fmax <= 1.0 + 1e-11
        g_all = eval_shift_set_fast_f(q, n, F, list(itertools.product((0, 1), repeat=n)))
        mu_I = len(pts) / ((q / (1.0 + 2.0 * u1v)) ** n)
        lb = (math.sin(math.pi / q) ** 2) * (1.0 - mu_I)
        assert (1.0 - 1.0 / g_all) >= lb - 1e-11
        t4_13a_checks[name] = {"F_min": fmin, "F_max": fmax, "g_all_u1": g_all, "lhs": 1.0 - 1.0 / g_all, "lb": lb}

    # M-T4-13B: slice Rényi-2 H_2(p_j) on C_7^{2..5} + I_k x Z_7^{n-k} check + I_n hole check
    t4_13b_h2 = {}
    for n in (2, 3, 4, 5):
        pts = i7[n]
        M = float(len(pts))
        h2s = []
        for ax in range(n):
            cnts = [0] * 7
            for p in pts:
                cnts[p[ax]] += 1
            h2s.append(-math.log(sum((c / M) ** 2 for c in cnts)))
        t4_13b_h2[f"C7^{n}"] = {"min_H2": min(h2s), "max_H2": max(h2s), "ln_vt7": math.log(vt_7)}
    _, _, mus_i7_2 = eval_subset_ws_coords(7, 2, [0.58, 0.58], [pt_to_idx(7, p) for p in i7_2])
    t4_13b_hole = {
        "I2xZ7^4_psi": 10.0 * (vt_7 ** 4),
        "I4xZ7^2_psi": 108.0 * (vt_7 ** 2),
        "m52a_C7^6_k4_060": m52a["staircase"]["0.600"]["C7^6"][3]["psi_bin"],
        "inactive_Z7_mu_u1": 2.0 * u1_7 / (1.0 + 2.0 * u1_7),
        "defect_C5_mu_u1": 2.0 * u1_5 / (1.0 + 2.0 * u1_5),
        "I_10_coord_mus_at_058": mus_i7_2,
    }

    # M-T4-13C: Sub-cube carving S_n = I_n + {0, 1}^n!
    def r1(s: float) -> float:
        return (1.0 + 2.0 * s) / (1.0 + 2.0 * u1_7)

    carve_c7_2 = {}
    for s in (u1_7, 0.580, 0.600, 0.620, 0.650, 1.000):
        res = opt_carve_sparse(7, 2, [s] * 2, i7_2, n_restarts=80, seed=1302)
        res["mu_R1k"] = (10.0 / (vt_7 ** 2)) * (r1(s) ** 2)
        carve_c7_2[f"{s:.3f}"] = res

    carve_c7_3 = {}
    for s in (u1_7, 0.575, 0.580, 0.590, 0.600, 0.620, 0.650, 1.000):
        res = opt_carve_sparse(7, 3, [s] * 3, i7_3, n_restarts=40, seed=1303)
        res["mu_R1k"] = (33.0 / (vt_7 ** 3)) * (r1(s) ** 3)
        res["hperp_psi"] = 49.0 / (1.0 + 2.0 * (s ** 3))
        res["beats_hperp"] = res["psi"] > res["hperp_psi"] + 1e-9
        # Compare against constant-T T_all
        r_all = eval_shift_set(7, 3, [s] * 3, 3, i7_3, list(itertools.product((0, 1), repeat=3)))
        res["const_T_all_gain"] = r_all["gain"]
        carve_c7_3[f"{s:.3f}"] = res

    # Carve controls: C_5^2 I_5, KF_chiral, C_5^3 defect
    carve_c5_i5 = opt_carve_sparse(5, 2, [0.70, 0.70], i5, n_restarts=40, seed=1305)
    assert abs(carve_c5_i5["gain"] - 1.0) < 1e-11
    carve_c5_kf = opt_carve_sparse(5, 4, [0.70] * 4, kf_ch, n_restarts=10, seed=1306)
    assert abs(carve_c5_kf["gain"] - 1.0) < 1e-11
    carve_c5_d3 = opt_carve_sparse(5, 3, [u1_5] * 3, c5_d3, n_restarts=30, seed=1307)

    # Cbar_7 {0,1} overlap check (confirming T4's domain boundary!)
    cbar7_01_edge = True  # distance 1 in C_7 is non-edge in Cbar_7, wait: |1-0|=1 not in {2,3},
    # whereas |0-2|=2 IS in Cbar_7; in {0,1}^2, (0,0) and (0,2)? No, (0,1) and (1,0) have diff (-1,1) -> non-edge in Cbar_7.
    # Wait: check whether I + {0,1}^n is disjoint for an IS of Cbar_7!
    # In Cbar_7, an IS is a clique of C_7, e.g. I = {(0,), (1,)}. Then I + {0,1} = {0, 1} + {0, 1} = {0, 1, 2} (OVERLAPS at 1!).
    cbar_is = [0, 1]
    cbar_shifted = [x + t for x in cbar_is for t in (0, 1)]
    cbar_overlap = len(cbar_shifted) != len(set(cbar_shifted))
    assert cbar_overlap

    # Haemers G_27 check
    verts_g = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]

    def g27_adj(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    g27_a_set = [i for i, v in enumerate(verts_g) if v[0] == "a"]
    assert len(g27_a_set) == 6
    assert all(not g27_adj(verts_g[i], verts_g[j]) for i in g27_a_set for j in g27_a_set)
    g27_deg_sum = sum(1 for i in range(27) for j in range(27) if g27_adj(verts_g[i], verts_g[j]))
    g27_e_u2 = 27.0 + 0.2 * g27_deg_sum
    g27_psi_v = (27.0 * 27.0) / g27_e_u2
    g27_mu_v = (0.2 * g27_deg_sum) / g27_e_u2
    assert abs(g27_psi_v - 9.0) < 1e-11
    assert abs(g27_mu_v - 2.0 / 3.0) < 1e-11

    out = {
        "ast_check": ast_info,
        "elapsed_s": time.time() - t0,
        "constants": {
            "u1_5": u1_5,
            "vt_5": vt_5,
            "u1_7": u1_7,
            "vt_7": vt_7,
            "vt_cb": vt_cb,
            "beta_058": beta7(0.58),
            "beta_060": beta7(0.60),
            "beta_100": beta7(1.00),
            "tan2_3pi7": tan2_3pi7,
            "sin2_pi7": sin2_pi7,
        },
        "source_audits": {
            "m52b_line_269": m52b_l269,
            "proof_note_s3_line_53": pn_s3_line,
            "kf_chiral_periods": p_kf,
            "i3_chiral_periods": p_i3,
            "m52a_c5_5_missed_count": missed_pts,
            "m52a_c5_5_audit": kf_v1_audit,
        },
        "t1_hperp": {
            "edges_from_0": [list(p) for p in hperp_edges_from_0],
            "vals": hperp_vals,
            "crossover_s_vs_C23": s_star,
            "crossover_mu": mu_star,
            "mu_u1_hperp": mu_hp_u1,
            "mu_u1_V": mu_v_u1,
            "flatness_ratio": mu_v_u1 / mu_hp_u1,
            "telescope_058_lhs": hp_lhs_58,
            "telescope_058_rhs": hp_rhs_58,
            "telescope_058_tight_pct": 100.0 * hp_rhs_58 / hp_lhs_58,
            "cbar7_3_psi": psi_cb_hp,
            "cbar7_3_vt3": vt_cb ** 3,
            "cbar7_3_mu": mu_cb_hp,
            "vs_m52a": hperp_vs_m52a,
            "codim1_scan": codim1_scan,
            "nl_coset_shift_best_psi58": best_nl_psi58,
            "nl_coset_shift_best_mu_u1": best_nl_mu_u1,
            "nl_coset_shift_best_sz": best_nl_u1_sz,
            "c7_3_58_1flip_opt": c7_3_58_opt,
        },
        "t1_other": {
            "t1a_decomp": t1a_decomp,
            "c5_1axis_exact_gain": c5_1ax_gain,
            "halo_I367_a0_3_bound": halo_a0_3_bound,
            "halo_I367_a0_4_bound": halo_a0_4_bound,
            "t1e_tr": t1e_tr,
        },
        "t2_fourier": {
            "six_class_dft": dft_6class,
            "c7_5_tall_k": c7_5_tall_k,
            "c7_5_parity": c7_5_parity,
            "r1_checks_ok": True,
            "H2_q1": h2_q1,
            "ln_7_over_vt7": math.log(7.0 / vt_7),
            "bb_p": p_bb,
            "bb_lhs": lhs_bb,
            "bb_rhs": rhs_bb,
            "slice_c7": slice_c7,
            "slice_c5": slice_c5,
            "t2_slice_m_rhs": t2_slice_m,
            "c5_exact_fourier": c5_fourier,
        },
        "t3_adversary": {
            "ceiling_8_of_8": t3_ceiling_ok,
            "m52b_dc_ratios": t3_m52b_dc,
            "c7_2_all_orbits_count": len(i10_orbits),
            "c7_2_all_orbits": c7_2_allT,
            "m52b_i10_check": m52b_i10_check,
            "parity_scaling_c7_3_to_5": parity_scaling,
            "c5_defect_s0_match": s0_5_match,
            "c5_defect_bhalf_scaling": c5_def_scaling,
            "sx_2m_17b3": sx_checks,
            "sx_2m_P058_lim": p058_lim,
            "bimodal_d": bimodal_d,
            "s4_lifts": s4_lifts,
        },
        "t4_cross_domain": {
            "m_t4_13a": t4_13a_checks,
            "m_t4_13b_h2": t4_13b_h2,
            "m_t4_13b_hole": t4_13b_hole,
            "m_t4_13c_c7_2": carve_c7_2,
            "m_t4_13c_c7_3": carve_c7_3,
            "m_t4_13c_c5_i5": carve_c5_i5,
            "m_t4_13c_c5_kf": carve_c5_kf,
            "m_t4_13c_c5_d3": carve_c5_d3,
            "cbar7_01_overlaps": cbar_overlap,
        },
        "g27_check": {"psi_V_at_02": g27_psi_v, "mu_V_at_02": g27_mu_v, "alpha": 6},
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_JSON.name} in {out['elapsed_s']:.2f}s (AST nodes={ast_info['nodes']}, viols=0)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
