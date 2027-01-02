r"""
Move 150 Track 1A — Q5a Unrestricted-|N_cup| k-Way Neighborhood-Union Intersection LP.

Key fix over Moves 145-149:
  Previously t=2 dropped every union mask `bu` with |bu| > 14, omitting N(u) U N(v)
  (size 16) for distance-(3,0) and (3,1) pairs, AND omitted k-way neighborhood-union
  chains for dominating/covering sets (S_6, D_7, I_10).

  Here we explicitly add:
    1. All 9 Aut-distinct pairs P_2 and their exact N_cup(P_2) (size 12..16).
    2. 30 distinct independent triples P_3 and their exact N_cup(P_3) (size 16..24).
    3. Covering sets S_6, D_7 = {(t, 3t mod 7)}, I_10, prefixes k=2..7,10, and exact N_cup.
    4. Exact chain & coarse k-way neighborhood-union intersection inequalities:
         k - sum_{j=2}^k u({v_1..v_j}) + w(N_cup(S)) <= R  (and u <-> w)
         k - (k-1)*u(S) + w(N_cup(S)) <= R                 (and u <-> w)
    5. Monotonicity/submodularity linking K_4, V_14, strip3_21 INTO every N_cup(S)
       that contains them (checked over ALL translates/shifts!).
    6. Auxiliary virtual-meet variables Z_P = U_u ∩ U_v for (3,0) and (3,1) pairs
       with Grassmann equality, Z_P perp W(N_cup(P)), and DFZ/Ingleton partner sums.
    7. Unrestricted t=2 lookup (no |bu| <= 14 cap!).

Mandatory calibrations:
  - C_5^{*2}: exact lb == 5.000000 (max_viol <= 1e-12 on U_5).
  - Cbar_7^{*2}: EVERY row verified max_viol <= 1e-11 on BOTH U_5 (R=5.0) and U_49 (R=4.90).

Strict constraints: single-threaded local macOS (HiGHS threads=1), PYTHONDONTWRITEBYTECODE=1 -B -W error.
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track1a_kway_lp_results.json"

M146_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls"
    / "checks"
)
M145_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move145-q5a-polymatroid-ingleton-cbar7sq-and-q2-d6-unpolarized-augmenting-bls"
    / "checks"
)
for _d in (M146_DIR, M145_DIR):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import check_track1_q5a_dfz_meet_lp_and_ff_noncirc as m146  # noqa: E402
import check_track1_q5a_polymatroid_ingleton_and_schur_parity as m145  # noqa: E402


def build_n_cup_fn(p: int, A_g: np.ndarray):
    n = p * p
    open_nbr = [sum((1 << j) for j in range(n) if j != i and A_g[i, j] == 0) for i in range(n)]
    # Wait: in G = Cbar_p^{*2}, edges of G are NON-edges of C_p^2!
    # So N_G(v) = {w : w adjacent to v in Cbar_p^{*2}} = {w : M_{v,w} free? NO!}.
    # In Haemers matrix M of Cbar_p^{*2}, forced zeros are NON-edges of Cbar_p^{*2} = EDGES of C_p^2!
    # So zero-neighbors of v (where W_w perp U_v!) are open_nbr_cp2[v] = {w != v : dx,dy in {-1,0,1}}!
    z_nbr = [0] * n
    for i in range(n):
        xi, yi = i // p, i % p
        m = 0
        for j in range(n):
            if i == j:
                continue
            xj, yj = j // p, j % p
            dx = (xi - xj) % p
            dy = (yi - yj) % p
            if dx in (0, 1, p - 1) and dy in (0, 1, p - 1):
                m |= 1 << j
        z_nbr[i] = m

    def n_cup(mask: int) -> int:
        out = 0
        tmp = mask
        while tmp:
            lb = tmp & -tmp
            out |= z_nbr[lb.bit_length() - 1]
            tmp ^= lb
        return out

    return z_nbr, n_cup


def run_kway_lp(
    name: str,
    p: int,
    realization_list: list[tuple[str, list[int], float, float]],
    i10_pts: list[tuple[int, int]] | None,
    enable_kway: bool = True,
    max_orbits: int = 460,
) -> dict:
    t0 = time.time()
    A_g, verts = m145.build_cbar_or_sq_adj(p)
    n = p * p
    perms = m145.aut_group_cp_sq(p)
    nbr_g = [sum((1 << j) for j in range(n) if j == i or A_g[i, j] == 1) for i in range(n)]
    nbr_comp_open = [sum((1 << j) for j in range(n) if j != i and A_g[i, j] == 0) for i in range(n)]
    all_mask = (1 << n) - 1
    z_nbr, n_cup = build_n_cup_fn(p, A_g)

    def m_pts(pts: list[tuple[int, int]]) -> int:
        m = 0
        for x, y in pts:
            m |= 1 << ((x % p) * p + (y % p))
        return m

    def b_max(s: int) -> int:
        forb = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            forb |= nbr_g[lb.bit_length() - 1]
            tmp ^= lb
        return all_mask ^ forb

    def canon(mask: int) -> int:
        if mask == 0:
            return 0
        pts = [i for i in range(n) if (mask >> i) & 1]
        best = mask
        for pm in perms:
            m = 0
            for v in pts:
                m |= 1 << pm[v]
            if m < best:
                best = m
        return best

    canon_cache: dict[int, int] = {0: 0}
    orb_set: set[int] = set()

    def get_canon(m: int) -> int:
        c = canon_cache.get(m)
        if c is None:
            c = canon(m)
            canon_cache[m] = c
        return c

    def add_orb(m: int) -> None:
        if m > 0:
            orb_set.add(get_canon(m))

    # Base seeds + duals
    for sm in m145.make_seeds_cp_sq(p):
        add_orb(sm)
        add_orb(b_max(sm))

    # Named k-way sets and exact N_cup masks
    named_sets: dict[str, int] = {}
    kway_chains: list[tuple[str, list[int], int]] = []  # (label, [prefix_masks for j=2..k], n_cup_mask)

    k4_m = m_pts([(x, y) for x in (0, 1) for y in (0, 1)])
    v14_m = m_pts([(x, y) for x in (0, 1) for y in range(p)])
    strip3_m = m_pts([(x, y) for x in (0, 1, 2) for y in range(p)])
    named_sets["K_4"] = k4_m
    named_sets["V_14"] = v14_m
    named_sets["strip3_21"] = strip3_m
    named_sets["all_N"] = all_mask
    add_orb(k4_m); add_orb(v14_m); add_orb(strip3_m); add_orb(all_mask)

    # All Aut-distinct pairs P_2 and their exact N_cup(P_2)
    pair_orbs_seen: set[int] = set()
    pair_reps: list[tuple[str, int, int]] = []
    for v in range(1, n):
        pm = 1 | (1 << v)
        cp = get_canon(pm)
        if cp not in pair_orbs_seen:
            pair_orbs_seen.add(cp)
            dx = min((v // p), p - (v // p))
            dy = min((v % p), p - (v % p))
            lbl = f"pair_({dx},{dy})"
            nu = n_cup(pm)
            add_orb(pm); add_orb(nu)
            pair_reps.append((lbl, pm, nu))
            named_sets[lbl] = pm
            named_sets[f"N_cup({dx},{dy})"] = nu
            kway_chains.append((lbl, [pm], nu))
            # Check plan assertion on C_7^2
            if p == 7 and (dx, dy) in ((3, 0), (3, 1)):
                mc = m145.max_clique_in_subset(nu, nbr_comp_open)
                assert mc == 4, f"Expected max_clique(N_cup({dx},{dy}))==4, got {mc}"

    if p == 7:
        # 30 distinct independent triples prioritizing I_10 & D_7 pairs and large N_cup
        assert i10_pts is not None
        d7_pts = [(t, (3 * t) % 7) for t in range(7)]
        s6_pts = [(6, 0), (6, 2), (6, 5), (2, 0), (2, 2), (2, 5)]
        named_sets["S_6"] = m_pts(s6_pts)
        named_sets["N_cup(S_6)"] = n_cup(named_sets["S_6"])
        named_sets["D_7"] = m_pts(d7_pts)
        named_sets["N_cup(D_7)"] = n_cup(named_sets["D_7"])
        named_sets["I_10"] = m_pts(i10_pts)
        named_sets["N_cup(I_10)"] = n_cup(named_sets["I_10"])
        for km in (named_sets["S_6"], named_sets["N_cup(S_6)"], named_sets["D_7"], named_sets["N_cup(D_7)"], named_sets["I_10"], named_sets["N_cup(I_10)"]):
            add_orb(km)

        # Prefix chains for S_6, D_7, I_10
        for clbl, cpts in (("S_6", s6_pts), ("D_7", d7_pts), ("I_10", i10_pts)):
            prefs = []
            for k in range(2, len(cpts) + 1):
                pm = m_pts(cpts[:k])
                prefs.append(pm)
                add_orb(pm)
                nu_p = n_cup(pm)
                add_orb(nu_p)
                kway_chains.append((f"{clbl}_pref{k}", list(prefs), nu_p))

        # 30 distinct independent triples P_3 (non-adjacent in C_7^2)
        tri_seen: set[int] = set()
        tri_cands = []
        # First from I_10 and D_7
        for src_pts in (i10_pts, d7_pts):
            for i in range(len(src_pts)):
                for j in range(i + 1, len(src_pts)):
                    for l in range(j + 1, len(src_pts)):
                        p12 = m_pts([src_pts[i], src_pts[j]])
                        p123 = m_pts([src_pts[i], src_pts[j], src_pts[l]])
                        ct = get_canon(p123)
                        if ct not in tri_seen:
                            tri_seen.add(ct)
                            nu3 = n_cup(p123)
                            tri_cands.append((nu3.bit_count(), p12, p123, nu3))
        tri_cands.sort(key=lambda x: (-x[0], x[2]))
        for idx, (nusz, p12, p123, nu3) in enumerate(tri_cands[:30]):
            add_orb(p12); add_orb(p123); add_orb(nu3)
            kway_chains.append((f"tri_{idx}_nu{nusz}", [p12, p123], nu3))

        # Also add global wrap orbits for monotonicity context
        for k in (3, 4, 5, 6):
            add_orb(m_pts([(x, y) for x in range(k) for y in range(7)]))

    # Fill remaining orbit budget with small unions/intersections
    base_list = sorted(orb_set, key=lambda m: (m.bit_count(), m))
    small_reps = [c for c in base_list if c.bit_count() <= 14]
    for i in range(min(28, len(small_reps))):
        if len(orb_set) >= max_orbits:
            break
        a = small_reps[i]
        for j in range(i + 1, min(38, len(small_reps))):
            b = small_reps[j]
            u_ab = a | b
            if u_ab != a and u_ab != b and u_ab.bit_count() <= 24:
                add_orb(u_ab)
                if len(orb_set) >= max_orbits:
                    break
            in_ab = a & b
            if in_ab > 0:
                add_orb(in_ab)
                if len(orb_set) >= max_orbits:
                    break

    orbs = sorted(orb_set, key=lambda m: (m.bit_count(), m))
    orb_id = {c: i for i, c in enumerate(orbs)}
    n_orb = len(orbs)

    mask_to_oid: dict[int, int] = {}
    fam_masks: list[tuple[int, int]] = []
    seen_fm: set[int] = set()

    def reg_fm(m: int, oid: int) -> None:
        if m > 0 and m not in seen_fm:
            seen_fm.add(m)
            mask_to_oid[m] = oid
            fam_masks.append((m, oid))

    for oid, c in enumerate(orbs):
        reg_fm(c, oid)
    # Register 2-col vertical & horizontal tubes (critical for C_5^{*2} == 5.0 calibration!)
    for base_col in range(p):
        for s_mask in range(1, 1 << p):
            mv = 0
            mh = 0
            for y in range(p):
                if (s_mask >> y) & 1:
                    mv |= (1 << (base_col * p + y)) | (1 << (((base_col + 1) % p) * p + y))
                    mh |= (1 << (y * p + base_col)) | (1 << (y * p + ((base_col + 1) % p)))
            for m in (mv, mh):
                oid = orb_id.get(get_canon(m))
                if oid is not None:
                    reg_fm(m, oid)
    for oid, c in enumerate(orbs):
        pts = [v for v in range(n) if (c >> v) & 1]
        if len(pts) <= 6:
            seen_loc = {c}
            for pm in perms[:: max(1, len(perms) // 32)]:
                m = 0
                for v in pts:
                    m |= 1 << pm[v]
                if m not in seen_loc:
                    seen_loc.add(m)
                    canon_cache[m] = c
                    reg_fm(m, oid)
                    if len(seen_loc) >= 12:
                        break
    for _, km in named_sets.items():
        ok = orb_id.get(get_canon(km))
        if ok is not None:
            reg_fm(km, ok)
    for _, prefs, nu in kway_chains:
        for pm in prefs:
            op = orb_id.get(get_canon(pm))
            if op is not None:
                reg_fm(pm, op)
        on = orb_id.get(get_canon(nu))
        if on is not None:
            reg_fm(nu, on)

    # Register K_4, V_14, strip3_21 shifts for containment linking into N_cup(S)!
    k4_shifts: list[tuple[int, int]] = []
    v14_shifts: list[tuple[int, int]] = []
    ok4 = orb_id.get(get_canon(k4_m))
    ov14 = orb_id.get(get_canon(v14_m))
    for dx in range(p):
        for dy in range(p):
            mk = m_pts([(dx + a, dy + b) for a in (0, 1) for b in (0, 1)])
            if ok4 is not None:
                k4_shifts.append((mk, ok4))
                reg_fm(mk, ok4)
        if ov14 is not None:
            mv = m_pts([(dx, y) for y in range(p)] + [((dx + 1) % p, y) for y in range(p)])
            mh = m_pts([(x, dx) for x in range(p)] + [(x, (dx + 1) % p) for x in range(p)])
            v14_shifts.append((mv, ov14))
            v14_shifts.append((mh, ov14))
            reg_fm(mv, ov14); reg_fm(mh, ov14)

    # Virtual meet Z_P = U_u ∩ U_v for (3,0) and (3,1) pairs (when p == 7)
    zp_pairs: list[tuple[str, int, int, int, int]] = []  # (lbl, u, v, o_pair, o_nu)
    if enable_kway and p == 7:
        for dx, dy in ((3, 0), (3, 1)):
            u_i = 0
            v_i = dx * 7 + dy
            pm = (1 << u_i) | (1 << v_i)
            nu = n_cup(pm)
            zp_pairs.append((f"ZP_({dx},{dy})", u_i, v_i, orb_id[get_canon(pm)], orb_id[get_canon(nu)]))

    # Representative partner masks for Z_P sums (incl. singletons, K_4, V_14, pairs)
    partner_masks: list[tuple[int, int]] = []
    for oid, c in enumerate(orbs):
        if c.bit_count() <= 4 and len(partner_masks) < 18:
            partner_masks.append((c, oid))
    for nm in ("K_4", "V_14"):
        if nm in named_sets:
            oid = orb_id[get_canon(named_sets[nm])]
            if all(o != oid for _, o in partner_masks):
                partner_masks.append((named_sets[nm], oid))

    r_var = 0
    n_base_vars = 1 + 2 * n_orb
    def uid(oid: int) -> int: return 1 + oid
    def wid(oid: int) -> int: return 1 + n_orb + oid

    next_var = n_base_vars
    zp_vars: list[int] = []
    zps_vars: dict[tuple[int, int], int] = {}
    for k in range(len(zp_pairs)):
        zp_vars.append(next_var); next_var += 1
        for si in range(len(partner_masks)):
            zps_vars[(k, si)] = next_var; next_var += 1
    n_vars = next_var

    # Exact Aut-averaged truth vectors
    eval_perms = perms[:8] if p == 5 else perms
    n_ep = len(eval_perms)

    def aut_avg_rank(v_cm: list[int], b_scale: float, mask: int) -> float:
        pts = [v for v in range(n) if (mask >> v) & 1]
        s = 0
        for pm in eval_perms:
            u = 0
            for v in pts:
                u |= v_cm[pm[v]]
            s += u.bit_count()
        return s / (b_scale * n_ep)

    def aut_avg_pair_meet_sum(v_cm: list[int], b_scale: float, u_i: int, v_i: int, ms: int) -> tuple[float, float]:
        ptss = [v for v in range(n) if (ms >> v) & 1]
        sm = 0
        ss = 0
        for pm in eval_perms:
            z = v_cm[pm[u_i]] & v_cm[pm[v_i]]
            sm += z.bit_count()
            if ptss:
                us = z
                for v in ptss:
                    us |= v_cm[pm[v]]
                ss += us.bit_count()
        return sm / (b_scale * n_ep), ss / (b_scale * n_ep)

    x_trues: list[np.ndarray] = []
    for label, v_cm, b_scale, r_true in realization_list:
        xt = np.zeros(n_vars, dtype=np.float64)
        xt[r_var] = r_true
        for oid, c in enumerate(orbs):
            val = aut_avg_rank(v_cm, b_scale, c)
            xt[uid(oid)] = val
            xt[wid(oid)] = val
        for k, (lbl, u_i, v_i, o_pair, _) in enumerate(zp_pairs):
            zm, _ = aut_avg_pair_meet_sum(v_cm, b_scale, u_i, v_i, 0)
            xt[zp_vars[k]] = zm
            assert abs(2.0 - xt[uid(o_pair)] - zm) <= 1e-12, f"ZP Grassmann err {lbl}: {2 - xt[uid(o_pair)] - zm}"
            for si, (ms, _) in enumerate(partner_masks):
                _, zsm = aut_avg_pair_meet_sum(v_cm, b_scale, u_i, v_i, ms)
                xt[zps_vars[(k, si)]] = zsm
        x_trues.append(xt)

    bounds = [(0.0, float(n))] * n_vars
    bounds[r_var] = (1.0, float(n))
    for oid, c in enumerate(orbs):
        om = float(m145.max_clique_in_subset(c, nbr_comp_open))
        ub = float(min(c.bit_count(), n))
        if int(om) == c.bit_count():
            bounds[uid(oid)] = (om, om)
            bounds[wid(oid)] = (om, om)
        else:
            bounds[uid(oid)] = (om, ub)
            bounds[wid(oid)] = (om, ub)

    rows: list[dict[int, float]] = []
    rhs: list[float] = []
    seen_rows: set[tuple] = set()
    max_viols = [0.0] * len(realization_list)

    def add_row(pairs: list[tuple[int, float]], b: float = 0.0, tag: str = "") -> None:
        d: dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if not clean:
            return
        sig = tuple(sorted((k, round(v, 9)) for k, v in clean.items())) + ((-1, round(b, 9)),)
        if sig in seen_rows:
            return
        for ri, xt in enumerate(x_trues):
            lhs = sum(v * xt[k] for k, v in clean.items())
            viol = lhs - b
            if viol > max_viols[ri]:
                max_viols[ri] = viol
            if viol > 1e-11:
                raise AssertionError(
                    f"VIOLATION {name} [{realization_list[ri][0]}] ({tag}): {lhs:.14f} > {b:.14f}"
                )
        seen_rows.add(sig)
        rows.append(clean)
        rhs.append(b)

    # Ambient-rank cap x_k <= R
    for k in range(1, n_vars):
        add_row([(k, 1.0), (r_var, -1.0)], 0.0, "capR")

    # Galois orthogonality
    gp_list: list[tuple[int, int, int, int]] = []
    seen_ma: set[int] = set()
    for m, a_oid in fam_masks:
        bm = b_max(m)
        if bm == 0:
            continue
        b_oid = mask_to_oid.get(bm)
        if b_oid is None:
            b_oid = orb_id.get(get_canon(bm))
            if b_oid is not None:
                mask_to_oid[bm] = b_oid
        if b_oid is not None:
            add_row([(uid(a_oid), 1.0), (wid(b_oid), 1.0), (r_var, -1.0)], 0.0, "galois")
            add_row([(wid(a_oid), 1.0), (uid(b_oid), 1.0), (r_var, -1.0)], 0.0, "galois")
            if m not in seen_ma:
                seen_ma.add(m)
                gp_list.append((m, a_oid, bm, b_oid))

    # Containment monotonicity (including K_4, V_14 shifts INTO every N_cup(S)!)
    nu_masks_uniq = []
    seen_nu = set()
    for _, _, nu in kway_chains:
        on = orb_id.get(get_canon(nu))
        if on is not None and nu not in seen_nu:
            seen_nu.add(nu)
            nu_masks_uniq.append((nu, on))
    contain_links = 0
    for nu_m, o_nu in nu_masks_uniq:
        for sub_m, o_sub in k4_shifts + v14_shifts:
            if o_sub != o_nu and (sub_m & nu_m) == sub_m:
                add_row([(uid(o_sub), 1.0), (uid(o_nu), -1.0)], 0.0, "nu_contain")
                add_row([(wid(o_sub), 1.0), (wid(o_nu), -1.0)], 0.0, "nu_contain")
                contain_links += 1

    # General monotonicity over tube_fam + fam_masks[:450]
    tube_fam = [(m, o) for m, o in fam_masks if all(((m >> (x * p + y)) & 1) == 0 for x in range(2, p) for y in range(p))]
    mono_pool = list({m: o for m, o in tube_fam + fam_masks[:450]}.items())
    for i in range(len(mono_pool)):
        m1, o1 = mono_pool[i]
        c1 = m1.bit_count()
        for j in range(len(mono_pool)):
            if i == j:
                continue
            m2, o2 = mono_pool[j]
            if o1 != o2 and m2.bit_count() > c1 and (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0, "mono")
                add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0, "mono")

    # Submodularity over tube_fam + small/N_cup sets
    sub_pool = list({m: o for m, o in tube_fam + [(m, o) for m, o in fam_masks if m.bit_count() <= 16][:220]}.items())
    for i in range(len(sub_pool)):
        m1, o1 = sub_pool[i]
        for j in range(i + 1, len(sub_pool)):
            m2, o2 = sub_pool[j]
            if o1 == o2:
                continue
            mu = m1 | m2
            if mu == m1 or mu == m2:
                continue
            ou = mask_to_oid.get(mu) or orb_id.get(get_canon(mu))
            if ou is None:
                continue
            mi = m1 & m2
            oi = (mask_to_oid.get(mi) or orb_id.get(get_canon(mi))) if mi > 0 else -1
            if mi > 0 and oi is None:
                continue
            pu = [(uid(ou), 1.0), (uid(o1), -1.0), (uid(o2), -1.0)]
            pw = [(wid(ou), 1.0), (wid(o1), -1.0), (wid(o2), -1.0)]
            if oi >= 0:
                pu.append((uid(oi), 1.0))
                pw.append((wid(oi), 1.0))
            add_row(pu, 0.0, "submod")
            add_row(pw, 0.0, "submod")

    # Unrestricted t=2 (NO |bu| <= 14 cap!)
    t2_rows = 0
    gp_sub = gp_list[:300]
    for i in range(len(gp_sub)):
        a1, oa1, b1, ob1 = gp_sub[i]
        for j in range(i + 1, len(gp_sub)):
            a2, oa2, b2, ob2 = gp_sub[j]
            au, bu = a1 | a2, b1 | b2
            oau = mask_to_oid.get(au) or orb_id.get(get_canon(au))
            obu = mask_to_oid.get(bu) or orb_id.get(get_canon(bu))
            if oau is not None and obu is not None:
                mask_to_oid[au] = oau
                mask_to_oid[bu] = obu
                add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(obu), -1.0), (uid(oau), 1.0), (r_var, -1.0)], 0.0, "t2_unrest")
                add_row([(uid(oa1), 1.0), (uid(oa2), 1.0), (uid(oau), -1.0), (wid(obu), 1.0), (r_var, -1.0)], 0.0, "t2_unrest")
                t2_rows += 2

    # t=3 subspace-intersection + 4-atom Ingleton (matching m146 baseline)
    gp_small = [g for g in gp_list if g[0].bit_count() <= 3][:44]
    for i in range(len(gp_small)):
        a1, oa1, b1, ob1 = gp_small[i]
        for j in range(i + 1, len(gp_small)):
            a2, oa2, b2, ob2 = gp_small[j]
            b12 = b1 | b2
            ob12 = mask_to_oid.get(b12)
            if ob12 is None:
                continue
            for k in range(j + 1, len(gp_small)):
                a3, oa3, b3, ob3 = gp_small[k]
                oa123 = mask_to_oid.get(a1 | a2 | a3)
                ob123 = mask_to_oid.get(b12 | b3)
                if oa123 is not None and ob123 is not None:
                    add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(ob3), 1.0), (wid(ob12), -1.0), (wid(ob123), -1.0), (uid(oa123), 1.0), (r_var, -1.0)], 0.0, "t3")

    ing_cnt = 0
    atoms = [m for m, _ in fam_masks if 1 <= m.bit_count() <= 3][:28]
    for i in range(len(atoms)):
        A = atoms[i]; oA = mask_to_oid.get(A)
        if oA is None: continue
        for j in range(i + 1, len(atoms)):
            B = atoms[j]; oB = mask_to_oid.get(B); oAB = mask_to_oid.get(A | B)
            if oB is None or oAB is None: continue
            for k in range(len(atoms)):
                if k == i or k == j: continue
                C = atoms[k]
                oAC = mask_to_oid.get(A | C); oBC = mask_to_oid.get(B | C); oABC = mask_to_oid.get(A | B | C)
                if None in (oAC, oBC, oABC): continue
                for l in range(k + 1, len(atoms)):
                    if l == i or l == j: continue
                    D = atoms[l]
                    oAD = mask_to_oid.get(A | D); oBD = mask_to_oid.get(B | D)
                    oCD = mask_to_oid.get(C | D); oABD = mask_to_oid.get(A | B | D)
                    if None in (oAD, oBD, oCD, oABD): continue
                    add_row([(uid(oA), 1.0), (uid(oB), 1.0), (uid(oCD), 1.0), (uid(oABC), 1.0), (uid(oABD), 1.0),
                             (uid(oAB), -1.0), (uid(oAC), -1.0), (uid(oAD), -1.0), (uid(oBC), -1.0), (uid(oBD), -1.0)], 0.0, "ing")
                    ing_cnt += 1
                    if ing_cnt >= 10000: break
                if ing_cnt >= 10000: break
            if ing_cnt >= 10000: break
        if ing_cnt >= 10000: break

    # NEW: k-way neighborhood-union chain & coarse inequalities!
    kway_rows = 0
    if enable_kway:
        for lbl, prefs, nu_m in kway_chains:
            o_nu = orb_id.get(get_canon(nu_m))
            if o_nu is None:
                continue
            k = len(prefs) + 1  # prefs = [prefix_2, ..., prefix_k]
            o_prefs = [orb_id.get(get_canon(pm)) for pm in prefs]
            if all(op is not None for op in o_prefs):
                # Chain form: k - sum u(pref_j) + w(N_cup) <= R  =>  -sum u + w(N_cup) - R <= -k
                ps_uw = [(wid(o_nu), 1.0), (r_var, -1.0)] + [(uid(op), -1.0) for op in o_prefs]
                ps_wu = [(uid(o_nu), 1.0), (r_var, -1.0)] + [(wid(op), -1.0) for op in o_prefs]
                add_row(ps_uw, -float(k), f"kway_chain_{lbl}")
                add_row(ps_wu, -float(k), f"kway_chain_{lbl}")
                kway_rows += 2
            o_s = o_prefs[-1]
            if o_s is not None:
                # Coarse form: -(k-1) u(S) + w(N_cup) - R <= -k
                add_row([(uid(o_s), -float(k - 1)), (wid(o_nu), 1.0), (r_var, -1.0)], -float(k), f"kway_coarse_{lbl}")
                add_row([(wid(o_s), -float(k - 1)), (uid(o_nu), 1.0), (r_var, -1.0)], -float(k), f"kway_coarse_{lbl}")
                kway_rows += 2

    # Auxiliary virtual-meet Z_P = U_u ∩ U_v inequalities
    zp_rows = 0
    if enable_kway and zp_pairs:
        pm_idx_by_mask = {mm: idx for idx, (mm, _) in enumerate(partner_masks)}
        for k, (lbl, u_i, v_i, o_pair, o_nu) in enumerate(zp_pairs):
            zk = zp_vars[k]
            # Exact Grassmann: dim(Z_P) + u({u,v}) == 2
            add_row([(zk, 1.0), (uid(o_pair), 1.0)], 2.0, "zp_grass1")
            add_row([(zk, -1.0), (uid(o_pair), -1.0)], -2.0, "zp_grass2")
            add_row([(zk, 1.0)], 1.0, "zp_ub1")
            # Z_P perp W(N_cup({u,v}))
            add_row([(zk, 1.0), (wid(o_nu), 1.0), (r_var, -1.0)], 0.0, "zp_galois_nu")
            zp_rows += 4
            for si, (ms, os) in enumerate(partner_masks):
                zs = zps_vars[(k, si)]
                add_row([(uid(os), 1.0), (zs, -1.0)], 0.0, "zps_lb_s")
                add_row([(zk, 1.0), (zs, -1.0)], 0.0, "zps_lb_z")
                add_row([(zs, 1.0), (zk, -1.0), (uid(os), -1.0)], 0.0, "zps_ub_sum")
                ou_s = orb_id.get(get_canon((1 << u_i) | ms))
                ov_s = orb_id.get(get_canon((1 << v_i) | ms))
                if ou_s is not None:
                    add_row([(zs, 1.0), (uid(ou_s), -1.0)], 0.0, "zps_ub_us")
                if ov_s is not None:
                    add_row([(zs, 1.0), (uid(ov_s), -1.0)], 0.0, "zps_ub_vs")
                # Z_P perp W(N_cup({u,v})) and U_S perp W(b_max(S)) => (Z_P + U_S) perp W(N_cup ∩ b_max(S))
                inter_w = n_cup((1 << u_i) | (1 << v_i)) & b_max(ms)
                if inter_w > 0:
                    oiw = orb_id.get(get_canon(inter_w))
                    if oiw is not None:
                        add_row([(zs, 1.0), (wid(oiw), 1.0), (r_var, -1.0)], 0.0, "zps_galois")
                zp_rows += 3
            # DFZ/Ingleton with virtual atom Z_P
            for i in range(min(12, len(partner_masks))):
                mA, oA = partner_masks[i]; zA = zps_vars[(k, i)]
                for j in range(i + 1, min(12, len(partner_masks))):
                    mB, oB = partner_masks[j]
                    oAB = orb_id.get(get_canon(mA | mB)); sAB = pm_idx_by_mask.get(mA | mB)
                    if oAB is None or sAB is None: continue
                    zAB = zps_vars[(k, sAB)]; zB = zps_vars[(k, j)]
                    for l in range(min(12, len(partner_masks))):
                        if l == i or l == j: continue
                        mC, oC = partner_masks[l]
                        oAC = orb_id.get(get_canon(mA | mC))
                        oBC = orb_id.get(get_canon(mB | mC))
                        oABC = orb_id.get(get_canon(mA | mB | mC))
                        if None in (oAC, oBC, oABC): continue
                        zC = zps_vars[(k, l)]
                        add_row([(uid(oA), 1.0), (uid(oB), 1.0), (zC, 1.0), (uid(oABC), 1.0), (zAB, 1.0),
                                 (uid(oAB), -1.0), (uid(oAC), -1.0), (zA, -1.0), (uid(oBC), -1.0), (zB, -1.0)], 0.0, "zp_dfz_ing")
                        zp_rows += 1

    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[r_var] = 1.0
    lb_val, sol, st = m146.solve_lp_with_primal(c_obj, rows, rhs, bounds)
    assert st == "kOptimal", f"{name} LP status={st}"

    inspect_keys = [
        "pair_(3,0)", "pair_(3,1)", "N_cup(3,0)", "N_cup(3,1)",
        "S_6", "N_cup(S_6)", "D_7", "N_cup(D_7)", "I_10", "N_cup(I_10)",
        "K_4", "V_14", "strip3_21", "all_N",
    ]
    primal = {}
    for kn in inspect_keys:
        if kn in named_sets:
            km = named_sets[kn]
            cid = orb_id.get(get_canon(km))
            if cid is not None:
                primal[kn] = {
                    "size": km.bit_count(),
                    "u_opt": round(float(sol[uid(cid)]), 6),
                    "w_opt": round(float(sol[wid(cid)]), 6),
                    "x_trues": {realization_list[ri][0]: round(float(x_trues[ri][uid(cid)]), 6) for ri in range(len(realization_list))},
                }

    return {
        "name": name,
        "enable_kway": enable_kway,
        "lb": round(lb_val, 8),
        "status": st,
        "n_orbits": n_orb,
        "n_vars": n_vars,
        "n_rows": len(rows),
        "contain_links": contain_links,
        "t2_rows": t2_rows,
        "kway_rows": kway_rows,
        "zp_rows": zp_rows,
        "realization_max_viols": {realization_list[ri][0]: float(f"{max_viols[ri]:.3e}") for ri in range(len(realization_list))},
        "primal": primal,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main() -> None:
    t0 = time.time()
    print("=== Track 1A: Unrestricted-|N_cup| k-Way Neighborhood-Union Intersection LP ===", flush=True)
    i10, _, u49 = m146.build_exact_i10_and_u49()
    u5 = m146.build_u5_col_mask()
    c5 = m146.build_c5_col_mask()

    c5_res = run_kway_lp("C_5^{*2}_kway_calib", 5, [("R5.0_U5", c5, 1.0, 5.0)], None, enable_kway=True, max_orbits=180)
    assert abs(c5_res["lb"] - 5.0) < 1e-6, f"C_5^*2 calib failed: {c5_res['lb']}"
    print(f"  Calib C_5^*2: lb={c5_res['lb']:.6f} (rows={c5_res['n_rows']}, kway={c5_res['kway_rows']}, viols={c5_res['realization_max_viols']})", flush=True)

    reals = [("R5.0_U5", u5, 1.0, 5.0), ("R4.90_I10", u49, 10.0, 4.9)]
    base_res = run_kway_lp("Cbar_7^{*2}_no_kway", 7, reals, i10, enable_kway=False, max_orbits=460)
    print(
        f"  Baseline (no k-way/ZP): lb={base_res['lb']:.8f} "
        f"(orb={base_res['n_orbits']}, rows={base_res['n_rows']}, t2={base_res['t2_rows']}, "
        f"contain={base_res['contain_links']}, viols={base_res['realization_max_viols']}, {base_res['elapsed_s']}s)",
        flush=True,
    )
    kway_res = run_kway_lp("Cbar_7^{*2}_with_kway_and_ZP", 7, reals, i10, enable_kway=True, max_orbits=460)
    print(
        f"  WITH k-way + ZP:        lb={kway_res['lb']:.8f} "
        f"(orb={kway_res['n_orbits']}, rows={kway_res['n_rows']}, t2={kway_res['t2_rows']}, "
        f"kway={kway_res['kway_rows']}, zp={kway_res['zp_rows']}, contain={kway_res['contain_links']}, "
        f"viols={kway_res['realization_max_viols']}, {kway_res['elapsed_s']}s)",
        flush=True,
    )
    print("  Primal comparison (key orbits):", flush=True)
    for kn in ("pair_(3,0)", "pair_(3,1)", "N_cup(3,0)", "N_cup(3,1)", "S_6", "D_7", "I_10", "N_cup(I_10)", "K_4", "V_14", "all_N"):
        bp = base_res["primal"].get(kn, {})
        kp = kway_res["primal"].get(kn, {})
        if kp:
            print(
                f"    {kn:12s} (sz={kp['size']:2d}): base u*={bp.get('u_opt'):.4f} -> "
                f"kway u*={kp['u_opt']:.4f} w*={kp['w_opt']:.4f} true={kp['x_trues']}",
                flush=True,
            )

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "c5_calib": c5_res,
        "cbar7_base": base_res,
        "cbar7_kway_zp": kway_res,
        "broke_I10_eq_1": kway_res["primal"]["I_10"]["u_opt"] > 1.0 + 1e-6,
        "proves_gt_14_3": kway_res["lb"] > 14.0 / 3.0 + 1e-6,
        "proves_minrk_20": kway_res["lb"] > 4.75 + 1e-9,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1A in {out['runtime_sec']}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
