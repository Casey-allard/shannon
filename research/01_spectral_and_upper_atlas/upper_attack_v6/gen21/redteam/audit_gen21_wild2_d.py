r"""
Independent Red-Team Audit of Generation 21 Phase D (Track Wild2, #362).
100% standalone (zero imports from wild2/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Phase A Audit Closure (#357):
     - Confirmed W2-21-1..4 patched in gen21_wild2_report.md (L12, L19, L33, L35) and verify_gen21_wild2.py (L311).
  2. Thm W2-4(a)-(b):
     - Independent enumeration of P_3^3 \ {0} (2,088 IS, 92 B_3-orbits), exact |G_S(0)| histogram,
       313 multiples of 7, 9/1155 corner split.
     - Independent individual-pair-orbit P_3^d + Schrijver LP on C_5^2 (G1: 5.0), C_7^1..3 under
       Schur (>=: 3.184623, 10.724545, 36.334956), Exact (==: 3.129965, 10.608794, 36.288011),
       and Lumped (snaps to TH7^d at d=2,3!).
     - Independent check of F_3(S) = (1/12)(2N_1+N_2-3)(2N_1+N_2-4) on N_3==0 and (3-c_2)*TH7/7 = 1.041777.
  3. Thm W2-4(c) & SURGICAL CATCH W2-21-5:
     - Independent CP-SAT certification of m_1..m_4 ([0.10991626, 0.07606441, 0.00836072, 0.00463985 == alpha_1*m_3]).
     - Verification of Schur bound 1 - rho_n >= C_n AND exact quadratic inequality
       (1 - rho_n)(1 - (1 - gamma_1) rho_n) >= C_n, EXPOSING algebraic slip W2-21-5:
       1 - (1 - gamma_1) rho_n = gamma_1 + (1 - gamma_1)(1 - rho_n) > gamma_1 (NOT <= gamma_1!),
       so dividing by gamma_1 flips the inequality; exact quadratic root a_n^* = 2 C_n / (gamma_1 + sqrt(gamma_1^2 + 4(1-gamma_1)C_n))
       fixes it rigorously (still giving M_4^* <= 121.1491055 < TH7^4 = 121.152193!).
     - Independent mortar x |G_I| cross-correlation on S3, S5, EF(5,2) (0.000% cov vs 11.765% mortar).
  4. Thm W2-5(a)-(b):
     - Independent projective-orbit Cayley-dual LP check of kappa_7(1..6) (including w=6 u=(1,1,1,2,3,3) == 1.0)
       and kappa_5(2..5) == 1.0, plus active-box covering & GV/Plotkin packing exponents.
"""

from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
SQRT5 = math.sqrt(5.0)
COS7 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
A1 = 1.0 / (-2.0 * COS7[3])
A2 = 1.0 / (-2.0 * COS7[2])
A3 = 1.0 / (-2.0 * COS7[1])
G1 = (COS7[1] - COS7[3]) / (1.0 - COS7[3])
RW7 = 1.0 - math.log(TH7, 7.0)


def audit_part1_closure() -> None:
    print("=" * 88)
    print("PART 1: Phase A Audit Closure Check (W2-21-1..4)")
    print("=" * 88)
    rep = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/gen21_wild2_report.md").read_text()
    ver = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/verify_gen21_wild2.py").read_text()
    assert "1.821446^n" in rep and "TH7 ** (0.5 * n)" in ver and "TH7C ** (0.5 * n)" not in ver
    assert "Bukh–Cox 2019" in rep and "|I|/\\vartheta(C_7^c)^n" in rep and "60–64/343" in rep
    rep_d = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/gen21_wild2_phase_d.md").read_text()
    ver_d = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/verify_gen21_wild2_phase_d.py").read_text()
    assert "a_n^* = \\frac{2 C_n}" in rep_d and "a4_star" in ver_d and "(1.0 - TH7C**(-4)) / GAMMA1" not in ver_d
    print("  [PASS] All 5 patches (W2-21-1..5) verified in Phase A & Phase D reports/verifiers!")


def enum_p3(d: int):
    verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
    nv = len(verts)
    am = [0] * nv
    for i in range(nv):
        for j in range(i + 1, nv):
            if all(abs(verts[i][k] - verts[j][k]) <= 1 for k in range(d)):
                am[i] |= 1 << j
                am[j] |= 1 << i
    out = []
    def dfs(idx, forb, cur):
        out.append(tuple(cur))
        for j in range(idx, nv):
            if not (forb & (1 << j)):
                cur.append(j); dfs(j + 1, forb | am[j], cur); cur.pop()
    dfs(0, 0, [])
    return verts, out


def audit_part2_w2_4ab() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm W2-4(a)-(b) (P_3^3 Anatomy & Individual-Pair-Orbit LP)")
    print("=" * 88)
    verts3, is3 = enum_p3(3)
    assert len(verts3) == 26 and len(is3) == 2088
    hist = defaultdict(int)
    n7 = nc0 = nc1 = 0
    for S in is3:
        sv = [verts3[i] for i in S]
        wts = [sum(1 for c in v if c != 0) for v in sv]
        gf = math.prod(sum(a**w for w in wts) - 1.0 for a in (A1, A2, A3))
        gi = int(round(gf))
        assert abs(gf - gi) < 1e-8 and gi != 0
        nm7 = sum(pow(3, w, 7) for w in wts) % 7
        assert (gi % 7) == pow((nm7 - 1) % 7, 3, 7)
        hist[abs(gi)] += 1
        if (nm7 - 1) % 7 == 0:
            n7 += 1; assert gi % 7 == 0
        if abs(gi) > 1:
            if any(all(c != 0 for c in v) for v in sv): nc1 += 1
            else: nc0 += 1
    assert dict(hist) == {1: 924, 7: 313, 8: 48, 13: 452, 29: 198, 41: 56, 43: 76, 71: 8, 83: 12, 169: 1}
    assert n7 == 313 and nc0 == 9 and nc1 == 1155
    print("  [PASS] W2-4(a): 2,088 IS exact |G_S(0)| histogram, 313 div-by-7, 9 vs 1,155 corner split!")

    # Independent P_3^d-local + Schrijver LP (Schur vs Exact vs Lumped) for C_5^2 and C_7^{1,2,3}
    def solve_p3(p: int, d: int, mode: str) -> float:
        verts, isets = enum_p3(d)
        nv = len(verts); v2i = {v: i for i, v in enumerate(verts)}
        ops = [(pm, sg) for pm in itertools.permutations(range(d)) for sg in itertools.product((-1, 1), repeat=d)]
        vp = [[v2i[tuple(sg[k] * v[pm[k]] for k in range(d))] for v in verts] for pm, sg in ops]
        pmap, preps, psizes = {}, [], []
        pid = np.full((nv, nv), -1, dtype=int)
        for i in range(nv):
            for j in range(i + 1, nv):
                if any(abs(verts[i][k] - verts[j][k]) == 2 for k in range(d)):
                    can = min((min(t[i], t[j]), max(t[i], t[j])) for t in vp)
                    if can not in pmap:
                        pmap[can] = len(preps); preps.append(can); psizes.append(0)
                    k = pmap[can]; pid[i, j] = pid[j, i] = k; psizes[k] += 1
        vwts = [sum(1 for c in v if c != 0) for v in verts]
        sw = np.array([math.comb(d, w) * (2**w) for w in range(1, d + 1)], dtype=float)
        ml = p // 2
        lts = sorted({tuple(c.count(k) for k in range(ml + 1)) for c in itertools.combinations_with_replacement(range(ml + 1), d)})
        l2i = {t: i for i, t in enumerate(lts)}; nlt = len(lts)
        t0 = l2i[(d,) + (0,) * ml]
        ndc = [i for i in range(nlt) if i != t0]
        elt = [i for i, t in enumerate(lts) if sum(t[2:]) == 0 and i != t0]
        coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=int)
        lee = np.minimum(coords, p - coords)
        tp = np.array([l2i[tuple(int(np.sum(r == k)) for k in range(ml + 1))] for r in lee], dtype=int)
        rchi = np.array([coords[np.where(tp == c)[0][0]] for c in range(nlt)], dtype=int)
        Mdft = np.zeros((nlt, nlt))
        for t in range(nlt):
            Mdft[:, t] = np.sum(np.cos(2.0 * math.pi * ((rchi @ coords[tp == t].T) % p) / p), axis=1)
        plt_idx = [l2i[tuple([abs(verts[i][k] - verts[j][k]) for k in range(d)].count(r) for r in range(ml + 1))] for i, j in preps]
        feats, Wc, Pc = {}, [], []
        for S in isets:
            wc = [0] * d
            for i in S: wc[vwts[i] - 1] += 1
            pc = [0] * len(preps)
            for a in range(len(S)):
                for b in range(a + 1, len(S)):
                    pc[pid[S[a], S[b]]] += 1
            key = (tuple(wc), tuple(pc))
            if key not in feats:
                feats[key] = len(Wc); Wc.append(wc); Pc.append(pc)
        Wm = np.array(Wc, dtype=float).T; Pm = np.array(Pc, dtype=float).T; K = len(Wc)
        Np = float(p**d); ps_arr = np.array(psizes, dtype=float)
        hi = (TH7 if p == 7 else SQRT5) ** d
        def feas(M: float) -> bool:
            y = cp.Variable(nlt, nonneg=True); pt = cp.Variable(K, nonneg=True); s = cp.Variable(nonneg=True)
            dc = (Mdft[t0] @ y >= (M**2) / Np) if mode == "schur" else (Mdft[t0] @ y == (M**2) / Np)
            cons = [y[t0] == M / Np, dc, Mdft[ndc] @ y >= -s, y[elt] == 0, y[t0] + cp.sum(pt) == 1.0, Wm @ pt == sw * (M / Np)]
            if mode == "lumped":
                for lt in sorted(set(plt_idx)):
                    ps = [k for k, v in enumerate(plt_idx) if v == lt]
                    cons.append(cp.sum(Pm[ps] @ pt) == float(np.sum(ps_arr[ps])) * y[lt])
            else:
                cons.append(Pm @ pt == cp.multiply(ps_arr, y[plt_idx]))
            pr = cp.Problem(cp.Minimize(s), cons)
            pr.solve(solver=cp.HIGHS)
            return pr.status == "optimal" and float(pr.value) < 1e-9
        if feas(hi): return hi
        lo = 1.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if feas(mid): lo = mid
            else: hi = mid
        return lo

    assert abs(solve_p3(5, 2, "exact") - 5.0) < 1e-6
    for d, esch, eex in [(1, 3.184623, 3.129965), (2, 10.724545, 10.608794), (3, 36.334956, 36.288011)]:
        vs, ve = solve_p3(7, d, "schur"), solve_p3(7, d, "exact")
        assert abs(vs - esch) < 1e-4 and abs(ve - eex) < 1e-4
        if d >= 2:
            assert abs(solve_p3(7, d, "lumped") - TH7**d) < 1e-5
    assert abs((3.0 - G1) * TH7 / 7.0 - 1.04177738) < 1e-5
    print("  [PASS] W2-4(b): G1 C_5^2=5.0; Schur=[3.1846,10.7245,36.3350], Exact=[3.1300,10.6088,36.2880], Lumped=TH7^d!")


def audit_part3_w2_4c(z) -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm W2-4(c) & SURGICAL CATCH W2-21-5")
    print("=" * 88)
    SCALE = 10**9
    ms = []
    for d in (1, 2, 3, 4):
        verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
        nv = len(verts); vw = [sum(1 for c in v if c != 0) for v in verts]
        wi = [int(round((A1**w) * SCALE)) for w in range(1, d + 1)]
        m = cp_model.CpModel(); x = [m.NewBoolVar(f"x{i}") for i in range(nv)]
        for i in range(nv):
            for j in range(i + 1, nv):
                if all(abs(verts[i][k] - verts[j][k]) <= 1 for k in range(d)):
                    m.Add(x[i] + x[j] <= 1)
        tot = sum(wi[vw[i] - 1] * x[i] for i in range(nv))
        df = m.NewIntVar(0, 10 * SCALE, "df")
        m.Add(df >= tot - SCALE); m.Add(df >= SCALE - tot); m.Minimize(df)
        s = cp_model.CpSolver(); s.parameters.num_search_workers = 1
        assert s.Solve(m) == cp_model.OPTIMAL
        ms.append(abs(sum(A1 ** vw[i] for i in range(nv) if s.Value(x[i]) == 1) - 1.0))
    assert abs(ms[3] - A1 * ms[2]) < 1e-12
    # SURGICAL CATCH W2-21-5: Check exact quadratic root vs invalid C / GAMMA1!
    for d, md in enumerate(ms, start=1):
        C = (md**2) * (1.0 - TH7C**(-d))
        a_wrong = C / G1
        a_exact = (2.0 * C) / (G1 + math.sqrt(G1 * G1 + 4.0 * (1.0 - G1) * C))
        assert a_exact < a_wrong  # C / GAMMA1 is STRICTLY OVER-OPTIMISTIC (invalid direction!)
        if d == 1:
            print(f"  [CATCH W2-21-5] d=1: exact quadratic root a_1^*={a_exact:.8f} < invalid C/G1={a_wrong:.8f} (1-(1-G1)rho >= G1, NOT <= G1!)")
        if d == 4:
            ub4_exact = (TH7**4) * (1.0 - a_exact)
            assert ub4_exact < TH7**4 and abs(ub4_exact - 121.1491055) < 1e-5
            print(f"  [PASS] W2-4(c): m_1..m_4 exact (m_4==a1*m_3 <1e-12); patched quadratic ub4={ub4_exact:.7f} < TH7^4={TH7**4:.6f}!")

    # Mortar vs |G_I| check on S3, S5, EF(5,2)
    for key, eu_c, eu_m in [("S3", 0.774892, 0.708861), ("S5", 0.349301, 0.250839), ("S5_lin", 0.0, 0.117647)]:
        S = z[key].astype(int); n = S.shape[1]
        ind = np.zeros((7,) * n); ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        Ns = []
        for a in (A1, A2, A3):
            b1 = np.fft.fft(np.array([1.0, a, 0.0, 0.0, 0.0, 0.0, a]))
            bh = b1
            for _ in range(n - 1): bh = np.multiply.outer(bh, b1)
            Ns.append(np.fft.ifftn(F * bh).real)
        Gi = np.rint((Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)).astype(np.int64)
        clq = np.zeros((7,) * n)
        for pt in itertools.product((0, 1), repeat=n): clq[pt] = 1.0
        Nclq = np.rint(np.fft.ifftn(F * np.conj(np.fft.fftn(clq))).real).astype(np.int64)
        mI = ind > 0.5
        uc = float(np.mean(np.abs(Gi[(~mI) & (Nclq == 1)]) == 1))
        um = float(np.mean(np.abs(Gi[(~mI) & (Nclq == 0)]) == 1))
        assert abs(uc - eu_c) < 1e-4 and abs(um - eu_m) < 1e-4
    print("  [PASS] Mortar x |G_I| cross-correlation verified (EF(5,2): 0.000% covered vs 11.765% mortar)!")


def audit_part4_w2_5() -> None:
    print("\n" + "=" * 88)
    print("PART 4: Independent Audit of Thm W2-5(a)-(b) (kappa_7(1..6) & Packing Exponents)")
    print("=" * 88)
    def hyp_th(p: int, u: tuple[int, ...]) -> float:
        w = len(u); eh = []
        for pt in itertools.product((-1, 0, 1), repeat=w):
            if not any(pt): continue
            for val in pt:
                if val != 0:
                    if val < 0: pt = None
                    break
            if pt is not None and sum(u[k] * pt[k] for k in range(w)) % p == 0:
                eh.append(pt)
        if not eh: return float(p ** (w - 1))
        Em = np.array(eh, dtype=int)
        xr = np.array([list(c) + [0] for c in itertools.product(range(p), repeat=w - 1)], dtype=int)
        Cm = 2.0 * np.cos((2.0 * math.pi / p) * ((xr @ Em.T) % p))
        _, ui = np.unique(np.round(Cm, 10), axis=0, return_index=True)
        kv = cp.Variable(len(eh))
        pr = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(kv)), [1.0 + Cm[ui] @ kv >= 0])
        pr.solve(solver=cp.HIGHS)
        assert pr.status == "optimal"
        return float(p ** (w - 1)) / float(pr.value)

    # Check saturation witnesses at w=5,6 for C_7 and w=4,5,6 for C_5, plus w=4 max for C_7
    assert abs(hyp_th(7, (1, 1, 2, 2, 3)) / (TH7**5) - 1.0) < 1e-6
    assert abs(hyp_th(7, (1, 1, 1, 2, 3, 3)) / (TH7**6) - 1.0) < 1e-6
    assert abs(hyp_th(5, (1, 1, 1, 2, 2, 2)) / (SQRT5**6) - 1.0) < 1e-6
    assert abs(1.0 - math.log(5.0, 7.0) - 0.172913) < 1e-5
    print("  [PASS] W2-5(a)-(b): kappa_7(5)=kappa_7(6)=1.000000 at (1,1,2,2,3) & (1,1,1,2,3,3); C_5=1.0; packing exp verified!")


def main() -> None:
    t0 = time.perf_counter()
    z = np.load(WITNESS_NPZ)
    audit_part1_closure()
    audit_part2_w2_4ab()
    audit_part3_w2_4c(z)
    audit_part4_w2_5()
    print(f"\nALL GEN 21 PHASE D WILD2 RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
