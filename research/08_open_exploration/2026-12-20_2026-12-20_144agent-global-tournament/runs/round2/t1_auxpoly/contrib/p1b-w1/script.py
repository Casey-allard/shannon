#!/usr/bin/env python3
"""p1b-w1, Round 2 thrust T-1: higher-order slice-rank / partition-rank /
multiplicity certificates for Theta(C7) -- exact obstruction audit.

Deterministic, offline, prints exactly one JSON object.
Runtime: about 3-8 seconds (exact F_7/F_5 linear algebra for small m only).
Writes no files.  Reads only exact_dmin_snapshot.json in its own directory.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SNAPSHOT_PATH = HERE / "exact_dmin_snapshot.json"


# --------------------------------------------------------------------------
# exact F_p linear algebra
# --------------------------------------------------------------------------
def rank_mod(A, p):
    """Gaussian elimination rank of an integer matrix over F_p."""
    A = np.array(A, dtype=np.int64) % p
    if A.ndim == 1:
        A = A.reshape(1, -1)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < rows:
            col = A[r + 1:, c].copy()
            nzr = np.nonzero(col)[0]
            if len(nzr):
                A[r + 1:][nzr] = (A[r + 1:][nzr] - col[nzr, None] * A[r]) % p
        r += 1
    return r


def monomials_reduced(m, D, p):
    out = []

    def rec(pref, left, idx):
        if idx == m:
            out.append(tuple(pref))
            return
        for e in range(min(p - 1, left) + 1):
            rec(pref + [e], left - e, idx + 1)

    rec([], D, 0)
    return out


def eval_monomial(x, al, p):
    v = 1
    for xi, ai in zip(x, al):
        if ai:
            v = (v * pow(xi, ai, p)) % p
    return v


def direct_min_degree(p, m):
    """Exact minimal total degree D of a reduced polynomial on F_p^m supported
    on B_m={0,1}^m union {0,-1}^m (i.e. vanishing outside B_m) with P(0)!=0.

    A reduced polynomial on F_p^m with deg<=D corresponds to monomials
    alpha in [0,p-1]^m with sum(alpha)<=D.  We evaluate on all points outside
    B_m; if rank(evals outside) equals the number of monomials there is no
    nonzero polynomial of degree<=D vanishing outside.  Otherwise adding the
    row ev_0 increases the rank iff some such polynomial has P(0)!=0.
    """
    pts = list(itertools.product(range(p), repeat=m))
    B = set(itertools.product([0, 1], repeat=m)) | set(
        itertools.product([0, p - 1], repeat=m)
    )
    outside = [x for x in pts if x not in B]
    target = m  # B has size 2*2^m-1 = 2^{m+1}-1
    assert len(B) == 2 ** (m + 1) - 1
    records = []
    for D in range(0, m * (p - 1) + 1):
        ms = monomials_reduced(m, D, p)
        A = np.empty((len(outside), len(ms)), dtype=np.int64)
        for i, x in enumerate(outside):
            for j, al in enumerate(ms):
                A[i, j] = eval_monomial(x, al, p)
        r_out = rank_mod(A, p)
        feasible = False
        r_aug = r_out
        if r_out < len(ms):
            row0 = np.array(
                [[1 if sum(al) == 0 else 0 for al in ms]], dtype=np.int64
            )
            r_aug = rank_mod(np.vstack([A, row0]), p)
            feasible = r_aug > r_out
        records.append(
            {
                "D": D,
                "cols": len(ms),
                "rows": len(outside),
                "rank_outside": r_out,
                "rank_augmented_by_ev0": r_aug,
                "feasible": feasible,
            }
        )
        if feasible:
            return D, records
    raise RuntimeError("no feasible D found for p=%d m=%d" % (p, m))


# --------------------------------------------------------------------------
# exact Hasse-jet multiplicity-s minimal degree for k=2, d=1 (unreduced monomials)
# --------------------------------------------------------------------------
def mult_min_degree_k2(p, s):
    """Minimal total degree D of P in F_p[x,y] (monomials x^i y^j, i+j<=D,
    unreduced exponents allowed) such that at every bad point (x,y) with
    x-y not in {0,1,-1} all Hasse derivatives of order <s vanish, and some
    order-<s Hasse derivative at (0,0) is nonzero.

    Returned dict includes the exact ranks of the bad-jet constraint matrix
    and of that matrix augmented by the diagonal-jet rows.
    """
    allowed = lambda d: d in (0, 1, p - 1)
    bad = [(x, y) for x in range(p) for y in range(p) if not allowed((x - y) % p)]
    jets = [(a, b) for a in range(s) for b in range(s) if a + b < s]
    for D in range(0, 2 * (p - 1) + 1):
        ms = [(i, j) for i in range(D + 1) for j in range(D + 1 - i)]
        rows = []
        for (x0, y0) in bad:
            for (a, b) in jets:
                row = []
                for (i, j) in ms:
                    if i < a or j < b:
                        val = 0
                    else:
                        val = (math.comb(i, a) * math.comb(j, b)) % p
                        val = val * pow(x0, i - a, p) % p * pow(y0, j - b, p) % p
                    row.append(val % p)
                rows.append(row)
        diag = []
        for (a, b) in jets:
            diag.append([1 if (i, j) == (a, b) else 0 for (i, j) in ms])
        r0 = rank_mod(np.array(rows, dtype=np.int64), p)
        r1 = rank_mod(np.array(rows + diag, dtype=np.int64), p)
        if r1 > r0:
            return {"D": D, "cols": len(ms), "rows": len(rows),
                    "rank_bad": r0, "rank_aug": r1}
    raise RuntimeError("multiplicity target not found")


# --------------------------------------------------------------------------
# rates
# --------------------------------------------------------------------------
def gamma_cumulative(p, m):
    """Exponential base lim_{d->inf} N_p(m*d)^{1/d}, where
    N_p(M)=#{alpha in [0,p-1]^d : sum alpha_i <= M}.

    For m <= (p-1)/2 the saddle is on u in (0,1]: min_{0<u<=1} P(u)/u^m,
    P(u)=1+u+...+u^{p-1}.  For m > (p-1)/2 the threshold is strictly above
    the mean (p-1)/2 and N_p(m*d) = p^{d(1-o(1))}, so the rate is p.
    """
    cap = p - 1
    if m >= cap / 2:
        return float(p)
    if m <= 0:
        return 1.0

    def mean_t(t):
        u = math.exp(t)
        w = [u ** k for k in range(cap + 1)]
        return sum(k * wk for k, wk in enumerate(w)) / sum(w)

    lo, hi = -80.0, 0.0
    for _ in range(160):
        mid = 0.5 * (lo + hi)
        if mean_t(mid) < m:
            lo = mid
        else:
            hi = mid
    t = 0.5 * (lo + hi)
    u = math.exp(t)
    P = sum(u ** k for k in range(cap + 1))
    return P / (u ** m)


def inverse_gamma_cumulative(p, target):
    """m in (0,(p-1)/2] with gamma_cumulative(p,m)=target (< p)."""
    lo, hi = 1e-9, (p - 1) / 2.0
    if gamma_cumulative(p, hi) <= target:
        return hi
    for _ in range(140):
        mid = 0.5 * (lo + hi)
        if gamma_cumulative(p, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def multiplicity_clp_base(p, s):
    """inf_{0<t<1} (1-t^{p*s})/((1-t) t^2) = inf_t (1+...+t^{p*s-1})/t^2.
    This is the fixed-s multiplicity/Alon-Furedi CLP base written in the
    prior audit (G33(a)'); we recompute it here for s=1,2,3."""
    N = p * s
    best = None
    best_t = None
    # coarse log grid then golden-section refine on log(t)
    for i in range(1, 4000):
        lt = -12.0 + 12.0 * i / 4000.0
        t = math.exp(lt)
        if t >= 1.0:
            break
        val = (1.0 - t ** N) / ((1.0 - t) * t * t)
        if best is None or val < best:
            best = val
            best_t = t
    lo = math.log(best_t) - 0.01
    hi = math.log(best_t) + 0.01
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(120):
        c = hi - gr * (hi - lo)
        d = lo + gr * (hi - lo)
        fc = (1.0 - math.exp(c * N)) / ((1.0 - math.exp(c)) * math.exp(2 * c))
        fd = (1.0 - math.exp(d * N)) / ((1.0 - math.exp(d)) * math.exp(2 * d))
        if fc < fd:
            hi = d
        else:
            lo = c
    t = math.exp(0.5 * (lo + hi))
    return (1.0 - t ** N) / ((1.0 - t) * t * t), t


def main():
    with open(SNAPSHOT_PATH, "rb") as f:
        raw_snap = f.read()
    snap = json.loads(raw_snap.decode("utf-8"))
    snap_sha = hashlib.sha256(raw_snap).hexdigest()

    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta_lower = 3.258840066218353
    sqrt5 = math.sqrt(5.0)
    half = 7.0 / 2.0  # fractional Haemers H_f(C7)

    # ---- 1. exact D_min(k,1) direct verification & snapshot check ----------
    direct = {}
    num_direct_checks = 0
    for p in [5, 7]:
        direct[str(p)] = {}
        for m in [1, 2, 3]:
            D, records = direct_min_degree(p, m)
            expected = snap["E_values"]["p%d" % p][str(m)]
            assert D == expected, (p, m, D, expected)
            last_infeasible = None
            for rec in records:
                if not rec["feasible"]:
                    last_infeasible = rec
            first_feasible = records[-1]
            direct[str(p)][str(m)] = {
                "E": D,
                "last_infeasible": last_infeasible,
                "first_feasible": first_feasible,
                "num_D_values_tested": len(records),
            }
            num_direct_checks += len(records)
    # cross-check the symmetry-reduced invariant records against direct values
    inv = snap["invariant_symmetric_records"]
    for p in [5, 7]:
        for m in [1, 2, 3, 4]:
            rec = inv["p%d" % p]["m%d" % m]
            assert rec["rank_aug"] > rec["rank_bad"]
            assert snap["E_values"]["p%d" % p][str(m)] == rec["D"]
    # also p7 m5 (k=6) exact invariant record
    assert inv["p7"]["m5"]["D"] == 24
    assert inv["p7"]["m5"]["rank_aug"] == inv["p7"]["m5"]["rank_bad"] + 1

    # ---- 2. exact D_min tables and Tao symmetric-split rates ---------------
    dmin_rows = {"p7": [], "p5": []}
    for p in [7, 5]:
        E = snap["E_values"]["p%d" % p]
        for m in sorted(int(x) for x in E):
            k = m + 1
            D = E[str(m)]
            avg_degree = D / float(k)  # per slot, per coordinate d=1
            rate = gamma_cumulative(p, avg_degree)
            row = {
                "k": k,
                "m": m,
                "D_min_k_1": D,
                "D_min_over_k": avg_degree,
                "tao_symmetric_rate": rate,
                "rate_above_theta": (rate > theta) if p == 7 else None,
                "rate_above_sqrt5": (rate > sqrt5) if p == 5 else None,
                "source": "direct_exact" if m <= 3 else "invariant_symmetric_exact",
                "record_at_Dmin": inv["p%d" % p]["m%d" % m],
            }
            dmin_rows["p%d" % p].append(row)

    # ---- 3. optimistic Alon-Furedi floor rates ------------------------------
    af_floor_rows = []
    for k in range(2, 13):
        m_opt = 4.0 / k
        r = gamma_cumulative(7, m_opt)
        exact_D = snap["E_values"]["p7"].get(str(k - 1))
        af_floor_rows.append(
            {
                "k": k,
                "AF_floor_D_over_d": 4.0,
                "AF_optimistic_m": m_opt,
                "AF_optimistic_rate_Gamma7_4_over_k": r,
                "exact_D_min_k_1": exact_D,
                "exact_rate": (
                    gamma_cumulative(7, exact_D / float(k))
                    if exact_D is not None
                    else None
                ),
            }
        )

    # ---- 4. windows to beat theta ------------------------------------------
    m_theta = inverse_gamma_cumulative(7, theta)
    m_lower = inverse_gamma_cumulative(7, theta_lower)
    windows = []
    for k in range(6, 13):
        windows.append(
            {
                "k": k,
                "D_over_d_window_open": [k * m_lower, k * m_theta],
                "integer_D_in_window_at_d1": [
                    n
                    for n in range(
                        int(math.floor(k * m_lower)),
                        int(math.ceil(k * m_theta)) + 1,
                    )
                    if k * m_lower < n < k * m_theta
                ],
                "exact_D_min_k_1_if_computed": snap["E_values"]["p7"].get(str(k - 1)),
            }
        )

    # ---- 5. multiplicity-s CLP bases ---------------------------------------
    mult = {}
    for p in [7, 5]:
        target = theta if p == 7 else sqrt5
        rows = []
        for s in [1, 2, 3]:
            val, t = multiplicity_clp_base(p, s)
            rows.append(
                {
                    "s": s,
                    "base": val,
                    "minimizer_t": t,
                    "above_target": val > target,
                }
            )
        rows.append({"s": "inf", "base": 27.0 / 4.0, "above_target": 27.0 / 4.0 > target})
        mult["p%d" % p] = rows

    # ---- 5b. exact Hasse-jet multiplicity-s minimal degrees (k=2,d=1) ------
    mult_exact = {"p7": [], "p5": []}
    for p in [7, 5]:
        for s_ in [1, 2, 3]:
            rec = mult_min_degree_k2(p, s_)
            exp = snap["multiplicity_k2_d1"]["p%d" % p][str(s_)]
            assert rec["D"] == exp, (p, s_, rec, exp)
            rate = gamma_cumulative(p, rec["D"] / 2.0)
            mult_exact["p%d" % p].append(
                {
                    "s": s_,
                    "D_min_k2_1": rec["D"],
                    "cols": rec["cols"],
                    "constraint_rows": rec["rows"],
                    "rank_bad": rec["rank_bad"],
                    "rank_aug": rec["rank_aug"],
                    "D_min_over_k": rec["D"] / 2.0,
                    "tao_rate_k2": rate,
                    "above_target": rate > (theta if p == 7 else sqrt5),
                }
            )

    # ---- 6. asynchronous multidegree-in-slot no-go --------------------------
    async_rows = []
    for k in range(2, 7):
        E = snap["E_values"]["p7"][str(k - 1)]
        # If every slot i has threshold tau_i with Gamma_cumulative(7,tau_i)<theta
        # then tau_i < m_theta.  Coverage of all monomials of total degree <= D
        # by union of slot boxes requires sum_i (tau_i + 1) > D/d = E(k-1).
        max_cover_sum = k * (1.0 + m_theta)
        async_rows.append(
            {
                "k": k,
                "E_k_minus_1": E,
                "required_sum_tau_plus_1_gt": E,
                "max_sum_if_all_rates_below_theta": max_cover_sum,
                "possible_to_have_all_rates_below_theta": max_cover_sum > E,
            }
        )

    norm = (half / theta) ** 1.0
    # minrank floor vs target, as per-copy rates
    obstruction = {
        "theorem": (
            "Closed-clique diagonal-fitting tensor floor. Let T be a k-tensor on "
            "(F_7^d)^k with T(x_1,...,x_k)=0 whenever some pair x_i-x_j is not in "
            "D_d={0,+-1}^d, and T(x,...,x)!=0 for all x. Then srank(T) >= prank(T) "
            ">= rank M >= minrank_F(C7^{boxtimes d}) >= H_f^F(C7)^d = (7/2)^d, "
            "where M_{x,y}=T(x,y,...,y). In particular no such tensor certifies "
            "|I| < (7/2)^d, and (7/2)=3.5 > vartheta(C7)=%.16f."
        )
        % theta,
        "proof": [
            "M_{x,y}=T(x,y,...,y) vanishes when x-y not in D_d and M_{x,x}=T(x,...,x)!=0, so M is a fitting matrix of C7^{boxtimes d}.",
            "M is obtained from T by contracting k-2 tensor factors to basis vectors, so rank(M) <= rank(any flattening of T) <= prank(T) <= srank(T).",
            "For an independent set I, M|_I is diagonal with nonzero diagonal, so |I| <= rank(M); also rank(M) >= minrank_F(C7^{boxtimes d}).",
            "Haemers/fractional-Haemers bound: minrank_F(C7^{boxtimes d}) >= H_f^F(C7^{boxtimes d}) = H_f^F(C7)^d = (7/2)^d (Bucket 16/28; Bukh-Cox multiplicativity).",
            "The same floor holds for every order k>=2, every field, every total degree and every multiplicity-s simple derivative Q=partial^delta P that is nonzero on the whole diagonal.",
        ],
        "H_f_C7": half,
        "target_vartheta_C7": theta,
        "floor_minus_target_per_copy": half - theta,
        "floor_over_target_per_copy": half / theta,
        "applies_to": [
            "s=1 k-variable polynomial-method tensors (Tao symmetric split, any k, any degree)",
            "asynchronous multidegree-in-slot splittings (still a closed-clique fitting tensor)",
            "higher-order 3-var/4-var/k-var partition-rank / slice-rank certificates with closed-clique support and diagonal nonzero",
            "any translation-invariant multidegree/downset certificate (its tensor has the same support)",
        ],
        "does_not_apply_to": [
            "multiplicity-s Hasse-jet tensors that are not themselves supported on the closed-clique locus; those are handled by the exact degree/multiplicity barrier (all bases > 6.15) in this report",
            "tensors that relax closed-clique support (must leave the diagonal-fitting framework; not covered here)",
        ],
    }

    out = {
        "agent": "p1b-w1",
        "pod": "pod1_transplant",
        "subteam": "algebraic_geometry",
        "round": 2,
        "thrust": "T-1 higher-order slice-rank / partition-rank / multiplicity certificates",
        "status": "killed",
        "status_scope": (
            "Every audited variant of the higher-order slice-rank / partition-rank / "
            "multiplicity-certificate family is obstructed above vartheta(C7); no "
            "candidate and no all-d rate below vartheta is produced."
        ),
        "claim": (
            "No k-variable polynomial/partition-rank certificate with closed-clique "
            "support can beat (7/2)^d > vartheta(C7)^d (exact fractional-Haemers "
            "floor via the contraction T(x,y,...,y)); exact D_min(k,1) over F_7 is "
            "4,10,14,20,24 for k=2..6 (F_5: 2,6,8,12 for k=2..5), giving Tao rates "
            "6.156205,7,7,7,7 (> theta) for C7 and 3.834437,5,5,5 (> sqrt5) for C5; "
            "asynchronous slot splits, multiplicity-s Hasse-jet versions and the "
            "optimistic Alon-Furedi window all fail to produce a sub-theta rate."
        ),
        "snapshot": {
            "file": "exact_dmin_snapshot.json",
            "sha256": snap_sha,
            "bytes": len(raw_snap),
            "schema": snap["schema"],
        },
        "exact_D_min": {
            "definition": "D_min(k,1;G): minimal total degree of P in F_p[x^(1),...,x^(k)] with P(x,...,x)=1 for all x in F_p and P=0 whenever some pair difference is not in D_1={0,+-1}.",
            "reduction": "With t=x_1 and y_i=x_i-x_1 (i=2..k), the allowed set is F_p x B_{k-1}, B_m={0,1}^m union {0,-1}^m. A polynomial vanishing outside F_p x B_m has P_a(y)=0 outside B_m for every x_1^a coefficient; hence D_min(k,1)=E_p(k-1), the minimal degree of a polynomial on F_p^{k-1} supported on B_{k-1} with value 1 at 0.",
            "direct_recomputation_in_this_run": direct,
            "invariant_symmetric_records": inv,
            "E_values": snap["E_values"],
            "D_min_k_d1": snap["D_min_k_d1"],
            "rows": dmin_rows,
            "exact_rank_records_original_basis": snap["direct_elimination_full_basis_records"],
            "note_on_k7": "k=7 (m=6) invariant rank run was stopped after several minutes; values k=2..6 are complete. No k=7 value is claimed.",
        },
        "tao_symmetric_rates": {
            "formula": "rate(k) = lim_d N_p((D_min(k,1)/k) d)^{1/d}, N_p(M)=#{alpha in [0,p-1]^d: sum alpha_i <= M}. For m<= (p-1)/2 this is min_{0<u<=1}(1+u+...+u^{p-1})/u^m; for m>(p-1)/2 it is p (cumulative monomial count is almost all of F_p^{md}).",
            "C7_rows": dmin_rows["p7"],
            "C5_rows": dmin_rows["p5"],
            "note_6_903": "The value Gamma_7(8/3)=6.903170663 is the symmetric saddle formula min_{u>0} P(u)/u^{10/3}; it is NOT the cumulative monomial-count rate for m=10/3>3, where N_7(md)=7^{d(1-o(1))} and the true rate is 7. We report both the correct cumulative rate (7.0) and the optimistic AF/saddle numbers below.",
        },
        "optimistic_AF_floor": af_floor_rows,
        "windows_to_beat_theta": {
            "m_theta": m_theta,
            "m_theta_lower_bound": m_lower,
            "vartheta_C7": theta,
            "Theta_lower_bound": theta_lower,
            "m_interval": [m_lower, m_theta],
            "rows": windows,
            "conclusion": "Exact D_min(5,1)=20 gives D/k=4.0, and D_min(6,1)=24 gives D/k=4.0; these are far above the k=5,6 windows [.., 3.792..] and [4.42178,4.55054). The lead's optimistic AF-floor-window question is answered: no k=2..6 exact D_min lands in the window; k=5 and k=6 give D/k=4.0 -> rate 6.156205.",
        },
        "multiplicity_s": {
            "formulation": "Multiplicity-s (Hasse-jet) fitting: P vanishes to Hasse order s on all forbidden tuples; the order-<s diagonal Hasse block is nonzero. This is strictly stronger than s=1 (all derivatives of order <s are themselves simple fitting polynomials that vanish on forbidden tuples), so it cannot lower the degree floor or create a sub-theta rate.",
            "fixed_s_CLP_bases": mult,
            "exact_k2_Hasse_jet_minimal_degrees": {
                "definition": snap["multiplicity_k2_d1"]["definition"],
                "rows": mult_exact,
                "note": "Unreduced monomials are required for s>=2 (x^p-x has nonzero Hasse derivative); exact rank records in exact_dmin_snapshot.json. D_min^{(s)}(2,1)=4s over F7 and 2s over F5; rates 6.156205 (s=1) then 7,7 for F7, and 3.834437,5,5 for F5.",
            },
            "prior_art": "Theorem G33(a)' (gen11/fourier/gen11_phase_d.md:19-29) proves fixed-s Alon-Furedi degree floor deg(F)>=max(4n+|delta|, 4*(2s-1)-3|delta|) and bases 6.156205 (s=1), 6.725432 (s=2), 6.748637 (s=3) -> 27/4=6.75; all exceed theta=3.317667. Scaling s=alpha*d is explicitly open in prior art; shell-patching degree is Theta(d^2).",
            "verdict": "No multiplicity-s variant below theta; all fixed-s exact bases > 6.15, and the s=1 tensor floor (7/2)^d already exceeds theta^d.",
        },
        "asynchronous_multidegree": {
            "formulation": "Assign each tensor slot i (i=1..k) a separate degree threshold t_i (in a d-block). Tao's slicing by slot i covers monomials with |alpha_i|<=t_i; the union covers all monomials of total degree <=D if sum_i(t_i+1)>D. The rank bound becomes sum_i N_p(t_i), whose d-th root is max_i Gamma_cum,p(t_i/d).",
            "result": "If every slot rate is below theta then every tau_i=t_i/d < m_theta=0.758423, so coverage sum_i(tau_i+1) < k(1+m_theta). Exact D_min=20 at k=5 gives required >20 vs max 8.792; k=6 requires >24 vs max 10.551; k=2..4 similarly impossible. Thus no asynchronous in-slot multidegree allocation beats theta; symmetric splitting is already optimal for the cumulative count.",
            "rows": async_rows,
        },
        "minrank_obstruction": obstruction,
        "closed_bucket_check": {
            "closest_buckets": [8, 11, 2, 16],
            "why_not_closed": (
                "The attempt is a higher-order slice-rank / partition-rank / multiplicity "
                "certificate, so closest are Bucket 11 (CLP/Tao polynomial slice rank), "
                "Bucket 8 (char-p P3 slice rank), and Bucket 2/16 (minrank/Haemers). "
                "It breaks the total-degree/symmetric-splitting assumption by exact "
                "multidegree/slot and multiplicity-s formulations, but reduces to the "
                "fractional-Haemers minrank floor (7/2)^d > vartheta^d: every closed-"
                "clique diagonal-fitting k-tensor has partition rank at least (7/2)^d. "
                "This is a kill/reduction, not a candidate."
            ),
        },
        "is_candidate": False,
        "gate_passed": False,
        "falsifier": (
            "Find a k>=2, d>=1, a tensor T on (F_7^d)^k supported on the closed-clique "
            "locus (zero whenever some pair is non-adjacent) with nonzero diagonal and "
            "prank_F(T) < (7/2)^d; equivalently a C7^{boxtimes d} fitting matrix of rank "
            "< (7/2)^d. Or find an exact D_min(k,1) value placing D_min/k in the window "
            "(m_(3.25884), m_theta)=(0.73696,0.75842) for some k>=6; our computed "
            "D_min(5,1)=20 and D_min(6,1)=24 both give D_min/k=4.0, so any claimed "
            "beating k>5 certificate must exhibit D_min(6,1) in (26.53,27.30) or "
            "D_min(7,1) in (36.11,37.16), contrary to the pattern E(m)=5m-(m mod 2)."
        ),
        "references_prior_art": [
            "MASTER_OBSTRUCTION_MAP_2026-12-20.md Buckets 8 (P3 slice rank), 11 (CLP/Tao on F_7^d), 2/16 (Haemers/minrank), 6 (higher-degree tensor cones), 24 (scalar 3-tensor functors), 28 (C7^2 minrank/H_f multiplicativity).",
            "cycle19_packing.md:28 — D_min(C7,k)=4,10,14 for k=2,3,4 (d=1); C5: 2,6,8; slice-rank floor srank>=4 all fields; D_min(C7_sq,2)=8.",
            "cycle25_algebra.md:92-113 — Alon-Furedi D>=4n and CLP/Tao obstruction.",
            "gen11/fourier/gen11_phase_d.md:19-29 — Theorem G33(a)' multiplicity/Hasse barrier 6.156205, 6.725432, 6.748637 -> 27/4.",
            "gen11_phase_d.md:20,21 — Alon-Furedi floor 4n; exact D_min for k=3,4 over F7 = 10,14.",
            "Round-1 p1b-w3 proof_operations.md — Operations 1-10; multidegree/downset theorem T_d=B_d=5^d (round 1 own team prior art).",
        ],
    }
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
