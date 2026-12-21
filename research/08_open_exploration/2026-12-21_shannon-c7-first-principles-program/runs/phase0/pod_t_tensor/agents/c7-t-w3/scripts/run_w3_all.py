#!/usr/bin/env python3
"""Capture all w3 exact/certified results into outputs/w3_results.json.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_w3_all.py
"""
import sys, os, json, math, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3_lib as L

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
HERE_AG = HERE.parent
LEAD_OUT = HERE_AG / "c7-pod-t" / "outputs"
W4_OUT = HERE_AG / "c7-t-w4" / "outputs"

def fs(x):
    """Fraction to readable exact/float pair (exact only when small enough)."""
    if isinstance(x, Fraction):
        if x.numerator.bit_length() + x.denominator.bit_length() <= 400:
            return {"exact": f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator), "float": float(x)}
        return {"exact": "rational_with_large_denominator(omitted)", "float": float(x)}
    return x

def interval_record(lo, hi):
    return {"lo": fs(lo), "hi": fs(hi),
            "lo_float": float(lo), "hi_float": float(hi)}

def theta_list():
    return [(Fraction(1,3), Fraction(1,3), Fraction(1,3)),
            (Fraction(1,2), Fraction(1,2), Fraction(0)),
            (Fraction(1), Fraction(0), Fraction(0)),
            (Fraction(1,5), Fraction(2,5), Fraction(2,5))]

THETA_NAMES = ["uniform_(1/3,1/3,1/3)", "(1/2,1/2,0)", "(1,0,0)", "(1/5,2/5,2/5)"]

results = {"meta": {
    "agent": "c7-t-w3", "pod": "pod_t_tensor",
    "date": "2026-12-21",
    "windows": {"lower_bound_theta_C7": 3.2588407547461085,
                "vartheta_C7": 3.3176672073940954,
                "H_f_C7": 3.5, "minrank_C7": 4, "alpha_C7": 3,
                "theta_C5": 2.23606797749979, "vartheta_G27": 9.0},
    "python": sys.version.split()[0],
    "rules": "All exact ranks are over Q via Fraction elimination; entropy intervals via exact charpoly+Yun+Sturm+rational atanh log bounds; all floats are search/display only.",
}}
T0 = time.time()

# --------------------------------------------------------------------------- #
# 1. Base tensors
# --------------------------------------------------------------------------- #
tensors = {}
tensors["T_clique_K3_C7"] = (L.all_ones_clique(), "C7 clique(K3)-fitting all-ones 3-tensor (49 entries)")
tensors["T_cover_4blocks_C7"] = (L.cover_clique(), "C7 clique-cover tensor, direct sum of 4 rank-1 tensors = <4> (25 entries)")
tensors["T_P3_all_ones_C7"] = (L.all_ones_p3(), "C7 P3-star-fitting all-ones 3-tensor (63 entries)")

# P3 extra-only: diagonal + the 14 leaf-swap triples
A = L.closed_adj_C7()
T_extra = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
for u in range(7):
    T_extra[u][u][u] = Fraction(1)
    T_extra[u][(u - 1) % 7][(u + 1) % 7] = Fraction(1)
    T_extra[u][(u + 1) % 7][(u - 1) % 7] = Fraction(1)
tensors["T_P3_extra_only_C7"] = (T_extra, "diagonal + 14 extra P3 leaf triples (u,u-1,u+1),(u,u+1,u-1)")

# w4 rank-4 P3 tensor
p = W4_OUT / "tensor_p3_rank4_Q4.json"
if p.exists():
    d = json.loads(p.read_text())
    vals = {}
    for (u, a, b), v in d["nonzero_entries"]:
        vals[(int(u), int(a), int(b))] = Fraction(str(v))
    T4 = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for (u, a, b), v in vals.items():
        T4[u][a][b] = v
    tensors["T_w4_P3_rank4_Q4"] = (T4, "w4 P3-star-fitting tensor with exact restriction maps <4> <= T and tensor rank 7 (14 entries)")

# lead minimal hitting O support
p = LEAD_OUT / "minimal_hitting.json"
if p.exists():
    d = json.loads(p.read_text())
    To = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        To[u][u][u] = Fraction(1)
    for (u, a, b) in d.get("O", []):
        To[int(u)][int(a)][int(b)] = Fraction(1)
    tensors["T_lead_minimal_O_support"] = (To, "P3-star-fitting tensor supported on diagonal + lead's 20-entry escape set O (min hitting set)")

# C5 calibration tensors
def c5_tensors():
    # C5 clique tensor
    A5 = np.zeros((5,5), bool)
    for i in range(5):
        A5[i,i] = True; A5[i,(i+1)%5] = True; A5[i,(i-1)%5] = True
    Tc5 = [[[Fraction(int(A5[u,a] and A5[u,b] and A5[a,b])) for b in range(5)] for a in range(5)] for u in range(5)]
    # C5 cover {0,1},{2,3},{4}
    Tcc = [[[Fraction(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for blk in [(0,1),(2,3),(4,)]:
        for u in blk:
            for a in blk:
                for b in blk:
                    Tcc[u][a][b] = Fraction(1)
    return Tc5, Tcc

# --------------------------------------------------------------------------- #
# exact rank/table
# --------------------------------------------------------------------------- #
rank_table = {}
for name, (T, desc) in tensors.items():
    tt = time.time()
    ranks = L.flattening_ranks(T)
    nz = sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0)
    # verify P3 fitting
    mask = L.p3_mask()
    fitting = all(T[u][u][u] != 0 for u in range(7)) and all(
        T[u][a][b] == 0 for u in range(7) for a in range(7) for b in range(7) if not mask[u][a][b])
    rank_table[name] = {"description": desc, "nnz": nz, "flattening_ranks_Q": ranks,
                        "P3_star_fitting": bool(fitting), "seconds": round(time.time()-tt, 2)}
    print("rank", name, ranks, "fitting", fitting, flush=True)

for nm, T in zip(["C5_clique_K3", "C5_cover_3blocks"], c5_tensors()):
    ranks = []
    for mode in range(3):
        rows = []
        if mode == 0:
            for u in range(5):
                rows.append([T[u][a][b] for a in range(5) for b in range(5)])
        elif mode == 1:
            for a in range(5):
                rows.append([T[u][a][b] for u in range(5) for b in range(5)])
        else:
            for b in range(5):
                rows.append([T[u][a][b] for u in range(5) for a in range(5)])
        ranks.append(L.frac_rank(rows))
    rank_table[nm] = {"flattening_ranks_Q": ranks, "nnz": sum(1 for u in range(5) for a in range(5) for b in range(5) if T[u][a][b] != 0)}
results["exact_ranks"] = rank_table

# --------------------------------------------------------------------------- #
# 2. Certified F_theta intervals
# --------------------------------------------------------------------------- #
# load rational GL for T_clique
gl_path = OUT / "clique_GL_q1000.json"
clique_gl = None
if gl_path.exists():
    dd = json.loads(gl_path.read_text())
    den = dd["denominator"]
    clique_gl = [[[Fraction(x, den) for x in row] for row in M] for M in dd["matrices"]]

F_table = {}
for name in ["T_clique_K3_C7", "T_cover_4blocks_C7", "T_w4_P3_rank4_Q4", "T_lead_minimal_O_support", "T_P3_all_ones_C7", "T_P3_extra_only_C7"]:
    if name not in tensors:
        continue
    T, desc = tensors[name]
    rec = {"description": desc, "thetas": {}}
    for th, thname in zip(theta_list(), THETA_NAMES):
        ranks = L.flattening_ranks(T)
        up = L.power_product_bounds(ranks, th)[:2]
        # exact identity entropy bounds (certified; may be slow)
        tt = time.time()
        res = L.certified_F_bounds_full(T, th, local_GL=None)
        rec["thetas"][thname] = {
            "theta": [str(x) for x in th],
            "F_lower_identity_certified": interval_record(*res["F_lower"]),
            "F_upper_flattening_certified": interval_record(*res["F_upper"]),
            "mode_entropy_nats_certified": [[float(a), float(b)] for a, b in res["entropy_nats"]],
            "seconds": round(time.time()-tt, 2),
        }
    # clique GL refined lower
    if name == "T_clique_K3_C7" and clique_gl is not None:
        for th, thname in zip(theta_list(), THETA_NAMES):
            res = L.certified_F_bounds_full(T, th, local_GL=clique_gl)
            rec["thetas"][thname]["F_lower_GL_certified"] = interval_record(*res["F_lower"])
            rec["thetas"][thname]["mode_entropy_GL_nats_certified"] = [[float(a), float(b)] for a, b in res["entropy_nats"]]
    F_table[name] = rec
    print("F intervals", name, {k: (v.get("F_lower_identity_certified",{}).get("lo_float"), v.get("F_upper_flattening_certified",{}).get("lo_float")) for k,v in rec["thetas"].items()}, flush=True)
results["F_theta_certified_intervals"] = F_table

# C5 calibration F bounds (exact ranks + identity entropy)
Tc5, Tcc5 = c5_tensors()
c5rec = {}
for nm, T in [("C5_clique_K3", Tc5), ("C5_cover_3blocks", Tcc5)]:
    th = (Fraction(1,3),)*3
    ranks = rank_table[nm]["flattening_ranks_Q"]
    up = L.power_product_bounds(ranks, th)[:2]
    # fast certified lower from purity (H >= H_2)
    pur = L.purity_bounds_S(T)
    lo, hi = L.certified_F_lower_from_purities(th, [x[0] for x in pur])
    c5rec[nm] = {"flattening_ranks_Q": ranks, "F_theta_uniform_upper": interval_record(*up),
                 "F_theta_uniform_purity_lower": interval_record(lo, hi),
                 "purities": [float(x[0]) for x in pur]}
results["C5_calibration"] = c5rec

# --------------------------------------------------------------------------- #
# 3. Support functional rho vs F_theta: counterexample to fixed-basis spectral claim
# --------------------------------------------------------------------------- #
supp_table = {}
for name in ["T_cover_4blocks_C7", "T_clique_K3_C7", "T_w4_P3_rank4_Q4", "T_P3_all_ones_C7"]:
    if name not in tensors:
        continue
    T = tensors[name][0]
    Tf = L.T_to_numpy(T)
    rho, m = L.support_functional_rho(Tf, theta=None)
    lo, hi = L.support_lower_rational(T)
    supp_table[name] = {
        "support_size": m,
        "rho_sym_numeric_cvxpy": rho,
        "rho_sym_uniform_distribution_certified_lower": interval_record(lo, hi),
    }
    if name == "T_cover_4blocks_C7":
        # concise basis transform to <4>: put first 4 columns of G equal to block indicators
        # G = [v0 v1 v2 v3 | extra unit vectors completing basis]
        V = []
        for blk in [(0,1),(2,3),(4,5),(6,)]:
            v = [0]*7
            for x in blk:
                v[x] = 1
            V.append(v)
        # complete with e1,e2,e3 (independent of V? block indicators span vectors with equal entries on {0,1},{2,3},{4,5},{6}; e0,e1? check)
        import itertools
        for cand in itertools.product(range(7), repeat=4):
            pass
        G = np.zeros((7,7), int)
        for c in range(4):
            G[:,c] = V[c]
        # complete columns greedily with standard basis vectors
        col = 4
        basis = list(V)
        def rank_over_q(cols):
            return L.frac_rank([[Fraction(x) for x in row] for row in np.array(cols).T.tolist()]) if cols else 0
        for j in range(7):
            if col >= 7:
                break
            e = [1 if i == j else 0 for i in range(7)]
            test = basis + [e]
            # rank of columns = rank of rows transposed
            rk = L.frac_rank([[Fraction(test[c][r]) for c in range(len(test))] for r in range(7)])
            if rk == len(test):
                basis.append(e); G[:,col] = e; col += 1
        assert col == 7, col
        # A = G^{-1} exactly via Fraction
        M = [[Fraction(int(G[i,j])) for j in range(7)] for i in range(7)]
        # solve M X = I
        aug = [M[i][:] + [Fraction(1 if i==j else 0) for j in range(7)] for i in range(7)]
        # gauss
        for c in range(7):
            piv = next(i for i in range(c,7) if aug[i][c] != 0)
            aug[c], aug[piv] = aug[piv], aug[c]
            inv = Fraction(1)/aug[c][c]
            aug[c] = [x*inv for x in aug[c]]
            for i in range(7):
                if i != c and aug[i][c] != 0:
                    f = aug[i][c]
                    aug[i] = [aug[i][j]-f*aug[c][j] for j in range(14)]
        Ainv = [row[7:] for row in aug]
        # local maps Ainv in all modes: (Ainv x Ainv x Ainv) T_cover = <4> padded
        S = L.apply_local_GL(tensors[name][0], [Ainv, Ainv, Ainv])
        supp2 = [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if S[u][a][b] != 0]
        supp_table[name]["concise_GL_transform"] = {
            "G_columns_are_first_4_block_indicators": G.tolist(),
            "transformed_support_size": len(supp2),
            "transformed_support": supp2,
            "transformed_tensor_is_<4>_padded": all(
                (S[u][a][b] == (Fraction(1) if (u==a==b and u<4) else Fraction(0))) for u in range(7) for a in range(7) for b in range(7)),
            "rho_value_on_transformed_support": len(supp2),
        }
results["support_functional_comparison"] = supp_table

# --------------------------------------------------------------------------- #
# 4. Analytic rank / bias: normalization failure and prior multiplicativity refutation
# --------------------------------------------------------------------------- #
# exact F2 bias of the diagonal unit tensor <m> for order 3:
# per coordinate block sum_{x in F2^3} (-1)^{x1 x2 x3} = 7 - 1 = 6, so bias(<m>) = (6/8)^m = (3/4)^m.
bias_unit = {}
for m in [1,2,3]:
    b = Fraction(3,4) ** m
    lo, hi = L.log2_bounds(b)
    bias_unit[str(m)] = {"bias_exact": fs(b),
                         "ar_exact_(bits)": fs(-m * (L.log2_bounds(Fraction(3,4))[0])) if False else None,
                         "ar_exact_formula": f"m * log2(4/3) = {m}*{float(L.log2_bounds(Fraction(4,3))[0]):.12f}",
                         "ar_numeric": m * float(L.log2_bounds(Fraction(4,3))[0]),
                         "m": m}
results["analytic_rank_bias"] = {
    "unit_tensor_bias_F2": bias_unit,
    "normalization_failure": "ar(<m>) = m log_2(4/3) != m, so raw analytic rank violates (M3). Rescaling by 1/log_2(4/3) restores (M3) on <m> but rank is not multiplicative.",
    "multiplicativity_refutation_prior_exact": {
        "source": "research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md lines 23,67-69",
        "witness": "T_r = (I_r (x) e_1) (+) (e_1 (x) I_r) over F_q",
        "bias_formula": "bias_q(T_r) = (q^{-r} + (1-q^{-r})q^{-1})^2",
        "bias_T_r_tensor_square": "bias_q(T_r^{x2}) has cross-block forcing bias = 2 q^{-r} - q^{-2r}, so ar_q(T_r^{x2}) >= r - log_q(2-q^{-r}) -> infinity",
        "recorded_values_F7_r8": "ar~_7(T_8)^2 = 8.6030 < 11.2099 <= ar~_7(T_8^{x2})",
        "conclusion": "Asymptotic analytic rank is NOT multiplicative (fails M2) and is unusable as a capacity functional.",
    },
    "Renyi_quantum_functionals": "For alpha != 1, max_{p in moment polytope} sum theta_i H_alpha(p_i) is not additive under Minkowski sums (H_alpha is concave for alpha in (0,1) but not linear), so the CVZ multiplicativity proof fails; prior Bucket 36 records the Renyi continuum is >= vartheta(C7). Fixed-basis Rényi entropy is also not restriction-monotone.",
}

# --------------------------------------------------------------------------- #
# 5. Structural lemmas / obstruction ledger (text statements)
# --------------------------------------------------------------------------- #
results["obstruction_ledger"] = [
    {"id": "W3-O1", "status": "PROVED (cite Stage-34 Thm 34-T2.3)",
     "statement": "For every graph-universal boxtimes-sound support family (in particular every connected-P3/P4/T-fitting tensor on C7, any order, any field) every nontrivial bipartition flattening rank is >= minrk_F(C7)=4."},
    {"id": "W3-O2", "status": "PROVED (cite Stage-34 Thm 34-T2.2 + CVZ JAMS Thm 4.10, Sawin-Tao)",
     "statement": "For every sound tensor T on C7: sr_F(T) >= minrk(C7)=4, sr~_F(T) >= H_f^C(C7)=3.5, and for every theta in Delta_s: rho^theta(T) >= F_theta(T) >= sr~_C(T) >= 3.5 (for C-valued sound tensors); hence CVZ F_theta and GL-invariant Strassen zeta^theta = F_theta cannot be < theta(C7)."},
    {"id": "W3-O3", "status": "PROVED (elementary)",
     "statement": "Every integer-valued monotone multiplicative normalized functional is >= ceil(Theta(C7)) = 4 on every sound tensor (tensor/slice/partition/border/G-stable/geometric rank, ordinary minrank)."},
    {"id": "W3-O4", "status": "PROVED (elementary counterexample, computed)",
     "statement": "Fixed-basis rho^theta(supp T) = max_{P on supp T} exp(sum theta_i H(P_i)) is not a spectral point: rho^{sym}(supp T_cover)=6.606362... > 4 = F_theta(T_cover)=zeta^{sym}(T_cover), and it is not restriction-monotone (can only increase under support enlargement). The GL-invariant zeta^theta(T)=inf_{A in GL} rho^theta(supp(A.T)) is the candidate point and equals F_theta (Sakabe-Dogan-Walter edge-support identity)."},
    {"id": "W3-O5", "status": "PROVED (moment-polytope rigidity)",
     "statement": "Any functional constructed from the moment polytope Delta(T) alone via a monotone, positively homogeneous, sublinear f (so f(Delta(T)) = sup_{lambda} <lambda,...>) and exponentiated is a supremum of CVZ F_theta points; hence >=3.5 on every sound tensor on C7. A winning non-additive point must use restriction/degeneration information not encoded in the moment polytope (e.g. asymptotic subrank Q~)."},
    {"id": "W3-O6", "status": "PROVED (calibration)",
     "statement": "T_cover = direct sum of four rank-1 tensors = <4> up to GL (concise support transform computed exactly); every semiring spectral point (and every monotone multiplicative functional additive on direct sums) gives exactly 4. T_clique: F_{uniform} certified in [6.9999917..., 7] via rational local GL and exact Sturm entropy; upper bound 7 from flattening ranks."},
    {"id": "W3-O7", "status": "OPEN missing lemma",
     "statement": "Exhibit a P3-star-fitting (or higher sound) tensor T on C7 and a monotone submultiplicative normalized functional H (equivalently, by Strassen duality Q~(T)=inf_{phi in Lambda} phi(T), a sound T with Q~(T)=lim Q(T^{x n})^{1/n} < vartheta(C7)=3.3176672; weaker target <3.5). All additive/entropic/cut invariants are proved >=3.5; only non-slice-rank, non-entropic points (e.g. asymptotic subrank Q~, or asymptotic partition rank at slack rank) are not sealed."},
    {"id": "W3-O8", "status": "CALIBRATION positive control",
     "statement": "T_cover C5 cover = <3> gives F=3>=sqrt5; C5 clique tensor exact intervals recorded; C5 H_f=2.5>sqrt5 consistent with no over-kill."},
]
results["moment_polytope_rigidity"] = {
    "statement": "Let f be convex, positively homogeneous and monotone on the cone of probability-vector tuples. Then f(p)=sup_{lambda in C} <lambda,p> and exp(f(Delta(T))) = max_{lambda} exp(<lambda,p>) = max over CVZ upper quantum functionals of T. Hence any such moment-polytope functional is >= min_theta F_theta = sr~(T) >= 3.5 on every sound C7 tensor.",
    "reference": "CVZ JAMS 2023 (moment/entanglement polytope, F_theta); Stage-34 Thm 34-T2.2 (sr~ floor).",
}

results["elapsed_s"] = round(time.time() - T0, 2)
with open(OUT / "w3_results.json", "w") as f:
    json.dump(results, f, indent=1, default=str)
print("WROTE", OUT / "w3_results.json", "elapsed", results["elapsed_s"])
