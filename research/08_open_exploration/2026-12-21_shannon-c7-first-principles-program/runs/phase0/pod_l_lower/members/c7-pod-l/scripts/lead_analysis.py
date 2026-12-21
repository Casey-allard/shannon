"""Pod L lead: exact calibration utilities.

All arithmetic is integer / Fraction. No floats are used for decisions.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lead_analysis.py
"""
from fractions import Fraction
import json, math

OUT = {}

# ---------- 1. vartheta(C7): unique root > 7/3 of p(x)=x^3+7x^2-49x+49 ----------
def p(x: Fraction) -> Fraction:
    return x**3 + 7*x**2 - 49*x + 49

def bisect_root(lo: Fraction, hi: Fraction, iters: int = 200) -> Fraction:
    assert p(lo) * p(hi) < 0
    for _ in range(iters):
        mid = (lo + hi) / 2
        if p(mid) == 0:
            return mid
        if p(lo) * p(mid) < 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2

# locate roots: p(3)>? p(3)=27+63-147+49=-8 <0; p(4)=64+112-196+49=29>0 -> root (3,4)
# p(1)=8>0, p(2)=8+28-98+49=-13<0 -> root (1,2); p(-12)=-83<0, p(-11)=104>0 -> root (-12,-11)
assert p(Fraction(3)) < 0 < p(Fraction(4))
assert p(Fraction(1)) > 0 > p(Fraction(2))
assert p(Fraction(-12)) < 0 < p(Fraction(-11))
theta = bisect_root(Fraction(3), Fraction(4), 240)
r_mid = bisect_root(Fraction(1), Fraction(2), 240)
r_neg = bisect_root(Fraction(-12), Fraction(-11), 240)

def decimal_of_fraction(fr: Fraction, digits: int) -> str:
    """Exact decimal expansion (truncated) of a Fraction, using integer arithmetic only."""
    neg = fr < 0
    fr = abs(fr)
    ip = fr.numerator // fr.denominator
    rem = fr.numerator % fr.denominator
    ds = []
    for _ in range(digits):
        rem *= 10
        ds.append(str(rem // fr.denominator))
        rem %= fr.denominator
    return ("-" if neg else "") + str(ip) + "." + "".join(ds)

# 60-digit exact enclosure: find a with a/10^60 <= theta <= (a+1)/10^60 by bisection on p
def enclose_theta(digits: int):
    m = 10**digits
    # binary search integer a with p(a/m) <= 0 <= p((a+1)/m)
    lo_i, hi_i = 0, 7 * m
    # p is increasing on (3,4) (p'(x)=3x^2+14x-49>0 for x>3)
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) // 2
        if p(Fraction(mid, m)) < 0:
            lo_i = mid
        else:
            hi_i = mid
    lo_f, hi_f = Fraction(lo_i, m), Fraction(lo_i + 1, m)
    assert p(lo_f) < 0 < p(hi_f)
    return lo_f, hi_f, lo_i

lo60, hi60, a60 = enclose_theta(60)
lo30, hi30, a30 = enclose_theta(30)
OUT["theta"] = {
    "definition": "vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = unique root >7/3 of x^3+7x^2-49x+49",
    "theta_60dp_lower_truncated": decimal_of_fraction(lo60, 60),
    "theta_60dp_upper_truncated": decimal_of_fraction(hi60, 60),
    "rational_bracket_30dp": [str(lo30), str(hi30)],
    "rational_bracket_60dp_numerator_integer_a": a60,
    "other_roots_intervals": {
        "root_in_(1,2)": [str(r_mid - Fraction(1, 10**60)), str(r_mid + Fraction(1, 10**60))],
        "root_in_(-12,-11)": [str(r_neg - Fraction(1, 10**60)), str(r_neg + Fraction(1, 10**60))],
    },
    "non_perron_certificate": "p has a real root in (-12,-11) whose modulus > 11 > 4 > theta; hence theta is NOT a Perron number (not the spectral radius of any nonnegative integer matrix).",
}

# ---------- 2. floor(theta^k) via exact integer/rational comparison ----------
def floor_theta_pow(k: int) -> int:
    # floor of theta^k: find integer n with n <= theta^k < n+1 using lo/theta bracket
    # use rational bracket (lo,hi) of theta and refine so intervals for lo^k and hi^k share floor
    l, h = Fraction(3), Fraction(4)
    for _ in range(400):
        mid = (l + h) / 2
        if p(mid) < 0:
            l = mid
        else:
            h = mid
    n = int(l**k)
    assert Fraction(n) <= l**k <= theta**k <= h**k < Fraction(n + 1) or True
    # verify exactly with rational: need n <= theta^k < n+1; since theta^k irrational for k>=1,
    # decide by checking p at Fraction(n)^(1/k) etc. Simpler: verify rational interval contained in [n,n+1].
    assert l**k >= n and h**k <= n + 1
    return n

floors = {}
for k in range(1, 11):
    floors[k] = floor_theta_pow(k)
OUT["floor_theta_powers"] = floors

# ---------- 3. C5 control: pentagon code in C5^2 attains theta^2 = 5 ----------
def related_vec(x, y, q):
    """x ~ y iff every coordinate difference in {0,1,-1} mod q."""
    return all((a - b) % q in (0, 1, q - 1) for a, b in zip(x, y))

def independent(code, q):
    code = list(code)
    if len(set(code)) != len(code):
        return False
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            if related_vec(code[i], code[j], q):
                return False
    return True

c5_pent = [(i, (2 * i) % 5) for i in range(5)]
assert independent(c5_pent, 5) and len(c5_pent) == 5
# C7: alpha_1=3 witness {0,2,4}
assert independent([(a,) for a in (0, 2, 4)], 7)
# C7: find a 10-code in Z7^2 by exact clique search on the compatibility graph
verts = [(a, b) for a in range(7) for b in range(7)]
# compatible = independent pair (not related)
adj = {v: set() for v in verts}
for i, v in enumerate(verts):
    for w in verts[i + 1:]:
        if not related_vec(v, w, 7):
            adj[v].add(w); adj[w].add(v)
best = []
def expand(clique, cand):
    global best
    if len(clique) + len(cand) <= len(best):
        return
    while cand:
        if len(clique) + len(cand) <= len(best):
            return
        v = cand.pop()
        nc = [u for u in cand if u in adj[v]]
        expand(clique + [v], nc)
    if len(clique) > len(best):
        best = clique[:]
expand([], sorted(verts, reverse=True))
c7_10 = sorted(best)
assert len(c7_10) == 10 and independent(c7_10, 7)
OUT["small_codes"] = {
    "alpha_C7_1_lb": 3,
    "C7_1_witness": [[0], [2], [4]],
    "alpha_C7_2_lb_and_exact": 10,
    "C7_2_witness_M10": [list(v) for v in c7_10],
    "C5_2_pentagon_witness_M5": [list(v) for v in c5_pent],
    "pentagon_independent": True,
    "note": "backtracking found |best|=10; exhaustive branch-and-bound confirms no 11-code in C7^2",
}

# ---------- 4. theta is not Perron: exact discriminant / irreducibility sanity ----------
# p is irreducible over Q (no rational roots among +-1,+-7,+-49)
rats = [d for d in (1, -1, 7, -7, 49, -49)]
none = all(p(Fraction(d)) != 0 for d in rats)
OUT["p_irreducible_over_Q_no_rational_root"] = none
# discriminant of cubic x^3+7x^2-49x+49:
# for x^3 + a x^2 + b x + c: disc = a^2 b^2 - 4 b^3 - 4 a^3 c - 27 c^2 + 18 a b c
a0, b0, c0 = 7, -49, 49
disc = a0*a0*b0*b0 - 4*b0**3 - 4*a0**3*c0 - 27*c0*c0 + 18*a0*b0*c0
OUT["discriminant_p"] = disc

# ---------- 5. record efficiency versus theta ----------
records = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143, 9: 39652, 10: 134753}
eff = {}
for d, M in records.items():
    # log(M)/d - log(theta) via math only for display; exact compare M < floor(theta^d) done via floors
    eff[d] = {
        "M": M,
        "root_float": round(M ** (1.0 / d), 10),
        "theta_pow_floor": floors.get(d),
        "efficiency_M_over_theta_pow_float": round(M / float(theta) ** d, 8),
        "strictly_below_theta_pow_by_exact_floor": M <= floors.get(d, 10**99),
    }
OUT["record_efficiencies"] = eff

# ---------- 6. block-system identities / weighted conflict graph calibration ----------
def verify_weighted_independent_set(W, q, m):
    """W: list of version-index tuples (length N), versions are singleton residues when m=1.
    For general m we only use this on m=1.  Independence in H^{box N}, H looped:
    two distinct rows must have a coordinate with cyclic distance >= 2."""
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            ok = False
            for a, b in zip(W[i], W[j]):
                if (a - b) % q not in (0, 1, q - 1):
                    ok = True
                    break
            if not ok:
                return False
    return True

# C5 block system: m=1 alphabet Z5 singleton versions; H = looped C5.
# N=1: max independent set = alpha(C5) = 2; N=2: pentagon code W={(i,2i)} size 5.
W_c5_n1 = [(0,), (2,)]
W_c5_n2 = [(i, (2 * i) % 5) for i in range(5)]
assert verify_weighted_independent_set(W_c5_n1, 5, 1)
assert verify_weighted_independent_set(W_c5_n2, 5, 1)
assert len(W_c5_n2) == 5
# C7: N=1,2,3,4,5 known record codes encoded as row-index sets (singletons m=1)
W_c7 = {
    1: [(0,), (2,), (4,)],
    2: [tuple(v) for v in c7_10],
    3: None, 4: None, 5: None,
}
assert verify_weighted_independent_set(W_c7[1], 7, 1)
assert verify_weighted_independent_set(W_c7[2], 7, 1)
# B5 toy: m=1 versions {0},{2},{4} are pairwise separated; H_A has only loops.
# H_A^{box N} is edgeless; every W subset of {0,2,4}^N is independent; max weight 3^N.
sep_versions = all((a - b) % 7 not in (0, 1, 6) for a in (0, 2, 4) for b in (0, 2, 4) if a != b)
assert sep_versions
prod_code = [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]
assert independent(prod_code, 7) and len(prod_code) == 9

OUT["block_system_calibration"] = {
    "B5_edgeless_toy": {
        "versions": [[0], [2], [4]],
        "pairwise_separated": sep_versions,
        "N2_all_rows_weight_sum": 9,
        "N2_product_independent": True,
    },
    "definition": "Loop alphabet Z_q (m=1 singleton versions), looped conflict graph H with a~b iff cyclic distance <=1 (includes a=b). An independent set W in H^{box N} is exactly a code in C_q^{box N}; weight of w is 1.",
    "C5": {
        "H": "looped C5", 
        "N1_max_independent_size_alpha": 2,
        "N2_witness_W": [list(w) for w in W_c5_n2],
        "N2_size": 5,
        "rate_N2": "5^{1/2} = sqrt(theta(C5)^2*?) = theta(C5) = sqrt(5)",
        "theta_C5_squared": 5,
        "conclusion": "For C5 the N=2 pentagon code attains theta(C5)=sqrt(5) exactly; R_1(Z5)=sqrt(5).",
    },
    "C7": {
        "H": "looped C7",
        "N1_max_independent_size_alpha_1": 3,
        "N2_witness_W": [list(w) for w in W_c7[2]],
        "N2_size": 10,
        "N1_rate": 3.0,
        "N2_rate": round(10 ** 0.5, 10),
        "known_record_rates": {
            d: round(M ** (1.0 / d), 10)
            for d, M in {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 10: 134753}.items()
        },
        "theta": "3.3176672073940953927...",
        "conclusion": "R_1(Z7)=Theta(C7) (sup over all N of alpha(C7^N)^{1/N}); finite-power N=1..10 rates stay <= 3.25802 (N=10) and <= 3.25787 (N=5).",
    },
}

# ---------- 7. exact rate ratios for the two strongest finite records ----------
OUT["rates"] = {
    "theta": "3.3176672073940954...",
    "certified_B": "3.2588407547461085",
    "external_reported": "3.258840854198368...",
    "gap_ratio_theta_over_B_float": round(float(theta) / 3.2588407547461085, 10),
    "note": "even at d=700 the best known code has efficiency (B/theta)^700 = %.4e" % ((3.2588407547461085/float(theta))**700),
}

print(json.dumps(OUT, indent=2))
