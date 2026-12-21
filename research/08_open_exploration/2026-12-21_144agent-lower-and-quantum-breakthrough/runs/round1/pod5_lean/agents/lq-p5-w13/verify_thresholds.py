#!/usr/bin/env python3
"""Exact integer verification of the TARGETS.md threshold table (no floats).

The threshold M_d is the least integer M with  M > (Bnum/10^16)^d, i.e.
    M * 10^(16*d) > Bnum^d.
Hence the two exact integer facts for each d are:
    (M_d - 1) * 10^(16*d) < Bnum^d   (M_d - 1 does NOT beat the baseline)
    Bnum^d < M_d * 10^(16*d)         (M_d DOES beat the baseline)
Note: the prompt's displayed inequalities with an extra ^d on M_d reduce to
(M_d-1) < B and B < M_d, which are not the threshold statement; the lower one
is false.  See note printed below.
"""
B = 32588407547461085          # baseline numerator over 10^16
S = 10 ** 16
THRESH = {
    5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
    11: 440246, 12: 1434689, 13: 4675422, 14: 15236456, 15: 49653182,
    16: 161811813,
}
ok = True
print("baseline B =", B, "/", S)
for d, M in sorted(THRESH.items()):
    rhs = B ** d
    lo = (M - 1) * S ** d
    hi = M * S ** d
    lower = lo < rhs          # M-1 does NOT beat baseline
    upper = rhs < hi          # M beats baseline
    ok = ok and lower and upper
    print(f"d={d:2d} M={M:9d}  (M-1)*10^(16d) < B^d : {str(lower):5s}   B^d < M*10^(16d) : {str(upper):5s}   gap_lo_digits={len(str(rhs-lo))} gap_hi_digits={len(str(hi-rhs))}")

print()
print("Literal prompt form with extra ^d on M (shows it is NOT the threshold):")
for d in (5, 6, 7):
    M = THRESH[d]
    print(f"  d={d}: (M-1)^d*10^(16d) < B^d is {((M-1)**d * S**d < B**d)},  B^d < M^d*10^(16d) is {(B**d < M**d * S**d)}")

print()
# d=4: 112 does not beat baseline; 113 would be the minimal integer threshold.
d4_112 = 112 * 10 ** 64 < B ** 4
d4_113 = B ** 4 < 113 * 10 ** 64
d4_108 = 108 * 10 ** 64 < B ** 4
print("d=4  112*10^64 < B^4 :", d4_112)
print("d=4  B^4 < 113*10^64 :", d4_113)
print("d=4  108*10^64 < B^4 :", d4_108)
print("d=4  (literal prompt form) 112^4*10^64 < B^4 :", 112 ** 4 * 10 ** 64 < B ** 4)
ok = ok and d4_112 and d4_113 and d4_108

# Cross-check against 80-digit Decimal roots from TARGETS.md
from decimal import Decimal, getcontext
getcontext().prec = 80
base = Decimal(B) / Decimal(S)
print()
for d, M in sorted(THRESH.items()):
    r = Decimal(M) ** (Decimal(1) / Decimal(d))
    rprev = Decimal(M - 1) ** (Decimal(1) / Decimal(d))
    print(f"d={d:2d} (M-1)^(1/d)={rprev:.12f} < base={base:.16f} < M^(1/d)={r:.12f}  margins: {base-rprev:.3e}, {r-base:.3e}")
print()
print("ALL_TRUE =", ok)
raise SystemExit(0 if ok else 1)
