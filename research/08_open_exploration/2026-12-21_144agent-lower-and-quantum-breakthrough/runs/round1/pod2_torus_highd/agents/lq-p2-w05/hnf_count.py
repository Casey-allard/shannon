#!/usr/bin/env python3
"""Count row-HNF sublattices of index M in Z^d (small d/M)."""
import sys


def hnf_diag_triples(M, d):
    # yield tuples of positive integers (diag entries) with product M
    if d == 1:
        yield (M,)
        return
    for x in range(1, M + 1):
        if M % x == 0:
            for rest in hnf_diag_triples(M // x, d - 1):
                yield (x,) + rest


def count_hnf(M, d):
    tot = 0
    for diag in hnf_diag_triples(M, d):
        # entries h_ij (i<j) reduced mod h_jj
        prod = 1
        for j in range(1, d):
            for i in range(j):
                prod *= diag[j]
        tot += prod
    return tot

if __name__ == "__main__":
    d = int(sys.argv[1])
    for M in [int(x) for x in sys.argv[2:]]:
        print(d, M, count_hnf(M, d))
