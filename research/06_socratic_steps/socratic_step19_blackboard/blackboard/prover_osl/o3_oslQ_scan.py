"""Scan B-dominant cores q (q_B >= max others) for failure of OSL(G) with G = Q itself (weights q),
i.e. failure of exact PP at m = 2.  Uses n-independence: deficit = alpha(QxQ) + N alpha(Q) - alpha(QxH_N), N large."""
import itertools, sys
from o1_mwis import osl_check, bits

C5 = [{1, 4}, {0, 2}, {1, 3}, {2, 4}, {3, 0}]
if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    fails = 0; tot = 0
    for q in itertools.product(range(1, top + 1), repeat=5):
        if q[0] < max(q[1:]): continue
        tot += 1
        aH, rhs, aQ, aG, sQ, V = osl_check(C5, list(q), list(q), 10 ** 6)
        if rhs != aH:
            fails += 1
            if fails <= 15:
                print("OSL(Q) FAILS q=(B,A,V,H,D)=", q, "deficit", rhs - aH, "alpha(Q^2)", aQ, "alpha(Q)", aG,
                      "code", [V[k] for k in bits(sQ)], flush=True)
    print("B-dominant cores scanned:", tot, " OSL(Q) failures:", fails)
