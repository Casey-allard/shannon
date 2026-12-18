"""All cores q in [1,top]^5: which fail OSL(Q) (exact PP at m=2)?  Report failures grouped by B-rank."""
import itertools, sys
from o1_mwis import osl_check
C5 = [{1, 4}, {0, 2}, {1, 3}, {2, 4}, {3, 0}]
if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    fails = []; tot = 0
    for q in itertools.product(range(1, top + 1), repeat=5):
        tot += 1
        aH, rhs, aQ, aG, sQ, V = osl_check(C5, list(q), list(q), 10 ** 6)
        if rhs != aH: fails.append((q, rhs - aH))
    print("scanned", tot, "failures", len(fails))
    for q, d in fails[:40]:
        print("  q(B,A,V,H,D)=", q, "deficit", d, " qB>=max(qA,qD):", q[0] >= max(q[1], q[4]),
              " qB>=max(qV,qH):", q[0] >= max(q[2], q[3]))
