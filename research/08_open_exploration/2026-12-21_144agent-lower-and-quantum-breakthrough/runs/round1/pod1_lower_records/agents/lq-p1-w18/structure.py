"""Print slice structure of d=8 seed."""
import os
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    n, d = P.shape
    # prefix pair count matrix x0,x1
    C = np.zeros((7, 7), dtype=int)
    for a, b in P[:, :2]:
        C[a, b] += 1
    print("count matrix (x0 rows, x1 cols):")
    print(C)
    # prefix triple list
    keys3 = P[:, 0] * 49 + P[:, 1] * 7 + P[:, 2]
    u, c = np.unique(keys3, return_counts=True)
    print("num triples:", len(u))
    print("triple counts sorted desc:", sorted(c.tolist(), reverse=True)[:40])
    # show triples grouped by (x0,x1)
    for a in range(7):
        for b in range(7):
            m = (P[:, 0] == a) & (P[:, 1] == b)
            if m.sum() == 0:
                continue
            k3 = P[m, 2]
            uu, cc = np.unique(k3, return_counts=True)
            if len(uu) <= 7:
                print("pair(%d,%d) n=%d x2 counts: %s" % (a, b, m.sum(), dict(zip(uu.tolist(), cc.tolist()))))
            else:
                print("pair(%d,%d) n=%d x2 distinct=%d" % (a, b, m.sum(), len(uu)))
    # check: does last coordinate distribution conditional on x2,x3.. have patterns?
    # distinct (x2..x7) tuples per prefix (x0,x1)?
    for a in range(7):
        for b in range(7):
            m = (P[:, 0] == a) & (P[:, 1] == b)
            if m.sum() == 0:
                continue
            sub = P[m][:, 2:]
            key = sub @ (7 ** np.arange(6))
            print("pair(%d,%d): n=%d unique rest=%d" % (a, b, m.sum(), len(np.unique(key))))
    # how many distinct suffixes overall?
    suff6 = P[:, 2:] @ (7 ** np.arange(6))
    print("unique suffix6:", len(np.unique(suff6)), "of", n)
    # multiplicity histogram of suffix6
    uu, cc = np.unique(suff6, return_counts=True)
    print("suffix6 multiplicity hist:", np.bincount(cc).tolist())
    # suffix 7 (x1..x7)
    suff7 = P[:, 1:] @ (7 ** np.arange(7))
    print("unique suffix7:", len(np.unique(suff7)), "of", n)
    # first 1 coords counts already known. Check fibers over (x0,x1,x2) again.
    # check affine relations among coords? e.g. is x0 = something?
    # pair of coordinate values distribution for (x0,x1) allowed pairs
    allowed = [(a, b) for a in range(7) for b in range(7) if C[a, b] > 0]
    print("allowed pairs:", allowed)


if __name__ == "__main__":
    main()
