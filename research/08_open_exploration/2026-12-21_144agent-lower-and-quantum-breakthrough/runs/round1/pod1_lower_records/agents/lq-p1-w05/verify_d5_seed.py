"""Two-method exact verifier for the read-only d=5 M=367 seed (best verified M).

Method A: exact big-integer bitmask.  Each point's closed conflict neighborhood
  {p + {-1,0,1}^5} is encoded as a 16807-bit Python integer; point q conflicts
  with p iff bit q is set in mask(p).  All pairs checked.
Method B: direct cyclic-coordinate Chebyshev conflict test on integer points.
Also prints the exact Fraction comparison showing 367 < baseline^5 < 368 and
SHA-256 hashes of the seed file and canonical sorted coordinates.
"""
import hashlib
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d5_M367.txt")
BASELINE = Fraction("3.2588407547461085")


def load(path):
    pts = []
    with open(path, "rb") as f:
        raw = f.read()
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append(tuple(int(t) for t in s.split()))
    return pts, raw


def vid(p):
    idx = 0
    for a in p:
        idx = idx * 7 + a
    return idx


def cdist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)


def method_a_bitmask(pts):
    masks = []
    for p in pts:
        m = 0
        for d0 in (-1, 0, 1):
            a0 = (p[0] + d0) % 7
            for d1 in (-1, 0, 1):
                a1 = (p[1] + d1) % 7
                for d2 in (-1, 0, 1):
                    a2 = (p[2] + d2) % 7
                    for d3 in (-1, 0, 1):
                        a3 = (p[3] + d3) % 7
                        for d4 in (-1, 0, 1):
                            a4 = (p[4] + d4) % 7
                            m |= 1 << (((((a0 * 7 + a1) * 7 + a2) * 7 + a3) * 7 + a4))
        masks.append(m)
    n = len(pts)
    vids = [vid(p) for p in pts]
    conflicts = 0
    for i in range(n):
        for j in range(n):
            if i != j and ((masks[i] >> vids[j]) & 1):
                conflicts += 1
    return conflicts


def method_b_direct(pts):
    n = len(pts)
    conflicts = 0
    for i in range(n):
        for j in range(i + 1, n):
            if all(cdist(pts[i][k], pts[j][k]) <= 1 for k in range(5)):
                conflicts += 1
    return conflicts


def main():
    pts, raw = load(SEED)
    n = len(pts)
    assert len(set(pts)) == n, "duplicate points"
    assert all(len(p) == 5 and all(0 <= x <= 6 for x in p) for p in pts)
    ca = method_a_bitmask(pts)
    cb = method_b_direct(pts)
    sha_file = hashlib.sha256(raw).hexdigest()
    canon = "\n".join(" ".join(map(str, p)) for p in sorted(pts)).encode()
    sha_canon = hashlib.sha256(canon).hexdigest()
    b5 = BASELINE ** 5
    print("seed path:", SEED)
    print("M =", n)
    print("method A (big-int bitmask) conflicts:", ca)
    print("method B (direct cyclic Chebyshev) conflicts:", cb)
    print("zero_conflict:", ca == 0 and cb == 0)
    print("seed file sha256:", sha_file)
    print("canonical sorted-coordinates sha256:", sha_canon)
    print("baseline^5 =", float(b5), "exact interval: 367 <= baseline^5 < 368:",
          Fraction(367) <= b5 < Fraction(368))
    print("367^(1/5) =", float(Fraction(367) ** Fraction(1, 5)))
    print("368^(1/5) =", 368 ** 0.2)
    print("best verified M =", n, "(no 368-point witness found; 368 is the minimal")
    print("integer needed to beat the certified baseline 3.2588407547461085)")


if __name__ == "__main__":
    main()
