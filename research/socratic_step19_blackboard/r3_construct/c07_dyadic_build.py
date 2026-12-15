"""r3 constructor c07: explicit H6^m code (m = 2^k) of the DYADIC MUTUAL-TOP ("cherry") family.

Preference system: binary hierarchy on [m]; j prefers its own dyadic block first.  The mutual-top
pairs of a pattern S are the cherries of the induced tree (pairs {a,j} whose lca-subtree meets S
in exactly {a,j}).  Per-pattern code C_S = Lovasz{AV,VD,HA,DH,BB} on every cherry x {B, V*} on the
unmatched elements, where V* is allowed only when the element's first non-empty sibling block
contains >= 2 lights (zone-certified anchor), or when the element is alone in [m].

Word-level recursion on dyadic blocks (types):
  E  : no light (filled later: N if inside a light's zone, else B)
  1  : exactly one light at p, rest of block N   (open: future cherry endpoint or anchored V)
  2+ : >= 2 lights, closed
Merges: (1,1)->cherry (Lovasz letters in position order), (1,2+)->lone must be V,
        (E,1)->E becomes N, (E,2+)->E becomes B, root type 1 needs letter V.
usage: c07_dyadic_build.py k  -> writes codes/dyadic_m{2^k}.txt  ("word weight" per line)
"""
import sys, os, math

W = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}
LOV = {("A", "V"), ("V", "D"), ("H", "A"), ("D", "H")}


def build(n):
    """return (ones, multi) for a block of size n: ones = list of (pos, letter) (word = N^n with
    that letter), multi = list of closed words (strings)."""
    if n == 1:
        return [(0, l) for l in "AVHD"], []
    h = n // 2
    o1, m1 = build(h)
    o2, m2 = build(n - h)
    ones = [(p, l) for p, l in o1] + [(h + p, l) for p, l in o2]
    multi = []
    def one_word(sz, p, l):
        return "N" * p + l + "N" * (sz - p - 1)
    # (1,1) cherries
    for p, a in o1:
        for q, b in o2:
            if (a, b) in LOV:
                multi.append(one_word(h, p, a) + one_word(n - h, q, b))
    # (1,2+): lone must be V
    for p, a in o1:
        if a == "V":
            for w in m2:
                multi.append(one_word(h, p, a) + w)
    for w in m1:
        for q, b in o2:
            if b == "V":
                multi.append(w + one_word(n - h, q, b))
    # (2+,2+)
    for w1 in m1:
        for w2 in m2:
            multi.append(w1 + w2)
    # (E,2+), (2+,E): E filled with B
    for w in m2:
        multi.append("B" * h + w)
    for w in m1:
        multi.append(w + "B" * (n - h))
    return ones, multi


def main():
    k = int(sys.argv[1]); m = 2 ** k
    ones, multi = build(m)
    words = ["B" * m] + ["N" * p + "V" + "N" * (m - p - 1) for p, l in ones if l == "V"] + multi
    assert len(set(words)) == len(words)
    os.makedirs("codes", exist_ok=True)
    tot = 0
    with open("codes/dyadic_m%d.txt" % m, "w") as f:
        for w in words:
            x = math.prod(W[c] for c in w)
            tot += x
            f.write("%s %d\n" % (w, x))
    print("m", m, "words", len(words), "W", tot, "rate", math.exp(math.log(tot) / m))


if __name__ == "__main__":
    main()
