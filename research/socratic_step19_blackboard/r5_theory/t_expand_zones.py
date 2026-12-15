"""Seat T: expand a k-zone skeleton/pattern code file ("g0|l1|g1|...|gt || ..." per line) into explicit
words.  Zone lengths given on the command line.  Independent of every builder.
usage: t_expand_zones.py codefile m1,m2,... outfile
"""
import sys, itertools


def realise(sk, m):
    parts = sk.strip().split("|")
    g = parts[0::2]; lam = parts[1::2]
    l = len(lam)
    out = []
    if l > m:
        return out
    for sup in itertools.combinations(range(m), l):
        w = []; j = 0
        for t in range(m):
            if j < l and sup[j] == t:
                w.append(lam[j]); j += 1
            else:
                w.append(g[j])
        out.append("".join(w))
    return out


def main():
    fn, ms, outf = sys.argv[1], [int(x) for x in sys.argv[2].split(",")], sys.argv[3]
    words = []
    with open(fn) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            zs = [z.strip() for z in line.split("||")]
            assert len(zs) == len(ms), line
            sets = [realise(z, m) for z, m in zip(zs, ms)]
            for tup in itertools.product(*sets):
                words.append("".join(tup))
    with open(outf, "w") as fh:
        fh.write("\n".join(words) + "\n")
    print(f"{len(words)} words, {len(set(words))} distinct")


if __name__ == "__main__":
    main()
