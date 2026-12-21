#!/usr/bin/env python3
"""Parse the public ShannonC7/TandonDataLower.lean radix-7 tries for the
Stage21C1 catalyst `baseR5` and reconstruct the 5 fibers of the independent
set V in C5 (Paley5) x C7^5 used by `c5_baseR5_het_lift`.

Read-only inputs: ShannonC7/TandonDataLower.lean, seeds/d5_M367.txt etc.
Outputs: baseR5_fibers.json in this directory.
"""
import json, re, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = HERE
for _ in range(8):
    ROOT = os.path.dirname(ROOT)
assert os.path.exists(os.path.join(ROOT, "ShannonC7/TandonDataLower.lean")), ROOT
DATA = os.path.join(ROOT, "ShannonC7/TandonDataLower.lean")

WANT = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]


class P:
    def __init__(self, s):
        self.s = s
        self.i = 0

    def ws(self):
        while self.i < len(self.s) and self.s[self.i] in " \t\r\n":
            self.i += 1

    def expr(self):
        self.ws()
        if self.s.startswith("(", self.i):
            self.i += 1
            e = self.expr()
            self.ws()
            assert self.s[self.i] == ")", (self.i, self.s[self.i:self.i+30])
            self.i += 1
            return e
        if self.s.startswith(".empty", self.i):
            self.i += 6
            return None
        if self.s.startswith(".leaf", self.i):
            self.i += 5
            return "LEAF"
        if self.s.startswith(".node", self.i):
            self.i += 5
            ch = []
            for _ in range(7):
                self.ws()
                if self.s[self.i] == "(":
                    self.i += 1
                    c = self.expr()
                    self.ws()
                    assert self.s[self.i] == ")"
                    self.i += 1
                else:
                    # bare atom
                    j = self.i
                    while self.i < len(self.s) and self.s[self.i] not in " \t\r\n()":
                        self.i += 1
                    tok = self.s[j:self.i]
                    if tok == ".empty":
                        c = None
                    elif tok == ".leaf":
                        c = "LEAF"
                    else:
                        raise ValueError(tok)
                ch.append(c)
            return ch
        raise ValueError(self.s[self.i:self.i+40])


def collect(node, depth, prefix, out):
    if node is None:
        return
    if depth == 0:
        assert node == "LEAF"
        out.append(tuple(prefix))
        return
    assert isinstance(node, list) and len(node) == 7
    for v in range(7):
        collect(node[v], depth - 1, prefix + [v], out)


def main():
    with open(DATA, encoding="utf-8") as fh:
        src = fh.read()
    sets = {}
    for name in WANT:
        m = re.search(r"^def " + re.escape(name) + r" : Trie7 5 := (.*)$", src, re.M)
        if not m:
            raise SystemExit("missing def " + name)
        text = m.group(1).strip()
        p = P(text)
        tree = p.expr()
        p.ws()
        assert p.i == len(text), (name, p.i, len(text))
        out = []
        collect(tree, 5, [], out)
        assert len(out) == len(set(out))
        sets[name] = sorted(out)
        print(name, len(out))

    # Stage21 baseR5Fibers : ZMod 5 -> Finset (Fin 5 -> ZMod 7)
    #  0 => baseR5.P .B  = tB5
    #  1 => baseR5.P .H  = tPH5
    #  2 => baseR5.P .A ∪ baseR5.P .N = tXV5 ∪ tX05
    #  3 => baseR5.P .D  = tXH5
    #  4 => baseR5.P .V  = tPV5
    fibers = {
        "0": sets["tB5"],
        "1": sets["tPH5"],
        "2": sorted(set(sets["tXV5"]) | set(sets["tX05"])),
        "3": sets["tXH5"],
        "4": sets["tPV5"],
    }
    sizes = {k: len(v) for k, v in fibers.items()}
    print("baseR5Fibers sizes:", sizes)
    assert sizes == {"0": 359, "1": 8, "2": 341, "3": 26, "4": 8}, sizes

    # also record the raw letter sets of baseR5 for provenance
    letters = {"B": "tB5", "H": "tPH5", "A": "tXV5", "N": "tX05", "D": "tXH5", "V": "tPV5", "S": "tS5"}

    out = {
        "source": "ShannonC7/TandonDataLower.lean (read-only) trie defs; Stage21Records.baseR5Fibers",
        "H": "C5 = Paley5 on ZMod 5, adjacency = difference in {1,4}",
        "fibers": fibers,
        "fiber_sizes": sizes,
        "letter_trie_sizes": {k: len(sets[v]) for k, v in letters.items()},
    }
    with open(os.path.join(HERE, "baseR5_fibers.json"), "w") as f:
        json.dump(out, f)

    # independent verification of the catalyst: V = mkC5FiberSet baseR5Fibers
    # is an independent set in C5 (Z5, edges +-1) x C7^5.
    def close7(a, b):
        d = (a - b) % 7
        return min(d, 7 - d) <= 1

    def close5(a, b):
        d = (a - b) % 5
        return d in (0, 1, 4)  # equal or adjacent in C5

    def conflicts(pa, pb):
        return close5(pa[0], pb[0]) and all(close7(x, y) for x, y in zip(pa[1:], pb[1:]))

    # (i) direct method
    pts = [(int(h),) + p for h in range(5) for p in fibers[str(h)]]
    allpts = []
    for h in range(5):
        for q in fibers[str(h)]:
            allpts.append((h,) + tuple(q))
    # within fiber check + cross adjacent fiber check (only adjacent need separation;
    # non-adjacent fibers have no C5 edge so no constraint)
    bad = []
    for i in range(len(allpts)):
        for j in range(i + 1, len(allpts)):
            if conflicts(allpts[i], allpts[j]):
                bad.append((allpts[i], allpts[j]))
                if len(bad) > 5:
                    break
        if len(bad) > 5:
            break
    print("catalyst conflict count:", len(bad), bad[:2])
    assert not bad
    out["catalyst_is_independent"] = True
    out["catalyst_vertex_count"] = len(allpts)
    with open(os.path.join(HERE, "baseR5_fibers.json"), "w") as f:
        json.dump(out, f)
    print("total catalyst vertices:", len(allpts))


if __name__ == "__main__":
    main()
