"""r3 independent verifier (shares no code with any builder or with verify/v_trackp.py).
Graph H6: 5-cycle B-A-V-H-D-B plus N adjacent only to B.  Two distinct words of equal length are
in conflict iff at every coordinate their letters are equal or adjacent.
Method: letter-trie; for each word, DFS through the trie following only letters confusable with the
word's letter at that depth; any other complete word reached is a conflict.
usage: v_r3.py <file with 'word weight' lines>"""
import sys

WEIGHT = dict(B=359, A=19, V=8, H=8, D=26, N=322)
RING = "BAVHD"
OK = {}
for u in "BAVHDN":
    s = {u}
    if u in RING:
        i = RING.index(u)
        s |= {RING[(i + 1) % 5], RING[(i - 1) % 5]}
        if u == "B":
            s.add("N")
    else:
        s.add("B")
    OK[u] = s


def main(path):
    words, claimed = [], 0
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if not t: continue
            words.append(t[0]); claimed += int(t[1])
    L = len(words[0])
    assert all(len(w) == L for w in words), "length mismatch"
    assert len(set(words)) == len(words), "duplicate words"
    trie = {}
    for idx, w in enumerate(words):
        node = trie
        for ch in w:
            node = node.setdefault(ch, {})
        node["#"] = idx
    conflicts = 0
    for idx, w in enumerate(words):
        stack = [(trie, 0)]
        while stack:
            node, d = stack.pop()
            if d == L:
                if node["#"] != idx: conflicts += 1
                continue
            for ch in OK[w[d]]:
                nxt = node.get(ch)
                if nxt is not None:
                    stack.append((nxt, d + 1))
    total = 0
    for w in words:
        p = 1
        for ch in w: p *= WEIGHT[ch]
        total += p
    print("file", path, "m", L, "words", len(words), "conflicting_pairs", conflicts // 2,
          "W", total, "claimed", claimed, "match", total == claimed)


if __name__ == "__main__":
    main(sys.argv[1])
