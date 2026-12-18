"""Lead-side independent check of Track P (no code shared with track_p/).
H6: pentagon B-A-V-H-D-B plus pendant N on B. Two words clash iff every
coordinate is equal or adjacent. Skeleton (light, marks): words
marks[0]* light[0] marks[1]* ... light[t-1] marks[t]* of length m."""
import sys, json, itertools
import numpy as np
L = "BAVHDN"
idx = {c: i for i, c in enumerate(L)}
wt = [359, 19, 8, 8, 26, 322]
E = [("B","A"),("A","V"),("V","H"),("H","D"),("D","B"),("B","N")]
C = np.eye(6, dtype=bool)
for a, b in E:
    C[idx[a], idx[b]] = C[idx[b], idx[a]] = True

def words_of(light, marks, m):
    t = len(light)
    if t > m: return
    for comp in itertools.product(range(m - t + 1), repeat=t + 1):
        if sum(comp) != m - t: continue
        s = []
        for k in range(t + 1):
            s.append(marks[k] * comp[k])
            if k < t: s.append(light[k])
        yield "".join(s)

def check(words):
    A = np.array([[idx[c] for c in w] for w in words], dtype=np.int8)
    n = len(A)
    bad = 0
    for i in range(n - 1):
        ok = np.ones(n - i - 1, dtype=bool)
        for p in range(A.shape[1]):
            ok &= C[A[i, p], A[i+1:, p]]
        bad += int(ok.sum())
    return bad

def weight(words):
    tot = 0
    for w in words:
        x = 1
        for c in w: x *= wt[idx[c]]
        tot += x
    return tot

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "list":
        with open(sys.argv[2]) as f: rows = [l.split() for l in f if l.strip()]
        ws = [r[0] for r in rows]; claimed = sum(int(r[1]) for r in rows)
        print("words", len(ws), "distinct", len(set(ws)), "conflicts", check(ws),
              "W", weight(ws), "claimed", claimed)
    else:
        with open(sys.argv[2]) as f: fam = json.load(f)
        m = int(sys.argv[3])
        ws = sorted({w for l, mk in fam["chosen"] for w in words_of(l, mk, m)})
        W = weight(ws)
        print("m", m, "words", len(ws), "conflicts", check(ws), "W", W,
              "claimed", fam["W"].get(str(m)), "rate", W ** (1.0 / m) if W < 10**300 else None)
