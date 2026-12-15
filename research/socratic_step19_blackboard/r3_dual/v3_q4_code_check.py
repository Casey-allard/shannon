"""v3: standalone check of the d2 Q^4 code file (independence in the strong power of the pentagon
B-A-V-H-D-B, and total weight with B=37, A=19, V=8, H=8, D=26).  Shares no code with d2."""
import sys
wts = {"B": 37, "A": 19, "V": 8, "H": 8, "D": 26}
pos = {"B": 0, "A": 1, "V": 2, "H": 3, "D": 4}
path = sys.argv[1]
with open(path) as fh:
    head = fh.readline().strip()
    words = [ln.strip() for ln in fh if ln.strip()]
assert len(set(words)) == len(words)
def confusable(u, v):
    return all(((pos[a] - pos[b]) % 5) in (0, 1, 4) for a, b in zip(u, v))
bad = sum(1 for i in range(len(words)) for j in range(i + 1, len(words)) if confusable(words[i], words[j]))
tot = 0
for wd in words:
    p = 1
    for ch in wd:
        p *= wts[ch]
    tot += p
print(head)
print(f"words={len(words)} confusable pairs={bad} weight={tot}  (2089^2 = {2089**2})")
assert bad == 0
