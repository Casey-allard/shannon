"""Check mixed erasure costs on the public 367-word witness, using integers."""
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("assertions required")

root = Path(__file__).resolve().parents[4]
words = json.loads((root / "external/c7_proof_bundle/certificates/witness_k5_367.json").read_text())["words"]
assert len(words) == 367 and all(len(x) == 5 and set(x) <= set(range(7)) for x in words)


def separation(x, y):
    return sum(1 << j for j, (a, b) in enumerate(zip(x, y)) if (a-b) % 7 in (2, 3, 4, 5))


sep = [[separation(x, y) for y in words] for x in words]
assert all(row.count(0) == 1 for row in sep)
moves = {1: [], 2: []}
for i, row in enumerate(sep):
    for mask in range(32):
        if mask.bit_count() in moves:
            lost = sum(1 << j for j, diff in enumerate(row) if not diff & ~mask)
            moves[mask.bit_count()].append((i, mask, lost))


def check(t, u):
    best = len(words)
    # For a homogeneous quartet, use T < 3.318 and 3.318^2 < 11.01.
    limit = (4 * (3318 if t == 1 else 11010)) // 1000
    earlier = []
    for a, (i, mask, lost) in enumerate(moves[t]):
        near = set()
        for b, (j, other, cost) in enumerate(moves[u]):
            if t == u and b >= a:
                break
            if sep[i][j] & ~(mask | other):
                size = (lost | cost).bit_count()
                best = min(best, size)
                if t == u and size <= limit:
                    near.add(b)
        if t == u:
            for b in near:
                for c in near & earlier[b]:
                    for d in near & earlier[b] & earlier[c]:
                        assert (lost | moves[t][b][2] | moves[t][c][2] | moves[t][d][2]).bit_count() > limit
            earlier.append(near)
    return best


assert [min(x.bit_count() for _, _, x in moves[t]) for t in (1, 2)] == [6, 23]
assert [check(t, u) for t, u in [(1, 1), (1, 2), (2, 2)]] == [12, 28, 42]
print("367 witness verified. Singles 6,23. Pairs 12,28,42. Homogeneous quartets excluded.")

counts = [sum(x[0] == i for x in words) for i in range(7)]
assert sum(c*c for c in counts) == 19267
assert 2*sum(c*counts[i-1] for i, c in enumerate(counts)) == 38464
# s is the root in (1/2, 3/5) of the decreasing cubic.
a, b = 55495, 100000
assert a**3 - 2*a*a*b - a*b*b + b**3 > 0
assert 3317*(19267*b + 38464*a) > 1000*367**2*b
