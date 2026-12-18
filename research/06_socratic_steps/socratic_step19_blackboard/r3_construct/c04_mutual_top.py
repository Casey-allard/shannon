"""r3 constructor c04: maximise the expected mutual-top (2-cycle) fraction
    F = (2 rho / m) * sum_{a<j} x^{|P_j(a) u P_a(j)|},   x = 1 - rho,
over preference systems (one linear order per j on [m]\\{j}); P_j(a) = elements j ranks above a.
F is the exact expected fraction of a Bernoulli(rho) pattern S covered by mutual-top pairs
(a zone-determined matching).  Local search (adjacent swaps in one list), started from
the dyadic hierarchy, the 1D nearest-neighbour system on a cycle, and random systems.
usage: c04_mutual_top.py m rho iters seed start(dyadic|nn|rand)
"""
import sys, random, math
import numpy as np


def F_of(rank, m, x):
    # rank[j][a] = position of a in j's list (0 = top); pref sets via comparison
    tot = 0.0
    for j in range(m):
        for a in range(j + 1, m):
            Pj = rank[j] < rank[j][a]
            Pa = rank[a] < rank[a][j]
            u = np.logical_or(Pj, Pa)
            u[j] = False; u[a] = False
            tot += x ** int(u.sum())
    return tot


def pair_term(rank, j, a, x):
    Pj = rank[j] < rank[j][a]
    Pa = rank[a] < rank[a][j]
    u = np.logical_or(Pj, Pa); u[j] = False; u[a] = False
    return x ** int(u.sum())


def start_lists(m, kind, rng):
    lists = []
    if kind == "dyadic":
        for j in range(m):
            others = [a for a in range(m) if a != j]
            # sort by lca level then by a fixed tiebreak (xor distance)
            others.sort(key=lambda a: ((j ^ a).bit_length(), j ^ a))
            lists.append(others)
    elif kind == "nn":
        for j in range(m):
            others = [a for a in range(m) if a != j]
            others.sort(key=lambda a: (min((a - j) % m, (j - a) % m), (a - j) % m))
            lists.append(others)
    else:
        for j in range(m):
            others = [a for a in range(m) if a != j]
            rng.shuffle(others); lists.append(others)
    return lists


def main():
    m = int(sys.argv[1]); rho = float(sys.argv[2]); iters = int(sys.argv[3]); seed = int(sys.argv[4]); kind = sys.argv[5]
    x = 1 - rho
    rng = random.Random(seed)
    lists = start_lists(m, kind, rng)
    rank = np.full((m, m), 10 ** 6, dtype=np.int64)
    for j in range(m):
        for i, a in enumerate(lists[j]): rank[j][a] = i
        rank[j][j] = 10 ** 6
    T = np.zeros((m, m))
    for j in range(m):
        for a in range(j + 1, m):
            T[j, a] = T[a, j] = pair_term(rank, j, a, x)
    S = T.sum() / 2
    print("start", kind, "F", 2 * rho / m * S, flush=True)
    best = S
    for it in range(iters):
        j = rng.randrange(m); i = rng.randrange(min(m - 2, 3 * int(1 / rho) + 4))
        a, b = lists[j][i], lists[j][i + 1]
        # swap a,b in j's list; affected pair terms: (j, *) and (c, j)?? only P_j changes, which enters
        # pairs (j, c) for all c (through P_j(c)) and pairs (c, d) never. Also P_j appears in pair (j,c).
        lists[j][i], lists[j][i + 1] = b, a
        rank[j][a], rank[j][b] = i + 1, i
        old = T[j].copy()
        newrow = np.array([pair_term(rank, j, c, x) if c != j else 0.0 for c in range(m)])
        delta = newrow.sum() - old.sum()
        temp = 1e-4 * (1 - it / iters) + 1e-9
        if delta >= 0 or rng.random() < math.exp(delta / temp):
            T[j, :] = newrow; T[:, j] = newrow; S += delta
            if S > best: best = S
        else:
            lists[j][i], lists[j][i + 1] = a, b
            rank[j][a], rank[j][b] = i, i + 1
        if it % 20000 == 0:
            print(it, "F", 2 * rho / m * S, "best", 2 * rho / m * best, flush=True)
    print("final F", 2 * rho / m * S, "best", 2 * rho / m * best)


if __name__ == "__main__":
    main()
