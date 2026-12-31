P = 29
W = 7  # primitive 7th root of unity mod 29
assert pow(W, 7, P) == 1 and W % P != 1

K = {(0, 0)} | {(x, y) for x in range(7) for y in range(7) if x in (3, 4) or y in (3, 4)}
assert len(K) == 25

DELTAS = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]


def rank_mod(mat, p=P):
    M = [[v % p for v in row] for row in mat]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(v * inv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


for j in (1, 2, 3):
    d = (3, j)
    S = sorted(b for b in K if ((b[0] + d[0]) % 7, (b[1] + d[1]) % 7) in K)

    # 1) Full 9-row rank test mod 29
    A = [
        [pow(W, (b[0] * dx + b[1] * dy) % 7, P) for b in S]
        for (dx, dy) in DELTAS
    ]
    r_full = rank_mod(A)
    assert r_full == 9
    print(d, len(S), r_full)
