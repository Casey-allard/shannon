"""Check the finite C7 block certificates with Python standard-library integer arithmetic."""
from hashlib import sha256
from itertools import combinations, permutations, product
from math import cos, pi, prod, sqrt
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGE25 = HERE.parents[2] / "04_specialized_attacks/stage25_theta_c7" / "primal"
PINNED = {
    HERE / "cycle1_cert_out.json":
        "3cdd172a6a0e7f9271cf8d4fcf0edefa685b64054c91251f5cbcb8ddd1503dc0",
    STAGE25 / "c9_strike9c1_exact_theta_10_5_batch_out.json":
        "fe73e2fb43849c15ff5f823f638383333594d547989e0f32c8e2de5f00204a04",
}
P = 7
TERNARY = (-1, 0, 1)
V5 = set(product(range(P), repeat=5))
UNIT_COLUMNS = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
SCALE = 10**8
COS_LO = (SCALE, 62348980, -22252094, -90096887, -90096887, -22252094, 62348980)
COS_HI = (SCALE, 62348981, -22252093, -90096886, -90096886, -22252093, 62348981)


def pinned_json(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == PINNED[path], path
    return json.loads(data)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % P


def ternary_sums(columns):
    reached = {(0,) * len(columns[0])}
    for col in columns:
        reached = {
            tuple((x + sign*y) % P for x, y in zip(s, col))
            for s in reached for sign in TERNARY
        }
    return reached


def normalized_vector(x):
    return next((a for a in x if a), 0) == 1


def hyperplane_normals(holes):
    return sorted(h for h in V5 if normalized_vector(h) and all(dot(h, z) for z in holes))


def check_ef_blocks():
    path = HERE / "cycle1_cert_out.json"
    data = pinned_json(path)["thm_S26_B1"]["EF10_5_benchmarks"]
    expected = [
        [(122, (0, 0, 1, 1, 2)), (128, (1, 0, 0, 1, 0))],
        [(152, (1, 0, 0, 5, 1)), (174, (1, 0, 1, 0, 0))],
    ]
    assert len(data) == len(expected)
    for k, entry in enumerate(data):
        matrix = tuple(tuple(row) for row in entry["M"])
        for j, columns in enumerate((matrix, tuple(zip(*matrix)))):
            holes = V5 - ternary_sums(UNIT_COLUMNS + columns)
            count, normal = expected[k][j]
            assert len(holes) == count and normal in hyperplane_normals(holes)
            if j == 0:
                assert count == entry["Z_cnt"]
            orientation = "transpose" if j == 0 else "untransposed"
            print(f"EF {k+1} {orientation}: {count} holes, hyperplane normal {normal}")


def check_cosines():
    # Distinct ordered roots of the triple-angle/cyclotomic polynomial.
    def poly(n):
        return 8*n**3 + 4*n**2*SCALE - 4*n*SCALE**2 - SCALE**3

    for i in (1, 2, 3):
        assert poly(COS_LO[i])*poly(COS_HI[i]) < 0
    assert COS_HI[3] < COS_LO[2] < COS_HI[2] < COS_LO[1]


def check_spectral_certificate(holes, entries):
    # Character weights and cosine bounds both have denominator SCALE.
    coefficients = [(tuple(map(int, digits)), weight) for digits, weight in entries.items()]
    assert all(len(a) == 5 and any(a) and all(0 <= x < P for x in a)
               and type(w) is int and w > 0 for a, w in coefficients)
    residual_den = 10_000
    for z in holes:
        grouped = [0]*P
        for a, weight in coefficients:
            grouped[dot(a, z)] += weight
        lo = SCALE**2 + sum(w*c for w, c in zip(grouped, COS_LO))
        hi = SCALE**2 + sum(w*c for w, c in zip(grouped, COS_HI))
        assert -SCALE**2 <= lo*residual_den and hi*residual_den <= SCALE**2
    # Correct the residual at each nonedge, then add |holes| / residual_den at zero.
    numerator = (SCALE + sum(w for _, w in coefficients))*residual_den + len(holes)*SCALE
    denominator = SCALE*residual_den
    assert numerator < 7*denominator
    return numerator, denominator


def check_stage25_batch():
    data = pinned_json(STAGE25 / "c9_strike9c1_exact_theta_10_5_batch_out.json")["records"]
    witnesses = json.loads((HERE / "cycle2_block_fourier_weights.json").read_bytes())
    hyperplanes = 0
    verified_weights = set()
    for entry in data:
        name = entry["kind"]
        columns = [tuple((v // P**i) % P for i in range(5)) for v in entry["cols"]]
        holes = V5 - ternary_sums(columns)
        assert len(holes) == entry["N0"] and len(columns) == 10
        normals = hyperplane_normals(holes)
        if normals:
            assert name not in witnesses
            hyperplanes += 1
            print(f"{name}: {len(holes)} holes, {len(normals)} hyperplanes, normal {normals[0]}")
        else:
            bound = check_spectral_certificate(holes, witnesses[name])
            verified_weights.add(name)
            print(f"{name}: {len(holes)} holes, theta upper bound {bound[0]}/{bound[1]} < 7")
    assert len(data) == 18 and hyperplanes == 11 and verified_weights == set(witnesses)


def check_rank_one_example():
    reached = {
        tuple((x + 2*y) % P for x, y in zip(u, v)) + (sum(u) % P,)
        for u in product(TERNARY, repeat=3) for v in product(TERNARY, repeat=3)
    }
    lines = [
        a for a in product(range(P), repeat=4) if normalized_vector(a)
        and all(tuple(t*x % P for x in a) in reached for t in range(P))
    ]
    assert len({v[:3] for v in reached}) == P**3
    assert len(reached) == 637 and len(lines) == 14
    for a, b in combinations(lines, 2):
        assert any(tuple((s*x + t*y) % P for x, y in zip(a, b)) not in reached
                   for s, t in product(range(P), repeat=2))
    print("Rank-one example: 637 images, 14 lines, zero contained planes")


def check_tail_collisions():
    # Exhaust all two suffix columns in one dimension; include zeros and equal columns.
    base = (1, 2)
    prefix_image = ternary_sums([(v,) for v in base])
    assert len(prefix_image) == P
    for suffix in product(range(P), repeat=2):
        all_edges = [x for x in product(TERNARY, repeat=4) if dot(x, base + suffix) == 0]
        assert {x[2:] for x in all_edges} == set(product(TERNARY, repeat=2))
        assert len(all_edges) >= 9
    print("All 49 two-column suffixes passed the projected-edge count")


def row_reduce(matrix, pivot_columns):
    matrix = [list(row) for row in matrix]
    rank = 0
    for j in range(pivot_columns):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][j] % P), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][j], -1, P)
        matrix[rank] = [x*inverse % P for x in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank:
                coefficient = matrix[i][j]
                matrix[i] = [(a-coefficient*b) % P for a, b in zip(matrix[i], matrix[rank])]
        rank += 1
    return rank, matrix


def check_affinity_screen():
    alphabet = {0, 1, 2, 5, 6}
    assert [len(alphabet & {(x+j) % P for x in alphabet}) for j in range(P)] == [5, 4, 3, 3, 3, 3, 4]
    d = 4
    vandermonde = [[(i+1)**j % P for j in range(d)] for i in range(d)]
    augmented = [row + [int(i == j) for j in range(d)] for i, row in enumerate(vandermonde)]
    rank, reduced = row_reduce(augmented, d)
    assert rank == d
    inv_columns = list(zip(*(row[d:] for row in reduced)))
    signed = [[[signs[i]*int(j == perm[i]) for j in range(d)] for i in range(d)]
              for perm in permutations(range(d)) for signs in product((-1, 1), repeat=d)]
    amplitude = [abs(sum(cos(2*pi*x*t/P) for x in alphabet))/sqrt(35) for t in range(P)]
    scalar = sum(amplitude[x]*amplitude[2*x % P] for x in range(P))
    points = [(x, prod(amplitude[xi] for xi in x)) for x in product(range(P), repeat=d)]
    ratios = []
    for a, b in product(range(2, P), repeat=2):
        diagonal = (a, b, 1, 1)
        matrix = [[sum(v*w*h for v, w, h in zip(row, diagonal, col)) % P for col in inv_columns]
                  for row in vandermonde]
        distances = [row_reduce([[x-y for x, y in zip(row, other)] for row, other in zip(matrix, perm)], d)[0]
                     for perm in signed]
        assert min(distances) == 2
        affinity = sum(sx*prod(amplitude[dot(row, x)] for row in matrix) for x, sx in points)
        ratios.append((affinity / scalar**2, a, b))
    result, a, b = max(ratios)
    assert (a, b) in {(6, 3), (6, 5)} and abs(result - 0.44888802) < 1e-7
    print(f"Affinity screen: 25 matrices at exact rank distance two; largest floating ratio {result:.8f}")


if __name__ == "__main__":
    check_cosines()
    check_ef_blocks()
    check_stage25_batch()
    check_rank_one_example()
    check_tail_collisions()
    check_affinity_screen()
