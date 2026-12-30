"""Integer certificates for all three cuts in CYCLE_EXTENSION.md."""
from itertools import product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

# Rows indexed by b-a, c-a, entries d-a. Only c-a in 2,3,4,5.
tables = [
    [
        [357844, 110668, -851269, -443588, -151722, 22584, 85449],
        [-75324, -482405, -104627, 325485, 60064, 314817, 32353],
        [-72088, 35414, 317830, 65717, 321126, -96325, -487622],
        [349621, 82839, 19832, -143228, -445790, -851497, 107138],
        [-520553, -629904, 111447, -187244, 122616, -43188, -127908],
        [-54297, 285322, -16819, -102108, 202451, -156734, -181446],
        [246488, -55857, -92202, 148764, 63169, 199998, 124385],
        [196769, 181970, 227166, -11037, 149373, -446331, -189955],
        [-110155, -520878, 347205, 194440, 90148, 128031, 339419],
        [365466, 4572, 295843, -496792, 124368, -24548, -210159],
        [6986, -64114, 151259, -85129, 316975, -148678, -12063],
        [78568, -370407, 27337, -144438, -6422, -165047, 130015],
        [343370, -129803, 96151, 183556, -378865, 24060, 36727],
        [-153283, 368610, -49507, -74510, 246116, -4135, -102277],
        [-110344, 26392, -68939, -55348, 31264, -180494, -212114],
        [117451, 9715, -198815, 38622, 224298, 30932, -33942],
        [117315, -51117, 31964, 220128, 25676, -208593, 17885],
        [-102478, -212240, -173259, 36630, -58626, -52047, 29309],
        [-160555, -107890, 10714, 249345, -71072, -61107, 366804],
        [344153, 37114, -962, -382586, 181969, 86660, -132619],
        [107046, 112887, -131846, -14051, -116235, 28357, -377286],
        [-12935, -13502, -164011, 320647, -99301, 145783, -60125],
        [366427, -208755, 7933, 115344, -481234, 280592, 15092],
        [-112144, 344813, 117460, 94824, 187534, 362205, -523483],
        [188565, -186716, -442792, 146870, -5696, 224749, 181634],
        [243756, 107868, 202896, 59535, 150847, -88491, -54340],
        [-57303, -183564, -159765, 199929, -99018, -14575, 285722],
        [-522233, -132623, -29056, 123250, -187336, 108930, -630768],
    ],
    [
        [286267, -204956, -666368, -413008, -131543, 50849, -82602],
        [-70588, -319848, 5047, 233397, 81000, 96134, 33371],
        [-74847, 33703, 101422, 82090, 235046, 6251, -325598],
        [258963, -81685, 51444, -103321, -414936, -675704, -210031],
        [-653120, -467891, -68155, 33471, 52512, -62835, 105440],
        [146418, 193980, -58027, -61197, 169362, -20699, -202281],
        [-41905, -3490, 113884, 82579, -36009, 96240, 92268],
        [208118, 167928, 43769, 92199, 107558, -266748, -174203],
        [-522149, 58116, 285013, 93094, 8509, 36583, 237392],
        [99731, 287408, -224400, 31118, -138877, -40117, -43816],
        [-63569, -109961, 108192, -50758, 21466, -61977, 102924],
        [8631, 18123, 20103, 539, -17657, 82945, -37664],
        [-71581, -102901, -30974, 61284, -20831, 23042, -24675],
        [127194, 8831, -26910, -20807, 67387, -4439, -42008],
        [-5562, 31870, 35404, -47386, 8205, -27064, -57337],
        [138170, -49554, -19206, -5196, 58915, -43996, -7437],
        [112010, -15629, -40248, 67440, -7478, -31237, -13914],
        [-11743, -59384, -24615, 6512, -41521, 34545, 40197],
        [125204, -46069, 2427, 74431, -23753, -25818, 7361],
        [-67788, -27740, -2309, -27375, 61540, -30104, -103188],
        [7676, -26633, 65611, -2542, 6149, 14868, 24754],
        [-74448, 77854, -47615, 11486, -46393, 96390, -106804],
        [98652, -40478, -48719, -116853, 19374, -214301, 287166],
        [-523348, 240603, 43883, -14466, 105752, 280952, 62315],
        [199228, -162306, -266309, 102169, 101171, 49701, 157253],
        [-46892, 85607, 95675, -33934, 82962, 121791, -1703],
        [131684, -202592, -24839, 169060, -69357, -59136, 205248],
        [-651013, 104450, -65833, 53981, 23156, -59525, -461640],
    ],
]


def positive_definite(A):
    """Fraction-free elimination, all leading principal determinants positive."""
    last = 1
    for j, row in enumerate(A):
        p = row[j]
        assert p > 0
        for b in A[j+1:]:
            for k in range(j+1, len(A)):
                b[k], rem = divmod(p*b[k] - b[j]*row[k], last)
                assert not rem
        last = p


def check_norm(rows):
    # Round entries to 1e-6. Including algebraic input error, each
    # entry changes by <1e-6. Spectral error <=49e-6 before normalization.
    B = [[round(v*10**6) for v in row] for row in rows]
    bound = 4451000
    assert F(bound+49, 10**6) < (1+2*u)**2 - F(1, 10**12)
    positive_definite([[bound**2*(i == j)-sum(a*b for a, b in zip(x, y))
                        for j, y in enumerate(B)] for i, x in enumerate(B)])


s = F(900968867902419126, 10**18)
eps = F(1, 10**18)


def cubic(x):
    return 8*x**3-4*x**2-4*x+1


assert cubic(s) < 0 < cubic(s+eps)
u = 1/(2*s)
g = [1, 1, 1/s-2*s, 4*s*s-3, 4*s*s-3, 1/s-2*s, 1]
v = [1, u, 0, 0, 0, 0, u]
P = list(product(range(7), repeat=2))
vv = sum(v[b-d]**2 for b, d in P)
for extra, table in enumerate(tables):
    assert len(table) == 28 and all(len(row) == 7 for row in table)
    assert max(abs(z) for row in table for z in row) <= 10**6
    H = {}
    for a, c in P:
        if v[a-c]:
            for b, d in P:
                H[a,b,c,d] = g[a-d]*g[b-c]*g[b-d]*g[a-b]**extra
        else:
            row = [F(table[4*((b-a)%7)+(c-a)%7-2][(d-a)%7], 10**6) for b, d in P]
            projection = sum(x*v[b-d] for x, (b, d) in zip(row, P))/vv
            for x, (b, d) in zip(row, P):
                H[a,b,c,d] = x-projection*v[b-d]
                assert abs(H[a,b,c,d]) < F(96, 100)
    check_norm([[H[a,b,c,d] for c, d in P] for a, b in P])
    check_norm([[H[a,b,c,d] for c, b in P] for a, d in P])
    # Remove the exact singular direction for ac | bd.
    check_norm([[H[a,b,c,d]-(1+2*u)**2*v[a-c]*v[b-d]/vv
                 for b, d in P] for a, c in P])
    print("cycle +", extra, "extra edge, three cuts certified")

# Correlation constants for PINNED_SQUARE and CLIPPED_TRIANGLES.
# Derivatives below 1000 on the cubic bracket, so 1e-12 padding suffices.
from math import isqrt

pad = F(1, 10**12)
c = 2*s*s-1
cosine = [1, c, 2*c*c-1, -s, -s, 2*c*c-1, c]
eta = sum(x*x for x in g)/7
assert F(582,1000)+pad < eta < F(583,1000)-pad
theta = 7/(1+2*u)
assert F(3317,1000)+pad < theta < F(3318,1000)-pad
c1 = sum(g[i]**2*cosine[i] for i in range(7))/7
c2 = sum(g[i]*g[i-2] for i in range(7))/7
assert F(27,100)+pad < c1 < F(28,100)-pad
assert -F(34,1000)+pad < c2 < -F(32,1000)-pad
b = F(548,1000)
rows = []
for j in range(7):
    h = [g[i]*g[i-j] for i in range(7)]
    row = []
    for t in range(7):
        z = sum(h[i]*h[l]*cosine[t*(i-l)%7] for i,l in P)/49 + pad
        row.append(F(1+isqrt(int(z*10**16)),10**8))
    rows.append(row)
fifth = [sum(x**5 for x in row)/b**4 for row in rows]
assert max(fifth) < F(781,1000)
assert sum(fifth)/7 < F(222,1000)
assert sum(x**10 for row in rows for x in row)/(7*b**8) < F(297,1000)**2
assert F(3318,1000)*b**2 < 1
print("Pinned correlations and Fourier truncation constants certified")

# STAR_ROWS.md. Unnormalized 49-by-49 face extension.
mask = [1, 1, -F(76,100), F(3,10), F(3,10), -F(76,100), 1]
star = [[round(10**6 * mask[a-c] *
               sum(g[a-z]*g[b-z]*g[c-z]*g[d-z] for z in range(7))/7)
         for c,d in P] for a,b in P]
positive_definite([[1330000**2*(i == j)-sum(a*b for a,b in zip(x,y))
                    for j,y in enumerate(star)] for i,x in enumerate(star)])
assert F(1330049,10**6) < 49/F(3318,1000)**3
auto = [sum(g[j]*g[j-i] for j in range(7))/7 for i in range(7)]
assert sum(x*x for x in auto)/7 + pad < F(223,1000)**2
assert sum(abs(g[j]*auto[j]) for j in range(7))/7 + pad < F(105,1000)
assert F(223,1000)*F(105,1000)*F(3318,1000)**3 < 1
print("Star cross-face extension and marginal bounds certified")

# Vertex order 0,1 (pair), 2 (single), 3 (integrated).
edges = [(0,2),(0,1),(2,3),(0,3),(1,2),(1,3)]
cycles = [{0,3,4,5},{1,2,0,5},{1,2,3,4}]
assert F(2960050,10**6)**2 < 343/F(3318,1000)**3
for bits in range(64):
    J = {i for i in range(6) if bits & (1 << i)}
    if any(c <= J for c in cycles) or not J & {2,3,5} or not J & {0,2,4}:
        continue
    if J <= {1,2}:  # averaging 3 leaves a constant in 2
        continue
    def entry(t):
        val = F(1)
        for e in J:
            a,b = edges[e]
            val *= g[t[a]-t[b]]
        return val
    cols = [[round(10**6 * sum(entry((a,b,c,z)) for z in range(7))/7)
             for a,b in P] for c in range(7)]
    positive_definite([[2960000**2*(i == j)-sum(a*b for a,b in zip(x,y))
                        for j,y in enumerate(cols)] for i,x in enumerate(cols)])
print("Retained mixed graph norms certified")

# Uniform positivity after projecting relative starts.
threshold = F(546,1000)
amp = F(102,100)
envelope = [max(row)**5/threshold**4 for row in rows]
assert max(envelope) < F(77,100)
assert sum(envelope)/7 < F(165,1000)
assert sum(x*x for x in envelope)/7 < F(87,1000)
assert amp*F(87,1000)*F(3318,1000)**2 < 1
assert amp*F(165,1000)*F(77,100)*F(3318,1000) < 1
growth = F(1008,1000)
assert growth**250 > 7 and growth < amp
assert growth*threshold**2*F(3318,1000) < 1
assert growth*7 < F(3317,1000)**2
print("Projected positivity envelope certified")

# One quarter of the relative coordinates fixed.
eta0 = F(582,1000)
m4 = F(431,1000)*eta0**6
assert sum(g[i]**2*g[i-1]**2 for i in range(7))/7 - pad > F(431,1000)
assert (7/F(3317,1000)**3)**4*7 < m4
assert F(3317,1000)**4*m4 > 1
assert m4*(F(8)*F(4,3)**3)/7**4 > F(106,1000)**4
assert F(106,1000)*F(3317,1000)**2 > F(116,100)
print("Quarter-coordinate obstruction certified")

# DISPLACEMENT.md. Off-face entries in units 1e-5 at x1=0, x3=2,3.
face_rows = [
    [-6537, -15384, -25937, 10132, 2429, -10602, 21008],
    [-2436, 8733, -15384, 11847, -6263, -8466, 18577],
    [-7241, -2436, -6537, 6283, -4291, 433, 5048],
    [5048, 18577, 21008, -6907, -4512, 5507, -6829],
    [433, -8466, -10602, 2885, 1691, -8126, 5507],
    [-4291, -6263, 2429, -3160, -5046, 1691, -4512],
    [6283, 11847, 10132, -1917, -3160, 2885, -6907],
    [-4876, 1464, 2599, 4898, -3098, -945, 2817],
    [-6079, -2153, -6481, 2599, -2623, 3735, 1895],
    [-673, 4682, -2153, 1464, -2286, 2412, -2688],
    [2174, -673, -6079, -4876, 1426, 3079, -2286],
    [-2286, -2688, 1895, 2817, 440, -1250, 2826],
    [3079, 2412, 3735, -945, 1639, -2501, -1250],
    [1426, -2286, -2623, -3098, 4402, 1639, 440],
]


def face_entry(a,b,c,d):
    r = (c-a) % 7
    if r in (0,1,6):
        return round(10**6 * sum(g[a-z]*g[b-z]*g[c-z]*g[d-z]
                                  for z in range(7))/7)
    sign = 1 if r <= 3 else -1
    return 10 * face_rows[7*(min(r,7-r)-2)+(sign*(b-a))%7][(sign*(d-a))%7]


star2 = [[face_entry(a,b,c,d) for c,d in P] for a,b in P]
positive_definite([[1263000**2*(i == j)-sum(a*b for a,b in zip(x,y))
                    for j,y in enumerate(star2)] for i,x in enumerate(star2)])
cost = F(1264,1000)/49
upper = F(3318,1000)
assert (7*cost*upper)**50 * 7**13 < 1
assert cost*upper**3 < 1 and F(223*105,10**6) < cost

# Symmetric envelope indexed by circular distances.
B = [[340,28,20,33], [28,87,25,51], [20,25,62,15], [33,51,15,41]]
positive_definite([row[:] for row in B])
def weight(a,b):
    return F(B[min(a,7-a)][min(b,7-b)],1000)


for a,b in P:
    assert weight(a,b) > abs(auto[a]*auto[b]) + pad
    for t in range(7):
        corr = sum(g[i]*g[i-a]*g[i-t]*g[(i-t-b)%7] for i in range(7))/7
        assert 5*weight(a,b) > abs(corr)+pad
positive_definite([[381*(i == j)-int(1000*weight(i,j))
                    for j in range(7)] for i in range(7)])
a0 = F(153,100)
assert a0**50 > 5**13
assert max(sum(weight(a,b) for b in range(7))/7 for a in range(7)) < F(73,1000)
cap = F(84,1000)
assert a0*F(381,7000) < cap and cap/F(3317,1000) < cost
assert F(73,1000)*a0*upper < 1
env = [max(row)**4/threshold**3 for row in rows]
a1 = F(101,100)
assert sum(x*x for x in env)*a1/7 < cap
assert sum(env)/7 * max(env)*a1*upper < 1 and a1 > growth
print("High-rank envelope and 13/50 coordinate test certified")

# Weighted observations of shifted starts.
weights = [12,20,0,3,3,0,20]
shift = [0,0,0,1,4,0,1]
assert sum(weights) == 58
profile = [sum(weights[j]*g[(i-shift[j])%7]*g[(i-shift[j]-j)%7]
               for j in range(7))/58 for i in range(7)]
d0 = F(284,1000)
assert sum(x*x for x in profile)/7 - pad > d0
loss = F(7*sum(x*x for x in weights),58**2)
signal13 = d0**8 * eta0**10
ratio13 = signal13 / (loss**8 * 7**5)
lower = F(3317,1000)
assert signal13 * lower**13 > 1
assert ratio13 * lower**26 > F(103,100)**13
assert ratio13 * lower**39 > 7**8
print("Translation frequency count certified")

# Aggregate Schur test on both sets of triples.
assert 7**8 < lower**26*signal13
assert sum(weights[j]*fifth[j] for j in range(7))/58 < F(30,100)
assert F(30,100)**16 * F(781,1000)**10 < signal13
assert sum(weights[j]*abs(auto[j]) for j in range(7))/58 + pad < F(16,100)
assert F(16,100)**16 * F(583,1000)**10 < signal13
assert F(781,1000)*F(222,1000) < F(30,100)
assert F(583,1000)*F(781,1000) < F(54,100)
assert F(54,100)**26 < signal13
print("Aggregate Schur signal separation certified")
