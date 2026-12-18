import sys, pickle, math
sys.path.insert(0, '.')
from c2_mip import solve
L = "BAVHD"
def fmt(p, l):
    lam, g = p[:l], p[l:]
    s = L[g[0]]
    for i in range(l):
        s += "|" + L[lam[i]].lower() + "|" + L[g[i+1]]
    return s
with open(sys.argv[1], "rb") as fh:
    data = pickle.load(fh)
for T in [float(x) for x in sys.argv[2].split(",")]:
    st, F, bd, ch = solve(data, T, float(sys.argv[3]))
    print(f"T={T} {st} c={math.log(F)/T:.6f}")
    for l, i in sorted(ch):
        print("  ", l, fmt(data["Q"][l][i], l))
