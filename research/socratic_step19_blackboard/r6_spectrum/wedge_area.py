"""Slice F5 = sqrt5 of the wedge, after the audited C23 code (F7 >= L):
   W_L = {(x, y) : ln L <= x < ln th7,  ln7 - x <= y <= ln(7/3)}   (x = ln F7, y = ln F7bar).
A C5-squeeze C7bar^a <= P(C5) cuts y <= ln u with u = P(sqrt5)^{1/a}. Report removed area fraction
and whether the x-projection shrinks (it does iff u < 7/L)."""
import math, json
L = 3.2588407547461085
th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)); thb = 7 / th7
x0, x1, ytop = math.log(L), math.log(th7), math.log(7 / 3)
def area(u):
    # integrate over x of length of [ln7 - x, min(ln u, ytop)]
    N = 20000; s = 0.0
    for k in range(N):
        x = x0 + (x1 - x0) * (k + 0.5) / N
        lo = math.log(7) - x; hi = min(math.log(u), ytop)
        s += max(0.0, hi - lo)
    return s * (x1 - x0) / N
A0 = area(7 / 3)
rows = []
for name, u in [("trivial C7bar<=C5", math.sqrt(5)), ("A1 (if true)", 11 ** (1 / 3)),
                ("A2 (if true)", (2 * 5 ** 1.5) ** 0.25), ("best spectrally-allowed a=6", 2.1547291699985496),
                ("best spectrally-allowed a=7", 2.1405375329210696), ("best a=12", 2.11338078256718)]:
    rows.append({"relation": name, "u": u, "area_left_frac": area(u) / A0,
                 "x_projection_shrinks": u < 7 / L, "min_F7_on_slice": max(L, 7 / u)})
for r in rows:
    print(r)
with open("logs/wedge_area.json", "w") as fh:
    json.dump({"A0": A0, "rows": rows}, fh, indent=1)
