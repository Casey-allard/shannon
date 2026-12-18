"""Margin of baseR5 inside its own zero-double-hit family q(h) = (a+d-h, a, h, h, d), a=19, d=26, n=322:
for which port weight h does OSL first fail on the class members Q, Q^2 (n-free) and H, QxH, HxH (n=322)?
baseR5 is h = 8.  Exact CP-SAT (o4.solve verifies independence of every returned set)."""
import sys
import o4_cpsat_osl as o4
if __name__ == "__main__":
    a, d, n = 19, 26, 322
    hs = [int(t) for t in sys.argv[1].split(",")]
    Gs = [g.split("x") for g in sys.argv[2].split(",")]
    for h in hs:
        q = [a + d - h, a, h, h, d]
        row = []
        for G in Gs:
            dlt, info = o4.osl(G, q, n, tl=600)
            row.append(("x".join(G), dlt, info["aQ"]))
        print("h", h, "q", q, " ".join("%s:deficit=%s(alpha(GxQ)=%d)" % r for r in row), flush=True)
