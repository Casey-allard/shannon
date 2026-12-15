"""Strictly B-dominant cores (q_B > max other q): OSL on class members H, QxH, HxH, QxQ (exact CP-SAT, each solve
re-verified for independence inside o4.solve / independent clause check).  Also near-uniform strict cores."""
import random, sys
from o4_cpsat_osl import osl
if __name__ == "__main__":
    random.seed(int(sys.argv[1])); trials = int(sys.argv[2]); style = sys.argv[3] if len(sys.argv) > 3 else "rand"
    bad = cnt = 0
    for t in range(trials):
        if style == "rand":
            qB = random.randint(4, 14); q = [qB] + [random.randint(1, qB - 1) for _ in range(4)]
        else:  # near-uniform strict
            base = random.randint(6, 14); q = [base + 1] + [base - random.randint(0, 2) for _ in range(4)]
        n = random.randint(1, 20)
        for G in (["H"], ["Q", "H"], ["H", "H"], ["Q", "Q"]):
            d, info = osl(G, q, n, tl=180)
            cnt += 1
            if d is None: print("not closed", q, n, G, info["st"], flush=True); continue
            if d: bad += 1; print("STRICT OSL FAILS", G, "q", q, "n", n, "deficit", d, flush=True)
    print(style, "strict class-K scan: tested", cnt, "failures", bad, flush=True)
