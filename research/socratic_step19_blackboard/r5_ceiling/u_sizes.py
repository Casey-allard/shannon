import sys, time
from u_patterns import *
bn = sys.argv[1]; L = int(sys.argv[2]); ms = [int(x) for x in sys.argv[3].split(",")]
B = base(bn)
for m in ms:
    t0 = time.time()
    pats, wts, A, cnt = build(B, m, L)
    keep = dominate(wts, A)
    print(f"{bn} m={m} L={L} counts={cnt} n={len(wts)} edges_density={A.sum()/max(1,len(wts)*(len(wts)-1)):.3f} survivors={len(keep)} t={time.time()-t0:.1f}s", flush=True)
