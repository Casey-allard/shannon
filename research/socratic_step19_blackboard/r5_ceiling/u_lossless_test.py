"""Exploratory: which base graphs have a lossless zone graph at m = 2 (theta(G_2) = theta(base)^2)?"""
import sys, math, warnings
import numpy as np
import u_patterns as UP
from u_theta import theta_cvx
warnings.simplefilter("ignore")
UP.BASES["C5H6"] = (list("BAVHD"), [359, 19, 8, 8, 26], [("B","A"),("A","V"),("V","H"),("H","D"),("D","B")], "B", "AVHD")
UP.BASES["PstarN"] = (list("BAVHDN"), [359, 19, 8, 8, 348, 322], [("B","A"),("A","V"),("V","H"),("H","D"),("D","B"),("B","N")], "BDN", "AVH")
UP.BASES["H6noN"] = (list("BAVHDN"), [359, 19, 8, 8, 26, 322], [("B","A"),("A","V"),("V","H"),("H","D"),("D","B"),("B","N")], "B", "AVHD")
UP.BASES["H6Dheavy"] = (list("BAVHDN"), [359, 19, 8, 8, 26, 322], [("B","A"),("A","V"),("V","H"),("H","D"),("D","B"),("B","N")], "BD", "AVH")
for bn in sys.argv[1].split(","):
    try:
        B = UP.base(bn)
    except AssertionError as e:
        print(bn, "skip:", e); continue
    k = len(B["let"]); A1 = B["conf"].copy(); np.fill_diagonal(A1, False)
    t1 = theta_cvx(np.array(B["w"], float), A1)[1]
    for m in (2, 3):
        pats, wts, A, cnt = UP.build(B, m, m)
        keep = UP.dominate(wts, A); Ar = A[np.ix_(keep, keep)]; wr = [wts[i] for i in keep]
        wm = max(wr)
        if len(keep) > 140:
            print(bn, m, "n too big", len(keep)); continue
        t = theta_cvx(np.array([x / wm for x in wr]), Ar)[1] * wm
        print(f"{bn} m={m} n={len(keep)} theta(base)={t1:.7f} c(m)={t**(1/m):.7f} loss={t1 - t**(1/m):.2e}", flush=True)
