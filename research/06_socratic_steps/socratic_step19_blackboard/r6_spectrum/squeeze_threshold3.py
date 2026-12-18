# S6-1 with the exact counting constraint of Thm S6-8 + Lemma S6-7 added (necessary for truth).
"""Theorem S6-1 numerics (corrected): minimal P(sqrt5)^{1/a} over nonneg-integer P with
  (i)  P(5/2) >= (7/3)^a              [chi_f is spectral]
  (ii) P(sqrt5) >= thetabar^a          [theta is spectral]
  (iii) P(F5(t)) >= Fbar(t)^a on the Vrana segment theta->chi_f (201-point grid + endpoints)
A relation C7bar^a <= P(C5) can remove a wedge point not already removed by the C23 code only if
P(sqrt5)^{1/a} < 7/L.  Exhaustive branch-and-bound over coefficient vectors (cost-ordered)."""
import math, json, heapq
L = 3.2588407547461085
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THB = 7 / TH7
s5 = math.sqrt(5)
TS = [i / 200 for i in range(201)]
F5 = [s5 ** (1 - t) * 2.5 ** t for t in TS]
FB = [THB ** (1 - t) * (7 / 3) ** t for t in TS]

def ok(a, combo):
    if sum(k * ((7 / 3) * 2.5 ** (b - 1) if b >= 1 else 1) for b, k in combo.items()) < (7 / 3) ** a * (1 - 1e-12):
        return False
    for x, y in zip(F5, FB):
        if sum(k * x ** b for b, k in combo.items()) < y ** a * (1 - 1e-12):
            return False
    return True

def search(a, cap):
    """enumerate all P with P(sqrt5) < cap satisfying (i); return best satisfying (i)-(iii)."""
    need0 = (7 / 3) ** a
    best = [float("inf"), None]
    def rec(b, need, cost, combo):
        if cost >= min(cap, best[0]):
            return
        if need <= 1e-12:
            if cost >= THB ** a * (1 - 1e-12) and ok(a, combo):
                best[0], best[1] = cost, dict(combo)
            # adding more terms only increases cost; but (ii)/(iii) may need more mass: continue
        if b < 0:
            return
        if need > 0 and cost + need * (2 / s5) ** b >= min(cap, best[0]):
            return
        gain, cu = 2.5 ** b, 5 ** (b / 2)
        kmax = int((min(cap, best[0]) - cost) / cu) + 1
        for k in range(kmax, -1, -1):
            if k:
                combo[b] = k
            else:
                combo.pop(b, None)
            rec(b - 1, max(0.0, need - k * gain), cost + k * cu, combo)
        combo.pop(b, None)
    rec(a, need0, 0.0, {})
    return best

out = []
for a in range(1, 15):
    cap = (7 / L) ** a * 1.03 if a > 2 else 5 ** (a / 2) * 1.0000001 + 1e-9
    cap = max(cap, 5 ** (a / 2) + 1e-9)
    cost, combo = search(a, cap)
    u = cost ** (1 / a) if combo else None
    rec = {"a": a, "u_min": u, "P": {str(k): v for k, v in sorted((combo or {}).items())},
           "cuts_beyond_C23": (u is not None and u < 7 / L)}
    out.append(rec)
    print(rec, flush=True)
with open("logs/squeeze_threshold3.json", "w") as fh:
    json.dump({"7/L": 7 / L, "thetabar": THB, "rows": out}, fh, indent=1)
