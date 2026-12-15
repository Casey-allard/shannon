"""Collect Seat-U certificates into the ceiling table (reads cert_*.json and verify logs)."""
import json, glob, os, re
import mpmath as mp

mp.mp.dps = 30
T = mp.mpf("3.2588407547461085") ** 5
rows = []
for fn in sorted(glob.glob("cert_*.json")):
    J = json.load(open(fn))
    if "base" not in J:
        continue
    pre = fn[:-5]
    ver = ""
    vl = f"logs/verify_{pre[5:]}.log"
    if os.path.exists(vl):
        s = open(vl).read()
        m = re.search(r"VERIFIED .* rate <= ([0-9.]+)", s)
        ver = f"VERIFIED {m.group(1)}" if m else "verify: FAIL/incomplete"
    tail_rel = mp.mpf(J["tail_ub"]) / mp.mpf(J["theta_ub"]) if J["tail_ub"] not in ("0.0", "0") else 0
    rows.append((J["base"], int(J["m"]), int(J["L"]), J["n_reduced"], J["rate_low_lb"], J["rate_ub"],
                 mp.nstr(tail_rel, 3), ",".join(J["solvers"].keys()),
                 "BELOW" if mp.mpf(J["rate_ub"]) < T else ("ABOVE(lb)" if mp.mpf(J["rate_low_lb"]) > T else "STRADDLES"), ver))
rows.sort()
print(f"target {mp.nstr(T, 12)}")
print("| base | m | L exact | n | c(m) >= (levels<=L) | c(m) <= (cert.) | tail rel. | solver | vs target | independent check |")
print("|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print("| " + " | ".join(str(x) for x in r) + " |")
