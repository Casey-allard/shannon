#!/usr/bin/env python3
r"""Independent verification of Phase12 m=4 quotient alpha witnesses."""
import json, os, sys, itertools, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAMPAIGN = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P12 = CAMPAIGN + "/runs/phase12/pod_l_lower/members"
sys.path.insert(0, P12 + "/c7-l-w2/scripts")
from qh4_analyze import quotient_set


def check(H, pts):
    """pts: iterable of triples in F7^3. Return (ok, size, conflicts)."""
    S = quotient_set(H)
    def red(p):
        p = tuple(int(x) % 7 for x in p)
        return ((p[0]-p[2])%7, (p[1]-p[0])%7, (p[2]-p[1])%7) if False else p
    pts = [tuple(int(x) % 7 for x in p) for p in pts]
    if len(set(pts)) != len(pts):
        return False, len(pts), -1
    conflicts = 0
    for a, b in itertools.combinations(pts, 2):
        d = ((a[0]-b[0])%7, (a[1]-b[1])%7, (a[2]-b[2])%7)
        # adjacency iff d in S (S is symmetric)
        if d in S:
            conflicts += 1
    return conflicts == 0, len(pts), conflicts


def decode_index(i):
    return (i // 49, (i // 7) % 7, i % 7)


def main():
    out = {"w5": [], "w3": [], "w1": []}
    # w5 witness files
    import glob
    for f in sorted(glob.glob(P12 + "/c7-l-w5/outputs/m4_witness*.json")):
        d = json.load(open(f))
        ok, n, c = check(d["H"], d["witness_Z7_3"])
        out["w5"].append({"file": os.path.basename(f), "H": d["H"], "n": n,
                          "ok": bool(ok), "conflicts": c})
        print("w5", d["H"], n, ok, c)
    # w3 exact MILP set rep(1,1,2,3)
    d = json.load(open(P12 + "/c7-l-w3/outputs/alpha_quotients.json"))
    r = d["results"][0]
    ok, n, c = check(r["rep"], r["solution_indices"])
    out["w3"].append({"H": r["rep"], "n": n, "ok": bool(ok), "conflicts": c,
                      "milp_status": r["status"], "incumbent": r["incumbent"],
                      "upper_bound": r["upper_bound"], "time_sec": r["time_sec"]})
    print("w3", r["rep"], n, ok, c, r["status"], r["incumbent"], r["upper_bound"])
    # w1 alpha_lower_type files
    w1 = json.load(open(P12 + "/c7-l-w1/outputs/quotient_types.json"))
    for f in sorted(glob.glob(P12 + "/c7-l-w1/outputs/alpha_lower_type*.json")):
        d = json.load(open(f))
        oi = d["orbit"]
        H = w1[oi]["rep"]
        pts = [decode_index(i) for i in d["set"]]
        ok, n, c = check(H, pts)
        out["w1"].append({"file": os.path.basename(f), "orbit": oi, "H": H,
                          "n": n, "ok": bool(ok), "conflicts": c,
                          "reported_best_lower": d.get("best_lower")})
        print("w1", oi, H, n, ok, c, d.get("best_lower"))
    # summary of failures
    allok = all(x["ok"] for k in ("w5","w3","w1") for x in out[k])
    out["all_witnesses_verified"] = bool(allok)
    with open(os.path.join(HERE, "outputs", "alpha_witness_verification.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("ALL VERIFIED", allok)


if __name__ == "__main__":
    main()
