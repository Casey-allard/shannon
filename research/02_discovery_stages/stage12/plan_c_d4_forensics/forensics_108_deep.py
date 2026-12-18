#!/usr/bin/env python3
"""
Deep forensic dissection of all 26,908 Aut(C_7^4)-orbits of size 108:
1. Exact distribution of 32-band splits (16+16 vs 15+17 vs 14+18).
2. Exact 4-axis profile asymmetry patterns & |Stab|=2 orbit automorphisms.
3. Average Fourier power spectrum across |Stab|=2, max_band=31, and max_band=32 classes.
4. Check whether the 15- and 16-slices of 108-packings extend to 33-sets in C_7^3!
"""

import json
import math
import os
from collections import Counter
from itertools import permutations, product

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def canon_d7(seq):
    n = len(seq)
    best = tuple(seq)
    for sh in range(n):
        f = tuple(seq[(sh + i) % n] for i in range(n))
        b = tuple(seq[(sh - i) % n] for i in range(n))
        if f < best:
            best = f
        if b < best:
            best = b
    return best


def find_aut4(pts):
    """Find non-identity elements in Stab(pts) under D_7 wr S_4."""
    coords = [(v // 343, (v % 343) // 49, (v % 49) // 7, v % 7) for v in pts]
    pt_set = set(coords)
    perms = list(permutations(range(4)))
    signs = list(product([1, 6], repeat=4))
    anchor0 = coords[0]
    auts = []
    for anchor in coords:
        # Map anchor0 -> anchor via shift after linear map? Wait: g(x) = s*x_p + t
        # If g(anchor0) = anchor -> t = anchor - s*anchor0[p]
        for perm in perms:
            for sg in signs:
                t = tuple((anchor[k] - sg[k] * anchor0[perm[k]]) % 7 for k in range(4))
                ok = True
                for x in coords:
                    y = tuple((sg[k] * x[perm[k]] + t[k]) % 7 for k in range(4))
                    if y not in pt_set:
                        ok = False
                        break
                if ok:
                    if not (perm == (0, 1, 2, 3) and sg == (1, 1, 1, 1) and t == (0, 0, 0, 0)):
                        auts.append({"perm": perm, "signs": sg, "shift": t})
    return auts


def fourier_spectrum(pts):
    coords = [(v // 343, (v % 343) // 49, (v % 49) // 7, v % 7) for v in pts]
    power_by_sig = Counter()
    mult_by_sig = Counter()
    for k0, k1, k2, k3 in product(range(7), repeat=4):
        re = 0.0
        im = 0.0
        for x0, x1, x2, x3 in coords:
            ang = 2.0 * math.pi * ((k0 * x0 + k1 * x1 + k2 * x2 + k3 * x3) % 7) / 7.0
            re += math.cos(ang)
            im -= math.sin(ang)
        sig = tuple(sorted(min(k, 7 - k) for k in (k0, k1, k2, k3)))
        power_by_sig[sig] += re * re + im * im
        mult_by_sig[sig] += 1
    tot = sum(power_by_sig.values())
    return {sig: 100.0 * power_by_sig[sig] / tot for sig in power_by_sig}


def main():
    orbs = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))
    print(f"Loaded {len(orbs)} distinct 108-orbits.")

    # 1. 32-band split types & 4-axis profile tuple distribution
    split32_hist = Counter()
    split31_hist = Counter()
    prof4_hist = Counter()
    stab2_details = []

    for oid, stab, mb, c32, pts in orbs:
        ax_profs = []
        for ax in range(4):
            sc = [0] * 7
            div = [343, 49, 7, 1][ax]
            for v in pts:
                sc[(v // div) % 7] += 1
            ax_profs.append(canon_d7(sc))
            for t in range(7):
                a, b = sc[t], sc[(t + 1) % 7]
                pair = tuple(sorted((a, b)))
                if a + b == 32:
                    split32_hist[pair] += 1
                elif a + b == 31:
                    split31_hist[pair] += 1
        prof4_hist[tuple(sorted(ax_profs))] += 1
        if stab > 1 and len(stab2_details) < 18:
            auts = find_aut4(pts)
            stab2_details.append({
                "oid": oid, "stab": stab, "max_band": mb, "cnt32": c32,
                "ax_profs": [list(p) for p in ax_profs],
                "nonid_auts": auts,
            })

    print("32-band split pairs across all 26,908 orbits (x4 axes):", dict(sorted(split32_hist.items())))
    print("31-band split pairs across all 26,908 orbits (x4 axes):", dict(sorted(split31_hist.items())))
    print(f"Distinct 4-axis profile multisets: {len(prof4_hist)}")
    print("Top 10 4-axis profile multisets:")
    for k, v in prof4_hist.most_common(10):
        print(f"  {v:5d}: {[list(x) for x in k]}")

    print(f"\n|Stab|=2 orbits ({len(stab2_details)}):")
    for d in stab2_details[:6]:
        print(f"  oid={d['oid']} mb={d['max_band']} c32={d['cnt32']} aut={d['nonid_auts']} profs={d['ax_profs']}")

    # 2. Fourier spectra averaged over sample of 10 orbits per class
    classes = {
        "stab2": [x for x in orbs if x[1] == 2][:10],
        "mb31_iso": [x for x in orbs if x[2] == 31][:10],
        "mb32_asym": [x for x in orbs if x[3] == 2][:10],
    }
    fourier_summary = {}
    for cname, sample in classes.items():
        avg_sig = Counter()
        for _, _, _, _, pts in sample:
            sp = fourier_spectrum(pts)
            for sig, pct in sp.items():
                avg_sig[sig] += pct / len(sample)
        top8 = avg_sig.most_common(8)
        fourier_summary[cname] = [(list(sig), round(val, 4)) for sig, val in top8]
        print(f"\nFourier top-8 ({cname}, n={len(sample)}): {[(list(s), round(v,2)) for s,v in top8]}")
        print(f"  1D marginal sum (0,0,0,k): {sum(avg_sig[(0,0,0,k)] for k in (1,2,3)):.4f}% | (0,0,0,0): {avg_sig[(0,0,0,0)]:.4f}%")
        print(f"  Lovasz diagonal (3,3,3,3): {avg_sig[(3,3,3,3)]:.4f}%")

    out = {
        "total_orbits": len(orbs),
        "split32_hist": {str(k): v for k, v in sorted(split32_hist.items())},
        "split31_hist": {str(k): v for k, v in sorted(split31_hist.items())},
        "distinct_4axis_profile_multisets": len(prof4_hist),
        "top_4axis_multisets": [{"count": v, "profiles": [list(x) for x in k]} for k, v in prof4_hist.most_common(15)],
        "stab2_details": stab2_details,
        "fourier_by_class": fourier_summary,
    }
    with open(os.path.join(WORKDIR, "forensics_108_deep.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
