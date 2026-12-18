#!/usr/bin/env python3
"""
Exact D_7-canonical slice profile taxonomy for C_7^4, N in 108..115.
"""

import json
from collections import Counter


def canon_d7(p):
    n = len(p)
    best = p
    for sh in range(n):
        f = tuple(p[(sh + i) % n] for i in range(n))
        b = tuple(p[(sh - i) % n] for i in range(n))
        if f < best:
            best = f
        if b < best:
            best = b
    return best


def enumerate_profiles(N, cap_band=33):
    profs = set()
    cur = [0] * 7
    lo = max(0, N - 3 * cap_band)

    def dfs(i, s):
        if i == 7:
            if s == N and cur[6] + cur[0] <= cap_band:
                profs.add(canon_d7(tuple(cur)))
            return
        hi = cap_band if i == 0 else cap_band - cur[i - 1]
        for v in range(lo, hi + 1):
            if s + v > N:
                break
            rem = 6 - i
            max_rem = (rem // 2) * cap_band + (rem % 2) * (cap_band - v)
            if s + v + max_rem < N:
                continue
            cur[i] = v
            dfs(i + 1, s + v)

    dfs(0, 0)
    return sorted(profs)


def main():
    out = {}
    for N in range(108, 116):
        profs = enumerate_profiles(N)
        cnt33_hist = Counter()
        cnt32_hist = Counter()
        has_adj33 = 0
        has_nonadj_only33 = 0
        le1_33 = []
        min_s, max_s = 999, -1
        for p in profs:
            min_s = min(min_s, min(p))
            max_s = max(max_s, max(p))
            bands = [p[i] + p[(i + 1) % 7] for i in range(7)]
            b33 = [i for i, b in enumerate(bands) if b == 33]
            b32 = [i for i, b in enumerate(bands) if b == 32]
            cnt33_hist[len(b33)] += 1
            cnt32_hist[len(b32)] += 1
            if len(b33) >= 2:
                adj = any(((i + 1) % 7) in b33 for i in b33)
                if adj:
                    has_adj33 += 1
                else:
                    has_nonadj_only33 += 1
            else:
                le1_33.append({"profile": list(p), "bands": bands, "cnt33": len(b33)})
        out[str(N)] = {
            "N": N,
            "deficit": 7 * 33 - 2 * N,
            "num_d7_profiles": len(profs),
            "slice_range": [min_s, max_s],
            "cnt33_hist": dict(sorted(cnt33_hist.items())),
            "cnt32_hist": dict(sorted(cnt32_hist.items())),
            "ge2_adj33": has_adj33,
            "ge2_nonadj_only33": has_nonadj_only33,
            "le1_33_count": len(le1_33),
            "le1_33_examples": le1_33[:15],
        }
        print(
            f"N={N:3d} (D={7*33-2*N:2d}): {len(profs):4d} profiles | slice in [{min_s},{max_s}] | "
            f"#33-bands={dict(sorted(cnt33_hist.items()))} | <=1 33-bands={len(le1_33)}"
        )

    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/profile_taxonomy_108_115.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
