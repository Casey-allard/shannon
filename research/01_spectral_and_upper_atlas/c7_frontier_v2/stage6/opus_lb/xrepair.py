#!/usr/bin/env python3
"""Near-valid crystal placements (few F-hits) as seeds for repair search (opus-lb-architect)."""
import sys, os, json, time, subprocess
import numpy as np
from xplace_fft import parse_cand, closed_nbhd_mask, to_grid, orientations, apply_orient, correlate_all, CANDDIR
from gadget_scan import load_all, check_indep, COORDS, W
from run_xsearch import mask_for, write_mask

def seeds_for(I0, I1, lib, maxhits=3, keep=40):
    S0, S1 = set(I0), set(I1)
    H = sorted(S0 - S1); V = sorted(S1 - S0)
    nH = closed_nbhd_mask(H); nV = closed_nbhd_mask(V)
    both = nH & nV
    Fb = np.fft.fftn(to_grid(both)); Fn = np.fft.fftn(to_grid(~(nH | nV)))
    cands = []
    for cname, C in lib.items():
        Cc = COORDS[np.array(C)]
        for perm, sm in orientations():
            g = apply_orient(Cc, perm, sm)
            grid = np.zeros((7,) * 5); grid[tuple(g.T)] = 1
            FX = np.conj(np.fft.fftn(grid))
            nb = correlate_all(FX, Fb).ravel()
            ok = np.nonzero(nb <= maxhits)[0]
            if ok.size == 0: continue
            nN = correlate_all(FX, Fn).ravel()[ok]
            sc = nN - 12 * nb[ok]
            for k in np.argsort(-sc)[:2]:
                cands.append((int(sc[k]), int(nb[ok[k]]), int(nN[k]), cname, perm, sm, int(ok[k])))
    cands.sort(key=lambda r: -r[0])
    out = []
    for (sc, hits, nN, cname, perm, sm, t) in cands[:keep]:
        g = apply_orient(COORDS[np.array(lib[cname])], perm, sm)
        tv = np.array(np.unravel_index(t, (7,) * 5))
        # correlation index t means X(x) aligned with R(x+t): placed set = g + t
        X = (((g + tv[None, :]) % 7) @ W).tolist()
        out.append(dict(score=sc, hits=hits, N=nN, crystal=cname, X=X))
    return out

if __name__ == '__main__':
    name = sys.argv[1]; secs = sys.argv[2]; nseeds = int(sys.argv[3])
    lib = {k: v for k, v in load_all().items() if check_indep(v)}
    d = json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json'))
    if name == 'tandon':
        I0 = sorted(set(d['tB5']) | set(d['tPH5'])); I1 = sorted(set(d['tB5']) | set(d['tPV5']))
    else:
        s = parse_cand(CANDDIR + name + '.txt'); I0, I1 = s['I0'], s['I1']
    t0 = time.time()
    seeds = seeds_for(I0, I1, lib)
    print(f"[{name}] {len(seeds)} seeds; top: {[(s['hits'], s['N'], s['crystal'][:12]) for s in seeds[:8]]} ({time.time()-t0:.0f}s)", flush=True)
    code, B, h, v = mask_for(I0, I1)
    best = None
    for i, s in enumerate(seeds[:nseeds]):
        seed = [x for x in s['X'] if code[x] != 0]
        mp = f'mask_{name}_seed{i}.txt'; write_mask(mp, code, seed)
        out = f'xrep_{name}_{i}.txt'
        r = subprocess.run(['./xsearch', mp, secs, '0.05', str(i + 7), out, '0.07', '0.02'], capture_output=True, text=True)
        sz, nN = map(int, open(out).readline().split())
        os.remove(mp)
        print(f"   seed {i} (hits {s['hits']}, N0 {s['N']}): repaired |X|={sz} N={nN}", flush=True)
        if best is None or (sz, nN) > best[:2]:
            best = (sz, nN, out)
    print(f"[{name}] BEST |X|={best[0]} N={best[1]} file={best[2]} (B={B}, H={h}, V={v})", flush=True)
