#!/usr/bin/env python3
"""
FFT placement search for the BPZ X-set given a port pair (I0 = B u H, I1 = B u V) (opus-lb-architect).

Realisation (B,N,A,D,H,V), O empty:  X any 367-independent set with X cap N[H] cap N[V] = empty;
N = X \ N[H u V], A = X cap N[V] \ N[H], D = X cap N[H] \ N[V].
For every crystal C in the library and every automorphism g = (signed perm) o (translation t)
of C_7^{x5} (3840 x 16807 per crystal), FFT cross-correlation counts |gC cap region| for all t at once.
Valid placements (zero 'both' hits) are scored by the T2A/greedy tower rate (target 367.5485/5D).
"""
import sys, os, glob, itertools, json, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadget_scan import load_all, load_txt, COORDS, NB, W, check_indep, N as NV
from weight_sensitivity import tower_rate
from bpz_tables import TARGET5

CANDDIR = '/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/cands/'

def parse_cand(path):
    secs = {}; cur = None
    for line in open(path):
        s = line.split()
        if not s or line.startswith('#'): continue
        if s[0].startswith('I') and len(s) == 2:
            cur = s[0]; secs[cur] = []
        else:
            secs[cur].append([int(x) for x in s])
    return {k: (np.array(v) @ W).tolist() for k, v in secs.items()}

def closed_nbhd_mask(P):
    m = np.zeros(NV, bool)
    m[P] = True
    for p in P:
        m[NB[p]] = True
    return m

def to_grid(mask):
    return mask.reshape((7,) * 5).astype(np.float64)

def orientations():
    for perm in itertools.permutations(range(5)):
        for sm in range(32):
            yield perm, sm

def apply_orient(pts_coords, perm, sm):
    c = pts_coords[:, list(perm)].copy()
    for i in range(5):
        if (sm >> i) & 1:
            c[:, i] = (-c[:, i]) % 7
    return c

def correlate_all(Xgrid_fft_conj, region_fft):
    # count(t) = sum_x X(x) R(x+t)  ->  ifft( conj(FX) * FR )
    return np.rint(np.real(np.fft.ifftn(Xgrid_fft_conj * region_fft))).astype(int)

def run(port_name, I0, I1, library, top=12):
    S0, S1 = set(I0), set(I1)
    B = sorted(S0 & S1); H = sorted(S0 - S1); V = sorted(S1 - S0)
    nH = closed_nbhd_mask(H); nV = closed_nbhd_mask(V)
    both = nH & nV; onlyH = nH & ~nV; onlyV = nV & ~nH
    F_both = np.fft.fftn(to_grid(both)); F_H = np.fft.fftn(to_grid(onlyH)); F_V = np.fft.fftn(to_grid(onlyV))
    print(f"[{port_name}] |B|={len(B)} |H|={len(H)} |V|={len(V)} both={both.sum()} onlyH={onlyH.sum()} onlyV={onlyV.sum()}", flush=True)
    best = []  # (score, N, A, D, crystal, perm, sm, t)
    t0 = time.time(); nvalid = 0
    for cname, C in library.items():
        Cc = COORDS[np.array(C)]
        for perm, sm in orientations():
            g = apply_orient(Cc, perm, sm)
            grid = np.zeros((7,) * 5)
            grid[tuple(g.T)] = 1
            FX = np.conj(np.fft.fftn(grid))
            nb = correlate_all(FX, F_both)
            ok = np.nonzero(nb.ravel() == 0)[0]
            if ok.size == 0: continue
            nD = correlate_all(FX, F_H).ravel()[ok]
            nA = correlate_all(FX, F_V).ravel()[ok]
            n = len(C)
            Nn = n - nD - nA
            nvalid += ok.size
            # proxy: maximise N (then minimise max(A,D) imbalance)
            for k in np.argsort(-Nn)[:3]:
                best.append((int(Nn[k]), int(nA[k]), int(nD[k]), cname, perm, sm, int(ok[k])))
        best.sort(key=lambda r: -r[0]); best = best[:200]
        print(f"   crystal {cname}: cumulative valid placements {nvalid}, best N so far {best[0][:3] if best else None} ({time.time()-t0:.0f}s)", flush=True)
    # exact tower scoring of top distinct weight vectors
    seen = set(); scored = []
    for (Nn, nA, nD, cname, perm, sm, t) in best:
        key = (Nn, nA, nD)
        if key in seen: continue
        seen.add(key)
        w = dict(B=len(B), N=Nn, A=nA, D=nD, O=0, H=len(H), V=len(V))
        r, dd = tower_rate(w, levels=5)
        scored.append(dict(rate5=r, dims5=dd, w=w, crystal=cname, perm=perm, sm=sm, t=t))
        if len(seen) >= top: break
    scored.sort(key=lambda s: -s['rate5'])
    for s in scored[:6]:
        flag = '  <<< BEATS WAVE25 (if realisation verified)' if s['rate5'] > TARGET5 else ''
        print(f"   tower rate5={s['rate5']:.6f} w={s['w']} via {s['crystal']} perm={s['perm']} sm={s['sm']} t={s['t']}{flag}", flush=True)
    return scored

if __name__ == '__main__':
    lib = load_all()
    lib = {k: v for k, v in lib.items() if check_indep(v)}
    files = sys.argv[1:] if len(sys.argv) > 1 else sorted(glob.glob(CANDDIR + 'q2_*.txt'))
    allres = {}
    import json as _j
    d = _j.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json'))
    ports = []
    if 'tandon' in files:
        ports.append(('baseR5_tandon', sorted(set(d['tB5']) | set(d['tPH5'])), sorted(set(d['tB5']) | set(d['tPV5']))))
        files = [f for f in files if f != 'tandon']
    for f in files:
        secs = parse_cand(f)
        ports.append((os.path.basename(f)[:-4], secs['I0'], secs['I1']))
    for name, I0, I1 in ports:
        assert check_indep(I0) and check_indep(I1), name
        allres[name] = run(name, I0, I1, lib)
        json.dump(allres, open('xplace_results.json', 'w'), default=str, indent=1)
