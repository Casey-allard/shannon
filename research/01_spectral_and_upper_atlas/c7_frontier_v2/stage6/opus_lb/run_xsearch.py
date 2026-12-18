#!/usr/bin/env python3
"""Build xsearch mask files for port pairs and run (opus-lb-architect)."""
import sys, json, os, subprocess
import numpy as np
from xplace_fft import parse_cand, closed_nbhd_mask, CANDDIR
from gadget_scan import check_indep, load_all

def mask_for(I0, I1):
    S0, S1 = set(I0), set(I1)
    H = sorted(S0 - S1); V = sorted(S1 - S0)
    nH = closed_nbhd_mask(H); nV = closed_nbhd_mask(V)
    code = np.ones(16807, int)
    code[nH & nV] = 0
    code[~(nH | nV)] = 2
    return code, len(S0 & S1), len(H), len(V)

def write_mask(path, code, seed):
    with open(path, 'w') as f:
        f.write(''.join(map(str, code)) + '\n')
        f.write(' '.join(map(str, seed)) + '\n')

if __name__ == '__main__':
    name = sys.argv[1]; secs = sys.argv[2]; eps = sys.argv[3]; rs = sys.argv[4]
    d = json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json'))
    if name == 'tandon':
        I0 = sorted(set(d['tB5']) | set(d['tPH5'])); I1 = sorted(set(d['tB5']) | set(d['tPV5']))
        seed = d['X_tandon']
    else:
        s = parse_cand(CANDDIR + name + '.txt'); I0, I1 = s['I0'], s['I1']
        seed = sys.argv[5:] and json.load(open(sys.argv[5])) or []
    code, B, h, v = mask_for(I0, I1)
    mp = f'mask_{name}.txt'
    seed = [x for x in seed if code[x] != 0]
    write_mask(mp, code, seed)
    print(f"{name}: B={B} H={h} V={v} forbidden={int((code==0).sum())} Nregion={int((code==2).sum())} seed={len(seed)}", flush=True)
    out = f'xbest_{name}_e{eps}_s{rs}.txt'
    subprocess.run(['./xsearch', mp, secs, eps, rs, out, os.environ.get('T0','0.12'), os.environ.get('T1','0.02')])
