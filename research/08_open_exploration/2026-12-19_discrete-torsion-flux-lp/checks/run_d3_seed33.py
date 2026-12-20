#!/usr/bin/env python3
import sys, numpy as np
sys.path.insert(0,'/tmp/shannon_dual_strike')
import trackb_d3_fast_sym_cg as B
D=B.build_kraft_d3_sym()
pts=[tuple(map(int,l.split())) for l in open('/tmp/shannon_dual_strike/seed_C7_d3_M33.txt') if l.strip()]
assert len(pts)==33
D0=B.make_seed_packing
B.make_seed_packing=lambda m: (pts if m==7 else D0(m))
B.solve_d3_fast(D,7,'C7_d3_seed33')
