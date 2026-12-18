import importlib.util, itertools
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_test.py')
h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)
sets=[tuple(int(x) for x in line.split()) for line in open('980_optima.txt')]
verts=[(a,b) for a in range(7) for b in range(7)]
codes=[[verts[i] for i in S] for S in sets]
for ci in [0,1,2]:
    print('=== code',ci, codes[ci])
    for ax in [0,1]:
        bags,a=h.bags_for(codes[ci],ax,2)
        masks=h.legal_masks(bags,a)
        loops=h.all_loops(masks,a)
        print(' axis',ax,'bags', [[x[0] for x in b] for b in bags])
        print('  nloops',len(loops),'loop perms',sorted(loops)[:10],'odd',sorted(set(h.odd_cycles(p) for p in loops)))
        import numpy as np
        print('  legal mask sizes per layer',[int(m.sum()) for m in masks])