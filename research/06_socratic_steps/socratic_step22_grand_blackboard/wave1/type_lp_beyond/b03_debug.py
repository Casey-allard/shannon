#!/usr/bin/env python3
import numpy as np, math, sys
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
import b02_tseng_yu as B
DD=B.data(2); LR=B.line_cut_matrix(DD)
print('LR shape',LR.shape)
for i,row in enumerate(LR):
    print(i, {tuple(DD['ty'][j]):round(row[j],3) for j in range(DD['n']) if abs(row[j])>1e-9})
res=B.solve(DD,11,line_rows=LR)
print('status',res.status, res.message)
if res.status==0:
    a=res.x
    print('a',np.round(a,4))
    lhs=LR@a; rhs=(121+ (11%7)*(7-11%7))/(11*7)
    print('min slack', (lhs-rhs).min(), 'rhs',rhs)
    print('viol', [(DD['ty'][j],round(lhs[i]-rhs,4)) for i in range(len(LR)) for j in [0]])
    print(lhs-rhs)
