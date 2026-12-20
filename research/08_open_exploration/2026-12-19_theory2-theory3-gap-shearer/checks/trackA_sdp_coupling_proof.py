#!/usr/bin/env python3
"""Exact obstruction for adding translation-invariant linear gap cuts to the Lovasz theta SDP.

Standard theta SDP: max <J,X> s.t. trace X=1, X_ij=0 on edges, X>=0.
Averageing any feasible X over the translation group preserves feasibility and objective.
The averaged matrix has constant diagonal y_i = trace(X)/N = 1/N.
The stated gap constraints sum_{z in F} G(z) >= 7^k-2^k alpha_k are linear in y,
because G=1-1_S*1_{0,-1}^d and E[1_S(s)]=X_ss.  At uniform y, LHS=N? compute.
"""
import json,math
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
alphas={1:3,2:10,3:33,4:108,5:367}
out={'theta':f'{theta:.16g}','theta_d':{},'gap_slack_at_uniform_diag':{}}
for d in range(1,6):
 out['theta_d'][str(d)]=f'{theta**d:.15g}'
 rows=[]
 N=7**d; y=1.0/N; Gbar=1-(2.0**d)*y
 for k in range(1,d+1):
  lhs=7**k*Gbar; rhs=7**k-2**k*alphas[k]
  # equivalent interval boundary alpha_k >= (2/7)^(d-k)
  rows.append({'k':k,'lhs':f'{lhs:.15g}','rhs':f'{rhs:.15g}','slack':f'{lhs-rhs:.15g}','trivial_threshold':f'{(2.0/7.0)**(d-k):.15g}'})
 out['gap_slack_at_uniform_diag'][str(d)]=rows
print(json.dumps(out,indent=1))
with open(__file__.replace('.py','.json'),'w') as f: f.write(json.dumps(out,indent=1)+'\n')
