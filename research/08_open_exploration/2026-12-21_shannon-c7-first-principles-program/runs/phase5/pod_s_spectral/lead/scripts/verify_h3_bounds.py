#!/usr/bin/env python3
"""Lead Phase-5: verify Q^2 21-set and derive H3 C lower bounds."""
import itertools, json, math

P = 7
B = (1, 2, 3)
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]
S0 = {( (x[1]-x[0]*B[1])%7, (x[2]-x[0]*B[2])%7 ) for x in D3} | {(0,0)}

def adj(u,v):
    if u==v: return False
    return ((v[0]-u[0])%7,(v[1]-u[1])%7) in S0

p3 = '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json'
with open(p3) as f: d=json.load(f)
pts=[(tuple(a),tuple(b)) for a,b in d['points']]
def adj2(x,y):
    if x==y: return False
    return (x[0]==y[0] or adj(x[0],y[0])) and (x[1]==y[1] or adj(x[1],y[1]))
conf=[(i,j) for i,j in itertools.combinations(range(len(pts)),2) if adj2(pts[i],pts[j])]
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
thetaQ=theta**3/7
out={'npts':len(pts),'distinct':len(set(pts)),'pairs_checked':len(pts)*(len(pts)-1)//2,
     'conflicts':len(conf),'independent':len(conf)==0,
     'theta_Q':thetaQ,'theta_Q_over_4':thetaQ/4,
     'rho2Q_upper_rounded4.00657':4.00657,
     'C_lower_from_Q2_with_4.00657':21/4.00657**2,
     'C_lower_if_rho2Q_4':21/16,
     'disjunction_for_C_le_5_4':'rho2(Q) >= sqrt(21/(5/4)) = '+str(math.sqrt(21/1.25))+' OR H3 C<=5/4 fails'}
with open('../outputs/h3_c_bounds.json','w') as fh: json.dump(out,fh,indent=1)
print(json.dumps(out,indent=1))
