#!/usr/bin/env python3
"""Independent audit Phase14 Q_H^2 codes for G=Q_(1,1,2,3): verify adjacency/witness/product/lift and arithmetic ceilings."""
import numpy as np,itertools,json,os,math
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
R=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P12=os.path.join(R,'runs','phase12','pod_s_spectral','w3_alpha_quotients','outputs')
A=np.load(os.path.join(P12,'A_E_1123.npy')).astype(np.uint8); ind=np.load(os.path.join(P12,'ind_E_1123_ils.npy')).astype(int)
N=A.shape[0]; deg=set(map(int,A.sum(1)))
valid=(A.shape==(343,343) and (A==A.T).all() and np.diag(A).sum()==0 and deg=={80})
ind=ind.tolist(); indep=all(A[i,j]==0 for i,j in itertools.combinations(ind,2)) and len(set(ind))==len(ind)==15
# product in strong square adjacency: adjacent iff (x==x' or A[x,x']=1) and (y==y' or A[y,y']=1) and pairs distinct
prod=[(x,y) for x in ind for y in ind]; conflicts=0
for (x,y),(xx,yy) in itertools.combinations(prod,2):
    if (x==xx or A[x,xx]==1) and (y==yy or A[y,yy]==1): conflicts+=1
# H intersection D4
H=[tuple((k*h)%7 for h in (1,1,2,3)) for k in range(7)]
D4=set(itertools.product((-1,0,1),repeat=4)); hit=[h for h in H if h in D4 and any(h)]
theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thQ=theta7**4/7
out={'N':N,'degree_set':list(deg),'symmetric_zero_diag':bool(valid),'ind_size':len(ind),'ind_zero_conflicts':bool(indep),'product_size':len(prod),'product_conflicts':conflicts,'product_independent':conflicts==0,'H':H,'H_nonzero_elements_in_D4':hit,'H_cap_D4_zero':hit==[],'theta_Q':thQ,'theta_Q_squared':thQ*thQ,'alpha_G2_theta_upper_int':math.floor(thQ*thQ),'baseline_product':225,'lift_baseline':49*225,'lift_target_226':49*226,'lift_target_248':49*248,'source':'phase12 w3 A_E_1123.npy/ind_E_1123_ils.npy read-only'}
json.dump(out,open(os.path.join(OUT,'audit_qh2_codes.json'),'w'),indent=1); print(out)
