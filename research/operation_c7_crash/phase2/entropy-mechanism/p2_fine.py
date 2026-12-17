import numpy as np, math, json
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=np.eye(7)+s*A
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(p,s,n,iters=50000):
    eta=1.0/(2*(1+2*s)**n); y=p.copy(); t=1.0; p=p.copy()
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj_simplex(y-eta*(2*gy)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p,it
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
p=z['p2_0.554958'].copy()
ss=np.arange(u1,0.6001,0.002)
rows=[]; prev=None
for s in ss:
    p,it=minquad(p,s,2)
    m=float(p@applyW(p,s,2)); H=ent(p)
    supp=np.where(p>1e-12)[0]
    rows.append(dict(s=float(s),m=m,H=H,Delta=(H+math.log(m))/2,supp=int(len(supp)),
                     supplist=[int(x) for x in supp], minp=float(p[p>0].min())))
    if prev is None or len(supp)!=prev:
        print('support change at s=%.6f -> %d'%(s,len(supp)), flush=True)
        prev=len(supp)
print('s, Delta, m, supp head/tail')
for i in range(0,len(rows),5):
    r=rows[i]; print('%.6f %.6f %.8f %d %.2e'%(r['s'],r['Delta'],r['m'],r['supp'],r['minp']))
# summarize support sequence
seq=[r['supp'] for r in rows]; 
print('unique supp sizes', sorted(set(seq)))
# group
cur=seq[0]; st=0
for i in range(1,len(seq)+1):
    if i==len(seq) or seq[i]!=cur:
        print('  s in [%.6f,%.6f] supp=%d'%(rows[st]['s'],rows[min(i,len(seq)-1)]['s'],cur)); st=i; cur=seq[i] if i<len(seq) else None
json.dump(rows,open('p2_fine_grid.json','w'))

