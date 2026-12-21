import json,itertools,math,time,numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
p=7; D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
with open('outputs/line_orbits.json') as f: data=json.load(f)
reps=[tuple(o['rep']) for o in data['orbits']]
theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); target=theta7**4/7
print('target theta^4/7 =',target)
def build_graph(h):
    h=[x%7 for x in h]; piv=next(i for i,x in enumerate(h) if x!=0)
    inds=[i for i in range(4) if i!=piv]
    def red(x):
        xp=x[piv]%7
        return tuple((x[i]-xp*h[i])%7 for i in inds)
    S=sorted({red(v) for v in D4})
    assert (0,0,0) not in S
    V=list(itertools.product(range(7),repeat=3)); idx={v:i for i,v in enumerate(V)}
    Sset=set(S)
    edges=[]
    for i,v in enumerate(V):
        for s in S:
            w=tuple((v[j]+s[j])%7 for j in range(3))
            j=idx[w]
            if j>i: edges.append((i,j))
    return {'pivot':piv,'inds':inds,'S':S,'V':V,'edges':edges}
def delsarte(S):
    Sset=set(S)|{(0,0,0)}
    V=list(itertools.product(range(7),repeat=3)); idx={v:i for i,v in enumerate(V)}
    allowed=[v for v in V if v!=(0,0,0) and v not in Sset]
    reps=[]; used=set()
    for x in allowed:
        if x in used: continue
        nx=tuple((-a)%7 for a in x); reps.append((x,nx)); used.add(x); used.add(nx)
    m=len(reps); chars=V
    rows=[];cols=[];vals=[]
    for yi,y in enumerate(chars):
        for r,(x,nx) in enumerate(reps):
            dot=sum(x[t]*y[t] for t in range(3))%7
            coef=-2*math.cos(2*math.pi*dot/7)
            if abs(coef)>1e-12: rows.append(yi);cols.append(r);vals.append(coef)
    A=coo_matrix((vals,(rows,cols)),shape=(len(chars),m)).tocsr()
    c=-2*np.ones(m); b=np.ones(len(chars))
    res=linprog(c,A_ub=A,b_ub=b,bounds=[(0,None)]*m,method='highs')
    return None if res.fun is None else 1-res.fun
out=[]
for k,rep in enumerate(reps):
    G=build_graph(rep); S=G['S']; V=G['V']; E=G['edges']
    # eigen via Fourier: lambda_y=sum_s cos(2pi s.y/7) (real; symmetric S makes real)
    eigs=[]
    for y in V:
        e=0.0
        for s in S:
            e+=math.cos(2*math.pi*(sum(s[t]*y[t] for t in range(3))%7)/7)
        eigs.append(e)
    t=time.time(); th=delsarte(S); dt=time.time()-t
    rec={'orbit':k,'rep':list(rep),'orbit_size':data['orbits'][k]['size'],'pivot':G['pivot'],'S_size':len(S),'degree':len(S),'edges':len(E),'theta_delsarte':th,'theta_target':target,'theta_tight':(th is not None and abs(th-target)<1e-6),'eig_min':min(eigs),'eig_max':max(eigs),'lp_time':dt}
    out.append(rec)
    print(k,'rep',rep,'size',rec['orbit_size'],'|S|',len(S),'edges',len(E),'theta',th,'tight',rec['theta_tight'],'eig',round(min(eigs),5),round(max(eigs),5),flush=True)
    # save adjacency lists (343 lists) and edges in json
    adj=[[] for _ in range(343)]
    for i,j in E: adj[i].append(j); adj[j].append(i)
    with open(f'outputs/qH_orbit{k}.json','w') as f: json.dump({'orbit':k,'rep':list(rep),'orbit_size':rec['orbit_size'],'pivot':G['pivot'],'S':[list(s) for s in S],'edges':[[i,j] for i,j in E],'adj':adj,'theta_delsarte':th,'eig_min':min(eigs),'eig_max':max(eigs)},f)
with open('outputs/quotient_types.json','w') as f: json.dump(out,f,indent=1)
print('theta-tight orbits:',[r['orbit'] for r in out if r['theta_tight']])
