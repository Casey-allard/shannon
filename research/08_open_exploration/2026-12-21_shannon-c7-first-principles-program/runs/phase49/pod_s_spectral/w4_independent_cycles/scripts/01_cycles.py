#!/usr/bin/env python3
"""Phase49/w4: observed trie row-type transition graph, h costs, min cycle mean."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_type_cycles.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best
# build D sets for crystals
def boxD(n):
    D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def cart(A,WA,B,WB):
    nA=A.shape[1];nB=B.shape[1];N=len(A)*len(B)
    DA=np.repeat(A,len(B),axis=0);DB=np.tile(B,(len(A),1));D=np.concatenate([DA,DB],axis=1);W=np.repeat(WA,len(B))*np.tile(WB,len(A));return D,W
def filterD(D,wt,K):
    K=np.asarray(K,dtype=np.int64)%P;mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
t0=time.time();D9,w9=boxD(9);D12,w12=boxD(12);D6,w6=boxD(6)
K9base=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K9phi=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D171=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=np.int64)
D149=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K12Rphi=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=np.int64)
K6r=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64)
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]],dtype=np.int64)
D6r,w6r=filterD(D6,w6,K6r);D6best,w6best=filterD(D6,w6,K6best)
D9b,w9b=filterD(D9,w9,K9base);D9p,w9p=filterD(D9,w9,K9phi)
D18,w18=cart(D9b,w9b,D9b,w9b)
D15,w15=cart(D6best,w6best,D9b,w9b)
crystals={'n9_base':(D9b,w9b),'n9_Rphibest':(D9p,w9p),'n12_D171':filterD(D12,w12,D171),'n12_D149':filterD(D12,w12,D149),'n12_Rphibest':filterD(D12,w12,K12Rphi),'n12_tensorRphimin2':cart(D6r,w6r,D6r,w6r),'n15_n6best_n9':(D15,w15),'n18_n9best2':(D18,w18)}
print('sizes',{k:len(v[0]) for k,v in crystals.items()},'time',time.time()-t0,flush=True)
# type keys / graph
types={} # key -> index
type_list=[];edge_counts={};trace=[];crystal_summary={}
def addtype(q):
    # canonicalize sign q1<->q6
    q0,q1,q6=q;q1,q6=min(q1,q6),max(q1,q6)
    key=tuple(round(x,9) for x in (q0,q1,q6))
    if key not in types:
        types[key]=len(type_list);C=q0*q0+q1*q1+q6*q6;pnz=1-q0;h=phi(C)-pnz*LN;type_list.append({'key':key,'q':[q0,q1,q6],'C':C,'P_nonzero':pnz,'h':h})
    return types[key]
for cname,(D,wt) in crystals.items():
    n=D.shape[1];Z=float(wt.sum());massweights=wt/Z;rphi=0.0;R2sum=0.0;nodes=0;edges_this={};paths=[]
    # recursive over prefix, store ids
    acc={'rphi':0.0,'nodes':0}
    def rec(ids,lev,parent_type,pkey,path_types):
        if not ids:return
        wtot=0.0;by={}
        for ii in ids:
            w=float(massweights[ii]);by[int(D[ii,lev])]=by.get(int(D[ii,lev]),0.0)+w;wtot+=w
        q=[by.get(0,0.0)/wtot,by.get(1,0.0)/wtot,by.get(6,0.0)/wtot];typ=addtype(q);acc['rphi']+=wtot*type_list[typ]['h'];acc['nodes']+=1
        if parent_type is not None:
            edge_counts[(parent_type,typ)]=edge_counts.get((parent_type,typ),0)+wtot;edges_this[(parent_type,typ)]=edges_this.get((parent_type,typ),0)+wtot
        if lev+1<n:
            for sy in (0,1,6):
                if sy in by:
                    sub=[ii for ii in ids if int(D[ii,lev])==sy]
                    rec(sub,lev+1,typ,pkey+(sy,),path_types+[typ])
    rec(list(range(len(D))),0,None,(),[])
    rphi=acc['rphi'];nodes=acc['nodes']
    crystal_summary[cname]={'n':int(n),'D':int(len(D)),'nodes':nodes,'Rphi_from_types':rphi,'types_count':len(set(t for t in []))}
    print('crystal',cname,'n',n,'D',len(D),'nodes',nodes,'Rphi_from_types',rphi,'types_sofar',len(type_list),'time',round(time.time()-t0,2),flush=True)
# graph analysis
V=len(type_list);adj=[set() for _ in range(V)]
for (a,b) in edge_counts:adj[a].add(b)
hedges=[type_list[v]['h'] for v in range(V)]
neg_states=[v for v in range(V) if hedges[v]<0]
print('types',V,'edges',len(edge_counts),'neg_states',len(neg_states),'min h',min(hedges) if V else None,flush=True)
# Karp min cycle mean with edge weight = h(destination), dp[k][v]
INF=1e100;dp=[[INF]*V for _ in range(V+1)]
for v in range(V):dp[0][v]=0.0
for k in range(1,V+1):
    for (a,b),cnt in edge_counts.items():
        if dp[k-1][a]+hedges[b]<dp[k][b]:dp[k][b]=dp[k-1][a]+hedges[b]
# compute min cycle mean via Karp; handle not all vertices reachable; dp0=0 all starts means paths any start
minmean=1e100;minv=None
for v in range(V):
    if dp[V][v]>=INF/2:continue
    mx=-1e100
    for k in range(V):
        if dp[k][v]>=INF/2 or dp[V][v]-dp[k][v] if False else False:pass
        if dp[k][v]<INF/2:
            val=(dp[V][v]-dp[k][v])/(V-k)
            if val>mx:mx=val
    if mx<minmean:minmean=mx;minv=v
print('Karp min cycle mean',minmean,'at',minv,'time',round(time.time()-t0,2),flush=True)
# Bellman-Ford negative cycle detection on edge weights h(dest), to extract one cycle if minmean<0
negcycle=[]
dist=[0.0]*V;par=[-1]*V
for it in range(V):
    upd=False
    for (a,b),cnt in edge_counts.items():
        if dist[a]+hedges[b]<dist[b]-1e-12:
            dist[b]=dist[a]+hedges[b];par[b]=a;upd=True
    if not upd:break
if upd:
    x=next((v for v in range(V) if par[v]!=-1),None)
    if x is not None:
        for _ in range(V):x=par[x] if par[x]!=-1 else x
        cur=x;seen=set()
        while cur not in seen:seen.add(cur);cur=par[cur] if par[cur]!=-1 else cur
        start=cur;cyc=[];cur=start
        while True:
            cyc.append(cur);cur=par[cur]
            if cur==start:break
        cyc=cyc[::-1];negcycle=cyc
print('negcycle nodes',[(type_list[v]['q'],type_list[v]['h']) for v in negcycle],flush=True)
# observed transitions table and h distribution
edge_records=[{'from':a,'to':b,'from_q':type_list[a]['q'],'to_q':type_list[b]['q'],'to_h':type_list[b]['h'],'count':int(round(cnt*1e9)) if cnt<1 else cnt,'weight_mass':cnt} for (a,b),cnt in sorted(edge_counts.items(),key=lambda kv:-kv[1])[:100]]
# canonical type list sorted by h
typerecords=[]
for i,t in enumerate(type_list):
    typerecords.append({'id':i,'q':t['q'],'C':t['C'],'P_nonzero':t['P_nonzero'],'h':t['h'],'outdeg':len(adj[i]),'h_negative':t['h']<0})
out={'types_count':V,'edges_count':len(edge_counts),'types':typerecords,'edges_top':edge_records,'negative_states':[typerecords[i] for i in neg_states],
     'min_h':min(hedges),'min_h_type':typerecords[int(np.argmin(hedges))],'karp_min_cycle_mean':minmean,'karp_argmin_vertex':int(minv) if minv is not None else None,
     'negative_cycle':[typerecords[v] for v in negcycle],'negative_cycle_mean':(sum(type_list[v]['h'] for v in negcycle)/len(negcycle)) if negcycle else None,
     'crystals':crystal_summary,'wall':time.time()-t0,'note':'edge weight=h(destination type); node cost h=phi(C)-P_nonzero*ln(1/u1); crystal Rphi=sum node mass*h.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0)
