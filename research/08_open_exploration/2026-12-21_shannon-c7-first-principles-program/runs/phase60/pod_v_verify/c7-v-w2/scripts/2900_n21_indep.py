import itertools,math,time
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
V=[1,1,6]
# group D9 by K9 syndrome
G={}
for d in itertools.product((0,1,6),repeat=9):
    syn=(sum(K9[0][j]*d[j] for j in range(9))%7)+7*(sum(K9[1][j]*d[j] for j in range(9))%7)+49*(sum(K9[2][j]*d[j] for j in range(9))%7)
    G.setdefault(syn,[]).append((d,sum(x!=0 for x in d)))
def neg(t):
    a=t%7;b=(t//7)%7;c=(t//49)%7
    return ((-a)%7)+7*((-b)%7)+49*((-c)%7)
def D_sets(s):
    sa=s[0]+7*s[1]+49*s[2]; sb=s[3]+7*s[4]+49*s[5]
    # branches (groupA,targetA,groupB,targetB,d3)
    parts=[(0,0,V),(neg(sa),neg(sb),V),(sa,sb,[6,6,1])]
    # wait d3=V condition Kd=-s -> groups neg(s); d3=-V condition Kd=s -> groups s
    # correct tuple list: (codeA, codeB, d3)
    parts=[(0,0,[0,0,0]),(neg(sa),neg(sb),V),(sa,sb,[6,6,1])]
    out=[]
    for ca,cb,d3 in parts:
        for da,wa in G[ca]:
            for db,wb in G[cb]:
                out.append((tuple(list(da)+list(db)+d3),wa+wb+sum(x!=0 for x in d3)))
    return out
PHI_CACHE={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    if C>=1-1e-14:return 0.0
    key=round(C,12)
    if key in PHI_CACHE:return PHI_CACHE[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12:continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12:continue
            d=math.sqrt(max(0.0,d2));a=(1-k*d)/m;b=a+d
            if a<-1e-12 or b>1+1e-12:continue
            a=max(a,0.0);b=min(b,1.0);H=0.0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            if H<best:best=H
    PHI_CACHE[key]=best;return best
def eval_s(s,n=21):
    D=D_sets(s); Z=sum(u**w for d,w in D); q=[u**w/Z for d,w in D]
    E=sum(qi*w for qi,(d,w) in zip(q,D)); target=E*LN; Cfull=sum(x*x for x in q)
    EC=[0.0]*n;El=[0.0]*n;Ep=[0.0]*n
    items=[(d,qi) for (d,w),qi in zip(D,q)]
    def rec(its,lev):
        if lev>=n:return
        groups={}
        for d,qi in its: groups.setdefault(d[lev],[]).append((d,qi))
        ws={a:sum(qi for d,qi in v) for a,v in groups.items()}
        tot=sum(ws.values())
        if tot<=0:return
        C=sum((x/tot)**2 for x in ws.values())
        EC[lev]+=tot*C;El[lev]+=tot*(-math.log(C));Ep[lev]+=tot*phi(C)
        if lev+1<n:
            for a,v in groups.items(): rec(v,lev+1)
    rec(items,0)
    return {'s':list(s),'D':len(D),'Z':Z,'Ea':E,'target':target,'Cfull':Cfull,'R2':sum(El)-target,'Rphi':sum(Ep)-target,'RJ':-sum(math.log(x) for x in EC)-target,'Rfull':-math.log(Cfull)-target}
if __name__=='__main__':
    tests=[[0,0,0,0,0,0],[0,0,0,0,0,1],[1,2,3,4,5,6]]
    for s in tests:
        t=time.time(); r=eval_s(s); print({k:(round(v,15) if isinstance(v,float) else v) for k,v in r.items()},"wall",round(time.time()-t,2),flush=True)
