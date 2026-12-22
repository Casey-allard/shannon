import math,time
ln=math.log
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return ln(7)
    if C>=1-1e-14: return 0.0
    key=round(C,13)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0.0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0.0); b=min(b,1.0); H=0.0
            if b>0: H-=k*b*ln(b)
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    phi_cache[key]=best; return best
def g(C,a,b): return a*(-ln(C))+b*(1-C)
def margin(C,a,b): return phi(C)-g(C,a,b)
a,b=-0.8025,2.4934
# dense grid: uniform 200k + log near1 and endpoints + breakpoints
pts=set([1/7,1.0])
for m in range(1,8): pts.add(1.0/m)
N=200000
for i in range(N+1): pts.add(1.0/max(1.0,1.0) if False else (1/7)+(1-1/7)*i/N)
for i in range(1,20001):
    # near 1 and near 1/7 logarithmic
    t=i/20000.0
    pts.add(1.0-(1.0-1/7)*10**(-9*t))
    pts.add((1/7)+(1.0-1/7)*10**(-9*t))
t0=time.time(); mn=(1e9,None); neg=0; n=0
for C in pts:
    if not (1/7-1e-15<=C<=1+1e-15): continue
    C=min(1.0,max(1/7,C)); mm=margin(C,a,b); n+=1
    if mm<mn[0]: mn=(mm,C)
    if mm < -1e-12: neg+=1
print("candidate",a,b,"points",n,"min_margin",mn,"neg_lt_-1e-12",neg,"wall",round(time.time()-t0,2))
for C in [1/7,1/6,1/5,1/4,1/3,1/2,0.5878471827791362,0.6,0.8,0.9,0.99,0.999,0.9999,1.0]:
    print("break/sample",C,"phi",phi(C),"g",g(C,a,b),"margin",margin(C,a,b))
# exact old/wrong vs corrected n9 C1
EC=[0.5332012186611763,0.5596792489068705,0.5953465671298618,0.8593039569545372,0.9688964649833924,1.0,1.0,1.0,1.0]
target=1.7084599282760005; S=sum(1-x for x in EC)
Elog_correct=1.969911415927482 # sum E[-ln(C_i)]=R2+target correct; NOT sum phi(EC_i)
Elog_wrong=sum(-ln(x) for x in EC) # sum -ln(E[C_i])=sum -ln(EC_i) old wrong Jensen direction
print("n9C1 S",S,"sumEC",sum(EC),"Elog_correct=sumE[-lnC_i]=R2+target",Elog_correct,"Elog_wrong=sum-lnEC_i",Elog_wrong)
for name,L in [("old_wrong",Elog_wrong),("correct",Elog_correct)]:
 print(name,"G",a*L+b*S-target,"minus Rphi",a*L+b*S-target-0.42968279114913055,"margin Rphi-G",0.42968279114913055-(a*L+b*S-target))
# check w1 lp max_minG alpha beta at n3 line C=.587847... ; n3 G-Rphi should equal g(C)-phi(C)
aa,bb=-0.9618401603942618,2.7017700950383325
C=0.5878471827791362
print("lp max_minG alpha beta at n3 C",C,"phi",phi(C),"g",g(C,aa,bb),"margin phi-g",margin(C,aa,bb),"g-phi",g(C,aa,bb)-phi(C))
# candidate safety near1 expansion
for eps in [1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9]:
    C=1-eps; print("near1 eps",eps,"margin",margin(C,a,b))
