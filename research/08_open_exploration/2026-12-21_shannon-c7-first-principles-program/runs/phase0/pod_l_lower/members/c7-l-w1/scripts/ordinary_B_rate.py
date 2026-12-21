"""Normalized ordinary-algebra recursion (doubling) with log tracking.
Shows B is super-367^k and computes the limiting rate; also the universal
scalar upper-bound recursion c_{t+1}=c_t^2+4/45.
"""
import math
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
# (A) exact balanced doubling, normalized ratios
n=322/367; u=45/367; a=19/367; d=26/367; h=8/367; v=8/367; o=8/367
logb=math.log(359/367)
print("== balanced doubling, normalized by 367^k, k=2^t ==")
print("t k   log(b)/k       rate_B")
for t in range(0,81):
    k=1<<t
    if t in (0,1,2,4,8,12,16,20,30,40,60,80):
        L=logb/k
        rate=math.exp((math.log(367)+L)/5)
        print(f"{t:2d} {k:24d} {L:.12e} {rate:.15f}")
    # normalized recurrences
    cross=h*d+v*a+d*v+a*h
    # nb = b^2 + cross ; track logb
    if logb < 300:
        b=math.exp(logb); nb=b*b+cross
        nlogb=math.log(nb)
    else:
        nlogb=2*logb+math.log1p(cross*math.exp(-2*logb))
    nb=n*n+(a+d)*(a+d)
    na=a*n+n*d
    nd=d*n+n*a
    no=o*n+n*o
    nh=h*n+n*v
    nv=v*n+n*h
    if t==80: logb80=nlogb
    logb,n,a,d,o,h,v=nlogb,nb,na,nd,no,nh,nv
rate_bal=math.exp((math.log(367)+logb80/(1<<81))/5)
print("balanced limit rate_B =",rate_bal)
# (B) universal scalar upper recursion c_{t+1}=c_t^2+4/45, c_0=359/367
logc=math.log(359/367); Ls=[]
print()
print("== universal scalar upper recursion c->c^2+4/45 (c0=359/367) ==")
for t in range(0,101):
    L=logc/(1<<t); Ls.append(L)
    if t in (0,4,8,12,16,20,30,40,60,100):
        print(f"t={t:2d} L={L:.12e} rate={math.exp((math.log(367)+L)/5):.15f}")
    logc=2*logc+math.log1p((4/45)*math.exp(-2*logc)) if logc>0 else math.log(math.exp(2*logc)+4/45)
rate_ub=math.exp((math.log(367)+logc/(1<<101))/5)
print("upper-recursion rate =",rate_ub, " vs theta=",theta," gap=",theta-rate_ub)
print("balanced rate <= upper rate:",rate_bal<=rate_ub)
print("rate_bal=",rate_bal,"; rate_ub=",rate_ub)
