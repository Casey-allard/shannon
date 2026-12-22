#!/usr/bin/env python3
"""Phase 47: phi7(C) properties, bounds relative -ln C, curvature and linear pieces."""
import json,math,os
OUT=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs');os.makedirs(OUT,exist_ok=True)
def phi(C):
 C=max(1/7,min(1.0,C));best=float('inf');arg=None
 for m in range(1,8):
  if abs(C-1/m)<1e-12:
   if math.log(m)<best:best=math.log(m);arg=(m,None)
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
   if a<-1e-12 or b<-1e-12:continue
   a=max(0,a);b=max(0,b);H=0
   if b>0:H-=k*b*math.log(b)
   if a>0:H-=(m-k)*a*math.log(a)
   if H<best:best=H;arg=(m,k)
 return best,arg
# sample grid
Cs=[1/7,0.16,0.2,0.25,1/3,0.4,0.45,0.5,0.55,0.6,0.7,0.8,0.9,0.95,1.0]
tab=[]
for C in Cs:
 v,arg=phi(C);tab.append({'C':C,'phi':v,'minus_lnC':-math.log(C),'gap_phi_plus_lnC':v+math.log(C),'arg':arg})
print('table');[print(x) for x in tab]
# concavity/convexity via dense grid second differences
N=2000;a=1/7;b=1-1e-9;xs=[a+(b-a)*i/N for i in range(N+1)];ys=[phi(x)[0] for x in xs];h=(b-a)/N
conc=0;conv=0;minsec=1e9;maxsec=-1e9
for i in range(1,N):
 sec=(ys[i+1]-2*ys[i]+ys[i-1])/(h*h)
 minsec=min(minsec,sec);maxsec=max(maxsec,sec)
 if sec>1e-8:conv+=1
 if sec<-1e-8:conc+=1
print('second diff min/max',minsec,maxsec,'conv',conv,'conc',conc)
# test gap>=0 dense
mingap=min(phi(x)[0]+math.log(x) for x in xs);maxgap=max(phi(x)[0]+math.log(x) for x in xs)
# check linearity pieces by slopes around intervals
slopes=[]
for C in [0.2,0.3,1/3,0.4,0.48,0.5,0.52,0.6,0.8,0.95]:
 e=1e-6;slope=(phi(C+e)[0]-phi(C-e)[0])/(2*e);slopes.append({'C':C,'slope':slope})
out={'table':tab,'curvature':{'grid_points':N+1,'conv_count':conv,'conc_count':conc,'min_second_diff':minsec,'max_second_diff':maxsec,'note':'numerical; phi appears piecewise smooth/curved, not piecewise linear'},'gap_phi_plus_lnC':{'min':mingap,'max':maxgap,'identity':'phi(C)>= -ln C >=1-C; equality iff uniform distribution on support (C=1/m)'},'slopes':slopes,
 'facts':['phi7(C)=min H(p) over 7-symbol distributions with collision C; support<=m where C>=1/m; phi(1/m)=ln m exactly; phi nonincreasing in C; phi(1)=0.',
          'H(p)>=-ln(sum p^2)=-ln C (Renyi monotonicity), so phi(C)>=-ln C; equality iff p uniform on its support C=1/m.',
          'Hence Rphi=sum E phi(C_i)-target >= sum E[-ln C_i]-target=R2; Rphi>=R2 always (also true by Jensen Elog>= -ln EC? here pointwise). Equality iff every conditional distribution is uniform on its support (C_i in {1/m}).',
          'Pointwise phi(C)>=1-C; gives Rphi>=n-sum_i E C_i-target, often weak/negative.',
          'Rphi>=0 not implied by R2; if Rphi<=0 then R2<=Rphi<=0; negative R2 does NOT imply negative Rphi.']}
with open(os.path.join(OUT,'01_phi_analysis.json'),'w') as f: json.dump(out,f,indent=2)
