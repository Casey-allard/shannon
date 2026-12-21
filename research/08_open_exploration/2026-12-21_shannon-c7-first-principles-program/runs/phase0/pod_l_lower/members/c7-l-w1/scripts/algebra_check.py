import math, json
from fractions import Fraction

def mul(x,y):
    b1,n1,a1,d1,o1,h1,v1=x['b'],x['n'],x['a'],x['d'],x['o'],x['h'],x['v']
    b2,n2,a2,d2,o2,h2,v2=y['b'],y['n'],y['a'],y['d'],y['o'],y['h'],y['v']
    return dict(
      b=b1*b2+h1*d2+v1*a2+d1*v2+a1*h2,
      n=n1*n2+(a1+d1)*(a2+d2),
      a=a1*n2+n1*d2,
      d=d1*n2+n1*a2,
      o=o1*n2+n1*o2,
      h=h1*n2+n1*v2,
      v=v1*n2+n1*h2)

def vec(d): return (d['b'],d['n'],d['a'],d['d'],d['o'],d['h'],d['v'])
seed=dict(b=359,n=322,a=19,d=26,o=8,h=8,v=8)

# balanced binary tree to power-of-two widths
trees={1:dict(seed)}
k=1
while k<64:
    trees[2*k]=mul(trees[k],trees[k]); k*=2
# arbitrary widths by binary decomposition (left-to-right)
def build(k):
    if k in trees: return trees[k]
    p=1
    while 2*p<=k: p*=2
    d=mul(trees[p],build(k-p))
    trees[k]=d; return d

print("== ordinary tuple sizes (balanced binary tree) ==")
print("k  B  N  A  D  O  H  V  sum   N==E_k? (A+D)==R_k?  rateN  rateB")
E=lambda k:(367**k+277**k)//2
R=lambda k:(367**k-277**k)//2
rows=[]
for k in range(1,17):
    d=build(k); s=sum(d.values())
    rN=math.exp(math.log(d['n'])/(5*k)); rb=math.exp(math.log(d['b'])/(5*k))
    okN = d['n']==E(k); okR=(d['a']+d['d'])==R(k)
    print(k,d['b'],d['n'],d['a'],d['d'],d['o'],d['h'],d['v'],s,okN,okR,f"{rN:.12f}",f"{rb:.12f}")
    rows.append((k,d,s,rN))
print("limit 367^(1/5)=",math.exp(math.log(367)/5))
print("check N formula for k=1..12:", all(build(k)['n']==E(k) for k in range(1,13)))
print("check A+D formula:", all(build(k)['a']+build(k)['d']==R(k) for k in range(1,13)))
# w=a-d recurrence
print("w=a-d:", [(k,build(k)['a']-build(k)['d']) for k in range(1,13)])

# paper prices
J={2:134753,3:49496015,4:18185380033,5:6682859228271,6:2456189458577209,7:902812024252777885,8:331856025848216749705,9:121990820188987232003439}
Q={2:27512,3:12858747,4:5424238700,5:2171271876875,6:842636000930544,7:320228526850747723,8:119999581753935568736,9:44514409280340766058759}
Jp={3:49493967,4:18183295169,5:6681442323567,6:2455387802572601}
Qp={3:12905723,4:5463725100,5:2193854783755,6:853568090850992}
print("== switch prices lambda_k=(R_k-Q_k)/(J_k-367^k) ==")
for k in range(3,10):
    lam=Fraction(R(k)-Q[k],J[k]-367**k)
    print(k, f"{float(lam):.9f}", "= lambda approx; paper:", {3:'18.874601',4:'15.878019',5:'13.653242',6:'11.988526'}.get(k,''))
print("== primed prices -(Q'-Q)/(J'-J) ==")
for k in range(3,7):
    lam=Fraction(-(Qp[k]-Q[k]),Jp[k]-J[k])
    print(k, f"{float(lam):.9f}", "dJ",Jp[k]-J[k],"dQ",Qp[k]-Q[k])
print("== final placement price arithmetic ==")
lam=Fraction(15575061,10**6)
print("lambda_place=",float(lam))
print("lambda*786432 - 10813440 =", float(lam*786432-10813440))
print("ratio cost/gain words:", Fraction(10813440,786432), "=",float(Fraction(10813440,786432)))
# cross-check required values for theta
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
rM=3.258840854198368095938177042064
rho=max(math.exp(math.log(J[k])/(5*k)) for k in range(2,10))
print("== ceilings ==")
print("rho* (best block rate, J9)=",repr(rho))
print("N=22001, L=700: N^(1/700)=",math.exp(math.log(22001)/700))
print("rho* * N^(1/700)=",rho*math.exp(math.log(22001)/700), "theta=",theta, "gap=",theta-rho*math.exp(math.log(22001)/700))
ln_need=700*math.log(theta/rho)
print("needed log N/L = log(theta/rho*)=",math.log(theta/rho)," ; N_needed=(theta/rho)^700=",math.exp(ln_need))
print("actual log N/L=",math.log(22001)/700)
print("theta^(700)/M =", math.exp(700*math.log(theta)-math.log(139381944687785834540912851152864644738977536423428972831229760236434648480675807511820607443843232929525011026461171897379035377391156373708237070147804103725624931342461756759763941832434960135470234681527180864209086762134689046394589427894911185911294355324023259314947278280163819750574438560068705330991904052565353311880282334033327482580352994101313217)))
# per-width quantities
print("== per-width exchange data ==")
for k in range(3,10):
    lam_k=Fraction(R(k)-Q[k],J[k]-367**k)
    print(k,"R-Q=",R(k)-Q[k],"E-(J-Q)=",E(k)-(J[k]-Q[k]),"lam=",float(lam_k),
          "excess over lam_place=", float(lam_k-lam), "*(J-367^k)=", float((lam_k-lam)*(J[k]-367**k)))
